# PENERAPAN ANALISIS FAKTOR DAN PERAMALAN ETS SERTA SARIMA DALAM MENGANALISIS
# POLA PENJUALAN HARIAN PRODUK BUSA PADA POLYURETHANE MOULDING INDONESIA
# Mata kuliah : Statistika Analis (INF-1318)
# Kelompok    : 1
# Anggota     : Deni Kristian (253016012)
#               Nathanael Alfredo Handoko (253016025)
#               Jonathan Valentino S (253016002)

# Paket
library(readxl)
library(dplyr)
library(tidyr)
library(psych)
library(GPArotation)
library(forecast)
library(tseries)
library(ggplot2)
library(openxlsx)

set.seed(123)
dir.create("output", showWarnings = FALSE)

# Pengaturan
file_data <- "Dataset_Penjualan_PMI_48_Hari.xlsx"
kategori <- "Busa"
periode <- 7
h_uji <- 7
h_ramal <- 14

# 1. IMPORT DAN PREPROCESSING

df <- read_excel(file_data, sheet = "Data Transaksi")
df$tanggal <- as.Date(df$tanggal)
str(df)

# Indikator harian produk busa
busa <- df %>% filter(kategori_produk == kategori)
semua_hari <- seq(min(df$tanggal), max(df$tanggal), by = "day")

harian <- busa %>%
  group_by(tanggal) %>%
  summarise(
    qty_pcs = sum(jumlah),
    omzet_rp = sum(subtotal_item),
    n_transaksi = n_distinct(id_transaksi),
    n_pelanggan = n_distinct(id_pelanggan),
    n_produk = n_distinct(nama_produk),
    n_baris_item = n(),
    n_kota = n_distinct(kota_pelanggan)
  )

ongkir <- busa %>%
  group_by(tanggal, id_transaksi) %>%
  summarise(ongkir = first(ongkir), .groups = "drop") %>%
  group_by(tanggal) %>%
  summarise(ongkir_rp = sum(ongkir))

konteks <- df %>%
  group_by(tanggal) %>%
  summarise(
    omzet_total = sum(subtotal_item),
    n_trx_total = n_distinct(id_transaksi),
    n_pel_total = n_distinct(id_pelanggan)
  )

data_harian <- data.frame(tanggal = semua_hari) %>%
  left_join(harian, by = "tanggal") %>%
  left_join(ongkir, by = "tanggal") %>%
  left_join(konteks, by = "tanggal") %>%
  mutate(across(-tanggal, ~ replace_na(.x, 0))) %>%
  mutate(
    harga_rata2 = ifelse(qty_pcs > 0, omzet_rp / qty_pcs, 0),
    pangsa_omzet = ifelse(omzet_total > 0, omzet_rp / omzet_total, 0)
  ) %>%
  select(-omzet_total) %>%
  arrange(tanggal)

indikator <- setdiff(names(data_harian), "tanggal")

cat("Jumlah hari:", nrow(data_harian), "\n")
cat("Hari tanpa transaksi busa:", sum(data_harian$n_transaksi == 0), "\n")
cat("Jumlah missing value:", sum(is.na(data_harian[, indikator])), "\n")

# Pemeriksaan outlier
for (v in indikator) {
  x <- data_harian[[v]]
  
  if (sd(x) > 0) {
    bawah <- mean(x) - 3 * sd(x)
    atas <- mean(x) + 3 * sd(x)
    
    cat(v, ": outlier =", sum(x < bawah | x > atas), "\n")
    
    data_harian[[v]] <- pmin(pmax(x, bawah), atas)
  }
}

# Pemeriksaan korelasi antarindikator
R <- cor(data_harian[, indikator])
buang <- c()

for (i in seq_along(indikator)) {
  for (j in seq_len(i - 1)) {
    if (abs(R[i, j]) > 0.98 && !(indikator[j] %in% buang)) {
      buang <- c(buang, indikator[i])
    }
  }
}

buang <- unique(buang)

if (length(buang) > 0) {
  cat("Variabel dibuang:", paste(buang, collapse = ", "), "\n")
  indikator <- setdiff(indikator, buang)
}

konstan <- indikator[sapply(data_harian[, indikator], sd) == 0]

if (length(konstan) > 0) {
  cat("Variabel konstan dibuang:", paste(konstan, collapse = ", "), "\n")
  indikator <- setdiff(indikator, konstan)
}

z <- as.data.frame(scale(data_harian[, indikator]))
tanggal <- data_harian$tanggal

png("output/01_korelasi_indikator.png", 900, 800, res = 130)
corPlot(cor(z), numbers = TRUE, main = "Korelasi antar Indikator", las = 2)
dev.off()

# 2. ANALISIS FAKTOR

R <- cor(z)
kmo <- KMO(R)
bart <- cortest.bartlett(R, n = nrow(z))

print(kmo)
print(bart)

eig <- eigen(R)$values
print(eig)

n_kaiser <- sum(eig > 1)

png("output/02_scree_parallel.png", 1000, 650, res = 130)
pa <- fa.parallel(
  z,
  fa = "fa",
  fm = "minres",
  n.iter = 100,
  main = "Scree Plot dan Parallel Analysis"
)
dev.off()

n_faktor <- max(1, min(n_kaiser, floor(ncol(z) / 3)))

cat(
  "Kaiser =", n_kaiser,
  "| Parallel =", pa$nfact,
  "| dipakai =", n_faktor, "\n"
)

rotasi <- ifelse(n_faktor > 1, "varimax", "none")

fit <- fa(
  z,
  nfactors = n_faktor,
  fm = "wls",
  rotate = rotasi,
  scores = "regression"
)

print(fit, digits = 3)

L <- unclass(fit$loadings)
colnames(L) <- paste0("F", 1:ncol(L))

skor <- as.data.frame(fit$scores)
colnames(skor) <- colnames(L)

loading <- data.frame(
  variabel = rownames(L),
  round(L, 3),
  communality = round(fit$communality, 3),
  uniqueness = round(fit$uniquenesses, 3)
)

ss <- colSums(L^2)

varians <- data.frame(
  faktor = colnames(L),
  SS_loading = round(ss, 3),
  prop_varians = round(ss / ncol(z), 3),
  kumulatif = round(cumsum(ss / ncol(z)), 3)
)

print(loading)
print(varians)

nama_faktor <- data.frame(
  faktor = colnames(L),
  indikator_dominan = NA
)

for (i in 1:ncol(L)) {
  dominan <- rownames(L)[abs(L[, i]) >= 0.50]
  
  if (length(dominan) == 0) {
    dominan <- rownames(L)[which.max(abs(L[, i]))]
  }
  
  nama_faktor$indikator_dominan[i] <- paste(dominan, collapse = ", ")
}

print(nama_faktor)

# 3. FACTOR SCORES SEBAGAI TIME SERIES

tabel_skor <- cbind(tanggal = tanggal, skor)

deret <- lapply(skor, function(s) ts(s, frequency = periode))

panjang <- pivot_longer(
  tabel_skor,
  -tanggal,
  names_to = "faktor",
  values_to = "skor"
)

p <- ggplot(panjang, aes(tanggal, skor)) +
  geom_line(color = "#1F4E79") +
  geom_point(size = 1.2, color = "#1F4E79") +
  geom_hline(yintercept = 0, linetype = "dashed", color = "grey50") +
  facet_wrap(~faktor, ncol = 1, scales = "free_y") +
  labs(
    title = "Factor Scores Harian Penjualan Busa",
    x = "Tanggal",
    y = "Factor score"
  ) +
  theme_minimal()

ggsave(
  "output/03_plot_factor_scores.png",
  p,
  width = 9,
  height = 3 + 2.2 * ncol(L),
  dpi = 130
)

# 4 DAN 5. ANALISIS TIME SERIES, PEMODELAN, DAN FORECASTING

akurasi_semua <- data.frame()
diagnostik_semua <- data.frame()
forecast_semua <- data.frame()

for (f in names(deret)) {
  
  y <- deret[[f]]
  n <- length(y)
  
  cat("\n", f, "\n")
  
  # Dekomposisi STL
  d <- stl(y, s.window = "periodic", robust = TRUE)
  komp <- d$time.series
  
  kekuatan_trend <- max(
    0,
    1 - var(komp[, "remainder"]) /
      var(komp[, "trend"] + komp[, "remainder"])
  )
  
  kekuatan_musiman <- max(
    0,
    1 - var(komp[, "remainder"]) /
      var(komp[, "seasonal"] + komp[, "remainder"])
  )
  
  cat(
    "Kekuatan trend =", round(kekuatan_trend, 2),
    "| kekuatan musiman =", round(kekuatan_musiman, 2), "\n"
  )
  
  png(paste0("output/04_dekomposisi_", f, ".png"), 1000, 750, res = 130)
  plot(d, main = paste("Dekomposisi STL -", f))
  dev.off()
  
  # Uji stasioneritas dan ACF PACF
  adf <- adf.test(y)
  print(adf)
  
  cat("Diferensiasi yang disarankan (ndiffs):", ndiffs(y, test = "adf"), "\n")
  
  png(paste0("output/05_acf_pacf_", f, ".png"), 1100, 500, res = 130)
  
  par(mfrow = c(1, 2))
  acf(y, lag.max = 21, main = paste("ACF -", f))
  pacf(y, lag.max = 21, main = paste("PACF -", f))
  par(mfrow = c(1, 1))
  
  dev.off()
  
  # Pembagian data latih dan data uji
  latih <- window(y, end = time(y)[n - h_uji])
  uji <- window(y, start = time(y)[n - h_uji + 1])
  
  # Pemodelan ETS dan SARIMA
  m_ets <- ets(latih)
  
  m_sar <- auto.arima(
    latih,
    seasonal = TRUE,
    stepwise = FALSE,
    approximation = FALSE
  )
  
  f_ets <- forecast(m_ets, h = h_uji)
  f_sar <- forecast(m_sar, h = h_uji)
  f_nv <- snaive(latih, h = h_uji)
  
  print(m_ets)
  print(m_sar)
  
  # Evaluasi akurasi model
  skala <- mean(abs(diff(latih, lag = periode)))
  
  akurasi <- function(ramalan, nama) {
    e <- uji - ramalan
    
    data.frame(
      faktor = f,
      model = nama,
      RMSE = sqrt(mean(e^2)),
      MAE = mean(abs(e)),
      MAPE = mean(abs(e / uji)) * 100,
      MASE = mean(abs(e)) / skala
    )
  }
  
  hasil_akurasi <- rbind(
    akurasi(f_ets$mean, paste("ETS", m_ets$method)),
    akurasi(f_sar$mean, paste("SARIMA", sub("^ARIMA", "", as.character(m_sar)))),
    akurasi(f_nv$mean, "Seasonal naive")
  )
  
  print(hasil_akurasi)
  
  akurasi_semua <- rbind(akurasi_semua, hasil_akurasi)
  
  # Uji diagnostik Ljung-Box
  npar_ets <- sum(
    names(m_ets$par) %in% c("alpha", "beta", "gamma", "phi")
  )
  
  npar_sar <- length(coef(m_sar))
  
  lag_ets <- max(10, npar_ets + 1)
  lag_sar <- max(10, npar_sar + 1)
  
  lb_ets <- Box.test(
    residuals(m_ets),
    lag = lag_ets,
    type = "Ljung-Box",
    fitdf = npar_ets
  )
  
  lb_sar <- Box.test(
    residuals(m_sar),
    lag = lag_sar,
    type = "Ljung-Box",
    fitdf = npar_sar
  )
  
  diag <- data.frame(
    faktor = f,
    model = c("ETS", "SARIMA"),
    lag = c(lag_ets, lag_sar),
    statistik = c(lb_ets$statistic, lb_sar$statistic),
    p_value = c(lb_ets$p.value, lb_sar$p.value)
  )
  
  diag$kesimpulan <- ifelse(
    diag$p_value > 0.05,
    "white noise",
    "masih ada autokorelasi"
  )
  
  print(diag)
  
  diagnostik_semua <- rbind(diagnostik_semua, diag)
  
  # Pemeriksaan residual
  png(paste0("output/06_residual_ETS_", f, ".png"), 1000, 800, res = 130)
  checkresiduals(m_ets)
  dev.off()
  
  png(paste0("output/06_residual_SARIMA_", f, ".png"), 1000, 800, res = 130)
  checkresiduals(m_sar)
  dev.off()
  
  # Pemilihan model terbaik
  if (hasil_akurasi$RMSE[1] <= hasil_akurasi$RMSE[2]) {
    
    terbaik <- "ETS"
    k <- m_ets$components
    
    final <- ets(
      y,
      model = paste0(k[1:3], collapse = ""),
      damped = if (k[4] == "TRUE") TRUE else NULL
    )
    
  } else {
    
    terbaik <- "SARIMA"
    ord <- arimaorder(m_sar)
    nama_koef <- names(coef(m_sar))
    
    ord_musim <- if (length(ord) >= 6) ord[4:6] else c(0, 0, 0)
    
    final <- Arima(
      y,
      order = ord[1:3],
      seasonal = list(order = ord_musim, period = periode),
      include.mean = "intercept" %in% nama_koef,
      include.drift = "drift" %in% nama_koef
    )
  }
  
  cat("Model terbaik", f, ":", terbaik, "\n")
  
  # Peramalan 14 hari ke depan
  fc <- forecast(final, h = h_ramal, level = c(80, 95))
  
  tabel_fc <- data.frame(
    faktor = f,
    model = terbaik,
    tanggal = seq(
      max(tanggal) + 1,
      by = "day",
      length.out = h_ramal
    ),
    ramalan = as.numeric(fc$mean),
    bawah80 = as.numeric(fc$lower[, 1]),
    atas80 = as.numeric(fc$upper[, 1]),
    bawah95 = as.numeric(fc$lower[, 2]),
    atas95 = as.numeric(fc$upper[, 2])
  )
  
  print(tabel_fc)
  
  forecast_semua <- rbind(forecast_semua, tabel_fc)
  
  p <- autoplot(fc) +
    labs(
      title = paste0(
        "Peramalan ", f, " (", terbaik, ") ",
        h_ramal, " hari ke depan"
      ),
      x = "Minggu ke-",
      y = "Factor score"
    ) +
    theme_minimal()
  
  ggsave(
    paste0("output/07_forecast_", f, ".png"),
    p,
    width = 9,
    height = 4.5,
    dpi = 130
  )
}

# 6. MENYIMPAN HASIL ANALISIS

hasil <- list(
  indikator_harian = data_harian,
  korelasi = data.frame(variabel = rownames(R), round(R, 3)),
  KMO_per_variabel = data.frame(
    variabel = names(kmo$MSAi),
    MSA = round(kmo$MSAi, 3)
  ),
  eigenvalue = data.frame(
    komponen = seq_along(eig),
    eigenvalue = round(eig, 3)
  ),
  factor_loading = loading,
  varians_faktor = varians,
  nama_faktor = nama_faktor,
  factor_scores = tabel_skor,
  akurasi_model = akurasi_semua,
  diagnostik = diagnostik_semua,
  forecast = forecast_semua
)

wb <- createWorkbook()

for (nm in names(hasil)) {
  addWorksheet(wb, nm)
  writeData(wb, nm, hasil[[nm]])
}

saveWorkbook(
  wb,
  "output/hasil_analisis.xlsx",
  overwrite = TRUE
)

cat("\nSelesai. Hasil tersimpan di folder output.\n")