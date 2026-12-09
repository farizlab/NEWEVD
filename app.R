# 1. IMPORT LIBRARY

library(shiny)
library(bslib)
library(dplyr)
library(tidyr)
library(ggplot2)
library(plotly)
library(DT)


# 2. FUNGSI DASAR

fmt_id <- function(x, digits = 2) {
  formatC(round(x, digits), format = "f", digits = digits, decimal.mark = ",", big.mark = ".")
}

fmt_p <- function(p) {
  vapply(p, function(x) {
    if (is.na(x)) NA_character_
    else if (x < 0.001) "< 0,001"
    else fmt_id(x, 3)
  }, character(1))
}

fmt_p_txt <- function(p) if (p < 0.001) "< 0,001" else paste("=", fmt_id(p, 3))

kesimpulan_asumsi <- function(p) ifelse(p > 0.05, "Terpenuhi", "Tidak terpenuhi")
kesimpulan_uji <- function(p) ifelse(p < 0.05, "Signifikan (p < 0,05)", "Tidak signifikan")
keputusan <- function(pv) if (pv < 0.05) "Tolak H0" else "Gagal tolak H0"


# 3. LOAD & PERSIAPAN DATA

raw_data <- read.csv2(
  "data_bersih_2024_2025_R.csv",
  stringsAsFactors = FALSE,
  fileEncoding = "UTF-8"
)

food_data <- raw_data %>%
  mutate(
    kode = as.integer(kode),
    provinsi = trimws(as.character(provinsi)),
    tahun = factor(as.character(tahun), levels = c("2024", "2025")),
    ikp = as.numeric(ikp),
    ikps = as.numeric(ikps),
    konsumsi = as.numeric(konsumsi),
    pou = as.numeric(pou),
    inflasi = as.numeric(inflasi),
    kategori_ketahanan_pangan = factor(
      trimws(as.character(kategori_ketahanan_pangan)),
      levels = c("Rendah", "Tinggi")
    )
  )

VARS_NUM <- c("ikp", "ikps", "konsumsi", "pou", "inflasi")

# Variabel biner untuk regresi logistik: 1 = Tinggi, 0 = Rendah
food_data$tinggi_bin <- as.integer(food_data$kategori_ketahanan_pangan == "Tinggi")


# 4. FUNGSI UJI STATISTIK (manual, tanpa paket tambahan)


# Brown-Forsythe: Levene berbasis median
brown_forsythe <- function(y, g) {
  med <- ave(y, g, FUN = median)
  dev <- abs(y - med)
  tab <- summary(aov(dev ~ g))[[1]]
  c(F = tab$`F value`[1], p = tab$`Pr(>F)`[1])
}

# VIF_j = 1 / (1 - R2_j)
hitung_vif <- function(df) {
  X <- model.matrix(~ ., data = df)[, -1, drop = FALSE]
  Xd <- as.data.frame(X)
  vif <- vapply(seq_along(Xd), function(j) {
    aux <- lm(Xd[[j]] ~ ., data = Xd[-j])
    1 / (1 - summary(aux)$r.squared)
  }, numeric(1))
  data.frame(
    Variabel = colnames(X),
    VIF = round(vif, 3),
    Keterangan = ifelse(vif > 10, "Multikolinearitas tinggi",
                        ifelse(vif > 5, "Perlu diwaspadai", "Tidak ada multikolinearitas")),
    stringsAsFactors = FALSE
  )
}

# Breusch-Pagan
uji_bp <- function(model) {
  e2 <- residuals(model)^2
  X <- as.data.frame(model.matrix(model)[, -1, drop = FALSE])
  aux <- lm(e2 ~ ., data = X)
  LM <- nrow(X) * summary(aux)$r.squared
  k <- ncol(X)
  c(LM = LM, df = k, p = pchisq(LM, k, lower.tail = FALSE))
}

# Hosmer-Lemeshow
hosmer_lemeshow <- function(y, p, g = 10) {
  breaks <- unique(quantile(p, probs = seq(0, 1, length.out = g + 1)))
  grp <- cut(p, breaks = breaks, include.lowest = TRUE)
  n <- tapply(y, grp, length)
  obs1 <- tapply(y, grp, sum)
  exp1 <- tapply(p, grp, sum)
  obs0 <- n - obs1
  exp0 <- n - exp1
  chi <- sum((obs1 - exp1)^2 / exp1 + (obs0 - exp0)^2 / exp0)
  df <- length(n) - 2
  c(Chi2 = chi, df = df, p = pchisq(chi, df, lower.tail = FALSE))
}

# Metrik klasifikasi untuk satu kelas
class_metrics <- function(act, pred, pos) {
  tp <- sum(pred == pos & act == pos)
  fp <- sum(pred == pos & act != pos)
  fn <- sum(pred != pos & act == pos)
  prec <- tp / (tp + fp)
  rec <- tp / (tp + fn)
  f1 <- 2 * prec * rec / (prec + rec)
  c(Precision = prec, Recall = rec, F1 = f1, Support = sum(act == pos))
}

# Silhouette rata-rata dari matriks jarak D
silhouette_avg <- function(cl, D) {
  cl <- as.integer(cl)
  n <- length(cl)
  s <- numeric(n)
  for (i in seq_len(n)) {
    same <- which(cl == cl[i])
    same <- same[same != i]
    a <- if (length(same) > 0) mean(D[i, same]) else 0
    others <- setdiff(unique(cl), cl[i])
    b <- min(vapply(others, function(k) mean(D[i, cl == k]), numeric(1)))
    s[i] <- if (max(a, b) == 0) 0 else (b - a) / max(a, b)
  }
  mean(s)
}


# 5. MODEL STATISTIK INFERENSIAL

# --- ANOVA satu arah ---
MODEL_AOV <- aov(ikp ~ kategori_ketahanan_pangan, data = food_data)
AOV_TAB <- summary(MODEL_AOV)[[1]]
ETA2 <- AOV_TAB$`Sum Sq`[1] / sum(AOV_TAB$`Sum Sq`)
F_AOV <- AOV_TAB$`F value`[1]
P_AOV <- AOV_TAB$`Pr(>F)`[1]
SW_AOV <- shapiro.test(residuals(MODEL_AOV))
LEV_AOV <- brown_forsythe(food_data$ikp, food_data$kategori_ketahanan_pangan)
P_TUKEY <- TukeyHSD(MODEL_AOV)$kategori_ketahanan_pangan[1, "p adj"]

# --- Regresi linier berganda ---
MODEL_LM <- lm(ikp ~ ikps + konsumsi + pou + inflasi + tahun, data = food_data)
SM_LM <- summary(MODEL_LM)
R2_LM <- SM_LM$r.squared
R2_LM_ADJ <- SM_LM$adj.r.squared
FS_LM <- SM_LM$fstatistic
P_F_LM <- pf(FS_LM[1], FS_LM[2], FS_LM[3], lower.tail = FALSE)
SW_LM <- shapiro.test(residuals(MODEL_LM))
BP_LM <- uji_bp(MODEL_LM)

df_reset <- food_data
df_reset$yhat <- fitted(MODEL_LM)
MODEL_RESET <- lm(ikp ~ ikps + konsumsi + pou + inflasi + tahun + I(yhat^2) + I(yhat^3),
                  data = df_reset)
RESET_TAB <- anova(MODEL_LM, MODEL_RESET)
RESET_F <- RESET_TAB$F[2]
RESET_P <- RESET_TAB$`Pr(>F)`[2]
VIF_LM <- hitung_vif(food_data[, c("ikps", "konsumsi", "pou", "inflasi", "tahun")])

# Data untuk grafik aktual vs prediksi
LM_DF <- data.frame(
  aktual = food_data$ikp,
  fitted = as.numeric(fitted(MODEL_LM)),
  label = paste0(food_data$provinsi, " (", food_data$tahun, ")")
)

# --- Regresi logistik biner
VARS_GLM <- c("pou", "konsumsi", "inflasi", "ikps")
MODEL_GLM <- suppressWarnings(
  glm(tinggi_bin ~ pou + konsumsi + inflasi + ikps, data = food_data, family = binomial)
)
MODEL_GLM0 <- suppressWarnings(glm(tinggi_bin ~ 1, data = food_data, family = binomial))
SM_GLM <- summary(MODEL_GLM)
R2_GLM <- 1 - MODEL_GLM$deviance / MODEL_GLM$null.deviance
VIF_GLM <- hitung_vif(food_data[, VARS_GLM])

# Box-Tidwell
bt_df <- food_data
for (v in VARS_GLM) {
  xs <- food_data[[v]] - min(food_data[[v]]) + 1
  bt_df[[paste0(v, "_ln")]] <- xs * log(xs)
}
MODEL_BT <- suppressWarnings(
  glm(tinggi_bin ~ pou + konsumsi + inflasi + ikps + pou_ln + konsumsi_ln + inflasi_ln + ikps_ln,
      data = bt_df, family = binomial)
)

PROB_GLM <- fitted(MODEL_GLM)
HL_GLM <- hosmer_lemeshow(food_data$tinggi_bin, PROB_GLM)
GLM_DEV <- deviance(MODEL_GLM)
GLM_DEV_DF <- df.residual(MODEL_GLM)
GLM_DEV_P <- pchisq(GLM_DEV, GLM_DEV_DF, lower.tail = FALSE)
LR_STAT <- MODEL_GLM0$deviance - MODEL_GLM$deviance
LR_DF <- length(coef(MODEL_GLM)) - 1
LR_P <- pchisq(LR_STAT, LR_DF, lower.tail = FALSE)

PRED_CLASS <- as.integer(PROB_GLM >= 0.5)
ACT_CLASS <- food_data$tinggi_bin
ACCURACY <- mean(PRED_CLASS == ACT_CLASS)
CM_TN <- sum(PRED_CLASS == 0 & ACT_CLASS == 0)
CM_FP <- sum(PRED_CLASS == 1 & ACT_CLASS == 0)
CM_FN <- sum(PRED_CLASS == 0 & ACT_CLASS == 1)
CM_TP <- sum(PRED_CLASS == 1 & ACT_CLASS == 1)

# Data odds ratio dan CI 95% untuk forest plot
GLM_OR <- exp(coef(MODEL_GLM)[-1])
GLM_CI <- exp(suppressMessages(confint.default(MODEL_GLM))[-1, , drop = FALSE])
GLM_OR_DF <- data.frame(
  var = names(GLM_OR),
  or = unname(GLM_OR),
  lo = unname(GLM_CI[, 1]),
  hi = unname(GLM_CI[, 2])
)
GLM_OR_DF$err_minus <- GLM_OR_DF$or - GLM_OR_DF$lo
GLM_OR_DF$err_plus <- GLM_OR_DF$hi - GLM_OR_DF$or

# --- K-Means ---
X_STD <- scale(food_data[, VARS_NUM])
D_STD <- as.matrix(dist(X_STD))

WSS_K <- 1:10
WSS_VAL <- vapply(WSS_K, function(k) {
  set.seed(123)
  kmeans(X_STD, centers = k, nstart = 25)$tot.withinss
}, numeric(1))

SIL_K <- 2:10
SIL_VAL <- vapply(SIL_K, function(k) {
  set.seed(123)
  silhouette_avg(kmeans(X_STD, centers = k, nstart = 25)$cluster, D_STD)
}, numeric(1))

PCA_FIT <- prcomp(X_STD)
VAR_EXP <- round(100 * PCA_FIT$sdev^2 / sum(PCA_FIT$sdev^2), 1)


# 6. WARNA

PAL <- list(
  olive_dark = "#2b3a1e",
  forest     = "#2f5a3a",
  sage       = "#6b8a58",
  cream      = "#fbf7ef",
  cream_card = "#fffcf4",
  member     = "#FEFCF3",
  mustard    = "#e7b54a",
  amber      = "#e0841a",
  terracotta = "#c46a3e",
  rust       = "#a24a2e",
  maroon     = "#722a26",
  brown      = "#4a2c22",
  tan        = "#c9996e",
  sidebar    = "#E3D5AF",
  text       = "#3a2e22"
)

# Warna metode statistik
M_DESC  <- PAL$sage
M_ANOVA <- PAL$forest
M_LM    <- PAL$terracotta
M_GLM   <- PAL$mustard
M_KM    <- PAL$maroon
M_PLOT  <- PAL$tan

# Palet plot 
RED_RAMP     <- colorRampPalette(c("#f2b8b5", "#b82e28", "#5e1513"))
GREEN_RAMP   <- colorRampPalette(c("#d4e4b5", "#6e9160", "#24401e"))
NEUTRAL_RAMP <- colorRampPalette(c("#e6efd9", "#24401e"))

KAT_COLOR <- c("Rendah" = "#b82e28", "Tinggi" = "#2f5a22")

# TRUE = nilai tinggi itu baik (hijau), FALSE = nilai tinggi itu buruk (merah)
GOOD_HIGH <- c(ikp = TRUE, ikps = TRUE, pou = FALSE, konsumsi = FALSE, inflasi = FALSE)

grad_pal <- function(good) {
  pal <- c(rev(RED_RAMP(50)), GREEN_RAMP(50))
  if (good) pal else rev(pal)
}

val_color <- function(v, lo, hi, good_high = TRUE) {
  if (is.na(v) || is.na(lo) || is.na(hi) || hi == lo) return("#d9d9d9")
  t <- max(0, min(1, (v - lo) / (hi - lo)))
  goodness <- if (good_high) t else 1 - t
  inten <- abs(goodness - 0.5) * 2
  idx <- round(inten * 100) + 1
  if (goodness >= 0.5) GREEN_RAMP(101)[idx] else RED_RAMP(101)[idx]
}

corr_color <- function(r) {
  if (is.na(r)) return("#ffffff")
  idx <- round(abs(r) * 100) + 1
  if (r >= 0) GREEN_RAMP(101)[idx] else RED_RAMP(101)[idx]
}

text_on <- function(bg) {
  rgb <- col2rgb(bg)[, 1]
  if (mean(rgb) < 140) "#ffffff" else "#2b2a22"
}

box_theme <- function(bg) value_box_theme(bg = bg, fg = text_on(bg))

rng_of <- function(key) range(food_data[[key]], na.rm = TRUE)

fill_map <- function(cat_key, grp, means, good, rg) {
  cols <- if (cat_key == "kategori_ketahanan_pangan") {
    unname(KAT_COLOR[grp])
  } else {
    vapply(as.numeric(means), val_color, character(1),
           lo = rg[1], hi = rg[2], good_high = good)
  }
  setNames(cols, grp)
}


# 7. METADATA VARIABEL

VARIABLES <- list(
  ikp = list(
    key = "ikp", label = "Indeks Ketahanan Pangan (IKP)", short = "IKP",
    type = "numeric", unit = "skor", roles = c("y", "x")
  ),
  ikps = list(
    key = "ikps", label = "Indeks Keamanan Pangan Segar (IKPS)", short = "IKPS",
    type = "numeric", unit = "skor", roles = c("y", "x")
  ),
  pou = list(
    key = "pou", label = "Ketidakcukupan Pangan / PoU (%)", short = "PoU (%)",
    type = "numeric", unit = "%", roles = c("y", "x")
  ),
  konsumsi = list(
    key = "konsumsi", label = "Konsumsi Pangan", short = "Konsumsi",
    type = "numeric", unit = "skor", roles = c("y", "x")
  ),
  inflasi = list(
    key = "inflasi", label = "Inflasi Pangan (%)", short = "Inflasi (%)",
    type = "numeric", unit = "%", roles = c("y", "x")
  ),
  kategori_ketahanan_pangan = list(
    key = "kategori_ketahanan_pangan", label = "Kategori Ketahanan Pangan", short = "Kategori",
    type = "categorical", unit = "", roles = c("y", "x")
  ),
  provinsi = list(
    key = "provinsi", label = "Provinsi (34 Provinsi)", short = "Provinsi",
    type = "categorical", unit = "", roles = c("x")
  ),
  tahun = list(
    key = "tahun", label = "Tahun Pengamatan (2024 vs 2025)", short = "Tahun",
    type = "categorical", unit = "", roles = c("x")
  )
)

PLOT_LABELS <- c(
  scatter  = "Scatter Plot",
  boxplot  = "Boxplot",
  barchart = "Bar Chart",
  heatmap  = "Heatmap",
  map      = "Peta Indonesia"
)

INFO_VARIABEL_DF <- data.frame(
  No = 1:6,
  Variabel = c(
    "Indeks Keamanan Pangan Segar",
    "Penduduk Ketidakcukupan Pangan (PoU)",
    "Inflasi Pangan",
    "Konsumsi Pangan",
    "Indeks Ketahanan Pangan",
    "Kategori Ketahanan Pangan"
  ),
  Kolom = c("ikps", "pou", "inflasi", "konsumsi", "ikp", "kategori_ketahanan_pangan"),
  Tipe_Data = c("Numerik", "Numerik", "Numerik", "Numerik", "Numerik", "Kategorik"),
  Rentang_Keterangan = c(
    "21,89 - 80,31",
    "2,55% - 31,66%",
    "-0,27% - 1,01%",
    "525,60 - 668,20",
    "56,27 - 81,98",
    "Rendah, Tinggi"
  ),
  stringsAsFactors = FALSE
)

KOORDINAT_PROV <- data.frame(
  kode = c(11, 12, 13, 14, 15, 16, 17, 18, 19, 21,
           31, 32, 33, 34, 35, 36,
           51, 52, 53,
           61, 62, 63, 64, 65,
           71, 72, 73, 74, 75, 76,
           81, 82,
           91, 94),
  nama = c("Aceh", "Sumatera Utara", "Sumatera Barat", "Riau", "Jambi",
           "Sumatera Selatan", "Bengkulu", "Lampung", "Kep. Bangka Belitung", "Kep. Riau",
           "DKI Jakarta", "Jawa Barat", "Jawa Tengah", "DI Yogyakarta", "Jawa Timur", "Banten",
           "Bali", "Nusa Tenggara Barat", "Nusa Tenggara Timur",
           "Kalimantan Barat", "Kalimantan Tengah", "Kalimantan Selatan", "Kalimantan Timur", "Kalimantan Utara",
           "Sulawesi Utara", "Sulawesi Tengah", "Sulawesi Selatan", "Sulawesi Tenggara", "Gorontalo", "Sulawesi Barat",
           "Maluku", "Maluku Utara",
           "Papua Barat", "Papua"),
  lat = c(5.55, 3.59, -0.95, 0.51, -1.61,
          -2.99, -3.80, -5.45, -2.13, 0.92,
          -6.21, -6.91, -7.15, -7.80, -7.25, -6.12,
          -8.65, -8.58, -10.18,
          -0.03, -1.68, -3.32, 1.09, 3.07,
          1.49, -0.90, -3.67, -3.99, 0.54, -2.68,
          -3.24, 1.57,
          -0.86, -2.53),
  lng = c(95.32, 98.67, 100.35, 101.45, 103.61,
          104.76, 102.27, 105.27, 106.12, 104.45,
          106.85, 107.61, 110.42, 110.37, 112.75, 106.15,
          115.22, 116.12, 123.61,
          109.33, 113.38, 114.59, 117.49, 116.58,
          124.84, 119.87, 119.97, 122.51, 123.06, 119.23,
          128.18, 127.38,
          134.06, 140.72),
  stringsAsFactors = FALSE
)


# 8. HELPER UI

GAP <- "1.5rem"

img_src <- function(f) {
  path <- file.path("www", f)
  v <- if (file.exists(path)) as.integer(file.mtime(path)) else 0L
  paste0(f, "?v=", v)
}

wrap_boxes <- function(width, boxes) {
  do.call(layout_column_wrap, c(list(width = width, gap = GAP), boxes))
}

r2_box <- function(title, value, bg) {
  value_box(title = title, value = value, theme = box_theme(bg))
}

# Blok hipotesis: model, H0, H1, statistik, p-value, keputusan, kesimpulan
hyp_box <- function(h0, h1, stat = NULL, pval = NULL, kesimpulan = NULL, model = NULL) {
  tags$div(
    class = "hyp-box",
    if (!is.null(model)) tagList(
      p(strong("Model:")),
      tags$div(class = "formula", model)
    ),
    p(strong("H0: "), h0),
    p(strong("H1: "), h1),
    if (!is.null(stat)) p(strong("Statistik uji: "), stat),
    if (!is.null(pval)) p(strong("p-value: "), paste("p", fmt_p_txt(pval))),
    if (!is.null(pval)) p(strong("Keputusan (α = 0,05): "), keputusan(pval)),
    if (!is.null(kesimpulan)) p(strong("Kesimpulan: "), kesimpulan)
  )
}

photo_stat <- function(img, title, value, sub) {
  tags$div(
    class = "photo-stat",
    tags$img(src = img_src(img), class = "photo-bg"),
    tags$div(class = "photo-overlay"),
    tags$div(
      class = "photo-text",
      tags$p(class = "photo-title", title),
      tags$h3(class = "photo-value", value),
      tags$p(class = "photo-sub", sub)
    )
  )
}

# Item navigasi: hanya judul, dengan lingkaran penanda
nav_item <- function(title) {
  tags$div(
    class = "nav-item",
    tags$span(class = "nav-dot"),
    tags$div(class = "nav-title", title)
  )
}

app_footer <- function() {
  tags$footer(
    class = "app-footer",
    "© 2026 PADI | Kelompok 10 EVD SD-A2 — Developed for Educational Purposes."
  )
}

desc_df <- function(df) {
  rows <- lapply(VARS_NUM, function(v) {
    x <- df[[v]]
    data.frame(
      Variabel = VARIABLES[[v]]$label,
      Rata_rata = round(mean(x, na.rm = TRUE), 2),
      SD = round(sd(x, na.rm = TRUE), 2),
      Median = round(median(x, na.rm = TRUE), 2),
      Min = round(min(x, na.rm = TRUE), 2),
      Max = round(max(x, na.rm = TRUE), 2),
      IQR = round(IQR(x, na.rm = TRUE), 2),
      stringsAsFactors = FALSE,
      check.names = FALSE
    )
  })
  do.call(rbind, rows)
}


# 9. REKOMENDASI GRAFIK & FINISHING PLOT

get_recommendation <- function(y_var, x_var) {
  if (y_var$type == "numeric" && x_var$type == "numeric") {
    list(
      recommended = "scatter",
      available = c("scatter", "heatmap", "barchart", "boxplot"),
      reason = sprintf(
        "Variabel %s (Numerik) dan %s (Numerik) sama-sama bertipe numerik. Scatter Plot paling direkomendasikan untuk melihat pola hubungan, arah korelasi, sebaran titik provinsi, dan garis tren linearnya.",
        y_var$short, x_var$short
      )
    )
  } else if (y_var$type == "numeric" && x_var$key == "provinsi") {
    list(
      recommended = "barchart",
      available = c("barchart", "heatmap", "boxplot", "scatter"),
      reason = sprintf(
        "Membandingkan nilai %s (Numerik) di 34 provinsi paling efektif menggunakan Bar Chart terurut agar peringkat provinsi tertinggi dan terendah terlihat jelas.",
        y_var$short
      )
    )
  } else if (y_var$type == "numeric" && x_var$type == "categorical") {
    list(
      recommended = "boxplot",
      available = c("boxplot", "barchart", "scatter", "heatmap"),
      reason = sprintf(
        "Karena %s bertipe Numerik dan %s bertipe Kategorik, Boxplot direkomendasikan untuk membandingkan median, rentang antar-kuartil (IQR), sebaran data, serta pencilan antar kelompok.",
        y_var$short, x_var$short
      )
    )
  } else if (y_var$type == "categorical" && x_var$type == "numeric") {
    list(
      recommended = "boxplot",
      available = c("boxplot", "barchart", "scatter", "heatmap"),
      reason = sprintf(
        "Karena %s bertipe Kategorik dan %s bertipe Numerik, Boxplot paling cocok untuk melihat perbedaan distribusi nilai %s pada kategori Rendah dan Tinggi.",
        y_var$short, x_var$short, x_var$short
      )
    )
  } else {
    list(
      recommended = "barchart",
      available = c("barchart", "heatmap"),
      reason = sprintf(
        "Kedua variabel (%s dan %s) bertipe Kategorik. Bar Chart berkelompok paling direkomendasikan untuk membandingkan jumlah provinsi pada setiap kategori.",
        y_var$short, x_var$short
      )
    )
  }
}

finish_plot <- function(p, tooltip = NULL) {
  gp <- if (is.null(tooltip)) ggplotly(p) else ggplotly(p, tooltip = tooltip)
  gp %>% layout(
    font = list(family = "Poppins", size = 13),
    margin = list(l = 90, r = 30, t = 70, b = 110),
    legend = list(orientation = "h", x = 0, y = -0.2)
  )
}

plotly_base <- function(p) p %>% layout(font = list(family = "Poppins", size = 13))


# 10. UI

y_choices <- setNames(
  sapply(Filter(function(v) "y" %in% v$roles, VARIABLES), `[[`, "key"),
  sapply(Filter(function(v) "y" %in% v$roles, VARIABLES), `[[`, "label")
)

x_choices <- setNames(names(VARIABLES), sapply(VARIABLES, `[[`, "label"))

APP_CSS <- "
  /* Heading */
  h1, h2, h3, h4, h5, h6, .photo-value, .hero-title, .about-title, .id-band, .page-title {
    font-family: 'Times New Roman', Times, serif !important;
    font-weight: 700;
    font-style: italic;
  }

  /* Judul halaman */
  .page-title { font-size: 3.5rem; color: #2b3a1e; line-height: 1.1; margin-bottom: 0.5rem; }

  /* Pembuka hero */
  .hero-kicker { font-family: 'Poppins', sans-serif; font-size: 1.2rem; font-weight: 500; letter-spacing: 1px; margin-bottom: 0.5rem; }

  /* Poppins */
  .card-header, .card-body, p, li, .value-box-title, .value-box-showcase, .app-footer {
    font-family: 'Poppins', sans-serif;
  }

  .card-header { font-weight: 600; }

  /* Kartu */
  .card:not(.bslib-value-box) { background-color: #fffcf4 !important; }

  /* Jarak area */
  .bslib-sidebar-layout > .main { gap: 1.5rem; padding: 2rem 2.5rem; }

  /* Bayangan 3D */
  .card, .value-box, .photo-stat, .hero-box, .app-footer {
    box-shadow: 0 14px 30px rgba(43, 58, 30, 0.28), 0 5px 12px rgba(43, 58, 30, 0.18) !important;
  }

  /* Header kartu: */
  .hdr-olive    { background-color: #2b3a1e !important; color: #ffffff !important; }
  .hdr-sage     { background-color: #6b8a58 !important; color: #ffffff !important; }
  .hdr-forest   { background-color: #2f5a3a !important; color: #ffffff !important; }
  .hdr-terra    { background-color: #c46a3e !important; color: #ffffff !important; }
  .hdr-mustard  { background-color: #e7b54a !important; color: #2b2a22 !important; }
  .hdr-maroon   { background-color: #722a26 !important; color: #ffffff !important; }
  .hdr-tan      { background-color: #c9996e !important; color: #2b2a22 !important; }
  .hdr-brown    { background-color: #4a2c22 !important; color: #ffffff !important; }
  .hdr-rust     { background-color: #a24a2e !important; color: #ffffff !important; }
  .hdr-gold     { background-color: #e7b54a !important; color: #2b2a22 !important; }

  /* Divider antar section */
  .section-divider { border: 0; border-top: 2px solid #d8cdb5; margin: 0.5rem 0 1rem; }

  /* Divider penjelasan */
  .page-divider { margin: 1.5rem 0 2rem; border-top: 2px solid #c9b99a; }

  /* Blok hipotesis */
  .hyp-box { background: #f4ecd9; border-left: 4px solid #4a2c22; padding: 0.8rem 1rem; border-radius: 10px; margin-bottom: 1rem; }
  .hyp-box p { margin-bottom: 0.35rem; }
  .formula { font-family: 'Courier New', monospace; background: #fffcf4; padding: 0.5rem 0.8rem; border-radius: 8px; margin: 0.3rem 0 0.8rem; }

  /* Kotak statistik */
  .photo-stat { position: relative; border-radius: 12px; overflow: hidden; min-height: 170px; color: #ffffff; }
  .photo-bg { position: absolute; top: 0; left: 0; width: 100%; height: 100%; object-fit: cover; z-index: 0; }
  .photo-overlay { position: absolute; top: 0; left: 0; width: 100%; height: 100%; background: rgba(43,58,30,0.6); z-index: 1; }
  .photo-text { position: relative; z-index: 2; height: 100%; padding: 1.25rem 1.4rem; display: flex; flex-direction: column; justify-content: center; }
  .photo-title { margin: 0; font-weight: 600; font-size: 1rem; }
  .photo-value { margin: 0.25rem 0; font-weight: 700; font-size: 1.8rem; color: #ffffff; }
  .photo-sub { margin: 0; font-size: 0.9rem; }

  /* Hero */
  .hero-box { position: relative; min-height: 320px; border-radius: 12px; overflow: hidden; display: flex; align-items: center; padding: 48px; color: #ffffff; background-color: #2b3a1e; }

  /* Sidebar: semua Poppins */
  .sidebar, .sidebar * { font-family: 'Poppins', sans-serif !important; }

  /* Jam live (di bawah menu sidebar), latar terang */
  .live-clock { margin: 1rem 0 0.25rem; padding: 0.7rem 0.9rem; border-radius: 10px; border: 1px solid rgba(43,42,34,0.45); color: #2b2a22; }
  .live-clock .clock-time { font-size: 1.4rem; font-weight: 600; letter-spacing: 1px; color: #2b2a22; }
  .live-clock .clock-date { font-size: 0.85rem; opacity: 0.85; color: #2b2a22; }

  /* Gambar di bawah jam sidebar */
  .sidebar-bottom-img { width: 100%; border-radius: 12px; margin-top: 1rem; }

  /* Navigasi: satu lingkaran (nav-dot). Radio bawaan disembunyikan */
  .nav-card-list .control-label { display: none; }
  .nav-card-list .shiny-options-group { margin: 0; }
  .nav-card-list .radio, .nav-card-list .form-check { margin: 0; padding: 0; }
  .nav-card-list .form-check-input,
  .nav-card-list input[type=radio] {
    position: absolute !important;
    opacity: 0 !important;
    width: 0 !important;
    height: 0 !important;
    margin: 0 !important;
    pointer-events: none;
  }
  .nav-card-list .form-check {
    position: relative;
    margin: 0 0 0.75rem 0;
    padding: 0.75rem 1rem;
    border-radius: 14px;
    border: 1px solid rgba(43,42,34,0.45);
    background: transparent;
    box-shadow: none;
    cursor: pointer;
  }
  .nav-card-list .form-check-label { display: block; width: 100%; color: #2b2a22; cursor: pointer; margin: 0; }
  .nav-card-list .form-check:has(input:checked) {
    border: 2px solid #2b3a1e;
    background: #2b3a1e;
  }
  .nav-card-list .form-check:has(input:checked) .form-check-label,
  .nav-card-list .form-check:has(input:checked) .nav-title { color: #ffffff; }
  .nav-card-list .nav-item { display: flex; gap: 0.9rem; align-items: center; }
  .nav-card-list .nav-dot {
    display: inline-block; width: 10px; height: 10px; border-radius: 50%;
    background: #2b2a22; flex-shrink: 0; transition: all 0.15s ease;
  }
  .nav-card-list .form-check:has(input:checked) .nav-dot {
    width: 24px; height: 24px; background: #e7b54a;
  }
  .nav-card-list .nav-title { font-weight: 600; font-size: 1rem; color: #2b2a22; }

  /* ID card */
  .member-card .card, .member-card .card-body { background-color: #FEFCF3 !important; }
  .id-card { display: flex; border-radius: 14px; overflow: hidden; background: #FEFCF3; border: 1px solid #d8cdb5; }
  .id-main { flex: 1; padding: 1.1rem; display: flex; flex-direction: column; align-items: flex-start; background: #FEFCF3; }
  .id-block { margin-bottom: 1rem; }
  .id-block:last-of-type { margin-bottom: 0.9rem; }
  .id-photo { width: 200px; max-width: 100%; aspect-ratio: 3 / 4; object-fit: cover; border-radius: 8px; margin-bottom: 1rem; }
  .id-wm { width: 200px; max-width: 100%; height: auto; border-radius: 8px; }
  .id-label { font-size: 0.7rem; letter-spacing: 1px; color: #7a6d5c; line-height: 1.1; margin-bottom: 0.1rem; }
  .id-nick { font-weight: 600; font-size: 1.05rem; color: #2b2a22; line-height: 1.2; }
  .id-nim { font-size: 0.95rem; color: #2b2a22; line-height: 1.2; }
  .id-band {
    writing-mode: vertical-rl; background: #2b3a1e; color: #ffffff;
    padding: 1rem 0.6rem; font-size: 1.3rem; display: flex;
    align-items: center; justify-content: center; text-align: center;
    letter-spacing: 1px;
  }

  /* QR code */
  .qr-img { width: 160px; max-width: 100%; border-radius: 8px; margin-top: 0.5rem; }

  /* Footer */
  .app-footer { margin-top: 2rem; padding: 1rem 1.5rem; text-align: center; background: #6b2a24; color: #ffffff; border-radius: 12px; font-size: 0.9rem; }

  /* Teks di dalam value box */
  .bslib-value-box .value-box-title,
  .bslib-value-box .value-box-title * {
    font-family: 'Poppins', sans-serif !important;
    font-size: 0.8rem !important;
    font-weight: 500 !important;
    line-height: 1.3 !important;
  }
  .bslib-value-box .value-box-value,
  .bslib-value-box .value-box-value * {
    font-family: 'Poppins', sans-serif !important;
    font-size: 0.95rem !important;
    font-weight: 600 !important;
    line-height: 1.35 !important;
  }
"

ui <- page_sidebar(
  fillable = FALSE,
  theme = bs_theme(
    version = 5,
    bg = PAL$cream,
    fg = PAL$text,
    primary = PAL$olive_dark,
    secondary = PAL$sage,
    warning = PAL$mustard,
    base_font = font_google("Poppins"),
    heading_font = "'Times New Roman', Times, serif"
  ) %>%
    bs_add_rules(APP_CSS),
  
  sidebar = sidebar(
    width = 280,
    bg = PAL$sidebar,
    tags$img(
      src = img_src("sidehead.jpg"),
      style = "width: 100%; border-radius: 12px; margin-bottom: 0.75rem;"
    ),
    div(
      class = "nav-card-list",
      radioButtons(
        inputId = "nav_page",
        label = NULL,
        choiceNames = list(
          nav_item("Home"),
          nav_item("Descriptive Statistics"),
          nav_item("Inferential Statistics"),
          nav_item("Plot Analysis"),
          nav_item("About Us")
        ),
        choiceValues = c("welcome", "desc", "stat", "explore", "credit"),
        selected = "welcome"
      )
    ),
    uiOutput("live_clock"),
    tags$img(
      src = img_src("sidebar_bawah.jpg"),
      class = "sidebar-bottom-img"
    )
  ),
  
  uiOutput("main_page_ui")
)


# 11. SERVER

server <- function(input, output, session) {
  
  output$live_clock <- renderUI({
    invalidateLater(1000)
    t <- Sys.time()
    tags$div(
      class = "live-clock",
      tags$div(class = "clock-time", format(t, "%H:%M:%S", tz = "Asia/Jakarta")),
      tags$div(class = "clock-date", paste(format(t, "%d/%m/%Y", tz = "Asia/Jakarta"), "WIB"))
    )
  })
  
  output$var_info_table <- renderTable({
    INFO_VARIABEL_DF
  }, striped = TRUE, hover = TRUE, bordered = TRUE)
  
  output$preview_table <- renderDT({
    datatable(food_data, options = list(pageLength = 8, scrollX = TRUE), rownames = FALSE)
  })
  

  # DESCRIPTIVE STATISTICS

  output$desc_all <- renderDT({
    datatable(desc_df(food_data), rownames = FALSE,
              options = list(dom = "t", paging = FALSE, scrollX = TRUE))
  })
  output$desc_2024 <- renderDT({
    datatable(desc_df(subset(food_data, tahun == "2024")), rownames = FALSE,
              options = list(dom = "t", paging = FALSE, scrollX = TRUE))
  })
  output$desc_2025 <- renderDT({
    datatable(desc_df(subset(food_data, tahun == "2025")), rownames = FALSE,
              options = list(dom = "t", paging = FALSE, scrollX = TRUE))
  })
  output$kat_table <- renderTable({
    tab <- table(food_data$kategori_ketahanan_pangan, food_data$tahun)
    data.frame(Kategori = rownames(tab), as.data.frame.matrix(tab),
               row.names = NULL, check.names = FALSE)
  }, striped = TRUE, hover = TRUE, bordered = TRUE)
  

  # INFERENTIAL: ANOVA

  output$tbl_aov_asumsi <- renderTable({
    data.frame(
      Uji = c("Normalitas residual (Shapiro-Wilk)",
              "Homogenitas varians (Brown-Forsythe)"),
      Statistik = c(paste0("W = ", fmt_id(unname(SW_AOV$statistic), 4)),
                    paste0("F = ", fmt_id(LEV_AOV[["F"]], 4))),
      `p-value` = c(fmt_p(SW_AOV$p.value), fmt_p(LEV_AOV[["p"]])),
      Kesimpulan = c(kesimpulan_asumsi(SW_AOV$p.value), kesimpulan_asumsi(LEV_AOV[["p"]])),
      check.names = FALSE
    )
  }, striped = TRUE, hover = TRUE, bordered = TRUE)
  
  output$tbl_aov <- renderTable({
    tab <- AOV_TAB
    data.frame(
      Sumber = c("Kategori", "Residual"),
      df = tab$Df,
      `Sum Sq` = round(tab$`Sum Sq`, 3),
      `Mean Sq` = round(tab$`Mean Sq`, 3),
      F = c(round(tab$`F value`[1], 3), NA),
      `p-value` = c(fmt_p(tab$`Pr(>F)`[1]), NA),
      check.names = FALSE
    )
  }, striped = TRUE, hover = TRUE, bordered = TRUE)
  
  output$tbl_tukey <- renderTable({
    tk <- TukeyHSD(MODEL_AOV)$kategori_ketahanan_pangan
    data.frame(
      Perbandingan = rownames(tk),
      Selisih = round(tk[, "diff"], 3),
      `Batas bawah` = round(tk[, "lwr"], 3),
      `Batas atas` = round(tk[, "upr"], 3),
      `p adj` = fmt_p(tk[, "p adj"]),
      check.names = FALSE
    )
  }, striped = TRUE, hover = TRUE, bordered = TRUE)
  

  # INFERENTIAL: REGRESI LINIER BERGANDA

  output$tbl_vif_lm <- renderTable({ VIF_LM }, striped = TRUE, hover = TRUE, bordered = TRUE)
  
  output$tbl_lm_asumsi <- renderTable({
    data.frame(
      Uji = c("Normalitas residual (Shapiro-Wilk)",
              "Heteroskedastisitas (Breusch-Pagan)",
              "Linearitas (Ramsey RESET)"),
      Statistik = c(
        paste0("W = ", fmt_id(unname(SW_LM$statistic), 4)),
        paste0("LM = ", fmt_id(BP_LM[["LM"]], 3), " (df = ", BP_LM[["df"]], ")"),
        paste0("F = ", fmt_id(RESET_F, 3), " (df = ", RESET_TAB$Df[2], ")")
      ),
      `p-value` = c(fmt_p(SW_LM$p.value), fmt_p(BP_LM[["p"]]), fmt_p(RESET_P)),
      Kesimpulan = c(kesimpulan_asumsi(SW_LM$p.value),
                     kesimpulan_asumsi(BP_LM[["p"]]),
                     kesimpulan_asumsi(RESET_P)),
      check.names = FALSE
    )
  }, striped = TRUE, hover = TRUE, bordered = TRUE)
  
  output$tbl_lm_f <- renderTable({
    data.frame(
      Uji = "Uji F (simultan)",
      `F hitung` = round(FS_LM[1], 3),
      df1 = FS_LM[2],
      df2 = FS_LM[3],
      `p-value` = fmt_p(P_F_LM),
      Keputusan = keputusan(P_F_LM),
      check.names = FALSE
    )
  }, striped = TRUE, hover = TRUE, bordered = TRUE)
  
  output$tbl_lm_coef <- renderTable({
    cf <- SM_LM$coefficients
    data.frame(
      Variabel = rownames(cf),
      Koefisien = round(cf[, 1], 4),
      `Std. Error` = round(cf[, 2], 4),
      t = round(cf[, 3], 3),
      `p-value` = fmt_p(cf[, 4]),
      Keputusan = ifelse(cf[, 4] < 0.05, "Tolak H0", "Gagal tolak H0"),
      Kesimpulan = ifelse(cf[, 4] < 0.05, "Berpengaruh signifikan", "Tidak berpengaruh signifikan"),
      check.names = FALSE
    )
  }, striped = TRUE, hover = TRUE, bordered = TRUE)
  
  output$plot_lm <- renderPlotly({
    rg <- range(c(LM_DF$aktual, LM_DF$fitted))
    plot_ly(
      LM_DF,
      x = ~fitted,
      y = ~aktual,
      type = "scatter",
      mode = "markers",
      text = ~label,
      hoverinfo = "text",
      marker = list(color = PAL$terracotta, size = 9,
                    line = list(color = PAL$olive_dark, width = 1))
    ) %>%
      add_lines(
        x = rg, y = rg,
        line = list(color = PAL$olive_dark, dash = "dash"),
        inherit = FALSE,
        showlegend = FALSE
      ) %>%
      plotly_base() %>%
      layout(
        title = list(text = "IKP Aktual vs Prediksi (Regresi Linier Berganda)"),
        xaxis = list(title = "IKP prediksi"),
        yaxis = list(title = "IKP aktual"),
        showlegend = FALSE
      )
  })
  

  # INFERENTIAL: REGRESI LOGISTIK BINER

  output$tbl_vif_glm <- renderTable({ VIF_GLM }, striped = TRUE, hover = TRUE, bordered = TRUE)
  
  output$tbl_bt <- renderTable({
    cfb <- summary(MODEL_BT)$coefficients
    sel <- grepl("_ln$", rownames(cfb))
    data.frame(
      Variabel = sub("_ln$", " x ln(x)", rownames(cfb)[sel]),
      `p-value` = fmt_p(cfb[sel, 4]),
      Kesimpulan = ifelse(cfb[sel, 4] > 0.05,
                          "Linear dalam logit (terpenuhi)",
                          "Tidak linear (tidak terpenuhi)"),
      check.names = FALSE
    )
  }, striped = TRUE, hover = TRUE, bordered = TRUE)
  
  output$tbl_glm_gof <- renderTable({
    data.frame(
      Uji = c("Hosmer-Lemeshow (g = 10)", "Deviance"),
      Statistik = c(
        paste0("Chi-square = ", fmt_id(HL_GLM[1], 3), " (df = ", HL_GLM[2], ")"),
        paste0("Deviance = ", fmt_id(GLM_DEV, 3), " (df = ", GLM_DEV_DF, ")")
      ),
      `p-value` = c(fmt_p(HL_GLM[3]), fmt_p(GLM_DEV_P)),
      Kesimpulan = c(kesimpulan_asumsi(HL_GLM[3]), kesimpulan_asumsi(GLM_DEV_P)),
      check.names = FALSE
    )
  }, striped = TRUE, hover = TRUE, bordered = TRUE)
  
  output$tbl_glm_lr <- renderTable({
    data.frame(
      Uji = "Likelihood ratio test (model vs null)",
      Statistik = paste0("LR chi-square = ", fmt_id(LR_STAT, 3), " (df = ", LR_DF, ")"),
      `p-value` = fmt_p(LR_P),
      Keputusan = keputusan(LR_P),
      check.names = FALSE
    )
  }, striped = TRUE, hover = TRUE, bordered = TRUE)
  
  output$tbl_glm_coef <- renderTable({
    cf <- summary(MODEL_GLM)$coefficients
    ci <- suppressMessages(confint.default(MODEL_GLM))
    orv <- exp(cf[, 1]); orv[1] <- NA
    lo <- exp(ci[, 1]); lo[1] <- NA
    hi <- exp(ci[, 2]); hi[1] <- NA
    data.frame(
      Variabel = rownames(cf),
      B = round(cf[, 1], 4),
      `Std. Error` = round(cf[, 2], 4),
      z = round(cf[, 3], 3),
      `p-value` = fmt_p(cf[, 4]),
      Keputusan = ifelse(cf[, 4] < 0.05, "Tolak H0", "Gagal tolak H0"),
      `Odds Ratio` = round(orv, 4),
      `CI 95% bawah` = round(lo, 4),
      `CI 95% atas` = round(hi, 4),
      check.names = FALSE
    )
  }, striped = TRUE, hover = TRUE, bordered = TRUE)
  
  output$plot_glm <- renderPlotly({
    # Model logistik: Y = tinggi_bin (1 = Tinggi, 0 = Rendah), X = provinsi
    m_prov <- suppressWarnings(
      glm(tinggi_bin ~ provinsi, data = food_data, family = binomial)
    )
    
    df_obs <- food_data
    df_obs$prob <- as.numeric(fitted(m_prov))
    
    # Ringkasan per provinsi (diurutkan dari peluang terendah ke tertinggi)
    df_sum <- df_obs %>%
      group_by(provinsi) %>%
      summarise(prob = mean(prob), .groups = "drop") %>%
      arrange(prob) %>%
      mutate(provinsi = factor(provinsi, levels = provinsi))
    
    df_obs$provinsi <- factor(df_obs$provinsi, levels = levels(df_sum$provinsi))
    
    p <- ggplot() +
      geom_point(
        data = df_obs,
        aes(
          x = provinsi, y = tinggi_bin, color = kategori_ketahanan_pangan,
          text = paste0(provinsi, " (", tahun, ")<br>Kategori: ",
                        kategori_ketahanan_pangan, "<br>Y = ", tinggi_bin)
        ),
        position = position_jitter(width = 0.15, height = 0.03),
        size = 2.5, alpha = 0.75
      ) +
      geom_line(
        data = df_sum, aes(x = provinsi, y = prob, group = 1),
        color = PAL$navy, linewidth = 1
      ) +
      geom_point(
        data = df_sum, aes(x = provinsi, y = prob,
                           text = paste0(provinsi, "<br>P(Tinggi) = ", round(prob, 3))),
        color = PAL$navy, size = 2
      ) +
      scale_color_manual(values = KAT_COLOR, name = "Kategori") +
      scale_y_continuous(breaks = c(0, 0.5, 1), limits = c(-0.05, 1.05)) +
      labs(
        title = "Peluang Kategori Tinggi per Provinsi (Regresi Logistik)",
        x = "Provinsi",
        y = "Prob(Tinggi)"
      ) +
      theme_minimal(base_size = 13) +
      theme(
        plot.title = element_text(face = "bold", color = PAL$olive_dark),
        axis.title = element_text(face = "bold", color = PAL$olive_dark),
        axis.text.x = element_text(angle = 90, vjust = 0.5, hjust = 1, size = 8),
        legend.position = "bottom"
      )
    
    ggplotly(p, tooltip = "text") %>%
      layout(
        font = list(family = "Poppins", size = 12),
        margin = list(b = 150),
        legend = list(orientation = "h", x = 0, y = -0.35)
      )
  })
  
  output$tbl_confusion <- renderTable({
    data.frame(
      `Aktual \\ Prediksi` = c("Rendah (0)", "Tinggi (1)"),
      `Prediksi Rendah` = c(CM_TN, CM_FN),
      `Prediksi Tinggi` = c(CM_FP, CM_TP),
      check.names = FALSE
    )
  }, striped = TRUE, hover = TRUE, bordered = TRUE)
  
  output$tbl_class_report <- renderTable({
    m0 <- class_metrics(ACT_CLASS, PRED_CLASS, 0)
    m1 <- class_metrics(ACT_CLASS, PRED_CLASS, 1)
    data.frame(
      Kelas = c("Rendah (0)", "Tinggi (1)"),
      Precision = round(c(m0[["Precision"]], m1[["Precision"]]), 3),
      Recall = round(c(m0[["Recall"]], m1[["Recall"]]), 3),
      `F1-score` = round(c(m0[["F1"]], m1[["F1"]]), 3),
      Support = c(m0[["Support"]], m1[["Support"]]),
      check.names = FALSE
    )
  }, striped = TRUE, hover = TRUE, bordered = TRUE)
  

  # INFERENTIAL: K-MEANS

  output$tbl_std <- renderTable({
    data.frame(
      Variabel = unname(sapply(VARS_NUM, function(v) VARIABLES[[v]]$short)),
      `Mean sebelum` = round(unname(colMeans(food_data[VARS_NUM])), 3),
      `SD sebelum` = round(unname(apply(food_data[VARS_NUM], 2, sd)), 3),
      `Mean sesudah` = round(unname(colMeans(X_STD)), 3),
      `SD sesudah` = round(unname(apply(X_STD, 2, sd)), 3),
      check.names = FALSE
    )
  }, striped = TRUE, hover = TRUE, bordered = TRUE)
  
  output$tbl_eval <- renderTable({
    data.frame(
      k = WSS_K,
      WSS = round(WSS_VAL, 2),
      Silhouette = c(NA, round(SIL_VAL, 4)),
      check.names = FALSE
    )
  }, striped = TRUE, hover = TRUE, bordered = TRUE)
  
  output$plot_elbow <- renderPlotly({
    plot_ly(
      x = WSS_K, y = WSS_VAL, type = "scatter", mode = "lines+markers",
      line = list(color = PAL$olive_dark), marker = list(color = PAL$maroon, size = 9)
    ) %>%
      plotly_base() %>%
      layout(
        title = list(text = "Elbow Method (Within-cluster sum of squares)"),
        xaxis = list(title = "Jumlah klaster (k)", dtick = 1),
        yaxis = list(title = "WSS")
      )
  })
  
  output$plot_sil <- renderPlotly({
    plot_ly(
      x = SIL_K, y = SIL_VAL, type = "scatter", mode = "lines+markers",
      line = list(color = PAL$forest), marker = list(color = PAL$olive_dark, size = 9)
    ) %>%
      plotly_base() %>%
      layout(
        title = list(text = "Silhouette Score per k"),
        xaxis = list(title = "Jumlah klaster (k)", dtick = 1),
        yaxis = list(title = "Silhouette rata-rata")
      )
  })
  
  km_react <- reactive({
    req(input$k_km)
    set.seed(123)
    kmeans(X_STD, centers = input$k_km, nstart = 25)
  })
  
  output$txt_km <- renderUI({
    req(input$k_km)
    best <- SIL_K[which.max(SIL_VAL)]
    km <- km_react()
    sil_now <- silhouette_avg(km$cluster, D_STD)
    p(
      strong("Kesimpulan: "),
      paste0("silhouette tertinggi terjadi pada k = ", best,
             " (", fmt_id(max(SIL_VAL), 3), "). Pada k = ", input$k_km,
             " silhouette rata-rata = ", fmt_id(sil_now, 3),
             " dan R² klaster = ", fmt_id(km$betweenss / km$totss, 3),
             ". Nilai silhouette mendekati 1 menunjukkan klaster yang terpisah dengan baik.")
    )
  })
  
  output$plot_cluster <- renderPlotly({
    km <- km_react()
    df <- data.frame(
      PC1 = PCA_FIT$x[, 1],
      PC2 = PCA_FIT$x[, 2],
      Klaster = factor(km$cluster),
      Provinsi = food_data$provinsi,
      Tahun = as.character(food_data$tahun)
    )
    pal <- c(PAL$forest, PAL$maroon, PAL$mustard, PAL$terracotta, PAL$sage, PAL$brown)
    plot_ly(
      df, x = ~PC1, y = ~PC2, color = ~Klaster,
      colors = pal[seq_len(input$k_km)],
      type = "scatter", mode = "markers",
      text = ~paste0(Provinsi, " (", Tahun, ")<br>Klaster ", Klaster),
      hoverinfo = "text",
      marker = list(size = 10, line = list(color = PAL$olive_dark, width = 1))
    ) %>%
      plotly_base() %>%
      layout(
        xaxis = list(title = paste0("PC1 (", VAR_EXP[1], "%)")),
        yaxis = list(title = paste0("PC2 (", VAR_EXP[2], "%)")),
        legend = list(orientation = "h", y = -0.2),
        title = list(text = "Visualisasi Klaster (PCA 2 dimensi)")
      )
  })
  
  output$tbl_km_profile <- renderTable({
    km <- km_react()
    d <- food_data[VARS_NUM]
    d$Klaster <- km$cluster
    prof <- aggregate(d[VARS_NUM], by = list(Klaster = d$Klaster), FUN = mean)
    prof$Jumlah_Provinsi <- as.integer(table(d$Klaster))
    prof <- prof[, c("Klaster", "Jumlah_Provinsi", VARS_NUM)]
    prof[VARS_NUM] <- round(prof[VARS_NUM], 2)
    prof
  }, striped = TRUE, hover = TRUE, bordered = TRUE)
  

  # PLOT ANALYSIS

  output$rec_banner_ui <- renderUI({
    req(input$var_y, input$var_x)
    if (input$var_y == input$var_x) {
      return(card(card_body(p("Pilih dua variabel yang berbeda untuk X dan Y."))))
    }
    rec <- get_recommendation(VARIABLES[[input$var_y]], VARIABLES[[input$var_x]])
    card(
      card_header(paste("Rekomendasi Grafik Terbaik:", PLOT_LABELS[[rec$recommended]]), class = "hdr-gold"),
      card_body(p(rec$reason))
    )
  })
  
  observeEvent(list(input$var_y, input$var_x), {
    req(input$var_y, input$var_x)
    if (input$var_y == input$var_x) return()
    rec <- get_recommendation(VARIABLES[[input$var_y]], VARIABLES[[input$var_x]])
    avail <- rec$available
    if (VARIABLES[[input$var_y]]$type == "numeric") avail <- c(avail, "map")
    avail_choices <- setNames(
      avail,
      sapply(avail, function(pk) {
        if (pk == rec$recommended) paste0(PLOT_LABELS[[pk]], " (Direkomendasikan)") else PLOT_LABELS[[pk]]
      })
    )
    updateRadioButtons(session, inputId = "plot_type",
                       choices = avail_choices, selected = rec$recommended, inline = TRUE)
  })
  
  filtered_df <- reactive({
    req(input$filter_year)
    if (input$filter_year == "all") food_data else filter(food_data, as.character(tahun) == input$filter_year)
  })
  
  output$plot_ui <- renderUI({
    req(input$var_y, input$var_x, input$plot_type)
    if (input$plot_type == "map") {
      if (input$var_y == "kategori_ketahanan_pangan") {
        return(p("Peta hanya menampilkan variabel Y numerik. Pilih IKP, IKPS, PoU, Konsumsi, atau Inflasi."))
      }
      return(plotlyOutput("map_plot", height = "620px"))
    }
    ada_provinsi <- (input$var_y == "provinsi" || input$var_x == "provinsi")
    tinggi <- if (ada_provinsi && input$plot_type %in% c("barchart", "heatmap")) "1000px" else "620px"
    plotlyOutput("main_plot", height = tinggi)
  })
  
  output$map_plot <- renderPlotly({
    req(input$var_y, input$plot_type == "map")
    if (input$var_y == "kategori_ketahanan_pangan") return(NULL)
    
    y_key <- input$var_y
    good <- GOOD_HIGH[[y_key]]
    
    agg <- filtered_df() %>%
      group_by(kode) %>%
      summarise(val = mean(.data[[y_key]], na.rm = TRUE), .groups = "drop")
    
    peta <- KOORDINAT_PROV %>% left_join(agg, by = "kode")
    peta$lbl <- sprintf("%s: %s %s", peta$nama, fmt_id(peta$val), VARIABLES[[y_key]]$unit)
    
    colorscale <- if (good) {
      list(c(0, RED_RAMP(3)[1]), c(0.5, "#c9c9c9"), c(1, GREEN_RAMP(3)[3]))
    } else {
      list(c(0, GREEN_RAMP(3)[3]), c(0.5, "#c9c9c9"), c(1, RED_RAMP(3)[1]))
    }
    
    plot_geo(peta, lat = ~lat, lon = ~lng) %>%
      add_markers(
        text = ~lbl,
        hoverinfo = "text",
        marker = list(
          size = 14,
          color = ~val,
          colorscale = colorscale,
          line = list(color = "#233d4d", width = 1),
          colorbar = list(title = VARIABLES[[y_key]]$short)
        )
      ) %>%
      layout(
        geo = list(
          scope = "asia",
          center = list(lon = 118, lat = -2),
          projection = list(scale = 4.5),
          showland = TRUE, landcolor = "#eceeea",
          showocean = TRUE, oceancolor = "#dfeaf0",
          showcountries = TRUE, countrycolor = "#a9b8b0"
        ),
        margin = list(l = 0, r = 0, t = 10, b = 10)
      )
  })
  
  output$main_plot <- renderPlotly({
    req(input$var_y, input$var_x, input$plot_type)
    if (input$var_y == input$var_x) return(NULL)
    
    df <- filtered_df()
    y_var <- VARIABLES[[input$var_y]]
    x_var <- VARIABLES[[input$var_x]]
    ptype <- input$plot_type
    
    base_theme <- theme_minimal(base_size = 14) +
      theme(
        plot.title = element_text(face = "bold", color = "#2b3a1e"),
        axis.title = element_text(face = "bold", color = "#2b3a1e"),
        legend.position = "bottom"
      )
    
    # 1. SCATTER PLOT
    if (ptype == "scatter") {
      if (y_var$type == "numeric" && x_var$type == "numeric") {
        p <- ggplot(
          df,
          aes(
            x = .data[[x_var$key]],
            y = .data[[y_var$key]],
            color = kategori_ketahanan_pangan,
            text = paste0(
              "Provinsi: ", provinsi, " (", tahun, ")",
              "<br>Kategori: ", kategori_ketahanan_pangan,
              "<br>", x_var$short, ": ", round(.data[[x_var$key]], 2),
              "<br>", y_var$short, ": ", round(.data[[y_var$key]], 2)
            )
          )
        ) +
          geom_point(size = 3) +
          geom_smooth(
            data = df,
            mapping = aes(x = .data[[x_var$key]], y = .data[[y_var$key]]),
            inherit.aes = FALSE,
            method = "lm", se = FALSE,
            color = "#2f5a22", linetype = "dashed", linewidth = 0.9
          ) +
          scale_color_manual(values = KAT_COLOR, name = "Kategori") +
          labs(
            title = paste("Hubungan", y_var$short, "vs", x_var$short),
            x = x_var$label, y = y_var$label
          ) +
          base_theme
        return(finish_plot(p, tooltip = "text"))
      } else {
        num_var <- if (y_var$type == "numeric") y_var else x_var
        cat_var <- if (y_var$type == "categorical") y_var else x_var
        is_y_num <- (y_var$type == "numeric")
        
        p <- ggplot(
          df,
          aes(
            x = if (is_y_num) .data[[cat_var$key]] else .data[[num_var$key]],
            y = if (is_y_num) .data[[num_var$key]] else .data[[cat_var$key]],
            color = kategori_ketahanan_pangan,
            text = paste0(provinsi, " (", tahun, ") - ", num_var$short, ": ", round(.data[[num_var$key]], 2))
          )
        ) +
          geom_point(size = 2.8) +
          scale_color_manual(values = KAT_COLOR, name = "Kategori") +
          labs(
            title = paste("Sebaran", num_var$short, "berdasarkan", cat_var$short),
            x = x_var$label, y = y_var$label
          ) +
          base_theme
        return(finish_plot(p, tooltip = "text"))
      }
    }
    
    # 2. BOXPLOT
    if (ptype == "boxplot") {
      if (y_var$type == "numeric" && x_var$type == "numeric") {
        p <- ggplot(
          df,
          aes(x = kategori_ketahanan_pangan, y = .data[[y_var$key]], fill = kategori_ketahanan_pangan)
        ) +
          geom_boxplot(color = "#1b2d38") +
          geom_jitter(width = 0.15, size = 1.8, color = "#1b2d38") +
          scale_fill_manual(values = KAT_COLOR, name = "Kategori") +
          labs(
            title = paste("Distribusi", y_var$short, "per Kategori Ketahanan Pangan"),
            x = "Kategori Ketahanan Pangan", y = y_var$label
          ) +
          base_theme
        return(finish_plot(p))
      }
      
      num_var <- if (y_var$type == "numeric") y_var else x_var
      cat_var <- if (y_var$type == "categorical") y_var else x_var
      is_y_num <- (y_var$type == "numeric")
      
      if (cat_var$key == "provinsi") {
        p <- ggplot(df, aes(x = "34 Provinsi", y = .data[[num_var$key]], fill = "34 Provinsi")) +
          geom_boxplot(color = "#1b2d38") +
          geom_jitter(width = 0.2, size = 2, color = "#1b2d38") +
          scale_fill_manual(values = c("34 Provinsi" = "#9db883"), name = "Kelompok") +
          labs(title = paste("Sebaran Nasional", num_var$short), x = "", y = num_var$label) +
          base_theme
        return(finish_plot(p))
      }
      
      rg <- rng_of(num_var$key)
      good <- GOOD_HIGH[[num_var$key]]
      means <- tapply(df[[num_var$key]], df[[cat_var$key]], mean, na.rm = TRUE)
      fills <- fill_map(cat_var$key, names(means), means, good, rg)
      
      p <- ggplot(
        df,
        aes(
          x = if (is_y_num) .data[[cat_var$key]] else .data[[num_var$key]],
          y = if (is_y_num) .data[[num_var$key]] else .data[[cat_var$key]],
          fill = .data[[cat_var$key]]
        )
      ) +
        geom_boxplot(color = "#1b2d38") +
        geom_jitter(width = 0.15, size = 1.8, color = "#1b2d38") +
        scale_fill_manual(values = fills, name = cat_var$short) +
        labs(
          title = paste("Boxplot", num_var$short, "menurut", cat_var$short),
          x = if (is_y_num) cat_var$label else num_var$label,
          y = if (is_y_num) num_var$label else cat_var$label
        ) +
        base_theme
      return(finish_plot(p))
    }
    
    # 3. BAR CHART
    if (ptype == "barchart") {
      if (y_var$type == "categorical" && x_var$type == "categorical") {
        if (x_var$key == "tahun") {
          agg <- df %>% count(tahun, kategori_ketahanan_pangan)
          p <- ggplot(agg, aes(x = tahun, y = n, fill = kategori_ketahanan_pangan)) +
            geom_col(position = "dodge") +
            scale_fill_manual(values = KAT_COLOR, name = "Kategori") +
            labs(title = "Jumlah Provinsi per Kategori Ketahanan Pangan (2024 vs 2025)",
                 x = "Tahun", y = "Jumlah Provinsi") +
            base_theme
          return(finish_plot(p))
        } else {
          agg <- df %>% count(provinsi, kategori_ketahanan_pangan)
          p <- ggplot(agg, aes(x = n, y = reorder(provinsi, n), fill = kategori_ketahanan_pangan)) +
            geom_col() +
            scale_fill_manual(values = KAT_COLOR, name = "Kategori") +
            labs(title = "Status Kategori Ketahanan Pangan per Provinsi",
                 x = "Frekuensi Tahun", y = "") +
            base_theme
          return(finish_plot(p))
        }
      }
      
      if ((y_var$type == "numeric" && x_var$key == "provinsi") || (y_var$type == "numeric" && x_var$type == "numeric")) {
        rg <- rng_of(y_var$key)
        good <- GOOD_HIGH[[y_var$key]]
        agg <- df %>%
          group_by(provinsi) %>%
          summarise(val = mean(.data[[y_var$key]], na.rm = TRUE), .groups = "drop")
        
        p <- ggplot(
          agg,
          aes(x = val, y = reorder(provinsi, val), fill = val,
              text = paste0(provinsi, ": ", round(val, 2)))
        ) +
          geom_col() +
          scale_fill_gradientn(colours = grad_pal(good), limits = rg, name = y_var$short) +
          labs(title = paste("Peringkat 34 Provinsi berdasarkan", y_var$short),
               x = y_var$label, y = "") +
          base_theme +
          theme(axis.text.y = element_text(size = 8))
        return(finish_plot(p, tooltip = "text"))
      }
      
      num_var <- if (y_var$type == "numeric") y_var else x_var
      cat_var <- if (y_var$type == "categorical") y_var else x_var
      rg <- rng_of(num_var$key)
      good <- GOOD_HIGH[[num_var$key]]
      agg <- df %>%
        group_by(grp = .data[[cat_var$key]]) %>%
        summarise(val = mean(.data[[num_var$key]], na.rm = TRUE), .groups = "drop")
      fills <- fill_map(cat_var$key, as.character(agg$grp), agg$val, good, rg)
      
      p <- ggplot(agg, aes(x = grp, y = val, fill = grp)) +
        geom_col() +
        geom_text(aes(label = fmt_id(val)), vjust = -0.4, size = 3.6, color = "#1b2d38") +
        scale_fill_manual(values = fills, name = cat_var$short) +
        labs(title = paste("Rata-rata", num_var$short, "berdasarkan", cat_var$short),
             x = cat_var$label, y = paste("Rata-rata", num_var$label)) +
        base_theme
      return(finish_plot(p))
    }
    
    # 4. HEATMAP
    if (y_var$type == "numeric" && x_var$type == "numeric") {
      num_keys <- c("ikp", "ikps", "konsumsi", "pou", "inflasi")
      labels <- sapply(num_keys, function(k) VARIABLES[[k]]$short)
      cmat <- round(cor(df[, num_keys], use = "complete.obs"), 2)
      colnames(cmat) <- labels
      rownames(cmat) <- labels
      
      heat_df <- as.data.frame(as.table(cmat))
      names(heat_df) <- c("Var1", "Var2", "Korelasi")
      heat_df$txt <- vapply(heat_df$Korelasi, function(r) text_on(corr_color(r)), character(1))
      
      p <- ggplot(heat_df, aes(x = Var1, y = Var2, fill = Korelasi)) +
        geom_tile(width = 0.92, height = 0.92, color = NA) +
        geom_text(aes(label = sprintf("%.2f", Korelasi), color = txt), size = 3.8) +
        scale_fill_gradientn(colours = grad_pal(TRUE), limits = c(-1, 1), name = "Korelasi r") +
        scale_color_identity() +
        labs(title = "Heatmap Matriks Korelasi Indikator Ketahanan Pangan (hijau = positif, merah = negatif)",
             x = "", y = "") +
        base_theme
      return(finish_plot(p))
    }
    
    if (x_var$key == "provinsi" || y_var$key == "provinsi") {
      num_var <- if (y_var$type == "numeric") y_var else VARIABLES$ikp
      rg <- rng_of(num_var$key)
      good <- GOOD_HIGH[[num_var$key]]
      hd <- df
      hd$txt <- vapply(hd[[num_var$key]], function(v) text_on(val_color(v, rg[1], rg[2], good)), character(1))
      
      p <- ggplot(hd, aes(x = tahun, y = provinsi, fill = .data[[num_var$key]])) +
        geom_tile(width = 0.92, height = 0.92, color = NA) +
        geom_text(aes(label = fmt_id(.data[[num_var$key]]), color = txt), size = 2.8) +
        scale_fill_gradientn(colours = grad_pal(good), limits = rg, name = num_var$short) +
        scale_color_identity() +
        labs(title = paste("Heatmap", num_var$short, "Antarprovinsi menurut Tahun"),
             x = "Tahun", y = "") +
        base_theme +
        theme(axis.text.y = element_text(size = 8))
      return(finish_plot(p))
    }
    
    # Contingency heatmap: kategori x tahun
    agg <- df %>% count(kategori_ketahanan_pangan, tahun, .drop = FALSE)
    agg$txt <- ifelse(agg$n >= max(agg$n) / 2, "#ffffff", "#1b2d38")
    
    p <- ggplot(agg, aes(x = tahun, y = kategori_ketahanan_pangan, fill = n)) +
      geom_tile(width = 0.92, height = 0.92, color = NA) +
      geom_text(aes(label = paste(n, "prov"), color = txt), size = 4) +
      scale_fill_gradient(low = NEUTRAL_RAMP(2)[1], high = NEUTRAL_RAMP(2)[2], name = "Jumlah provinsi") +
      scale_color_identity() +
      labs(title = "Heatmap Distribusi Kategori Ketahanan Pangan per Tahun",
           x = "Tahun", y = "Kategori") +
      base_theme
    finish_plot(p)
  })
  
  output$interpretation_ui <- renderUI({
    req(input$var_y, input$var_x)
    if (input$var_y == input$var_x) return(NULL)
    
    df <- filtered_df()
    y_var <- VARIABLES[[input$var_y]]
    x_var <- VARIABLES[[input$var_x]]
    yr_val <- input$filter_year
    period_label <- if (yr_val == "all") "periode 2024-2025" else paste("tahun", yr_val)
    scope_text <- if (yr_val == "all") {
      paste0("Cakupan: 2024 & 2025 (", nrow(df), " Observasi)")
    } else {
      paste0("Cakupan: Tahun ", yr_val, " (", nrow(df), " Provinsi)")
    }
    
    rg <- rng_of(if (y_var$type == "numeric") y_var$key else "ikp")
    good <- if (y_var$type == "numeric") GOOD_HIGH[[y_var$key]] else TRUE
    
    # Numerik vs Numerik
    if (y_var$type == "numeric" && x_var$type == "numeric") {
      r <- cor(df[[x_var$key]], df[[y_var$key]], use = "complete.obs")
      abs_r <- abs(r)
      strength <- if (abs_r >= 0.7) "kuat" else if (abs_r >= 0.4) "sedang" else if (abs_r >= 0.2) "lemah" else "sangat lemah"
      dir_txt <- if (r > 0.05) "positif (searah)" else if (r < -0.05) "negatif (berlawanan arah)" else "hampir tidak berkorelasi"
      
      max_row <- df[which.max(df[[y_var$key]]), ]
      min_row <- df[which.min(df[[y_var$key]]), ]
      detail_note <- if (r > 0.15) {
        sprintf("Provinsi dengan nilai %s yang lebih tinggi cenderung memiliki %s yang lebih tinggi pula.", x_var$short, y_var$short)
      } else if (r < -0.15) {
        sprintf("Peningkatan %s cenderung diikuti oleh penurunan %s antarprovinsi.", x_var$short, y_var$short)
      } else {
        sprintf("Variasi %s tidak sepenuhnya dijelaskan secara linear oleh %s saja, melainkan dipengaruhi faktor multidimensi lainnya.", y_var$short, x_var$short)
      }
      
      mean_y <- mean(df[[y_var$key]], na.rm = TRUE)
      boxes <- list(
        value_box(title = "Korelasi Pearson (r)", value = fmt_id(r, 3), theme = box_theme(corr_color(r))),
        value_box(title = paste("Rata-rata", y_var$short), value = paste(fmt_id(mean_y), y_var$unit),
                  theme = box_theme(val_color(mean_y, rg[1], rg[2], good))),
        value_box(title = paste("Tertinggi (", y_var$short, ")"),
                  value = paste0(max_row$provinsi, " (", fmt_id(max_row[[y_var$key]]), ")"),
                  theme = box_theme(val_color(max_row[[y_var$key]], rg[1], rg[2], good))),
        value_box(title = paste("Terendah (", y_var$short, ")"),
                  value = paste0(min_row$provinsi, " (", fmt_id(min_row[[y_var$key]]), ")"),
                  theme = box_theme(val_color(min_row[[y_var$key]], rg[1], rg[2], good)))
      )
      
      return(tagList(
        p(strong(scope_text)),
        wrap_boxes(1 / 4, boxes),
        p("Pada ", period_label, ", hubungan antara ", strong(x_var$label), " dan ", strong(y_var$label),
          " menunjukkan korelasi ", strong(dir_txt), " dengan kekuatan ", strong(strength),
          " (r = ", fmt_id(r, 3), "). ", detail_note),
        p("Nilai ", strong(y_var$short), " tertinggi tercatat di ", strong(max_row$provinsi),
          " (", as.character(max_row$tahun), ") sebesar ", strong(fmt_id(max_row[[y_var$key]])),
          ", sedangkan yang terendah berada di ", strong(min_row$provinsi),
          " (", as.character(min_row$tahun), ") sebesar ", strong(fmt_id(min_row[[y_var$key]])), ".")
      ))
    }
    
    # Numerik vs Provinsi
    if (y_var$type == "numeric" && x_var$key == "provinsi") {
      agg <- df %>%
        group_by(provinsi) %>%
        summarise(val = mean(.data[[y_var$key]], na.rm = TRUE), .groups = "drop") %>%
        arrange(desc(val))
      nat_mean <- mean(agg$val)
      gap <- agg$val[1] - agg$val[nrow(agg)]
      top3 <- paste(sprintf("%s (%s)", agg$provinsi[1:3], fmt_id(agg$val[1:3])), collapse = ", ")
      bot3 <- paste(sprintf("%s (%s)", rev(tail(agg$provinsi, 3)), fmt_id(rev(tail(agg$val, 3)))), collapse = ", ")
      
      boxes <- list(
        value_box(title = "Rata-rata Nasional", value = paste(fmt_id(nat_mean), y_var$unit),
                  theme = box_theme(val_color(nat_mean, rg[1], rg[2], good))),
        value_box(title = "Peringkat #1", value = paste0(agg$provinsi[1], " (", fmt_id(agg$val[1]), ")"),
                  theme = box_theme(val_color(agg$val[1], rg[1], rg[2], good))),
        value_box(title = "Peringkat #34", value = paste0(agg$provinsi[nrow(agg)], " (", fmt_id(agg$val[nrow(agg)]), ")"),
                  theme = box_theme(val_color(agg$val[nrow(agg)], rg[1], rg[2], good))),
        value_box(title = "Rentang (Gap)", value = fmt_id(gap), theme = box_theme("#b82e28"))
      )
      
      return(tagList(
        p(strong(scope_text)),
        wrap_boxes(1 / 4, boxes),
        p("Terdapat disparitas antarprovinsi pada indikator ", strong(y_var$label), " selama ", period_label,
          " dengan rata-rata nasional sebesar ", strong(fmt_id(nat_mean)),
          " dan selisih antara provinsi tertinggi dan terendah mencapai ", strong(fmt_id(gap)), "."),
        p("Tiga provinsi dengan nilai ", y_var$short, " tertinggi adalah ", strong(top3),
          ". Sementara itu, tiga provinsi dengan nilai terendah adalah ", strong(bot3), ".")
      ))
    }
    
    # Numerik vs Kategorik (atau sebaliknya)
    if ((y_var$type == "numeric" && x_var$type == "categorical") || (y_var$type == "categorical" && x_var$type == "numeric")) {
      num_var <- if (y_var$type == "numeric") y_var else x_var
      cat_var <- if (y_var$type == "categorical") y_var else x_var
      rg2 <- rng_of(num_var$key)
      good2 <- GOOD_HIGH[[num_var$key]]
      
      stats_df <- df %>%
        group_by(grp = .data[[cat_var$key]]) %>%
        summarise(n = n(), mn = mean(.data[[num_var$key]], na.rm = TRUE),
                  md = median(.data[[num_var$key]], na.rm = TRUE), .groups = "drop")
      
      hi <- stats_df[which.max(stats_df$mn), ]
      lo <- stats_df[which.min(stats_df$mn), ]
      
      boxes <- lapply(seq_len(nrow(stats_df)), function(i) {
        s <- stats_df[i, ]
        bg <- if (cat_var$key == "kategori_ketahanan_pangan") {
          KAT_COLOR[[as.character(s$grp)]]
        } else {
          val_color(s$mn, rg2[1], rg2[2], good2)
        }
        value_box(
          title = sprintf("%s (n=%d)", s$grp, s$n),
          value = sprintf("Mean: %s | Med: %s", fmt_id(s$mn), fmt_id(s$md)),
          theme = box_theme(bg)
        )
      })
      
      return(tagList(
        p(strong(scope_text)),
        wrap_boxes(1 / nrow(stats_df), boxes),
        p("Berdasarkan pengelompokan ", strong(cat_var$label), " pada ", period_label,
          ", kelompok ", strong(as.character(hi$grp)), " memiliki rata-rata ", strong(num_var$short),
          " tertinggi sebesar ", strong(fmt_id(hi$mn)), " (median ", fmt_id(hi$md),
          "), sedangkan kelompok ", strong(as.character(lo$grp)), " mencatat rata-rata terendah sebesar ",
          strong(fmt_id(lo$mn)), " (median ", fmt_id(lo$md), ").")
      ))
    }
    
    # Kategorik vs Kategorik
    counts <- df %>% count(kategori_ketahanan_pangan, .drop = FALSE)
    max_n <- max(counts$n)
    top_cats <- paste(as.character(counts$kategori_ketahanan_pangan[counts$n == max_n]), collapse = " dan ")
    
    boxes <- lapply(seq_len(nrow(counts)), function(i) {
      c_row <- counts[i, ]
      value_box(
        title = paste("Kategori", c_row$kategori_ketahanan_pangan),
        value = sprintf("%d Observasi (%s%%)", c_row$n, fmt_id((c_row$n / nrow(df)) * 100, 1)),
        theme = box_theme(KAT_COLOR[[as.character(c_row$kategori_ketahanan_pangan)]])
      )
    })
    
    tagList(
      p(strong(scope_text)),
      wrap_boxes(1 / nrow(counts), boxes),
      p("Selama ", period_label, ", kategori ketahanan pangan yang paling banyak muncul adalah ",
        strong(top_cats), " dengan masing-masing ", strong(max_n), " dari total ",
        strong(nrow(df)), " observasi (", fmt_id((max_n / nrow(df)) * 100, 1), "%).")
    )
  })
  

  # ROUTER HALAMAN

  output$main_page_ui <- renderUI({
    req(input$nav_page)
    pg <- input$nav_page
    
    if (pg == "welcome") {
      tagList(
        tags$div(
          class = "hero-box",
          tags$img(
            src = img_src("header.jpg"),
            style = "position: absolute; top: 0; left: 0; width: 100%; height: 100%; object-fit: cover; z-index: 0;"
          ),
          tags$div(style = "position: absolute; top: 0; left: 0; width: 100%; height: 100%; background: rgba(43,58,30,0.6); z-index: 1;"),
          tags$div(
            style = "position: relative; z-index: 2;",
            tags$p(class = "hero-kicker", "Selamat Datang di PADI"),
            tags$h1(class = "hero-title", style = "font-size: 2.8rem; color: #ffffff; max-width: 900px; margin-bottom: 0.75rem;",
                    "Ketahanan Pangan Bukan Sekadar Ketersediaan, Melainkan Fondasi Kesejahteraan Bangsa."),
            tags$p(style = "font-size: 1.1rem; max-width: 850px; margin-top: 12px;",
                   "Menyajikan perspektif multidimensional terhadap kondisi ketahanan pangan antarprovinsi di Indonesia melalui eksplorasi data, analisis statistik, dan visualisasi informasi.")
          )
        ),
        
        tags$hr(class = "section-divider"),
        
        layout_column_wrap(
          width = 1 / 4,
          gap = GAP,
          photo_stat("foto1.jpg", "Cakupan Wilayah", "34 Provinsi", "Seluruh Indonesia"),
          photo_stat("foto2.jpg", "Periode Pengamatan", "2024 - 2025", "68 Total Observasi"),
          photo_stat("foto3.jpg", "Variabel Indikator", "6 Indikator", "5 Numerik, 1 Kategorik"),
          photo_stat("foto4.jpg", "Fokus Tujuan", "SDG 2", "No Hunger")
        ),
        
        tags$hr(class = "section-divider"),
        
        layout_columns(
          col_widths = c(7, 5),
          gap = GAP,
          card(
            card_header("Informasi Dataset & Variabel", class = "hdr-olive"),
            card_body(
              p("Dataset merupakan hasil penggabungan dan pembersihan data ketahanan pangan 34 provinsi di Indonesia tahun 2024 dan 2025."),
              tableOutput("var_info_table")
            )
          ),
          card(
            card_header("Sumber Data & Tautan Referensi", class = "hdr-sage"),
            card_body(
              p("Klik tautan di bawah ini untuk membuka portal data resmi:"),
              p(strong("IKP: "), a("https://data.badanpangan.go.id/datasetpublications/8cf/ikp-provinsi-12i-2024-2026",
                                   href = "https://data.badanpangan.go.id/datasetpublications/8cf/ikp-provinsi-12i-2024-2026", target = "_blank")),
              p(strong("IKPS: "), a("https://data.badanpangan.go.id/datasetpublications/255/indeks-keamanan-pangan-segar",
                                    href = "https://data.badanpangan.go.id/datasetpublications/255/indeks-keamanan-pangan-segar", target = "_blank")),
              p(strong("Konsumsi Pangan: "), a("https://data.badanpangan.go.id/datasetpublications/x1y/konsumsi-provinsi",
                                               href = "https://data.badanpangan.go.id/datasetpublications/x1y/konsumsi-provinsi", target = "_blank")),
              p(strong("PoU: "), a("https://www.bps.go.id/id/statistics-table/2/MTQ3MyMy/prevalensi-ketidakcukupan-konsumsi-pangan.html",
                                   href = "https://www.bps.go.id/id/statistics-table/2/MTQ3MyMy/prevalensi-ketidakcukupan-konsumsi-pangan.html", target = "_blank")),
              p(strong("Inflasi Pangan: "), a("https://www.bps.go.id/id/statistics-table/2/MjI5MyMy/inflasi-bulanan-m-to-m-38-provinsi-2022-100-menurut-kelompok-dan-sub-kelompok-01-makanan-minuman-dan-tembakau.html",
                                              href = "https://www.bps.go.id/id/statistics-table/2/MjI5MyMy/inflasi-bulanan-m-to-m-38-provinsi-2022-100-menurut-kelompok-dan-sub-kelompok-01-makanan-minuman-dan-tembakau.html", target = "_blank")),
              tags$hr(),
              p("Silakan pindai QR Code di bawah untuk mengakses repositori lengkap."),
              tags$img(src = img_src("qr.png"), class = "qr-img", alt = "QR Code repositori")
            )
          )
        ),
        
        tags$hr(class = "section-divider"),
        
        card(
          card_header("Pratinjau Dataset (2024-2025)", class = "hdr-maroon"),
          card_body(DTOutput("preview_table"))
        ),
        
        app_footer()
      )
      
    } else if (pg == "desc") {
      tagList(
        tags$h1(class = "page-title", "Descriptive Statistics"),
        p("Ringkasan statistik deskriptif untuk lima indikator numerik, dihitung untuk seluruh periode dan per tahun."),
        tags$hr(class = "page-divider"),
        
        card(
          card_header("Statistik Deskriptif Seluruh Periode (2024-2025)", class = "hdr-sage"),
          card_body(DTOutput("desc_all"))
        ),
        
        tags$hr(class = "section-divider"),
        
        layout_column_wrap(
          width = 1 / 2,
          gap = GAP,
          card(
            card_header("Statistik Deskriptif Tahun 2024", class = "hdr-sage"),
            card_body(DTOutput("desc_2024"))
          ),
          card(
            card_header("Statistik Deskriptif Tahun 2025", class = "hdr-sage"),
            card_body(DTOutput("desc_2025"))
          )
        ),
        
        tags$hr(class = "section-divider"),
        
        card(
          card_header("Distribusi Kategori Ketahanan Pangan per Tahun (jumlah provinsi)", class = "hdr-sage"),
          card_body(tableOutput("kat_table"))
        ),
        
        app_footer()
      )
      
    } else if (pg == "stat") {
      tagList(
        tags$h1(class = "page-title", "Inferential Statistics"),
        p("Halaman ini memuat statistik inferensial: ANOVA, regresi linier berganda, regresi logistik biner, dan K-Means clustering. Setiap pengujian utama disertai hipotesis, keputusan, dan kesimpulan. Uji asumsi ditampilkan dengan keterangannya."),
        tags$hr(class = "page-divider"),
        
        # ---------- 1. ANOVA ----------
        h3("1. ANOVA Satu Arah"),
        
        card(
          card_header("Uji Asumsi: Normalitas Residual & Homogenitas Varians", class = "hdr-forest"),
          card_body(
            tableOutput("tbl_aov_asumsi"),
            p(em("Keterangan: asumsi terpenuhi jika p-value > 0,05. Normalitas residual diuji dengan Shapiro-Wilk dan homogenitas varians dengan Brown-Forsythe."))
          )
        ),
        
        card(
          card_header("Uji Utama: ANOVA IKP menurut Kategori Ketahanan Pangan", class = "hdr-forest"),
          card_body(
            hyp_box(
              h0 = "μ Rendah = μ Tinggi (rata-rata IKP kedua kategori sama)",
              h1 = "μ Rendah ≠ μ Tinggi (rata-rata IKP kedua kategori berbeda)",
              stat = paste0("F(", AOV_TAB$Df[1], ", ", AOV_TAB$Df[2], ") = ", fmt_id(F_AOV, 2)),
              pval = P_AOV,
              kesimpulan = if (P_AOV < 0.05) {
                paste0("terdapat perbedaan rata-rata IKP yang signifikan antara kategori Rendah dan Tinggi. ",
                       "Kategori menjelaskan ", fmt_id(ETA2 * 100, 1), "% keragaman IKP (η²).")
              } else {
                "tidak terdapat perbedaan rata-rata IKP yang signifikan antara kategori Rendah dan Tinggi."
              },
              model = "IKP_ij = μ + τ_i + ε_ij,  dengan i = Rendah, Tinggi"
            ),
            wrap_boxes(1 / 2, list(r2_box("Koefisien determinasi (η²)", fmt_id(ETA2, 3), M_ANOVA))),
            tableOutput("tbl_aov"),
            p(em("Catatan: kategori dibentuk dari nilai IKP, sehingga η² yang tinggi wajar dan menggambarkan seberapa kuat kategori menjelaskan IKP."))
          )
        ),
        
        card(
          card_header("Post-hoc: Tukey HSD (jika diperlukan)", class = "hdr-forest"),
          card_body(
            p("Dengan hanya dua kategori, post-hoc sebenarnya tidak diperlukan karena perbandingan sudah langsung dilakukan oleh ANOVA. Tabel berikut tetap ditampilkan sebagai pelengkap."),
            hyp_box(
              h0 = "μ Rendah = μ Tinggi",
              h1 = "μ Rendah ≠ μ Tinggi",
              pval = P_TUKEY,
              kesimpulan = if (P_TUKEY < 0.05) "pasangan Rendah-Tinggi berbeda secara signifikan." else "pasangan Rendah-Tinggi tidak berbeda secara signifikan."
            ),
            tableOutput("tbl_tukey")
          )
        ),
        
        tags$hr(class = "section-divider"),
        
        # ---------- 2. REGRESI LINIER BERGANDA ----------
        h3("2. Regresi Linier Berganda"),
        
        card(
          card_header("Model", class = "hdr-terra"),
          card_body(
            tags$div(class = "formula",
                     "IKP = β0 + β1·IKPS + β2·Konsumsi + β3·PoU + β4·Inflasi + β5·Tahun2025 + ε")
          )
        ),
        
        card(
          card_header("Uji Asumsi: Multikolinearitas, Normalitas, Heteroskedastisitas, Linearitas", class = "hdr-terra"),
          card_body(
            h5("Multikolinearitas (VIF)"),
            tableOutput("tbl_vif_lm"),
            tags$br(),
            h5("Normalitas, Heteroskedastisitas, dan Linearitas"),
            tableOutput("tbl_lm_asumsi"),
            p(em("Keterangan: asumsi terpenuhi jika p-value > 0,05. VIF di atas 10 menunjukkan multikolinearitas yang tinggi."))
          )
        ),
        
        card(
          card_header("Uji F (simultan) dan R-squared", class = "hdr-terra"),
          card_body(
            hyp_box(
              h0 = "β1 = β2 = β3 = β4 = β5 = 0 (tidak ada prediktor yang berpengaruh)",
              h1 = "minimal ada satu βj ≠ 0",
              stat = paste0("F(", FS_LM[2], ", ", FS_LM[3], ") = ", fmt_id(FS_LM[1], 2)),
              pval = P_F_LM,
              kesimpulan = if (P_F_LM < 0.05) {
                paste0("model secara simultan signifikan. Prediktor menjelaskan ", fmt_id(R2_LM * 100, 1),
                       "% keragaman IKP (R² = ", fmt_id(R2_LM, 3), ").")
              } else {
                "model secara simultan tidak signifikan."
              }
            ),
            wrap_boxes(1 / 2, list(
              r2_box("R-squared", fmt_id(R2_LM, 3), M_LM),
              r2_box("R-squared Adjusted", fmt_id(R2_LM_ADJ, 3), PAL$rust)
            )),
            tableOutput("tbl_lm_f")
          )
        ),
        
        card(
          card_header("Uji t (parsial)", class = "hdr-terra"),
          card_body(
            hyp_box(
              h0 = "βj = 0 (variabel j tidak berpengaruh terhadap IKP, dengan variabel lain tetap)",
              h1 = "βj ≠ 0 (variabel j berpengaruh terhadap IKP, dengan variabel lain tetap)"
            ),
            tableOutput("tbl_lm_coef"),
            plotlyOutput("plot_lm", height = "420px")
          )
        ),
        
        tags$hr(class = "section-divider"),
        
        # ---------- 3. REGRESI LOGISTIK BINER ----------
        h3("3. Regresi Logistik Biner"),
        
        card(
          card_header("Model", class = "hdr-mustard"),
          card_body(
            p("Variabel terikat Y = 1 jika kategori Tinggi, dan Y = 0 jika kategori Rendah. π = P(Y = 1)."),
            tags$div(class = "formula", "ln( π / (1 − π) ) = β0 + β1·PoU + β2·Konsumsi + β3·Inflasi + β4·IKPS"),
            tags$div(class = "formula", "π = 1 / (1 + e^−(β0 + β1·PoU + β2·Konsumsi + β3·Inflasi + β4·IKPS))")
          )
        ),
        
        card(
          card_header("Uji Asumsi: Multikolinearitas & Linearitas Logit", class = "hdr-mustard"),
          card_body(
            h5("Multikolinearitas (VIF)"),
            tableOutput("tbl_vif_glm"),
            tags$br(),
            h5("Linearitas logit (Box-Tidwell, prediktor kontinu)"),
            tableOutput("tbl_bt"),
            p(em("Keterangan: prediktor digeser agar bernilai positif sebelum dihitung x·ln(x). Asumsi terpenuhi jika p-value suku x·ln(x) > 0,05."))
          )
        ),
        
        card(
          card_header("Goodness of Fit: Hosmer-Lemeshow", class = "hdr-mustard"),
          card_body(
            hyp_box(
              h0 = "model sesuai dengan data (goodness of fit baik)",
              h1 = "model tidak sesuai dengan data",
              stat = paste0("Chi-square = ", fmt_id(HL_GLM[1], 3), " (df = ", HL_GLM[2], ")"),
              pval = HL_GLM[3],
              kesimpulan = if (HL_GLM[3] < 0.05) {
                "model tidak sesuai dengan data menurut uji Hosmer-Lemeshow."
              } else {
                "model sesuai dengan data menurut uji Hosmer-Lemeshow."
              }
            ),
            tableOutput("tbl_glm_gof")
          )
        ),
        
        card(
          card_header("Likelihood Ratio Test & Pseudo R²", class = "hdr-mustard"),
          card_body(
            hyp_box(
              h0 = "β1 = β2 = β3 = β4 = 0 (tidak ada prediktor yang berpengaruh)",
              h1 = "minimal ada satu βj ≠ 0",
              stat = paste0("LR χ² = ", fmt_id(LR_STAT, 3), " (df = ", LR_DF, ")"),
              pval = LR_P,
              kesimpulan = if (LR_P < 0.05) {
                "model dengan prediktor signifikan lebih baik dibandingkan model tanpa prediktor."
              } else {
                "model dengan prediktor tidak lebih baik dibandingkan model tanpa prediktor."
              }
            ),
            wrap_boxes(1 / 2, list(
              r2_box("Pseudo R² (McFadden)", fmt_id(R2_GLM, 3), M_GLM)
            )),
            tableOutput("tbl_glm_lr")
          )
        ),
        
        card(
          card_header("Uji Utama: Wald Test per Koefisien & Odds Ratio", class = "hdr-mustard"),
          card_body(
            hyp_box(
              h0 = "βj = 0 (prediktor j tidak berpengaruh terhadap peluang kategori Tinggi)",
              h1 = "βj ≠ 0 (prediktor j berpengaruh terhadap peluang kategori Tinggi)"
            ),
            tableOutput("tbl_glm_coef"),
            plotlyOutput("plot_glm", height = "420px")
          )
        ),
        
        card(
          card_header("Classification Report (ambang 0,5)", class = "hdr-mustard"),
          card_body(
            h5("Confusion matrix"),
            tableOutput("tbl_confusion"),
            tags$br(),
            h5("Precision, recall, dan F1-score"),
            tableOutput("tbl_class_report"),
            p(strong("Kesimpulan: "),
              paste0("dengan ambang 0,5, model mengklasifikasikan ", fmt_id(ACCURACY * 100, 1),
                     "% provinsi-tahun dengan benar."))
          )
        ),
        
        tags$hr(class = "section-divider"),
        
        # ---------- 4. K-MEANS ----------
        h3("4. K-Means Clustering"),
        
        card(
          card_header("Model", class = "hdr-maroon"),
          card_body(
            p("K-Means meminimalkan jumlah kuadrat jarak setiap observasi ke pusat klasternya:"),
            tags$div(class = "formula", "J = Σk Σ x∈Ck ‖ x − μk ‖²"),
            p("Silhouette untuk observasi i:"),
            tags$div(class = "formula", "s(i) = ( b(i) − a(i) ) / max{ a(i), b(i) }"),
            p("a(i) = jarak rata-rata ke anggota klaster sendiri, b(i) = jarak rata-rata terkecil ke klaster lain.")
          )
        ),
        
        card(
          card_header("Standardisasi Data", class = "hdr-maroon"),
          card_body(
            tags$div(class = "formula", "z = ( x − x̄ ) / s"),
            p("Lima variabel numerik distandarisasi agar setiap variabel memiliki skala yang sebanding. Mean sesudah standardisasi mendekati 0 dan SD mendekati 1."),
            tableOutput("tbl_std")
          )
        ),
        
        card(
          card_header("Evaluasi Cluster: Elbow Method & Silhouette Score", class = "hdr-maroon"),
          card_body(
            sliderInput("k_km", "Pilih jumlah klaster (k)", min = 2, max = 6, value = 2, step = 1, width = "300px"),
            layout_column_wrap(
              width = 1 / 2,
              gap = GAP,
              plotlyOutput("plot_elbow", height = "340px"),
              plotlyOutput("plot_sil", height = "340px")
            ),
            tableOutput("tbl_eval"),
            uiOutput("txt_km")
          )
        ),
        
        card(
          card_header("Visualisasi Cluster & Profil Klaster", class = "hdr-maroon"),
          card_body(
            plotlyOutput("plot_cluster", height = "520px"),
            tags$br(),
            h5("Profil rata-rata tiap klaster (skala asli)"),
            tableOutput("tbl_km_profile")
          )
        ),
        
        app_footer()
      )
      
    } else if (pg == "explore") {
      tagList(
        tags$h1(class = "page-title", "Plot Analysis"),
        p("Pilih variabel X dan Y secara bebas, lalu lihat rekomendasi grafik, visualisasi interaktif, dan interpretasi otomatis."),
        tags$hr(class = "page-divider"),
        
        card(
          card_header("Pengaturan Variabel & Filter", class = "hdr-brown"),
          card_body(
            layout_columns(
              col_widths = c(4, 4, 4),
              gap = GAP,
              selectInput("var_x", "Variabel X (Pembanding / Penjelas)",
                          choices = x_choices, selected = "pou", width = "100%"),
              selectInput("var_y", "Variabel Y (Utama / Respon)",
                          choices = y_choices, selected = "ikp", width = "100%"),
              selectInput("filter_year", "Filter Tahun",
                          choices = c("Semua Tahun (2024 & 2025)" = "all",
                                      "Tahun 2024" = "2024",
                                      "Tahun 2025" = "2025"),
                          selected = "all", width = "100%")
            ),
            uiOutput("rec_banner_ui")
          )
        ),
        
        tags$hr(class = "section-divider"),
        
        card(
          full_screen = TRUE,
          card_header("Visualisasi Interaktif", class = "hdr-rust"),
          card_body(
            radioButtons(
              inputId = "plot_type",
              label = "Pilih Jenis Grafik:",
              choices = c(
                "Scatter Plot" = "scatter",
                "Boxplot" = "boxplot",
                "Bar Chart" = "barchart",
                "Heatmap" = "heatmap",
                "Peta Indonesia" = "map"
              ),
              selected = "scatter",
              inline = TRUE
            ),
            uiOutput("plot_ui")
          )
        ),
        
        tags$hr(class = "section-divider"),
        
        card(
          card_header("Interpretasi Hasil Analisis", class = "hdr-tan"),
          card_body(uiOutput("interpretation_ui"))
        ),
        
        app_footer()
      )
      
    } else {
      member_card <- function(foto, nama_lengkap, nama_panggilan, peran, nim, wm) {
        card(
          class = "member-card",
          card_body(
            tags$div(
              class = "id-card",
              tags$div(
                class = "id-main",
                tags$img(src = img_src(foto), class = "id-photo"),
                tags$div(
                  class = "id-block",
                  tags$div(class = "id-label", "NAMA PANGGILAN"),
                  tags$div(class = "id-nick", nama_panggilan)
                ),
                tags$div(
                  class = "id-block",
                  tags$div(class = "id-label", "PERAN"),
                  tags$div(class = "id-nick", peran)
                ),
                tags$div(
                  class = "id-block",
                  tags$div(class = "id-label", "NIM"),
                  tags$div(class = "id-nim", nim)
                ),
                tags$img(src = img_src(wm), class = "id-wm")
              ),
              tags$div(class = "id-band", nama_lengkap)
            )
          )
        )
      }
      
      tagList(
        tags$div(
          class = "hero-box",
          style = "justify-content: center; text-align: center;",
          tags$img(
            src = img_src("group.jpg"),
            style = "position: absolute; top: 0; left: 0; width: 100%; height: 100%; object-fit: cover; z-index: 0;"
          ),
          tags$div(style = "position: absolute; top: 0; left: 0; width: 100%; height: 100%; background: rgba(43,58,30,0.6); z-index: 1;"),
          tags$div(
            style = "position: relative; z-index: 2; width: 100%;",
            tags$h1(class = "about-title", style = "font-size: 3.5rem; color: #ffffff; margin: 0;",
                    "The Analysts")
          )
        ),
        
        tags$hr(class = "section-divider"),
        
        layout_column_wrap(
          width = 1 / 3,
          gap = GAP,
          member_card("anggota1.jpg", "Anindya Widyaning Resti", "Anindya", "Researcher", "164251023", "wm1.jpg"),
          member_card("anggota2.jpg", "Fikry Faiz Lahmadi", "Fikry", "Analyst", "164251067", "wm2.jpg"),
          member_card("anggota3.jpg", "Fariza Singgih Ichwarani", "Fariza", "Developer", "164251081", "wm3.jpg")
        ),
        
        app_footer()
      )
    }
  })
}


# 12. SHINY APP

shinyApp(ui = ui, server = server)