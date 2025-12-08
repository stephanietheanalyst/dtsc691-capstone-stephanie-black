################################################################################
# DTSC 691 — Capstone Project
# Stephanie Black
# R Analysis Notebook
# Purpose: Load master panel, add regions, QC coverage, fit simple models,
#          export Power BI datasets, figures, and reproducibility artifacts
################################################################################

# ============================ #
# Step 0: Setup
# ============================ #
set.seed(42)
options(stringsAsFactors = FALSE, scipen = 999)

need <- c("readr","dplyr","ggplot2","scales","broom","pROC","countrycode")
opt  <- c("sandwich","lmtest")  # optional: clustered SEs
to_install <- setdiff(c(need, opt), rownames(installed.packages()))
if (length(to_install) > 0) install.packages(to_install, quiet = TRUE)

invisible(lapply(need, library, character.only = TRUE))
# optional libraries; load only if present
suppressWarnings({
  if ("sandwich" %in% rownames(installed.packages())) library(sandwich)
  if ("lmtest"    %in% rownames(installed.packages())) library(lmtest)
})

# ================================ #
# Step 1: Project folders
# ================================ #
base <- "C:/DTSC 691 Project"
raw  <- file.path(base, "Raw Data")
proc <- file.path(base, "Processed Data")
figs <- file.path(base, "Figures")
if (!dir.exists(proc)) dir.create(proc, recursive = TRUE, showWarnings = FALSE)
if (!dir.exists(figs)) dir.create(figs, recursive = TRUE, showWarnings = FALSE)

# =============================================== #
# Step 2: Load the master dataset (from Raw)
# =============================================== #
# IMPORTANT: load from Raw; derived outputs will be written to Processed Data
master_path <- file.path(raw, "master_panel_1990_2024.csv")  # adjust if needed
stopifnot(file.exists(master_path))
df <- readr::read_csv(master_path, show_col_types = FALSE)

cat("Loaded:", master_path, "\nRows:", nrow(df), "Cols:", ncol(df), "\n")
print(utils::head(df, 3))

# ======================================================= #
# Step 3: Harmonize expected columns & basic prep
# ======================================================= #
# Normalize names
names(df) <- tolower(names(df))

# Map common alternate names (edit as needed)
if (!"u5_mr" %in% names(df) && "u5mr_per_1000" %in% names(df)) {
  df <- dplyr::mutate(df, u5_mr = u5mr_per_1000)
}
if (!"onset_any" %in% names(df) && all(c("newconf","onset1") %in% names(df))) {
  df <- df %>% mutate(onset_any = as.integer(newconf == 1 | onset1 == 1))
}
if (!"onset_1yr" %in% names(df) && "onset1" %in% names(df)) {
  df <- df %>% mutate(onset_1yr = as.integer(onset1 == 1))
}

# Clean identifiers
df <- df %>%
  mutate(
    iso3 = toupper(trimws(iso3)),
    year = as.integer(year)
  ) %>%
  filter(!is.na(iso3), !is.na(year)) %>%
  arrange(iso3, year)

# Keep core columns if present
df <- df %>%
  dplyr::select(
    dplyr::any_of(c(
      "iso3","year","onset_any","onset_1yr",
      "milex_const_2023_usd_millions","u5_mr","wgi_ge",
      "pk_budget_millions","pk_personnel","ln_milex"
    ))
  )

# Feature: log1p(milex) if missing
if (!"ln_milex" %in% names(df) && "milex_const_2023_usd_millions" %in% names(df)) {
  df <- df %>% mutate(ln_milex = log1p(milex_const_2023_usd_millions))
}

# =========================================================== #
# Step 4: Coverage and base rates (quick QC)
# =========================================================== #
cov_vars <- c("milex_const_2023_usd_millions","u5_mr","wgi_ge",
              "pk_budget_millions","pk_personnel")
have <- intersect(cov_vars, names(df))
coverage <- sapply(have, function(v) mean(!is.na(df[[v]])))
cat("\nCoverage (non-missing share):\n")
print(round(sort(coverage, decreasing = TRUE), 3))
cat("\nBase rate (onset_any): ", round(mean(df$onset_any, na.rm = TRUE), 3), "\n")

# ==================================================== #
# Step 5: Figure — Global conflict onset trend
# ==================================================== #
trend <- df %>%
  group_by(year) %>%
  summarise(onset_rate = mean(onset_any, na.rm = TRUE), .groups = "drop")

p_trend <- ggplot(trend, aes(year, onset_rate)) +
  geom_line(linewidth = 1) +
  scale_y_continuous(labels = scales::percent_format(accuracy = 1)) +
  labs(
    title    = "Global Conflict Onset Rate, 1990–2024",
    subtitle = "Share of countries with a new conflict onset (onset_any = 1)",
    x = "Year",
    y = "Share of Countries (%)"
  )
ggsave(file.path(figs, "trend_onset_rate.png"), p_trend, width = 8, height = 5, dpi = 300)
if (interactive()) print(p_trend)

# =============================================================== #
# Step 6: Logistic regression (associations; not causal)
# =============================================================== #
d_model <- df %>%
  filter(!is.na(onset_any), !is.na(ln_milex), !is.na(u5_mr), !is.na(wgi_ge))
cat("\nModeling rows:", nrow(d_model), "\n")

m1 <- NULL; auc_val <- NA_real_
if (nrow(d_model) >= 100) {
  # Year fixed effects
  m1 <- glm(onset_any ~ ln_milex + u5_mr + wgi_ge + factor(year),
            family = binomial(link = "logit"),
            data   = d_model)
  print(summary(m1))
  
  # Odds ratios (95% CI)
  tbl_or <- broom::tidy(m1, conf.int = TRUE, conf.level = 0.95, exponentiate = TRUE) %>%
    dplyr::rename(odds_ratio = estimate,
                  conf.low.or = conf.low,
                  conf.high.or = conf.high) %>%
    dplyr::select(term, odds_ratio, conf.low.or, conf.high.or, std.error, p.value)
  readr::write_csv(tbl_or, file.path(proc, "logit_table_odds_ratios.csv"))
  
  # Standardized (z-scores) + year FE
  d_z <- d_model %>%
    mutate(
      z_ln_milex = as.numeric(scale(ln_milex)),
      z_u5_mr    = as.numeric(scale(u5_mr)),
      z_wgi_ge   = as.numeric(scale(wgi_ge))
    )
  m1_z <- glm(onset_any ~ z_ln_milex + z_u5_mr + z_wgi_ge + factor(year),
              family = binomial(link = "logit"),
              data   = d_z)
  readr::write_csv(broom::tidy(m1_z),
                   file.path(proc, "logit_standardized_tidy.csv"))
  
  # Optional: country-clustered SEs (if packages available)
  if ("sandwich" %in% .packages() && "lmtest" %in% .packages() && "iso3" %in% names(d_model)) {
    vcov_cl  <- sandwich::vcovCL(m1, cluster = d_model$iso3)
    cl_table <- broom::tidy(lmtest::coeftest(m1, vcov = vcov_cl))
    readr::write_csv(cl_table, file.path(proc, "logit_coefficients_clusteredSE.csv"))
  }
  
  # ROC / AUC
  d_model$pred <- predict(m1, type = "response")
  roc_obj <- pROC::roc(d_model$onset_any, d_model$pred, quiet = TRUE)
  auc_val <- as.numeric(pROC::auc(roc_obj))
  cat(sprintf("\nAUC: %.3f\n", auc_val))
  base::writeLines(sprintf("AUC_logit: %.3f", auc_val), file.path(proc, "model_auc.txt"))
  
  # ROC ggplot
  roc_df <- tibble(
    tpr = roc_obj$sensitivities,
    fpr = 1 - roc_obj$specificities
  )
  p_roc <- ggplot(roc_df, aes(fpr, tpr)) +
    geom_line(linewidth = 1) +
    geom_abline(slope = 1, intercept = 0, linetype = 2) +
    labs(
      title = sprintf("ROC — Onset Model with Year FE (AUC = %.3f)", auc_val),
      x = "False Positive Rate", y = "True Positive Rate"
    )
  ggsave(file.path(figs, "roc_logit.png"), p_roc, width = 7, height = 5, dpi = 300)
  if (interactive()) print(p_roc)
  
  # Predicted probability vs WGI (holding others at medians)
  wgi_seq <- seq(
    from = max(-2.5, min(d_model$wgi_ge, na.rm = TRUE)),
    to   = min( 2.5, max(d_model$wgi_ge, na.rm = TRUE)),
    length.out = 200
  )
  newdat <- data.frame(
    wgi_ge   = wgi_seq,
    ln_milex = median(d_model$ln_milex, na.rm = TRUE),
    u5_mr    = median(d_model$u5_mr,    na.rm = TRUE),
    year     = stats::median(d_model$year, na.rm = TRUE) |> as.integer()
  )
  newdat$pred <- predict(m1, newdata = newdat, type = "response")
  p_pred <- ggplot(newdat, aes(wgi_ge, pred)) +
    geom_line(linewidth = 1) +
    scale_y_continuous(labels = scales::percent_format(accuracy = 0.1)) +
    labs(
      title = "Predicted Probability of Onset vs. Government Effectiveness",
      subtitle = "Controls held at medians; year fixed effects included in model",
      x = "WGI: Government Effectiveness", y = "Predicted Probability"
    )
  ggsave(file.path(figs, "pred_onset_vs_wgi.png"), p_pred, width = 8, height = 5, dpi = 300)
  if (interactive()) print(p_pred)
  
  # Metrics summary (glance + AUC)
  broom::glance(m1) %>%
    dplyr::mutate(auc = auc_val) %>%
    readr::write_csv(file.path(proc, "logit_glance_metrics.csv"))
} else {
  message("Model skipped: insufficient complete cases (< 100).")
}

# ========================================================== #
# Step 7: Regional labels and Power BI exports
# ========================================================== #

# Validate ISO3 codes and keep Kosovo
valid_iso3 <- unique(stats::na.omit(countrycode::codelist$iso3c))
df_clean <- df %>%
  mutate(iso3 = ifelse(iso3 == "XKX", "XKX", iso3)) %>%
  filter(iso3 %in% valid_iso3 | iso3 == "XKX")

# Region labels (WB, UN fallback, Kosovo fix, Unknown/Other)
df_clean <- df_clean %>%
  mutate(
    region = countrycode::countrycode(iso3, "iso3c", "region"),
    region = dplyr::if_else(
      is.na(region),
      countrycode::countrycode(iso3, "iso3c", "un.region.name"),
      region
    ),
    region = dplyr::if_else(iso3 == "XKX" & is.na(region),
                            "Europe & Central Asia", region),
    region = dplyr::if_else(is.na(region) | trimws(region) == "",
                            "Unknown / Other", region)
  ) %>%
  arrange(iso3, year)

# === BI export: simple (WITH region column) ===
readr::write_csv(
  df_clean %>% dplyr::select(
    dplyr::any_of(c(
      "iso3","year","region","onset_any","onset_1yr",
      "milex_const_2023_usd_millions","u5_mr","wgi_ge",
      "pk_budget_millions","pk_personnel","ln_milex"
    ))
  ),
  file.path(proc, "master_panel_for_bi_simple.csv")
)

# === BI export: more with region ===
df_bi <- df_clean %>%
  mutate(
    country_name = countrycode::countrycode(iso3, "iso3c", "country.name.en"),
    wb_region    = countrycode::countrycode(iso3, "iso3c", "region"),
    un_region    = countrycode::countrycode(iso3, "iso3c", "un.region.name"),
    un_subregion = countrycode::countrycode(iso3, "iso3c", "un.regionsub.name"),
    wb_region    = dplyr::if_else(iso3 == "XKX" & (is.na(wb_region) | trimws(wb_region) == ""),
                                  "Europe & Central Asia", wb_region),
    region       = dplyr::coalesce(region, wb_region, un_region, "Unknown / Other")
  ) %>%
  dplyr::select(
    iso3, country_name, year, region, wb_region, un_region, un_subregion,
    onset_any, onset_1yr,
    milex_const_2023_usd_millions, ln_milex, u5_mr, wgi_ge,
    dplyr::any_of(c("pk_budget_millions","pk_personnel"))
  )
readr::write_csv(df_bi, file.path(proc, "master_panel_for_bi_with_region.csv"))

# === Regional summary table ===
regional_summary <- df_clean %>%
  group_by(region) %>%
  summarise(
    n_cty_years  = dplyr::n(),
    onset_rate   = mean(onset_any, na.rm = TRUE),
    wgi_ge_avg   = mean(wgi_ge, na.rm = TRUE),
    u5_mr_avg    = mean(u5_mr, na.rm = TRUE),
    milex_median = median(milex_const_2023_usd_millions, na.rm = TRUE),
    .groups = "drop"
  ) %>%
  arrange(desc(onset_rate))
readr::write_csv(regional_summary, file.path(proc, "regional_summary.csv"))

# ========================================================== #
# Step 8: Reproducibility artifacts & README
# ========================================================== #

# Codebooks (for both BI outputs)
codebook_simple <- tibble::tibble(
  variable  = names(readr::read_csv(file.path(proc, "master_panel_for_bi_simple.csv"),
                                    show_col_types = FALSE)),
  source    = "master_panel_for_bi_simple.csv"
)
readr::write_csv(codebook_simple, file.path(proc, "codebook_master_panel_for_bi_simple.csv"))

codebook_withreg <- tibble::tibble(
  variable  = names(df_bi),
  source    = "master_panel_for_bi_with_region.csv"
)
readr::write_csv(codebook_withreg, file.path(proc, "codebook_master_panel_for_bi_with_region.csv"))

# Session info
capture.output(sessionInfo()) |>
  writeLines(file.path(proc, "SESSION_INFO.txt"))

# Run summary
summary_lines <- c(
  "DTSC 691 — Conflict Onset Project: Run Summary (Stephanie Black)",
  paste("Input panel:", basename(master_path)),
  paste("Output BI (simple):", "master_panel_for_bi_simple.csv"),
  paste("Output BI (with region):", "master_panel_for_bi_with_region.csv"),
  paste("Rows (df):", nrow(df)),
  paste("Rows (df_clean):", nrow(df_clean)),
  paste("Years:", paste(range(df$year, na.rm = TRUE), collapse = "–")),
  paste("Regions:", paste(sort(unique(df_clean$region)), collapse = "; ")),
  paste("AUC (if modeled):", ifelse(is.na(auc_val), "NA", sprintf("%.3f", auc_val)))
)
writeLines(summary_lines, file.path(proc, "RUN_SUMMARY.txt"))

# README for graders/stakeholders
readme <- c(
  "# DTSC 691 — Capstone: Conflict Onset (Stephanie Black)",
  "",
  "## Contents",
  "- Power BI datasets: `master_panel_for_bi_simple.csv`, `master_panel_for_bi_with_region.csv`",
  "- Figures (in `Figures/`): `trend_onset_rate.png`, `roc_logit.png`, `pred_onset_vs_wgi.png`",
  "- Appendices: `regional_summary.csv`, codebooks, `RUN_SUMMARY.txt`, `SESSION_INFO.txt`, model tables (`logit_*`)",
  "",
  "## Notes",
  "- Logistic regression with year fixed effects; AUC reported.",
  "- Regions: World Bank with UN fallback; Kosovo assigned to Europe & Central Asia.",
  "- Datasets are ordered by iso3, year for easy joins and visuals."
)
writeLines(readme, file.path(proc, "README_CAPSTONE.md"))

cat("\nAll done.\n",
    "Figures: ", figs, "\n",
    "Processed Data: ", proc, "\n",
    "• BI (simple):                ", file.path(proc, "master_panel_for_bi_simple.csv"), "\n",
    "• BI (with region):           ", file.path(proc, "master_panel_for_bi_with_region.csv"), "\n",
    "• Regional summary:           ", file.path(proc, "regional_summary.csv"), "\n",
    "• Model tables/metrics:       ",
    file.path(proc, "logit_table_odds_ratios.csv"), " | ",
    file.path(proc, "logit_standardized_tidy.csv"), " | ",
    file.path(proc, "logit_glance_metrics.csv"), " | ",
    file.path(proc, "model_auc.txt"), "\n",
    "• Codebooks:                  ",
    file.path(proc, "codebook_master_panel_for_bi_simple.csv"), " | ",
    file.path(proc, "codebook_master_panel_for_bi_with_region.csv"), "\n",
    "• Reproducibility:            ",
    file.path(proc, "RUN_SUMMARY.txt"), " | ",
    file.path(proc, "SESSION_INFO.txt"), " | ",
    file.path(proc, "README_CAPSTONE.md"), "\n")

