# ============================================================================
# STAGE 1: Makroprudenzielle Policy Shocks 
# ============================================================================

## 0) Pakete installieren (falls nötig) und laden -----------------------------
needed <- c(
  "readxl","dplyr","stringr","lubridate","plm","sandwich","lmtest",
  "broom","openxlsx","tidyr"
)
to_install <- needed[!sapply(needed, requireNamespace, quietly = TRUE)]
if (length(to_install)) install.packages(to_install, dependencies = TRUE)

suppressPackageStartupMessages({
  library(readxl);   library(dplyr);     library(stringr);  library(lubridate)
  library(plm);      library(sandwich);  library(lmtest);   library(broom)
  library(openxlsx); library(tidyr)
})
lag <- dplyr::lag

## 1) logLik() für plm (AIC für DK-Lagwahl) -----------------------------------
logLik.plm <- function(object, ...) {
  n  <- plm::nobs(object)
  s2 <- stats::var(residuals(object))
  ll <- -(n/2) * (log(2*pi*s2) + 1)
  attr(ll, "df") <- length(coef(object)); attr(ll, "nobs") <- n
  ll
}

cat("\n=== STAGE 1: Daten werden eingelesen ===\n")
raw <- readxl::read_excel("G:/Meine Ablage/BA/Datensätze/Clean_dataset_working_version_v3.xlsx",
                          col_types = "text")

## 2) Aufbereitung -------------------------------------------------------------
cat("\nDatenaufbereitung startet...\n")
df <- raw %>%
  mutate(
    date = case_when(
      str_detect(date, "^\\d{4}-\\d{2}-\\d{2}$")     ~ as_date(date),
      str_detect(date, "^\\d{2}\\.\\d{2}\\.\\d{4}$") ~ dmy(date),
      TRUE ~ NA_Date_
    )
  ) %>%
  mutate(across(-c(country_date, country, date),
                ~ suppressWarnings(as.numeric(str_replace(.x, ",", ".")))))

cat("\nBerechne Wachstumsraten und Lags...\n")
df <- df %>%
  arrange(country, date) %>%
  group_by(country) %>%
  mutate(
    credit_yoy                 = (domestic_credit / lag(domestic_credit, 12) - 1) * 100,
    lag_credit_yoy             = lag(credit_yoy, 1),
    lag_z_score                = lag(z_score, 1),
    lag_houseprice_yoy         = lag(residential_property_prices, 1),
    ip_yoy                     = (industrie_production / lag(industrie_production, 12) - 1) * 100,
    lag_ip_yoy                 = lag(ip_yoy, 1),
    cpi_yoy                    = (inflation / lag(inflation, 12) - 1) * 100,
    lag_cpi_yoy                = lag(cpi_yoy, 1),
    lag_exch_rate              = lag(effective_exchange_rates, 1),
    lag_leitzins               = lag(leitzins, 1),
    lag_leitzins_diff          = lag(leitzins_diff_US, 1),
    lag_fx                     = lag(FX_Volatility, 1),
    lag_Exchange_rate_regime   = lag(Exchange_rate_regime, 1),
    lag_Kaopen                 = lag(Kaopen, 1),
    lag_Institutional_Quality  = lag(Institutional_Quality, 1),
    lag_crisis                 = lag(crisis, 1),
    lag_currency               = lag(currency, 1),
    lag_sovereign              = lag(sovereign, 1),
    lag_banking                = lag(banking, 1),
    lag_asset_corr             = lag(significant_asset_price_correction, 1)
  ) %>%
  ungroup()

cat("\nSample-Filter werden angewendet...\n")
df_stage1 <- df %>%
  filter(
    date >= as.Date("2014-02-01"),
    date <= as.Date("2023-12-30"),
    !country %in% c("Iceland", "Luxembourg")
  ) %>%
  arrange(country, date)

cat(sprintf("Sample gesamt: N=%d, Länder=%d, Perioden=%d\n",
            nrow(df_stage1),
            dplyr::n_distinct(df_stage1$country),
            dplyr::n_distinct(df_stage1$date)))

pdata <- plm::pdata.frame(df_stage1, index = c("country","date"))

## 3) Variablenselektion -------------------------------------------------------
vars_all <- c(
  "lag_currency","lag_sovereign","lag_banking","lag_crisis","lag_asset_corr",
  "lag_leitzins","lag_leitzins_diff","lag_Kaopen",
  "lag_cpi_yoy","lag_ip_yoy","lag_exch_rate",
  "lag_houseprice_yoy","lag_credit_yoy","lag_z_score",
  "lag_fx","lag_Institutional_Quality","lag_Exchange_rate_regime"
)

select_optimal_vars <- function(alpha, verbose = TRUE) {
  if (verbose) cat(sprintf("\n--- Variablenselektion mit α = %.0f%% ---\n", alpha*100))
  # perfekte Kollinearität via OLS-Hilfsmodell
  check_model <- stats::lm(stats::reformulate(vars_all, "NII"), data = df_stage1)
  ali <- stats::alias(check_model)
  selected <- if (!is.null(ali$Complete)) {
    removed <- rownames(ali$Complete)[rowSums(ali$Complete) > 0]
    if (verbose && length(removed)) cat("Entferne wegen perfekter Kollinearität:", paste(removed, collapse=", "), "\n")
    setdiff(vars_all, removed)
  } else vars_all
  
  # Backward (FE + White1)
  if (verbose) cat("\nBackward Elimination startet...\n")
  repeat {
    m  <- plm::plm(stats::reformulate(selected, "NII"), data = pdata, model = "within")
    ct <- tryCatch(lmtest::coeftest(m, vcov = plm::vcovHC(m, method = "white1")), error = function(e) NULL)
    if (is.null(ct)) break
    pv <- ct[,4]; names(pv) <- rownames(ct); pv <- pv[names(pv) %in% selected]
    worst_p <- suppressWarnings(max(pv, na.rm = TRUE))
    if (!is.finite(worst_p) || worst_p <= alpha) { if (verbose) cat("Backward Elimination abgeschlossen.\n"); break }
    worst_var <- names(which.max(pv))
    if (verbose) cat(sprintf("  Entferne %s (p = %.3f)\n", worst_var, worst_p))
    selected <- setdiff(selected, worst_var); if (length(selected)==0) break
  }
  # Forward
  if (verbose) cat("\nForward Inclusion startet...\n")
  for (v in setdiff(vars_all, selected)) {
    m_test <- plm::plm(stats::reformulate(c(selected, v), "NII"), data = pdata, model = "within")
    ct     <- lmtest::coeftest(m_test, vcov = plm::vcovHC(m_test, method = "white1"))
    if (v %in% rownames(ct) && ct[v, "Pr(>|t|)"] <= alpha) {
      if (verbose) cat(sprintf("  Füge %s hinzu (p = %.3f)\n", v, ct[v, "Pr(>|t|)"]))
      selected <- c(selected, v)
    }
  }
  selected
}

sel10 <- select_optimal_vars(0.10)
sel20 <- select_optimal_vars(0.20)

## 4) FE-Modelle ---------------------------------------------------------------
fe_all <- plm::plm(stats::reformulate(vars_all, "NII"), data = pdata, model = "within")
fe10   <- plm::plm(stats::reformulate(sel10,   "NII"), data = pdata, model = "within")
fe20   <- plm::plm(stats::reformulate(sel20,   "NII"), data = pdata, model = "within")

## 5) Diagnostik & optimale DK-Lag-Länge --------------------------------------
run_diagnostics <- function(model, name) {
  cat(sprintf("\n--- Diagnostik für %s ---\n", name))
  bp <- lmtest::bptest(model, studentize = FALSE)
  wb <- plm::pbgtest(model)
  cd <- tryCatch(plm::pcdtest(model, test = "cd"), error = function(e) NULL)
  cat(sprintf("BP (Heterosked):    p = %.3f %s\n", bp$p.value, ifelse(bp$p.value < 0.05, "→ H0 abgelehnt", "")))
  cat(sprintf("Wooldridge/BG (AR): p = %.3f %s\n", wb$p.value, ifelse(wb$p.value < 0.05, "→ H0 abgelehnt", "")))
  if (!is.null(cd)) cat(sprintf("Pesaran CD:         p = %.3f %s\n", cd$p.value, ifelse(cd$p.value < 0.05, "→ H0 abgelehnt", "")))
  lag_aic <- sapply(1:12, function(L) {
    vc <- plm::vcovSCC(model, type = "HC1", cluster = "group", maxlag = L)
    -2 * as.numeric(logLik(model)) + 2 * L
  })
  optL <- which.min(lag_aic)
  cat(sprintf("Optimaler DK-Lag (AIC): %d\n", optL))
  list(optimal_lag = optL)
}
diag_all <- run_diagnostics(fe_all, "FE ALL")
diag10   <- run_diagnostics(fe10,   "FE α=10%")
diag20   <- run_diagnostics(fe20,   "FE α=20%")

## 6) Robuste SE (Driscoll–Kraay) ---------------------------------------------
dk_all_hc1 <- plm::vcovSCC(fe_all, type = "HC1", cluster = "group", maxlag = diag_all$optimal_lag)
dk_all_hc3 <- plm::vcovSCC(fe_all, type = "HC3", cluster = "group", maxlag = diag_all$optimal_lag)
dk10       <- plm::vcovSCC(fe10,   type = "HC1", cluster = "group", maxlag = diag10$optimal_lag)
dk20       <- plm::vcovSCC(fe20,   type = "HC1", cluster = "group", maxlag = diag20$optimal_lag)
dk20_hc3   <- plm::vcovSCC(fe20,   type = "HC3", cluster = "group", maxlag = diag20$optimal_lag)

cat("\n--- FE ALL (DK-HC1) ---\n");  print(lmtest::coeftest(fe_all, vcov = dk_all_hc1))
cat("\n--- FE ALL (DK-HC3) ---\n");  print(lmtest::coeftest(fe_all, vcov = dk_all_hc3))
cat("\n--- FE α=10% (DK-HC1) ---\n");  print(lmtest::coeftest(fe10,   vcov = dk10))
cat("\n--- FE α=20% (DK-HC1) ---\n");  print(lmtest::coeftest(fe20,   vcov = dk20))
cat("\n--- FE α=20% (DK-HC3) ---\n");  print(lmtest::coeftest(fe20,   vcov = dk20_hc3))

## 7) Varianten-Liste ----------------------------------------------------------
variants <- list(
  list(id = "FE_ALL_DK_HC1", model = fe_all, vc = dk_all_hc1),
  list(id = "FE_ALL_DK_HC3", model = fe_all, vc = dk_all_hc3),
  list(id = "FE10_DK_HC1",   model = fe10,   vc = dk10),
  list(id = "FE20_DK_HC1",   model = fe20,   vc = dk20),
  list(id = "FE20_DK_HC3",   model = fe20,   vc = dk20_hc3)
)

## 8) Modell-Stats / klassische & robuste Tests --------------------------------
overall_tests <- function(model, vc) {
  F_stat <- NA_real_; F_df1 <- NA_integer_; F_df2 <- NA_integer_; F_p <- NA_real_
  wt <- tryCatch(lmtest::waldtest(model, vcov = vc, test = "F"), error = function(e) NULL)
  if (!is.null(wt) && "F" %in% names(wt)) {
    F_stat <- as.numeric(wt$F[2])
    F_df1  <- as.integer(wt$Df[2] - wt$Df[1])
    F_df2  <- as.integer(wt$Res.Df[2])
    F_p    <- as.numeric(wt$`Pr(>F)`[2])
  }
  b <- stats::coef(model); keep <- names(b)
  V <- tryCatch(as.matrix(vc[keep, keep, drop = FALSE]), error = function(e) NULL)
  Chi2 <- NA_real_; Chi2_df <- length(keep); Chi2_p <- NA_real_
  if (!is.null(V) && all(is.finite(b)) && nrow(V) == length(b)) {
    Chi2 <- as.numeric(t(b) %*% solve(V) %*% b)
    Chi2_p <- 1 - stats::pchisq(Chi2, df = Chi2_df)
  }
  data.frame(F_stat = F_stat, F_df1 = F_df1, F_df2 = F_df2, F_p = F_p,
             Wald_Chi2 = Chi2, Wald_df = Chi2_df, Wald_p = Chi2_p)
}
tests_all <- dplyr::bind_rows(lapply(variants, function(v){
  out <- overall_tests(v$model, v$vc); out$Model <- v$id; out
})) %>% dplyr::relocate(Model)

classic_tests <- function(model) {
  fs <- tryCatch(summary(model)$fstatistic, error = function(e) NULL)
  if (is.null(fs)) return(data.frame(F_classic = NA_real_, Fc_df1 = NA_integer_,
                                     Fc_df2 = NA_integer_, Fc_p = NA_real_))
  F_val <- suppressWarnings(as.numeric(if (!is.null(fs[["value"]])) fs[["value"]] else fs[[1]]))
  df1   <- suppressWarnings(as.numeric(if (!is.null(fs[["numdf"]])) fs[["numdf"]] else fs[[2]]))
  df2   <- suppressWarnings(as.numeric(if (!is.null(fs[["dendf"]])) fs[["dendf"]] else fs[[3]]))
  if (!all(is.finite(c(F_val, df1, df2)))) return(data.frame(F_classic = NA_real_,
                                                             Fc_df1 = NA_integer_,
                                                             Fc_df2 = NA_integer_,
                                                             Fc_p = NA_real_))
  pval <- 1 - stats::pf(F_val, df1, df2)
  data.frame(F_classic = F_val, Fc_df1 = df1, Fc_df2 = df2, Fc_p = pval)
}
classic_all <- dplyr::bind_rows(lapply(variants, function(v){
  out <- classic_tests(v$model); out$Model <- v$id; out
})) %>% dplyr::relocate(Model)

model_stats <- function(model, model_name) {
  s <- summary(model)
  get_r2 <- function(s, key) {
    out <- NA_real_
    if (!is.null(s$r.squared)) {
      rs <- s$r.squared
      if (!is.null(rs[[key]])) out <- as.numeric(rs[[key]])
      else if (!is.null(rs[key]) && !is.na(rs[key])) out <- as.numeric(rs[key])
      else if (!is.null(rs[["rsq"]])) out <- as.numeric(rs[["rsq"]])
    }
    out
  }
  r2_within  <- tryCatch(get_r2(s, "within"),  error = function(e) NA_real_)
  r2_between <- tryCatch(get_r2(s, "between"), error = function(e) NA_real_)
  r2_overall <- tryCatch(get_r2(s, "overall"), error = function(e) NA_real_)
  N <- plm::nobs(model)
  idx <- tryCatch(plm::index(model), error = function(e) NULL)
  n_i <- if (!is.null(idx)) length(unique(idx[[1]])) else NA_integer_
  n_t <- if (!is.null(idx)) length(unique(idx[[2]])) else NA_integer_
  data.frame(
    Model = model_name,
    R2_within  = r2_within,
    R2_between = r2_between,
    R2_overall = r2_overall,
    N = N, N_countries = n_i, N_periods = n_t,
    check.names = FALSE, row.names = NULL
  )
}
stats_all <- dplyr::bind_rows(lapply(variants, function(v){
  model_stats(v$model, v$id)
})) %>%
  dplyr::left_join(tests_all,  by = "Model") %>%
  dplyr::left_join(classic_all, by = "Model")

## 9) Summenstatistiken (ALL/10%/20%) -----------------------------------------
make_sumstats <- function(data, vars) {
  vars <- unique(vars[vars %in% names(data)])
  rows <- lapply(vars, function(v) {
    x <- as.numeric(data[[v]])
    n <- sum(!is.na(x))
    c(
      Mean     = mean(x, na.rm = TRUE),
      "St.Dev."= stats::sd(x, na.rm = TRUE),
      Min      = suppressWarnings(min(x, na.rm = TRUE)),
      "75%"    = as.numeric(stats::quantile(x, 0.75, na.rm = TRUE, names = FALSE)),
      "50%"    = as.numeric(stats::quantile(x, 0.50, na.rm = TRUE, names = FALSE)),
      "25%"    = as.numeric(stats::quantile(x, 0.25, na.rm = TRUE, names = FALSE)),
      Max      = suppressWarnings(max(x, na.rm = TRUE)),
      "# Obs"  = n
    )
  })
  df_out <- as.data.frame(do.call(rbind, rows))
  df_out <- cbind(Variable = vars, df_out)
  rownames(df_out) <- NULL
  numcols <- setdiff(names(df_out), c("Variable", "# Obs"))
  df_out[numcols] <- lapply(df_out[numcols], function(z) round(as.numeric(z), 3))
  df_out[["# Obs"]] <- as.integer(df_out[["# Obs"]])
  df_out
}
sumstats_ALL <- make_sumstats(df_stage1, c("NII", vars_all))
sumstats_10  <- make_sumstats(df_stage1, c("NII", sel10))
sumstats_20  <- make_sumstats(df_stage1, c("NII", sel20))

cat("\n=== SUMMENSTATISTIKEN (ALL/10%/20%) – erste Zeilen ===\n")
print(head(sumstats_ALL), row.names = FALSE)
print(head(sumstats_10),  row.names = FALSE)
print(head(sumstats_20),  row.names = FALSE)

## 10) Vollständiger Koeffizienten-Export -------------------------------------
# Meta zu Varianten
variant_meta <- dplyr::tibble(
  Model  = c("FE_ALL_DK_HC1","FE_ALL_DK_HC3","FE10_DK_HC1","FE20_DK_HC1","FE20_DK_HC3"),
  Spec   = c("ALL","ALL","10%","20%","20%"),
  HC     = c("HC1","HC3","HC1","HC1","HC3"),
  DK_lag = c(diag_all$optimal_lag, diag_all$optimal_lag,
             diag10$optimal_lag,  diag20$optimal_lag,  diag20$optimal_lag)
)

# Long-Tabelle aller Koeffizienten
coeffs_long <- dplyr::bind_rows(lapply(variants, function(v) {
  cf <- broom::tidy(lmtest::coeftest(v$model, vcov = v$vc))
  cf$Model <- v$id
  cf
})) %>%
  dplyr::select(Model, term, estimate, std.error, statistic, p.value)

# Wide-Übersichten
all_terms <- sort(unique(coeffs_long$term))
est_wide <- coeffs_long %>% dplyr::select(term, Model, estimate)   %>% tidyr::pivot_wider(names_from = Model, values_from = estimate)   %>% dplyr::arrange(match(term, all_terms))
se_wide  <- coeffs_long %>% dplyr::select(term, Model, std.error)  %>% tidyr::pivot_wider(names_from = Model, values_from = std.error)  %>% dplyr::arrange(match(term, all_terms))
t_wide   <- coeffs_long %>% dplyr::select(term, Model, statistic)  %>% tidyr::pivot_wider(names_from = Model, values_from = statistic)  %>% dplyr::arrange(match(term, all_terms))
p_wide   <- coeffs_long %>% dplyr::select(term, Model, p.value)    %>% tidyr::pivot_wider(names_from = Model, values_from = p.value)    %>% dplyr::arrange(match(term, all_terms))

sig_stars <- function(p) {
  ifelse(is.na(p), "",
         ifelse(p < 0.001, "***",
                ifelse(p < 0.01,  "**",
                       ifelse(p < 0.05,  "*", ""))))
}

by_model_tables <- lapply(variants, function(v){
  ct <- broom::tidy(lmtest::coeftest(v$model, vcov = v$vc))
  dplyr::transmute(ct,
                   term,
                   estimate   = estimate,
                   std.error  = std.error,
                   statistic  = statistic,
                   p.value    = p.value,
                   stars      = sig_stars(p.value)
  ) %>% dplyr::arrange(match(term, all_terms))
})
names(by_model_tables) <- sapply(variants, `[[`, "id")

## 11) Shocks (Residuen) exportieren ------------------------------------------
df_stage1 <- df_stage1 %>%
  mutate(MP_shock_ALL = residuals(fe_all),
         MP_shock_10  = residuals(fe10),
         MP_shock_20  = residuals(fe20))

wb_shock <- openxlsx::createWorkbook()
openxlsx::addWorksheet(wb_shock, "shocks")      # 10% als Default
openxlsx::addWorksheet(wb_shock, "shocks_20")
openxlsx::addWorksheet(wb_shock, "shocks_all")
openxlsx::writeData(wb_shock, "shocks",
                    df_stage1 %>% dplyr::select(country, date, MP_shock_10))
openxlsx::writeData(wb_shock, "shocks_20",
                    df_stage1 %>% dplyr::select(country, date, MP_shock_20))
openxlsx::writeData(wb_shock, "shocks_all",
                    df_stage1 %>% dplyr::select(country, date, MP_shock_ALL))
openxlsx::saveWorkbook(wb_shock,
                       "G:/Meine Ablage/BA/Datensätze/bereinigt/Stage1_residuals_hc10.xlsx",
                       overwrite = TRUE)

## 12) Excel: ALLE Tabellen schreiben -----------------------------------------
wb <- openxlsx::createWorkbook()
openxlsx::addWorksheet(wb, "Coefficients_long")
openxlsx::addWorksheet(wb, "Coef_Estimates_wide")
openxlsx::addWorksheet(wb, "Coef_SE_wide")
openxlsx::addWorksheet(wb, "Coef_t_wide")
openxlsx::addWorksheet(wb, "Coef_p_wide")
openxlsx::addWorksheet(wb, "Coef_Meta")
openxlsx::addWorksheet(wb, "Model_Stats")
openxlsx::addWorksheet(wb, "Selected_Vars")
openxlsx::addWorksheet(wb, "SumStats_ALL")
openxlsx::addWorksheet(wb, "SumStats_10")
openxlsx::addWorksheet(wb, "SumStats_20")

openxlsx::writeData(wb, "Coefficients_long",    coeffs_long)
openxlsx::writeData(wb, "Coef_Estimates_wide",  est_wide)
openxlsx::writeData(wb, "Coef_SE_wide",         se_wide)
openxlsx::writeData(wb, "Coef_t_wide",          t_wide)
openxlsx::writeData(wb, "Coef_p_wide",          p_wide)
openxlsx::writeData(wb, "Coef_Meta",            variant_meta)

openxlsx::writeData(wb, "Model_Stats",          stats_all)
openxlsx::writeData(wb, "Selected_Vars", data.frame(
  Spec = c("ALL","10%","20%"),
  Variables = c(paste(vars_all, collapse = ", "),
                paste(sel10,    collapse = ", "),
                paste(sel20,    collapse = ", "))
))
openxlsx::writeData(wb, "SumStats_ALL",         sumstats_ALL)
openxlsx::writeData(wb, "SumStats_10",          sumstats_10)
openxlsx::writeData(wb, "SumStats_20",          sumstats_20)


for (nm in names(by_model_tables)) {
  safe_name <- substr(paste0("Coef_", nm), 1, 31) 
  openxlsx::addWorksheet(wb, safe_name)
  openxlsx::writeData(wb, safe_name, by_model_tables[[nm]])
}

openxlsx::saveWorkbook(wb, "G:/Meine Ablage/BA/R/Stage1_Results1.xlsx", overwrite = TRUE)


