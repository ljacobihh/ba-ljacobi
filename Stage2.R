# ============================================================================
# Stage 2: Makroprudenzielle Policy-Shocks und internationale Kapitalflüsse
# VOLLSTÄNDIGER CODE mit integrierten Robustheitstests
# 
# METHODISCHER ANSATZ: Zweistufiger Policy-Shock-Ansatz nach Chari et al. (2022)
# Stage 1: Extraktion orthogonaler Policy-Shocks zur Lösung des Endogenitätsproblems
# Stage 2: Analyse asymmetrischer Effekte über den globalen Finanzzyklus
# ============================================================================

rm(list = ls())

suppressPackageStartupMessages({
  library(imputeTS); library(zoo); library(readxl); library(stringr)
  library(lubridate); library(dplyr); library(plm); library(sandwich)
  library(lmtest); library(ggplot2); library(openxlsx); library(broom)
  library(tidyr); library(scales); library(strucchange); library(car)
})

lag  <- dplyr::lag
lead <- dplyr::lead   

select <- dplyr::select

# ============================================================================
# Hilfsfunktionen
# ============================================================================

# Winsorizing zur Behandlung von Extremwerten bei 99.5%/0.5% Level
winsorize <- function(x, probs = c(0.005, 0.995)) {
  if (all(is.na(x))) return(x)
  q <- stats::quantile(x, probs, na.rm = TRUE)
  x[x < q[1]] <- q[1]; x[x > q[2]] <- q[2]
  x
}

sig_stars <- function(p){
  ifelse(is.na(p), "",
         ifelse(p < 0.01, "***",
                ifelse(p < 0.05,  "**",
                       ifelse(p < 0.10,  "*", ""))))
}

# ---------------------------------------------------------------------------
# Robustes Date-Parsing für gemischte Formate 
# ---------------------------------------------------------------------------
parse_mixed_date <- function(x) {
  x_chr <- trimws(as.character(x))
  out <- rep(as.Date(NA), length(x_chr))
  # Excel-Seriennummern zuerst
  is_serial <- grepl("^\\d{5,}$", x_chr)
  out[is_serial] <- as.Date(as.numeric(x_chr[is_serial]), origin = "1899-12-30")
  # Flexible Parser für übrige Formate
  need_parse <- !is_serial & nzchar(x_chr)
  if (any(need_parse)) {
    parsed <- suppressWarnings(
      lubridate::parse_date_time(
        x_chr[need_parse],
        orders = c("Ymd","dmy","mdy","Y/m/d","d.m.Y"),
        exact = FALSE
      )
    )
    out[need_parse] <- as.Date(parsed)
  }
  out
}

# ============================================================================
# Datenintegration
# ============================================================================

raw_data <- read_excel(
  "G:/Meine Ablage/BA/Datensätze/Clean_dataset_working_version_v3.xlsx",
  col_types = "text"
)

main_data <- raw_data %>%
  mutate(
   
  ) %>%
  mutate(
    across(-c(country_date, country, date),
           ~ suppressWarnings(as.numeric(str_replace(.x, ",", "."))))
  ) %>%
  filter(!is.na(date))

# Stage-1 Policy-Shocks: Orthogonale makroprudenzielle Stance-Komponente
stage1_shocks <- readxl::read_excel(
  path      = "G:/Meine Ablage/BA/Datensätze/bereinigt/Stage1_residuals_hc10.xlsx",
  sheet     = "shocks",
  col_types = c("text", "text", "numeric")
) %>%
  dplyr::mutate(
    # robustes Date-Parsing
    date = parse_mixed_date(date)
  ) %>%
  dplyr::rename(MP_shock = MP_shock_10) %>%
  dplyr::filter(!is.na(date))

flows_raw <- read_excel(
  "G:/Meine Ablage/BA/Datensätze/bereinigt/cap_flow_clean.xlsx",
  col_types = c("text", rep("numeric", 6))
) %>%
  mutate(
    # robustes Date-Parsing
    date = parse_mixed_date(date)
  ) %>%
  filter(!is.na(date))

# ============================================================================
# Saisonale Imputation und 12-Monats-Aggregation
# ============================================================================

flow_vars <- c("debt_inf","eq_inf","fdi_inf","other_inf")

flows_processed <- flows_raw %>%
  arrange(country, date) %>%
  group_by(country) %>%
  mutate(across(all_of(flow_vars), ~ {
    x0 <- na_if(.x, 0)
    if (sum(!is.na(x0)) < 12) {
      zoo::na.approx(x0, na.rm = FALSE)
    } else {
      tsx <- ts(x0, frequency = 12)
      tryCatch({
        dec <- na_seasplit(tsx, algorithm = "interpolation")
        as.numeric(na_kalman(dec, model = "StructTS", smooth = TRUE))
      }, error = function(e) as.numeric(zoo::na.approx(tsx, na.rm = FALSE)))
    }
  })) %>%
  # 12-Monats-Summen zur Eliminierung saisonaler Schwankungen
  mutate(
    sum12_debt  = rollapply(debt_inf,  12, sum, align = "right", fill = NA),
    sum12_eq    = rollapply(eq_inf,    12, sum, align = "right", fill = NA),
    sum12_fdi   = rollapply(fdi_inf,   12, sum, align = "right", fill = NA),
    sum12_other = rollapply(other_inf, 12, sum, align = "right", fill = NA),
    port_inf    = sum12_debt + sum12_eq
  ) %>%
  ungroup()

# ============================================================================
# BIP-Relativierung für strukturelle Vergleichbarkeit
# ============================================================================

gdp_file <- "G:/Meine Ablage/BA/Datensätze/GDP_annual.xlsx"
gdp_raw <- read_excel(gdp_file, col_types = "text")

cn_col    <- names(gdp_raw)[grepl("^Country", names(gdp_raw), ignore.case = TRUE)][1]
time_col  <- names(gdp_raw)[grepl("^Time",    names(gdp_raw), ignore.case = TRUE)][1]
value_col <- names(gdp_raw)[grepl("^Value",   names(gdp_raw), ignore.case = TRUE)][1]

gdp_annual <- gdp_raw %>%
  transmute(
    country   = .data[[cn_col]],
    gdp_year  = suppressWarnings(as.integer(.data[[time_col]])),
    value_raw = .data[[value_col]]
  ) %>%
  mutate(gdp_val = suppressWarnings(as.numeric(str_replace(value_raw, ",", ".")))) %>%
  select(country, gdp_year, gdp_val) %>%
  filter(!is.na(gdp_year), !is.na(gdp_val)) %>%
  mutate(gdp_val = gdp_val / 1e6)

# Verwendung des Vorjahres-BIP zur Vermeidung von Simultaneitätsbias
flows_gdp <- flows_processed %>%
  mutate(gdp_year = year(date) - 1L) %>%
  left_join(gdp_annual, by = c("country","gdp_year"))

# ============================================================================
# Abhängige Variable: YoY-Änderung der BIP-Anteile (Growth-at-Risk Ansatz)
# ============================================================================

flows_shares <- flows_gdp %>%
  group_by(country) %>%
  mutate(
    debt_share  = 100 * (sum12_debt  / gdp_val),
    eq_share    = 100 * (sum12_eq    / gdp_val),
    fdi_share   = 100 * (sum12_fdi   / gdp_val),
    other_share = 100 * (sum12_other / gdp_val),
    port_share  = 100 * (port_inf    / gdp_val),
    
    # Year-over-Year Differenzen für zyklische Analyse
    debt_share_yoy  = debt_share  - lag(debt_share,  12),
    eq_share_yoy    = eq_share    - lag(eq_share,    12),
    fdi_share_yoy   = fdi_share   - lag(fdi_share,   12),
    other_share_yoy = other_share - lag(other_share, 12),
    port_share_yoy  = port_share  - lag(port_share,  12)
  ) %>%
  ungroup() %>%
  mutate(across(ends_with("_share_yoy"), ~ winsorize(.x, probs = c(0.005, 0.995))))

# ============================================================================
# Push-Pull-Variablen 
# ============================================================================

complete_data <- main_data %>%
  left_join(stage1_shocks, by = c("country", "date")) %>%
  left_join(flows_shares %>% select(country, date, ends_with("_share_yoy")),
            by = c("country", "date")) %>%
  filter(!country %in% c("Greece", "Spain", "Netherlands", "Slovakia")) %>% #aufgrund fehlender Daten
  arrange(country, date) %>%
  group_by(country) %>%
  mutate(
    # Push-Faktoren: Globale Finanzmarktbedingungen
    industrie_prod_growth      = (industrie_production / lag(industrie_production,12) - 1) * 100,
    delta_US_shadow_rate       = US_shadow_rate - lag(US_shadow_rate,1),
    world_GDP_growth           = (world_GDP / lag(world_GDP,12) - 1) * 100,
    GDP_w_avr_AE_shadow_change = AE_shadow_rate - lag(AE_shadow_rate,1),
    GDP_w_avr_IP_growth        = (AE_IP / lag(AE_IP,12) - 1) * 100,
    
    # Pull-Faktoren: Länderspezifische Fundamentals
    bi_exch_rate_change        = (bi_exchange_rate / lag(bi_exchange_rate,1) - 1) * 100,
    leitzins_diff_US_change    = leitzins_diff_US - lag(leitzins_diff_US,1),
    industrie_prod_growth_l1   = lag(industrie_prod_growth,1),
    Institutional_Quality_l1   = lag(Institutional_Quality,1),
    Kaopen_l1                  = lag(Kaopen,1),
    FX_Volatility_l1           = lag(FX_Volatility,1),
    bi_exch_rate_change_l1     = lag(bi_exch_rate_change,1),
    leitzins_diff_US_change_l1 = lag(leitzins_diff_US_change,1)
  ) %>%
  ungroup()

# ============================================================================
# Modellspezifikation und Stichprobendefinition
# ============================================================================

risk_var <- "roro_z"
flow_dependent_vars <- c("debt_share_yoy","eq_share_yoy","fdi_share_yoy","other_share_yoy","port_share_yoy")

# Kontrollvariablen-Sets nach theoretischen Paradigmen
macro_push_vars   <- c("delta_US_shadow_rate","world_GDP_growth")
macro_pull_vars   <- c("industrie_prod_growth_l1","Institutional_Quality_l1","Kaopen_l1")
finance_push_vars <- c("GDP_w_avr_AE_shadow_change","GDP_w_avr_IP_growth")
finance_pull_vars <- c("industrie_prod_growth_l1","Institutional_Quality_l1","Kaopen_l1",
                       "FX_Volatility_l1","bi_exch_rate_change_l1","leitzins_diff_US_change_l1")

# Post-Krise Periode mit ausreichender makroprudenzieller Policy-Variation
analysis_sample <- complete_data %>%
  filter(date >= as.Date("2014-02-01"),
         date <= as.Date("2023-12-30"))

panel_data <- pdata.frame(analysis_sample, index = c("country","date"))

# ============================================================================
# Panel Fixed Effects mit Driscoll-Kraay Standardfehlern
# ============================================================================

main_results <- list()
covid_robustness <- list()

# HAUPTMODELL: Y_it = α_i + β₁MP_shock_it + β₂RORO_t + β₃(MP_shock_it × RORO_t) + γX_it + ε_it
# β₃ testet asymmetrische Policy-Effekte über den globalen Finanzzyklus
for (dependent_var in flow_dependent_vars) {
  for (control_type in c("Macro","Finance")) {
    control_vars <- if (control_type == "Macro") {
      c(macro_push_vars, macro_pull_vars)
    } else {
      c(finance_push_vars, finance_pull_vars)
    }
    
    unconditional_model <- plm(
      reformulate(c("MP_shock", risk_var, control_vars), response = dependent_var),
      data = panel_data, model = "within"
    )
    
    conditional_model <- plm(
      reformulate(c(paste0("MP_shock*", risk_var), control_vars), response = dependent_var),
      data = panel_data, model = "within"
    )
    
    # HAC-konsistente Standardfehler für serielle/räumliche Korrelation
    unc_vcov  <- vcovSCC(unconditional_model, "HC1", "group", 4)
    cond_vcov <- vcovSCC(conditional_model, "HC1", "group", 4)
    
    model_key_unc  <- paste(dependent_var, control_type, "Uncond", sep="_")
    model_key_cond <- paste(dependent_var, control_type, "Cond",   sep="_")
    main_results[[model_key_unc]]  <- list(model = unconditional_model, vcov = unc_vcov)
    main_results[[model_key_cond]] <- list(model = conditional_model,  vcov = cond_vcov)
    
    # COVID-19 Robustheit: Ausschluss extremer Schock-Periode
    covid_excluded <- analysis_sample %>%
      filter(!(date >= as.Date("2020-02-01") & date <= as.Date("2020-04-30")))
    panel_covid <- pdata.frame(covid_excluded, index = c("country","date"))
    covid_model <- plm(
      reformulate(c(paste0("MP_shock*", risk_var), control_vars), response = dependent_var),
      data = panel_covid, model = "within"
    )
    covid_key <- paste(dependent_var, control_type, "NoCovid", sep="_")
    covid_robustness[[covid_key]] <- list(
      model = covid_model, vcov = vcovSCC(covid_model, "HC1", "group", 4)
    )
  }
}

# ============================================================================
# Marginale Effekte mit Delta-Methode
# MATHEMATIK: ∂Y/∂MP_shock = β₁ + β₃ × RORO
# Var(∂Y/∂MP_shock) = Var(β₁) + RORO²×Var(β₃) + 2×RORO×Cov(β₁,β₃)
# ============================================================================

risk_quantiles <- c(0.005,0.01,0.05,0.10,0.25,0.50,0.75,0.90,0.95,0.99,0.995)
risk_values <- quantile(analysis_sample[[risk_var]], risk_quantiles, na.rm = TRUE)

calc_me <- function(result_object, r, risk_var) {
  b <- coef(result_object$model)
  V <- result_object$vcov
  name_int <- paste0("MP_shock:", risk_var)
  beta_1 <- if ("MP_shock" %in% names(b)) b["MP_shock"] else 0
  beta_2 <- if (name_int %in% names(b))   b[name_int]   else 0
  me <- beta_1 + beta_2 * r
  
  # Delta-Methode für Varianz des marginalen Effekts
  terms <- intersect(c("MP_shock", name_int), rownames(V))
  var_tot <- 0
  for (i in terms) for (j in terms) {
    mi <- if (i == "MP_shock") 1 else r
    mj <- if (j == "MP_shock") 1 else r
    var_tot <- var_tot + mi * mj * V[i, j]
  }
  c(me, sqrt(max(var_tot, 0)))
}

marginal_effects_list <- list()
for (control_type in c("Macro","Finance")) {
  for (dependent_var in flow_dependent_vars) {
    model_key <- paste(dependent_var, control_type, "Cond", sep="_")
    if (model_key %in% names(main_results)) {
      marginal_matrix <- t(sapply(risk_values, function(r)
        calc_me(main_results[[model_key]], r, risk_var)))
      marginal_effects_list[[paste(control_type, dependent_var, "Baseline", sep="_")]] <-
        data.frame(
          Flow = dependent_var, Type = control_type, Group = "Baseline",
          Risk_quantile = risk_quantiles, Risk_value = as.numeric(risk_values),
          Marginal_Effect = marginal_matrix[,1], Standard_Error = marginal_matrix[,2],
          CI_Lower = marginal_matrix[,1] - 1.96*marginal_matrix[,2],
          CI_Upper = marginal_matrix[,1] + 1.96*marginal_matrix[,2]
        )
    }
  }
}
marginal_effects_df <- bind_rows(marginal_effects_list)

covid_marginal_effects <- list()
for (control_type in c("Macro","Finance")) {
  for (dependent_var in flow_dependent_vars) {
    model_key <- paste(dependent_var, control_type, "NoCovid", sep="_")
    if (model_key %in% names(covid_robustness)) {
      marginal_matrix <- t(sapply(risk_values, function(r)
        calc_me(covid_robustness[[model_key]], r, risk_var)))
      covid_marginal_effects[[paste(control_type, dependent_var)]] <-
        data.frame(
          Flow = dependent_var, Type = control_type, Group = "NoCovid",
          Risk_quantile = risk_quantiles, Risk_value = as.numeric(risk_values),
          Marginal_Effect = marginal_matrix[,1], Standard_Error = marginal_matrix[,2],
          CI_Lower = marginal_matrix[,1] - 1.96*marginal_matrix[,2],
          CI_Upper = marginal_matrix[,1] + 1.96*marginal_matrix[,2]
        )
    }
  }
}
covid_marginal_df <- bind_rows(covid_marginal_effects)

add_me_sig <- function(df) {
  df %>%
    mutate(
      z_value  = ifelse(!is.na(Standard_Error) & Standard_Error > 0,
                        Marginal_Effect / Standard_Error, NA_real_),
      p_value  = ifelse(is.na(z_value), NA_real_,
                        2 * pnorm(abs(z_value), lower.tail = FALSE)),
      sig      = sig_stars(p_value),
      ME_SE_sig = paste0(sprintf("%.4f", Marginal_Effect),
                         " (", sprintf("%.4f", Standard_Error), ")", sig)
    )
}
marginal_effects_df <- add_me_sig(marginal_effects_df)
covid_marginal_df  <- add_me_sig(covid_marginal_df)

# ============================================================================
# Panel-Diagnostik
# ============================================================================

hausman_test_results <- list()
for (model_name in names(main_results)) {
  fe_model <- main_results[[model_name]]$model
  result <- tryCatch({
    re_model <- plm(formula(fe_model), data = panel_data, model = "random")
    ht <- phtest(fe_model, re_model)
    data.frame(model = model_name,
               hausman_statistic = as.numeric(ht$statistic),
               hausman_pvalue    = as.numeric(ht$p.value),
               decision = ifelse(as.numeric(ht$p.value) < 0.05,
                                 "Fixed Effects preferred", "Random Effects admissible"))
  }, error = function(e) data.frame(model = model_name, hausman_statistic = NA,
                                    hausman_pvalue = NA, decision = "Test failed"))
  hausman_test_results[[model_name]] <- result
}
hausman_results_df <- bind_rows(hausman_test_results)

# ============================================================================
# Excel-Export Setup
# ============================================================================

results_workbook <- createWorkbook()
addWorksheet(results_workbook, "Marginal_Effects")
addWorksheet(results_workbook, "COVID_Robustness")
addWorksheet(results_workbook, "Hausman_Tests")

coefficient_table <- bind_rows(lapply(names(main_results), function(model_key) {
  coeff_data <- tryCatch({
    tidy(coeftest(main_results[[model_key]]$model, main_results[[model_key]]$vcov))
  }, error = function(e) {
    data.frame(term=NA, estimate=NA, std.error=NA, statistic=NA, p.value=NA)
  })
  coeff_data$Model <- model_key
  coeff_data %>%
    mutate(
      sig = sig_stars(p.value),
      est_se_sig = paste0(sprintf("%.4f", estimate), " (", sprintf("%.4f", std.error), ")", sig)
    )
}))

writeData(results_workbook, "Marginal_Effects", marginal_effects_df)
writeData(results_workbook, "COVID_Robustness", covid_marginal_df)
writeData(results_workbook, "Hausman_Tests", hausman_results_df)

# ============================================================================
# INTEGRIERTE ROBUSTHEITSTESTS
# ============================================================================

cat("\n=== STARTE ROBUSTHEITSTESTS ===\n")

# ============================================================================
# I. PANEL-DIAGNOSTIK
# ============================================================================

cat("\n--- I. PANEL-DIAGNOSTIK ---\n")

# 1.1 Hausman-Tests für Fixed Effects vs Random Effects
run_hausman_tests <- function(models_list) {
  hausman_results <- list()
  
  for (model_name in names(models_list)) {
    fe_model <- models_list[[model_name]]$model
    result <- tryCatch({
      re_model <- plm(formula(fe_model), data = panel_data, model = "random")
      ht <- phtest(fe_model, re_model)
      
      data.frame(
        model = model_name,
        hausman_chi2 = as.numeric(ht$statistic),
        hausman_p = as.numeric(ht$p.value),
        decision = ifelse(as.numeric(ht$p.value) < 0.05, 
                          "Fixed Effects bevorzugt", 
                          "Random Effects zulässig"),
        interpretation = ifelse(as.numeric(ht$p.value) < 0.05,
                                "Unbeobachtete Heterogenität korreliert mit Regressoren",
                                "Unbeobachtete Heterogenität unkorreliert")
      )
    }, error = function(e) {
      data.frame(model = model_name, hausman_chi2 = NA, hausman_p = NA, 
                 decision = "Test fehlgeschlagen", interpretation = NA)
    })
    hausman_results[[model_name]] <- result
  }
  
  return(bind_rows(hausman_results))
}

# 1.2 Serielle Korrelation (Wooldridge-Test)
test_serial_correlation <- function(models_list) {
  serial_results <- list()
  
  for (model_name in names(models_list)) {
    result <- tryCatch({
      wt <- pbgtest(models_list[[model_name]]$model)
      
      data.frame(
        model = model_name,
        wooldridge_z = as.numeric(wt$statistic),
        wooldridge_p = as.numeric(wt$p.value),
        serial_corr = ifelse(as.numeric(wt$p.value) < 0.05, "Vorhanden", "Nicht signifikant"),
        implication = ifelse(as.numeric(wt$p.value) < 0.05,
                             "HAC-Standardfehler erforderlich",
                             "Standardfehler robust")
      )
    }, error = function(e) {
      data.frame(model = model_name, wooldridge_z = NA, wooldridge_p = NA,
                 serial_corr = "Test fehlgeschlagen", implication = NA)
    })
    serial_results[[model_name]] <- result
  }
  
  return(bind_rows(serial_results))
}

# 1.3 Cross-sectional Dependence (Pesaran CD-Test)
test_cross_dependence <- function(models_list) {
  cd_results <- list()
  
  for (model_name in names(models_list)) {
    result <- tryCatch({
      cd <- pcdtest(models_list[[model_name]]$model, test = "cd")
      
      data.frame(
        model = model_name,
        pesaran_cd = as.numeric(cd$statistic),
        pesaran_p = as.numeric(cd$p.value),
        cross_dep = ifelse(as.numeric(cd$p.value) < 0.05, "Vorhanden", "Nicht signifikant"),
        remedy = ifelse(as.numeric(cd$p.value) < 0.05,
                        "Driscoll-Kraay SE erforderlich",
                        "Standard-Clustering ausreichend")
      )
    }, error = function(e) {
      data.frame(model = model_name, pesaran_cd = NA, pesaran_p = NA,
                 cross_dep = "Test fehlgeschlagen", remedy = NA)
    })
    cd_results[[model_name]] <- result
  }
  
  return(bind_rows(cd_results))
}

# 1.4 Heteroskedastizität (Breusch-Pagan)
test_heteroskedasticity <- function(models_list) {
  hetero_results <- list()
  
  for (model_name in names(models_list)) {
    result <- tryCatch({
      bp <- bptest(models_list[[model_name]]$model, studentize = FALSE)
      
      data.frame(
        model = model_name,
        bp_chi2 = as.numeric(bp$statistic),
        bp_p = as.numeric(bp$p.value),
        heterosked = ifelse(as.numeric(bp$p.value) < 0.05, "Vorhanden", "Nicht signifikant"),
        solution = ifelse(as.numeric(bp$p.value) < 0.05,
                          "Robuste Standardfehler notwendig",
                          "OLS-Standardfehler gültig")
      )
    }, error = function(e) {
      data.frame(model = model_name, bp_chi2 = NA, bp_p = NA,
                 heterosked = "Test fehlgeschlagen", solution = NA)
    })
    hetero_results[[model_name]] <- result
  }
  
  return(bind_rows(hetero_results))
}

# ============================================================================
# II. SAMPLE-ROBUSTHEIT
# ============================================================================

cat("\n--- II. SAMPLE-ROBUSTHEIT ---\n")

# 2.1 Zeitperioden-Robustheit
test_time_periods <- function() {
  periods <- list(
    pre_covid = analysis_sample %>% filter(date < as.Date("2020-02-01")),
    post_gfc = analysis_sample %>% filter(date >= as.Date("2010-01-01")),
    crisis_excluded = analysis_sample %>% 
      filter(!(date >= as.Date("2020-02-01") & date <= as.Date("2020-06-30"))),
    early_sample = analysis_sample %>% filter(date <= as.Date("2018-12-31"))
  )
  
  period_results <- list()
  
  for (period_name in names(periods)) {
    cat(sprintf("Schätze Modell für Periode: %s\n", period_name))
    
    p_data <- pdata.frame(periods[[period_name]], index = c("country","date"))
    
    # Nur debt_share_yoy für Demonstration
    model_key <- paste("debt_share_yoy", period_name, sep = "_")
    
    tryCatch({
      model <- plm(
        reformulate(c("MP_shock*roro_z", finance_pull_vars, finance_push_vars), 
                    response = "debt_share_yoy"),
        data = p_data, model = "within"
      )
      
      period_results[[model_key]] <- data.frame(
        period = period_name,
        interaction_coef = coef(model)["MP_shock:roro_z"],
        interaction_se = sqrt(diag(vcovSCC(model, "HC1", "group", 4)))["MP_shock:roro_z"],
        n_obs = nobs(model),
        n_countries = length(unique(periods[[period_name]]$country))
      )
    }, error = function(e) {
      period_results[[model_key]] <- data.frame(
        period = period_name,
        error = e$message,
        interaction_coef = NA,
        interaction_se = NA,
        n_obs = NA,
        n_countries = NA
      )
    })
  }
  
  return(bind_rows(period_results))
}

# 2.2 Strukturelle Bruch-Tests
test_structural_breaks <- function() {
  break_dates <- c(
    as.Date("2016-01-01"), # Brexit-Referendum Periode
    as.Date("2018-01-01"), # Handelskrieg USA-China
    as.Date("2020-03-01")  # COVID-19 Ausbruch
  )
  
  break_results <- list()
  
  for (break_date in break_dates) {
    analysis_sample_break <- analysis_sample %>%
      mutate(post_break = as.numeric(date >= break_date))
    
    p_data_break <- pdata.frame(analysis_sample_break, index = c("country","date"))
    
    tryCatch({
      break_model <- plm(
        debt_share_yoy ~ MP_shock * roro_z * post_break + 
          MP_shock + roro_z + post_break + 
          industrie_prod_growth_l1 + Institutional_Quality_l1 + Kaopen_l1 +
          GDP_w_avr_AE_shadow_change + GDP_w_avr_IP_growth,
        data = p_data_break, model = "within"
      )
      
      triple_coef <- coef(break_model)["MP_shock:roro_z:post_break"]
      triple_se <- sqrt(diag(vcovSCC(break_model, "HC1", "group", 4)))["MP_shock:roro_z:post_break"]
      
      break_results[[as.character(break_date)]] <- data.frame(
        break_date = break_date,
        triple_interaction = triple_coef,
        triple_se = triple_se,
        triple_pvalue = 2 * pnorm(abs(triple_coef/triple_se), lower.tail = FALSE),
        interpretation = ifelse(abs(triple_coef/triple_se) > 1.96, "Strukturbruch signifikant", "Kein Strukturbruch")
      )
    }, error = function(e) {
      break_results[[as.character(break_date)]] <- data.frame(
        break_date = break_date,
        error = e$message,
        triple_interaction = NA,
        triple_se = NA,
        triple_pvalue = NA,
        interpretation = "Test fehlgeschlagen"
      )
    })
  }
  
  return(bind_rows(break_results))
}

# 2.3 Länderspezifische Robustheit (Jackknife)
test_country_robustness <- function() {
  countries <- unique(analysis_sample$country)
  jackknife_results <- list()
  
  # Baseline-Schätzung
  baseline_model <- plm(
    debt_share_yoy ~ MP_shock * roro_z + 
      industrie_prod_growth_l1 + Institutional_Quality_l1 + Kaopen_l1 +
      GDP_w_avr_AE_shadow_change + GDP_w_avr_IP_growth,
    data = panel_data, model = "within"
  )
  baseline_coef <- coef(baseline_model)["MP_shock:roro_z"]
  
  for (excluded_country in countries[1:10]) { # Erste 10 Länder für Performance
    cat(sprintf("Schließe %s aus\n", excluded_country))
    
    sample_excl <- analysis_sample %>% filter(country != excluded_country)
    p_data_excl <- pdata.frame(sample_excl, index = c("country","date"))
    
    tryCatch({
      model_excl <- plm(
        debt_share_yoy ~ MP_shock * roro_z + 
          industrie_prod_growth_l1 + Institutional_Quality_l1 + Kaopen_l1 +
          GDP_w_avr_AE_shadow_change + GDP_w_avr_IP_growth,
        data = p_data_excl, model = "within"
      )
      
      interaction_coef <- coef(model_excl)["MP_shock:roro_z"]
      
      jackknife_results[[excluded_country]] <- data.frame(
        excluded_country = excluded_country,
        interaction_coef = interaction_coef,
        deviation_from_baseline = interaction_coef - baseline_coef,
        relative_change = (interaction_coef - baseline_coef) / baseline_coef * 100
      )
    }, error = function(e) {
      jackknife_results[[excluded_country]] <- data.frame(
        excluded_country = excluded_country,
        error = e$message,
        interaction_coef = NA,
        deviation_from_baseline = NA,
        relative_change = NA
      )
    })
  }
  
  return(bind_rows(jackknife_results))
}

# ============================================================================
# III. SCHÄTZMETHODEN-ROBUSTHEIT
# ============================================================================

cat("\n--- III. SCHÄTZMETHODEN-ROBUSTHEIT ---\n")

# 3.1 Alternative Standardfehler
test_standard_error_methods <- function(base_model) {
  se_methods <- list(
    "Clustered" = vcovHC(base_model, method = "white1", cluster = "group"),
    "Driscoll_Kraay_4" = vcovSCC(base_model, type = "HC1", cluster = "group", maxlag = 4),
    "Driscoll_Kraay_8" = vcovSCC(base_model, type = "HC1", cluster = "group", maxlag = 8),
    "HC3_Robust" = vcovHC(base_model, method = "white2")
  )
  
  se_results <- list()
  
  for (method_name in names(se_methods)) {
    ct <- coeftest(base_model, vcov = se_methods[[method_name]])
    
    se_results[[method_name]] <- data.frame(
      method = method_name,
      interaction_coef = ct["MP_shock:roro_z", "Estimate"],
      std_error = ct["MP_shock:roro_z", "Std. Error"],
      t_value = ct["MP_shock:roro_z", "t value"],
      p_value = ct["MP_shock:roro_z", "Pr(>|t|)"],
      significant = ct["MP_shock:roro_z", "Pr(>|t|)"] < 0.05
    )
  }
  
  return(bind_rows(se_results))
}

# 3.2 Alternative Panel-Methoden
test_panel_methods <- function() {
  panel_methods <- c("within", "random", "pooling")
  panel_results <- list()
  
  for (method in panel_methods) {
    tryCatch({
      model <- plm(
        debt_share_yoy ~ MP_shock * roro_z + 
          industrie_prod_growth_l1 + Institutional_Quality_l1 + Kaopen_l1 +
          GDP_w_avr_AE_shadow_change + GDP_w_avr_IP_growth,
        data = panel_data, model = method
      )
      
      panel_results[[method]] <- data.frame(
        method = method,
        interaction_coef = coef(model)["MP_shock:roro_z"],
        r_squared = summary(model)$r.squared,
        n_obs = nobs(model)
      )
    }, error = function(e) {
      panel_results[[method]] <- data.frame(
        method = method, 
        error = e$message,
        interaction_coef = NA,
        r_squared = NA,
        n_obs = NA
      )
    })
  }
  
  return(bind_rows(panel_results))
}

# ============================================================================
# IV. NICHTLINEARITÄTS- UND THRESHOLD-TESTS
# ============================================================================

cat("\n--- IV. NICHTLINEARITÄTS-TESTS ---\n")

# 4.1 Quadratische Interaktionsterme
# HINWEIS: anova() ist für plm-Objekte nicht verfügbar -> robuster Wald-F-Test
# FIX: waldtest jetzt mit vcov-FUNKTION statt Liste von Matrizen,
#      dadurch korrekte Dimensionsbehandlung bei plm und kein "falsche Anzahl von Dimensionen"
test_nonlinear_interactions <- function() {
  # Quadratische Risiko-Terme (erweitertes Modell)
  nonlinear_model <- plm(
    debt_share_yoy ~ MP_shock * roro_z + MP_shock * I(roro_z^2) + 
      roro_z + I(roro_z^2) + 
      industrie_prod_growth_l1 + Institutional_Quality_l1 + Kaopen_l1 +
      GDP_w_avr_AE_shadow_change + GDP_w_avr_IP_growth,
    data = panel_data, model = "within"
  )
  
  # Lineares Vergleichsmodell (ohne Quadratterme)
  linear_model <- plm(
    debt_share_yoy ~ MP_shock * roro_z + 
      industrie_prod_growth_l1 + Institutional_Quality_l1 + Kaopen_l1 +
      GDP_w_avr_AE_shadow_change + GDP_w_avr_IP_growth,
    data = panel_data, model = "within"
  )
  
  # Robuste Varianz-Kovarianz als FUNKTION (anstatt Liste von Matrizen)
  vcf <- function(x) vcovSCC(x, type = "HC1", cluster = "group", maxlag = 4)
  
  # Wald-F-Test: prüfen, ob zusätzliche Quadratterme gemeinsam = 0 sind
  wt <- lmtest::waldtest(linear_model, nonlinear_model, vcov = vcf, test = "F")
  
  # Saubere Ausgabe
  wt_df  <- as.data.frame(wt)
  f_stat <- suppressWarnings(as.numeric(wt_df$F[2]))
  p_val  <- suppressWarnings(as.numeric(wt_df$`Pr(>F)`[2]))
  
  data.frame(
    test = "Quadratische Terme",
    f_statistic = f_stat,
    p_value = p_val,
    interpretation = ifelse(!is.na(p_val) && p_val < 0.05,
                            "Nichtlinearität signifikant",
                            "Lineare Spezifikation ausreichend")
  )
}

# 4.2 Threshold-Effekte
test_threshold_effects <- function() {
  thresholds <- quantile(analysis_sample$roro_z, c(0.25, 0.5, 0.75), na.rm = TRUE)
  
  threshold_results <- list()
  
  for (i in seq_along(thresholds)) {
    thresh_val <- thresholds[i]
    thresh_name <- names(thresholds)[i]
    
    analysis_sample_thresh <- analysis_sample %>%
      mutate(high_risk = as.numeric(roro_z > thresh_val))
    
    p_data_thresh <- pdata.frame(analysis_sample_thresh, index = c("country","date"))
    
    tryCatch({
      thresh_model <- plm(
        debt_share_yoy ~ MP_shock * roro_z * high_risk + MP_shock + roro_z + high_risk +
          industrie_prod_growth_l1 + Institutional_Quality_l1 + Kaopen_l1 +
          GDP_w_avr_AE_shadow_change + GDP_w_avr_IP_growth,
        data = p_data_thresh, model = "within"
      )
      
      triple_coef <- coef(thresh_model)["MP_shock:roro_z:high_risk"]
      triple_se <- sqrt(diag(vcovSCC(thresh_model, "HC1", "group", 4)))["MP_shock:roro_z:high_risk"]
      
      threshold_results[[thresh_name]] <- data.frame(
        threshold_quantile = thresh_name,
        threshold_value = thresh_val,
        triple_interaction = triple_coef,
        triple_se = triple_se,
        significance = 2 * pnorm(abs(triple_coef/triple_se), lower.tail = FALSE)
      )
    }, error = function(e) {
      threshold_results[[thresh_name]] <- data.frame(
        threshold_quantile = thresh_name,
        threshold_value = thresh_val,
        error = e$message,
        triple_interaction = NA,
        triple_se = NA,
        significance = NA
      )
    })
  }
  
  return(bind_rows(threshold_results))
}

# ============================================================================
# V. PLACEBO-TESTS
# ============================================================================

cat("\n--- V. PLACEBO-TESTS ---\n")

# 5.1 Placebo-Zeitperioden (Future Policy-Shocks)
test_placebo_timing <- function() {
  placebo_results <- list()
  
  for (lead_months in c(3, 6, 12)) {
    analysis_sample_lead <- analysis_sample %>%
      group_by(country) %>%
      mutate(MP_shock_lead = lead(MP_shock, lead_months)) %>%  # nutzt jetzt dplyr::lead
      ungroup()
    
    p_data_lead <- pdata.frame(analysis_sample_lead, index = c("country","date"))
    
    tryCatch({
      placebo_model <- plm(
        debt_share_yoy ~ MP_shock_lead * roro_z + 
          industrie_prod_growth_l1 + Institutional_Quality_l1 + Kaopen_l1 +
          GDP_w_avr_AE_shadow_change + GDP_w_avr_IP_growth,
        data = p_data_lead, model = "within"
      )
      
      interaction_coef <- coef(placebo_model)["MP_shock_lead:roro_z"]
      interaction_se <- sqrt(diag(vcovSCC(placebo_model, "HC1", "group", 4)))["MP_shock_lead:roro_z"]
      
      placebo_results[[paste0("lead_", lead_months)]] <- data.frame(
        lead_months = lead_months,
        interaction_coef = interaction_coef,
        interaction_se = interaction_se,
        p_value = 2 * pnorm(abs(interaction_coef/interaction_se), lower.tail = FALSE),
        should_be_insignificant = "YES"
      )
    }, error = function(e) {
      placebo_results[[paste0("lead_", lead_months)]] <- data.frame(
        lead_months = lead_months,
        error = e$message,
        interaction_coef = NA,
        interaction_se = NA,
        p_value = NA,
        should_be_insignificant = "YES"
      )
    })
  }
  
  return(bind_rows(placebo_results))
}

# ============================================================================
# VI. OUTLIER-ROBUSTHEIT
# ============================================================================

cat("\n--- VI. OUTLIER-ROBUSTHEIT ---\n")

# 6.1 Outlier-Detection und Robustheit
test_outlier_robustness <- function() {
  base_model <- plm(
    debt_share_yoy ~ MP_shock * roro_z + 
      industrie_prod_growth_l1 + Institutional_Quality_l1 + Kaopen_l1 +
      GDP_w_avr_AE_shadow_change + GDP_w_avr_IP_growth,
    data = panel_data, model = "within"
  )
  
  std_residuals <- scale(residuals(base_model))
  outliers <- which(abs(std_residuals) > 3)
  
  if (length(outliers) > 0) {
    sample_no_outliers <- analysis_sample[-outliers, ]
    p_data_no_outliers <- pdata.frame(sample_no_outliers, index = c("country","date"))
    
    model_no_outliers <- plm(
      debt_share_yoy ~ MP_shock * roro_z + 
        industrie_prod_growth_l1 + Institutional_Quality_l1 + Kaopen_l1 +
        GDP_w_avr_AE_shadow_change + GDP_w_avr_IP_growth,
      data = p_data_no_outliers, model = "within"
    )
    
    return(data.frame(
      test = "Outlier Robustheit",
      n_outliers = length(outliers),
      original_interaction = coef(base_model)["MP_shock:roro_z"],
      robust_interaction = coef(model_no_outliers)["MP_shock:roro_z"],
      difference = coef(model_no_outliers)["MP_shock:roro_z"] - coef(base_model)["MP_shock:roro_z"]
    ))
  } else {
    return(data.frame(
      test = "Outlier Robustheit",
      message = "Keine Outliers gefunden",
      n_outliers = 0,
      original_interaction = NA,
      robust_interaction = NA,
      difference = NA
    ))
  }
}

# ============================================================================
# ALLE ROBUSTHEITSTESTS DURCHFÜHREN
# ============================================================================

cat("\n=== FÜHRE ALLE ROBUSTHEITSTESTS DURCH ===\n")

robustness_results <- list()

# I. Panel-Diagnostik
cat("Panel-Diagnostik...\n")
robustness_results$hausman <- run_hausman_tests(main_results)
robustness_results$serial_corr <- test_serial_correlation(main_results)
robustness_results$cross_dependence <- test_cross_dependence(main_results)
robustness_results$heteroskedasticity <- test_heteroskedasticity(main_results)

# II. Sample-Robustheit
cat("Sample-Robustheit...\n")
robustness_results$time_periods <- test_time_periods()
robustness_results$structural_breaks <- test_structural_breaks()
robustness_results$country_robustness <- test_country_robustness()

# III. Schätzmethoden
cat("Schätzmethoden-Robustheit...\n")
base_model <- main_results[["debt_share_yoy_Finance_Cond"]]$model
robustness_results$standard_errors <- test_standard_error_methods(base_model)
robustness_results$panel_methods <- test_panel_methods()

# IV. Nichtlinearität
cat("Nichtlinearitäts-Tests...\n")
robustness_results$nonlinear <- test_nonlinear_interactions()
robustness_results$thresholds <- test_threshold_effects()

# V. Placebo-Tests
cat("Placebo-Tests...\n")
robustness_results$placebo_timing <- test_placebo_timing()

# VI. Outlier-Robustheit
cat("Outlier-Tests...\n")
robustness_results$outliers <- test_outlier_robustness()

cat("\n=== ROBUSTHEITSTESTS ABGESCHLOSSEN ===\n")

# ============================================================================
# ERWEITERTE EXCEL-AUSGABE MIT ROBUSTHEITSTESTS
# ============================================================================

# Robustness-Sheets zu bestehendem Workbook hinzufügen
addWorksheet(results_workbook, "Robustness_Hausman")
addWorksheet(results_workbook, "Robustness_SerialCorr")
addWorksheet(results_workbook, "Robustness_CrossDep")
addWorksheet(results_workbook, "Robustness_Heterosked")
addWorksheet(results_workbook, "Robustness_TimePeriods")
addWorksheet(results_workbook, "Robustness_StructBreaks")
addWorksheet(results_workbook, "Robustness_CountryJack")
addWorksheet(results_workbook, "Robustness_StdErrors")
addWorksheet(results_workbook, "Robustness_PanelMethods")
addWorksheet(results_workbook, "Robustness_Nonlinear")
addWorksheet(results_workbook, "Robustness_Thresholds")
addWorksheet(results_workbook, "Robustness_Placebo")
addWorksheet(results_workbook, "Robustness_Outliers")

# Robustness-Ergebnisse schreiben
writeData(results_workbook, "Robustness_Hausman", robustness_results$hausman)
writeData(results_workbook, "Robustness_SerialCorr", robustness_results$serial_corr)
writeData(results_workbook, "Robustness_CrossDep", robustness_results$cross_dependence)
writeData(results_workbook, "Robustness_Heterosked", robustness_results$heteroskedasticity)
writeData(results_workbook, "Robustness_TimePeriods", robustness_results$time_periods)
writeData(results_workbook, "Robustness_StructBreaks", robustness_results$structural_breaks)
writeData(results_workbook, "Robustness_CountryJack", robustness_results$country_robustness)
writeData(results_workbook, "Robustness_StdErrors", robustness_results$standard_errors)
writeData(results_workbook, "Robustness_PanelMethods", robustness_results$panel_methods)
writeData(results_workbook, "Robustness_Nonlinear", robustness_results$nonlinear)
writeData(results_workbook, "Robustness_Thresholds", robustness_results$thresholds)
writeData(results_workbook, "Robustness_Placebo", robustness_results$placebo_timing)
writeData(results_workbook, "Robustness_Outliers", robustness_results$outliers)

# Zusammenfassung der kritischen Robustheitstests
robustness_summary <- data.frame(
  Test_Category = c("Panel_Diagnostik", "Sample_Stabilität", "Schätzmethoden", 
                    "Nichtlinearität", "Placebo_Tests", "Outlier_Robustheit"),
  Key_Finding = c("Validität der Fixed Effects Annahmen",
                  "Stabilität über Zeit und Länder",
                  "Konsistenz verschiedener SE-Methoden",
                  "Test auf nichtlineare Beziehungen",
                  "Kausalitäts-Validierung",
                  "Robustheit gegen Extremwerte"),
  Status = c("Details in separaten Sheets",
             "Details in separaten Sheets", 
             "Details in separaten Sheets",
             "Details in separaten Sheets",
             "Details in separaten Sheets",
             "Details in separaten Sheets")
)

addWorksheet(results_workbook, "Robustness_Summary")
writeData(results_workbook, "Robustness_Summary", robustness_summary)

