############################################################
# Code for statistical analyses
# Manuscript: Lipoprotein(a) and Oxidized Phospholipids are
# Associated with Myocardial Inflammation Following AMI
############################################################

library(readxl)
library(dplyr)
library(broom)

############################################################
# Helper functions
############################################################

to_numeric <- function(x) {
  x <- as.character(x)
  x <- trimws(x)
  x <- gsub(",", "", x)
  x[x %in% c("", "NA", "N/A", "—", "-", "NULL")] <- NA
  suppressWarnings(as.numeric(x))
}

log2_safe <- function(x) {
  x <- to_numeric(x)
  x[x <= 0] <- NA_real_
  log2(x)
}

fmt_p <- function(p) {
  ifelse(is.na(p), NA_character_,
         ifelse(p < 0.001, "<0.001", sprintf("%.3f", p)))
}

get_model_row <- function(model, term_name, model_label) {
  tidy(model, conf.int = TRUE) %>%
    filter(term == term_name) %>%
    mutate(Model = model_label) %>%
    select(Model, term, estimate, conf.low, conf.high, p.value)
}

############################################################
# Load data
############################################################

data_file <- "Myocardial_inflammation_data.xlsx"
df <- read_excel(data_file, sheet = "Sheet1")

############################################################
# Prepare variables
############################################################

df <- df %>%
  mutate(
    group01 = to_numeric(`Group...2`),
    
    suvtotal_bl  = to_numeric(matched_heart_SUV_total),
    suvtotal_d30 = to_numeric(matched_30d_heart_SUV_total),
    
    suvmean_bl   = to_numeric(matched_heart_voi_mean),
    suvmean_d30  = to_numeric(matched_30d_heart_voi_mean),
    
    lpa_bl   = to_numeric(`lpa B.L.`),
    lpa_d30  = to_numeric(`lpa Day 30`),
    
    apob_bl  = to_numeric(Baseline_OxPL_ApoB),
    apob_d30 = to_numeric(Day_30_OxPL_ApoB),
    
    apoa_bl  = to_numeric(`Baseline_OxPL_Apo(a)`),
    apoa_d30 = to_numeric(`Day_30_OxPL_Apo(a)`),
    
    log2_lpa_bl   = log2_safe(lpa_bl),
    log2_lpa_d30  = log2_safe(lpa_d30),
    
    log2_apob_bl  = log2_safe(apob_bl),
    log2_apob_d30 = log2_safe(apob_d30),
    
    log2_apoa_bl  = log2_safe(apoa_bl),
    log2_apoa_d30 = log2_safe(apoa_d30)
  )

############################################################
# Multivariable linear regression (SUVtotal)
############################################################

m_lpa_d30  <- lm(suvtotal_d30 ~ log2_lpa_d30 + suvtotal_bl, data = df)
m_apob_d30 <- lm(suvtotal_d30 ~ log2_apob_d30 + suvtotal_bl, data = df)
m_apoa_d30 <- lm(suvtotal_d30 ~ log2_apoa_d30 + suvtotal_bl, data = df)
m_group    <- lm(suvtotal_d30 ~ group01 + suvtotal_bl, data = df)

m_lpa_d30_g  <- lm(suvtotal_d30 ~ log2_lpa_d30 + group01 + suvtotal_bl, data = df)
m_apob_d30_g <- lm(suvtotal_d30 ~ log2_apob_d30 + group01 + suvtotal_bl, data = df)
m_apoa_d30_g <- lm(suvtotal_d30 ~ log2_apoa_d30 + group01 + suvtotal_bl, data = df)

results_suvtotal <- bind_rows(
  get_model_row(m_lpa_d30,  "log2_lpa_d30",  "Day-30 Lp(a)"),
  get_model_row(m_apob_d30, "log2_apob_d30", "Day-30 OxPL-apoB"),
  get_model_row(m_apoa_d30, "log2_apoa_d30", "Day-30 OxPL-apo(a)"),
  get_model_row(m_group,    "group01",       "Group only"),
  get_model_row(m_lpa_d30_g,  "log2_lpa_d30",  "Day-30 Lp(a) + Group"),
  get_model_row(m_apob_d30_g, "log2_apob_d30", "Day-30 OxPL-apoB + Group"),
  get_model_row(m_apoa_d30_g, "log2_apoa_d30", "Day-30 OxPL-apo(a) + Group")
) %>%
  mutate(
    Beta_CI = paste0(round(estimate, 1), " (", round(conf.low, 1), ", ", round(conf.high, 1), ")"),
    p_value_fmt = fmt_p(p.value)
  )

print(results_suvtotal)

############################################################
# Sensitivity analysis (SUVmean)
############################################################

m_mean_lpa  <- lm(suvmean_d30 ~ log2_lpa_d30 + suvmean_bl, data = df)
m_mean_apob <- lm(suvmean_d30 ~ log2_apob_d30 + suvmean_bl, data = df)
m_mean_group <- lm(suvmean_d30 ~ group01 + suvmean_bl, data = df)

results_suvmean <- bind_rows(
  get_model_row(m_mean_lpa,  "log2_lpa_d30",  "Day-30 Lp(a)"),
  get_model_row(m_mean_apob, "log2_apob_d30", "Day-30 OxPL-apoB"),
  get_model_row(m_mean_group, "group01",      "Group only")
)

print(results_suvmean)

############################################################
# Session info
############################################################

sessionInfo()