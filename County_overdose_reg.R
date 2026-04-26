req_pkgs <- c(
  "haven", "readxl", "openxlsx", "readr", "dplyr", "tidyr", "stringr",
  "broom", "sf", "tigris", "spdep", "sandwich", "lmtest", "tibble"
)

new_pkgs <- req_pkgs[!req_pkgs %in% installed.packages()[, "Package"]]
if (length(new_pkgs)) install.packages(new_pkgs, dependencies = TRUE)

library(haven)
library(readxl)
library(openxlsx)
library(readr)
library(dplyr)
library(tidyr)
library(stringr)
library(broom)
library(sf)
library(tigris)
library(spdep)
library(sandwich)
library(lmtest)
library(tibble)

options(tigris_use_cache = TRUE)

output_dir <- "/Users/davidzhu/Downloads"

overdose_path  <- file.path(output_dir, "overdose_county_panel_1999_2024.xlsx")
treatment_path <- file.path(output_dir, "merged_PE_SAMHSA_SUD_SDOH_withdates_withoverdose.xlsx")
sdoh_path      <- file.path(output_dir, "SDOH_2023.csv")
svi_path       <- file.path(output_dir, "SVI_2022_US_county.csv")
bup_path       <- file.path(output_dir, "buprxstate_20_22_tb1.sas7bdat")
out_path       <- file.path(output_dir, "drug_overdose_rate_difference_multivariable_models_main_and_sensitivity.xlsx")

standardize_county_fips <- function(data) {
  candidate_cols <- c(
    "county_fips5", "county_fips", "CountyFIPS", "COUNTYFIPS",
    "fips", "FIPS", "Geocodio Postal Code", "geocodio_postal_code",
    "State-county FIPS Code (5-digit)"
  )
  
  found_col <- candidate_cols[candidate_cols %in% names(data)][1]
  
  if (length(found_col) == 0 || is.na(found_col)) {
    stop("No county FIPS column found. Checked: ", paste(candidate_cols, collapse = ", "))
  }
  
  data %>%
    mutate(
      county_fips5 = str_pad(
        str_extract(as.character(.data[[found_col]]), "\\d+"),
        width = 5,
        side = "left",
        pad = "0"
      )
    )
}

state_fips_to_division <- function(state_fips) {
  case_when(
    state_fips %in% c("09","23","25","33","44","50") ~ "New England",
    state_fips %in% c("34","36","42") ~ "Middle Atlantic",
    state_fips %in% c("17","18","26","39","55") ~ "East North Central",
    state_fips %in% c("19","20","27","29","31","38","46") ~ "West North Central",
    state_fips %in% c("10","11","12","13","24","37","45","51","54") ~ "South Atlantic",
    state_fips %in% c("01","21","28","47") ~ "East South Central",
    state_fips %in% c("05","22","40","48") ~ "West South Central",
    state_fips %in% c("04","08","16","30","32","35","49","56") ~ "Mountain",
    state_fips %in% c("02","06","15","41","53") ~ "Pacific",
    TRUE ~ NA_character_
  )
}

format_p <- function(x) {
  ifelse(is.na(x), NA_character_, ifelse(x < 0.001, "<0.001", sprintf("%.3f", x)))
}

rescale_term_label <- function(term) {
  case_when(
    term == "log_bup_per_100k" ~ "10% increase in buprenorphine claims per 100,000",
    term == "log_sud_treatment_density_per_100k" ~ "10% increase in SUD treatment facilities per 100,000",
    term == "svi_overall" ~ "0.1 increase in SVI overall",
    term == "baseline_fentanyl" ~ "1-point increase in baseline fentanyl overdose rate per 100,000",
    term == "spatial_lag_rate_difference" ~ "1-point increase in spatially lagged rate difference",
    TRUE ~ NA_character_
  )
}

rescale_multiplier <- function(term) {
  case_when(
    term %in% c("log_bup_per_100k", "log_sud_treatment_density_per_100k") ~ 0.10,
    term == "svi_overall" ~ 0.10,
    term %in% c("baseline_fentanyl", "spatial_lag_rate_difference") ~ 1,
    TRUE ~ NA_real_
  )
}

add_rescaled_linear_effects <- function(tbl) {
  tbl %>%
    mutate(
      rescaled_unit = rescale_term_label(term),
      rescale_multiplier = rescale_multiplier(term),
      rescaled_estimate = ifelse(!is.na(rescale_multiplier), estimate * rescale_multiplier, NA_real_),
      rescaled_conf.low = ifelse(!is.na(rescale_multiplier), conf.low * rescale_multiplier, NA_real_),
      rescaled_conf.high = ifelse(!is.na(rescale_multiplier), conf.high * rescale_multiplier, NA_real_),
      rescaled_outcome_unit = "Change in all-drug overdose rate per 100,000"
    )
}

add_rescaled_logit_effects <- function(tbl) {
  tbl %>%
    mutate(
      rescaled_unit = rescale_term_label(term),
      rescale_multiplier = rescale_multiplier(term),
      rescaled_log_odds = ifelse(!is.na(rescale_multiplier), log(odds_ratio) * rescale_multiplier, NA_real_),
      rescaled_odds_ratio = ifelse(!is.na(rescale_multiplier), exp(log(odds_ratio) * rescale_multiplier), NA_real_),
      rescaled_conf.low_or = ifelse(!is.na(rescale_multiplier), exp(log(conf.low_or) * rescale_multiplier), NA_real_),
      rescaled_conf.high_or = ifelse(!is.na(rescale_multiplier), exp(log(conf.high_or) * rescale_multiplier), NA_real_),
      rescaled_outcome_unit = "Odds of being a bright spot rather than a cold spot"
    )
}

tidy_clustered_lm <- function(model, cluster_vec, conf.level = 0.95) {
  vc <- sandwich::vcovCL(model, cluster = cluster_vec, type = "HC1")
  est <- coef(model)
  se <- sqrt(diag(vc))
  z <- est / se
  p <- 2 * pnorm(abs(z), lower.tail = FALSE)
  alpha <- 1 - conf.level
  crit <- qnorm(1 - alpha / 2)
  
  tibble(
    term = names(est),
    estimate = unname(est),
    std.error = unname(se),
    statistic = unname(z),
    p.value = unname(p),
    conf.low = unname(est - crit * se),
    conf.high = unname(est + crit * se)
  )
}

tidy_clustered_glm_or <- function(model, cluster_vec, conf.level = 0.95) {
  vc <- sandwich::vcovCL(model, cluster = cluster_vec, type = "HC1")
  est <- coef(model)
  se <- sqrt(diag(vc))
  z <- est / se
  p <- 2 * pnorm(abs(z), lower.tail = FALSE)
  alpha <- 1 - conf.level
  crit <- qnorm(1 - alpha / 2)
  
  tibble(
    term = names(est),
    odds_ratio = unname(exp(est)),
    std.error = unname(se),
    statistic = unname(z),
    p.value = unname(p),
    conf.low_or = unname(exp(est - crit * se)),
    conf.high_or = unname(exp(est + crit * se))
  )
}

build_county_change <- function(data, pre_years, post_years) {
  data %>%
    filter(year %in% c(pre_years, post_years)) %>%
    group_by(county_fips5) %>%
    summarise(
      pre_rate = mean(drug_overdose_rate_per_100k[year %in% pre_years], na.rm = TRUE),
      post_rate = mean(drug_overdose_rate_per_100k[year %in% post_years], na.rm = TRUE),
      rate_difference = post_rate - pre_rate,
      .groups = "drop"
    ) %>%
    mutate(
      pre_rate = ifelse(is.nan(pre_rate), NA_real_, pre_rate),
      post_rate = ifelse(is.nan(post_rate), NA_real_, post_rate),
      rate_difference = ifelse(is.nan(rate_difference), NA_real_, rate_difference)
    ) %>%
    filter(!is.na(pre_rate), !is.na(post_rate), !is.na(rate_difference))
}

build_baseline_fentanyl <- function(data, pre_years) {
  data %>%
    filter(year %in% pre_years) %>%
    group_by(county_fips5) %>%
    summarise(
      baseline_fentanyl = mean(fentanyl_overdose_rate_per_100k[year %in% pre_years], na.rm = TRUE),
      .groups = "drop"
    ) %>%
    mutate(
      baseline_fentanyl = ifelse(is.nan(baseline_fentanyl), NA_real_, baseline_fentanyl)
    )
}

run_analysis <- function(
    county_change,
    baseline_fentanyl_df,
    sdoh_selected,
    treatment_density_df,
    bup_selected,
    svi_selected,
    analysis_label,
    pre_label,
    post_label
) {
  counties_sf <- counties(cb = TRUE, year = 2022, class = "sf") %>%
    mutate(county_fips5 = paste0(STATEFP, COUNTYFP))
  
  non_contig <- c("02", "15", "60", "66", "69", "72", "78")
  
  counties_sf_conus <- counties_sf %>%
    filter(!STATEFP %in% non_contig)
  
  spatial_data <- counties_sf_conus %>%
    left_join(county_change, by = "county_fips5") %>%
    filter(!is.na(rate_difference))
  
  nb <- poly2nb(spatial_data, queen = TRUE, snap = 1e-04)
  isolated_ids <- which(card(nb) == 0)
  
  if (length(isolated_ids) > 0) {
    message("[", analysis_label, "] Dropping ", length(isolated_ids), " counties with no neighbors before Moran's I / Gi*.")
    spatial_data <- spatial_data[-isolated_ids, ]
    nb <- poly2nb(spatial_data, queen = TRUE, snap = 1e-04)
  }
  
  lw <- nb2listw(nb, style = "W", zero.policy = TRUE)
  moran_test <- moran.test(spatial_data$rate_difference, lw, zero.policy = TRUE)
  
  spatial_data$gi_star <- as.numeric(localG(spatial_data$rate_difference, lw, zero.policy = TRUE))
  spatial_data$spatial_lag_rate_difference <- as.numeric(lag.listw(lw, spatial_data$rate_difference, zero.policy = TRUE))
  
  spatial_data <- spatial_data %>%
    mutate(
      gi_cluster = case_when(
        gi_star <= -2.58 ~ "Bright spot (99%)",
        gi_star <= -1.96 ~ "Bright spot (95%)",
        gi_star >=  2.58 ~ "Cold spot (99%)",
        gi_star >=  1.96 ~ "Cold spot (95%)",
        TRUE ~ "Not significant"
      )
    )
  
  division_df <- county_change %>%
    distinct(county_fips5) %>%
    mutate(
      state_fips = substr(county_fips5, 1, 2),
      census_division = state_fips_to_division(state_fips)
    ) %>%
    select(county_fips5, state_fips, census_division)
  
  analysis_df <- spatial_data %>%
    st_drop_geometry() %>%
    select(
      county_fips5,
      gi_star,
      gi_cluster,
      spatial_lag_rate_difference,
      pre_rate,
      post_rate,
      rate_difference
    ) %>%
    left_join(baseline_fentanyl_df, by = "county_fips5") %>%
    left_join(
      treatment_density_df %>%
        select(
          county_fips5,
          sud_treatment_facilities_n,
          county_population,
          sud_treatment_density_per_100k,
          log_sud_treatment_density_per_100k
        ),
      by = "county_fips5"
    ) %>%
    left_join(
      bup_selected %>%
        select(
          county_fips5,
          county_bup_claims,
          bup_per_100k,
          log_bup_per_100k
        ),
      by = "county_fips5"
    ) %>%
    left_join(sdoh_selected, by = "county_fips5") %>%
    left_join(svi_selected, by = "county_fips5") %>%
    left_join(division_df, by = "county_fips5") %>%
    mutate(
      bright_spot = ifelse(gi_cluster %in% c("Bright spot (95%)", "Bright spot (99%)"), 1L, 0L),
      cold_spot = ifelse(gi_cluster %in% c("Cold spot (95%)", "Cold spot (99%)"), 1L, 0L),
      rural = factor(rural, levels = c(0, 1), labels = c("Urban", "Rural")),
      census_division = factor(
        census_division,
        levels = c(
          "New England",
          "Middle Atlantic",
          "East North Central",
          "West North Central",
          "South Atlantic",
          "East South Central",
          "West South Central",
          "Mountain",
          "Pacific"
        )
      ),
      census_division = relevel(census_division, ref = "New England")
    )
  
  analysis_extreme_df <- analysis_df %>%
    filter(bright_spot == 1 | cold_spot == 1) %>%
    mutate(
      bright_vs_cold = ifelse(bright_spot == 1, 1L, 0L),
      rural = factor(rural, levels = c("Urban", "Rural"))
    )
  
  missingness_analysis <- analysis_df %>%
    summarise(
      across(
        .cols = c(
          rate_difference,
          spatial_lag_rate_difference,
          baseline_fentanyl,
          log_bup_per_100k,
          log_sud_treatment_density_per_100k,
          census_division,
          rural,
          svi_overall
        ),
        .fns = ~ sum(is.na(.x))
      )
    ) %>%
    pivot_longer(everything(), names_to = "variable", values_to = "n_missing") %>%
    mutate(
      pct_missing = 100 * n_missing / nrow(analysis_df),
      analysis = analysis_label
    )
  
  missingness_extreme <- analysis_extreme_df %>%
    summarise(
      across(
        .cols = c(
          bright_vs_cold,
          baseline_fentanyl,
          log_bup_per_100k,
          log_sud_treatment_density_per_100k,
          rural,
          svi_overall
        ),
        .fns = ~ sum(is.na(.x))
      )
    ) %>%
    pivot_longer(everything(), names_to = "variable", values_to = "n_missing") %>%
    mutate(
      pct_missing = 100 * n_missing / nrow(analysis_extreme_df),
      analysis = analysis_label
    )
  
  lm_df <- analysis_df %>%
    select(
      county_fips5,
      state_fips,
      rate_difference,
      spatial_lag_rate_difference,
      baseline_fentanyl,
      log_bup_per_100k,
      log_sud_treatment_density_per_100k,
      census_division,
      rural,
      svi_overall
    ) %>%
    filter(if_all(everything(), ~ !is.na(.)))
  
  logit_df <- analysis_extreme_df %>%
    select(
      county_fips5,
      state_fips,
      bright_vs_cold,
      baseline_fentanyl,
      log_bup_per_100k,
      log_sud_treatment_density_per_100k,
      rural,
      svi_overall
    ) %>%
    filter(if_all(everything(), ~ !is.na(.)))
  
  lm_model <- lm(
    rate_difference ~ spatial_lag_rate_difference + baseline_fentanyl + log_bup_per_100k +
      log_sud_treatment_density_per_100k + census_division + rural + svi_overall,
    data = lm_df
  )
  
  logit_model <- glm(
    bright_vs_cold ~ baseline_fentanyl + log_bup_per_100k +
      log_sud_treatment_density_per_100k + rural + svi_overall,
    data = logit_df,
    family = binomial()
  )
  
  outcome_label <- paste0(
    "Rate difference in all-drug overdose rate (",
    post_label,
    " - ",
    pre_label,
    ")"
  )
  
  lm_results <- tidy_clustered_lm(lm_model, cluster_vec = lm_df$state_fips) %>%
    mutate(
      analysis = analysis_label,
      model = "Multivariable linear regression",
      outcome = outcome_label,
      pre_period = pre_label,
      post_period = post_label,
      se_type = "State-clustered (HC1)",
      p_value_display = format_p(p.value)
    ) %>%
    add_rescaled_linear_effects() %>%
    select(
      analysis,
      model,
      outcome,
      pre_period,
      post_period,
      se_type,
      term,
      estimate,
      std.error,
      statistic,
      p.value,
      p_value_display,
      conf.low,
      conf.high,
      rescaled_unit,
      rescaled_estimate,
      rescaled_conf.low,
      rescaled_conf.high,
      rescaled_outcome_unit
    )
  
  lm_fit <- glance(lm_model) %>%
    mutate(
      analysis = analysis_label,
      model = "Multivariable linear regression",
      outcome = outcome_label,
      pre_period = pre_label,
      post_period = post_label,
      se_type = "State-clustered (HC1)",
      n = nobs(lm_model),
      n_state_clusters = n_distinct(lm_df$state_fips)
    ) %>%
    select(
      analysis,
      model,
      outcome,
      pre_period,
      post_period,
      se_type,
      n,
      n_state_clusters,
      r.squared,
      adj.r.squared,
      sigma,
      statistic,
      p.value,
      AIC,
      BIC
    )
  
  logit_results <- tidy_clustered_glm_or(logit_model, cluster_vec = logit_df$state_fips) %>%
    mutate(
      analysis = analysis_label,
      model = "Multivariable logistic regression",
      outcome = "Bright spot vs cold spot",
      pre_period = pre_label,
      post_period = post_label,
      se_type = "State-clustered (HC1)",
      p_value_display = format_p(p.value)
    ) %>%
    add_rescaled_logit_effects() %>%
    select(
      analysis,
      model,
      outcome,
      pre_period,
      post_period,
      se_type,
      term,
      odds_ratio,
      std.error,
      statistic,
      p.value,
      p_value_display,
      conf.low_or,
      conf.high_or,
      rescaled_unit,
      rescaled_odds_ratio,
      rescaled_conf.low_or,
      rescaled_conf.high_or,
      rescaled_outcome_unit
    )
  
  logit_fit <- glance(logit_model) %>%
    mutate(
      analysis = analysis_label,
      model = "Multivariable logistic regression",
      outcome = "Bright spot vs cold spot",
      pre_period = pre_label,
      post_period = post_label,
      se_type = "State-clustered (HC1)",
      n = nobs(logit_model),
      n_state_clusters = n_distinct(logit_df$state_fips)
    ) %>%
    select(
      analysis,
      model,
      outcome,
      pre_period,
      post_period,
      se_type,
      n,
      n_state_clusters,
      null.deviance,
      df.null,
      logLik,
      AIC,
      BIC,
      deviance,
      df.residual
    )
  
  cluster_summary <- analysis_df %>%
    mutate(
      cluster_group = case_when(
        bright_spot == 1 ~ "Bright spot",
        cold_spot == 1 ~ "Cold spot",
        TRUE ~ "Not significant"
      )
    ) %>%
    group_by(cluster_group) %>%
    summarise(
      n_counties = n(),
      mean_pre_rate = mean(pre_rate, na.rm = TRUE),
      mean_post_rate = mean(post_rate, na.rm = TRUE),
      mean_rate_difference = mean(rate_difference, na.rm = TRUE),
      mean_spatial_lag_rate_difference = mean(spatial_lag_rate_difference, na.rm = TRUE),
      mean_baseline_fentanyl = mean(baseline_fentanyl, na.rm = TRUE),
      mean_bup_per_100k = mean(bup_per_100k, na.rm = TRUE),
      mean_log_bup_per_100k = mean(log_bup_per_100k, na.rm = TRUE),
      mean_sud_treatment_density_per_100k = mean(sud_treatment_density_per_100k, na.rm = TRUE),
      mean_log_sud_treatment_density_per_100k = mean(log_sud_treatment_density_per_100k, na.rm = TRUE),
      mean_svi_overall = mean(svi_overall, na.rm = TRUE),
      pct_rural = 100 * mean(rural == "Rural", na.rm = TRUE),
      .groups = "drop"
    ) %>%
    mutate(
      analysis = analysis_label,
      pre_period = pre_label,
      post_period = post_label,
      .before = 1
    )
  
  division_summary <- analysis_df %>%
    count(census_division, sort = TRUE, name = "n_counties") %>%
    mutate(
      analysis = analysis_label,
      pre_period = pre_label,
      post_period = post_label,
      .before = 1
    )
  
  state_cluster_summary <- analysis_df %>%
    distinct(state_fips) %>%
    summarise(n_state_clusters = n()) %>%
    mutate(
      analysis = analysis_label,
      pre_period = pre_label,
      post_period = post_label,
      .before = 1
    )
  
  moran_summary <- tibble(
    analysis = analysis_label,
    pre_period = pre_label,
    post_period = post_label,
    moran_I = unname(moran_test$estimate[["Moran I statistic"]]),
    expected_I = unname(moran_test$estimate[["Expectation"]]),
    variance_I = unname(moran_test$estimate[["Variance"]]),
    p_value = moran_test$p.value
  )
  
  list(
    county_change = county_change,
    baseline_fentanyl_df = baseline_fentanyl_df,
    analysis_df = analysis_df,
    analysis_extreme_df = analysis_extreme_df,
    missingness_analysis = missingness_analysis,
    missingness_extreme = missingness_extreme,
    lm_df = lm_df,
    logit_df = logit_df,
    lm_results = lm_results,
    lm_fit = lm_fit,
    logit_results = logit_results,
    logit_fit = logit_fit,
    cluster_summary = cluster_summary,
    division_summary = division_summary,
    state_cluster_summary = state_cluster_summary,
    moran_summary = moran_summary
  )
}

# =========================
# 4. Load overdose panel
# =========================
df <- read_excel(overdose_path) %>%
  standardize_county_fips() %>%
  mutate(
    year = as.numeric(year),
    drug_overdose_rate_per_100k = as.numeric(drug_overdose_rate_per_100k),
    fentanyl_overdose_rate_per_100k = as.numeric(fentanyl_overdose_rate_per_100k)
  )

sdoh <- read_csv(sdoh_path, show_col_types = FALSE) %>%
  standardize_county_fips()

if (!"AHRF_USDA_RUCC_2023" %in% names(sdoh)) {
  stop("Column 'AHRF_USDA_RUCC_2023' not found in SDOH_2023.csv")
}
if (!"ACS_TOT_POP_WT" %in% names(sdoh)) {
  stop("Column 'ACS_TOT_POP_WT' not found in SDOH_2023.csv")
}

sdoh_selected <- sdoh %>%
  mutate(
    AHRF_USDA_RUCC_2023 = as.numeric(AHRF_USDA_RUCC_2023),
    ACS_TOT_POP_WT = as.numeric(ACS_TOT_POP_WT),
    rural = case_when(
      AHRF_USDA_RUCC_2023 %in% c(5, 6) ~ 1L,
      AHRF_USDA_RUCC_2023 %in% c(1, 2, 3, 4) ~ 0L,
      TRUE ~ NA_integer_
    )
  ) %>%
  select(county_fips5, rural, ACS_TOT_POP_WT)

treatment_raw <- read_excel(treatment_path) %>%
  standardize_county_fips()

if (!"unique_id" %in% names(treatment_raw)) {
  stop("Column 'unique_id' not found in merged_PE_SAMHSA_SUD_SDOH_withdates_withoverdose.xlsx")
}
if (!"sa" %in% names(treatment_raw)) {
  stop("Column 'sa' not found in merged_PE_SAMHSA_SUD_SDOH_withdates_withoverdose.xlsx")
}

treatment_counts_df <- treatment_raw %>%
  mutate(sa = as.numeric(sa)) %>%
  group_by(county_fips5) %>%
  summarise(
    sud_treatment_facilities_n = n_distinct(unique_id[sa == 1 & !is.na(unique_id)]),
    .groups = "drop"
  )

treatment_density_df <- treatment_counts_df %>%
  left_join(
    sdoh_selected %>% select(county_fips5, ACS_TOT_POP_WT),
    by = "county_fips5"
  ) %>%
  mutate(
    county_population = ACS_TOT_POP_WT,
    sud_treatment_density_per_100k = ifelse(
      !is.na(county_population) & county_population > 0,
      sud_treatment_facilities_n / county_population * 100000,
      NA_real_
    ),
    log_sud_treatment_density_per_100k = log1p(sud_treatment_density_per_100k)
  ) %>%
  select(
    county_fips5,
    sud_treatment_facilities_n,
    county_population,
    sud_treatment_density_per_100k,
    log_sud_treatment_density_per_100k
  )

bup_raw <- read_sas(bup_path) %>%
  mutate(
    year = as.numeric(substr(quarter, 1, 4)),
    county_fips5 = str_pad(as.character(as.integer(cnty)), width = 5, side = "left", pad = "0"),
    bup_claims = as.numeric(bup_claims)
  )

bup_selected <- bup_raw %>%
  filter(year == 2022, !is.na(county_fips5), !is.na(bup_claims)) %>%
  group_by(county_fips5) %>%
  summarise(
    county_bup_claims = sum(bup_claims, na.rm = TRUE),
    .groups = "drop"
  ) %>%
  left_join(
    sdoh_selected %>% select(county_fips5, ACS_TOT_POP_WT),
    by = "county_fips5"
  ) %>%
  mutate(
    county_population = ACS_TOT_POP_WT,
    bup_per_100k = ifelse(
      !is.na(county_population) & county_population > 0,
      county_bup_claims / county_population * 100000,
      NA_real_
    ),
    log_bup_per_100k = log1p(bup_per_100k)
  ) %>%
  select(
    county_fips5,
    county_bup_claims,
    bup_per_100k,
    log_bup_per_100k
  )

svi <- read_csv(svi_path, show_col_types = FALSE) %>%
  standardize_county_fips()

if (!"RPL_THEMES" %in% names(svi)) {
  stop("Column 'RPL_THEMES' not found in SVI_2022_US_county.csv")
}

svi_selected <- svi %>%
  transmute(
    county_fips5,
    svi_overall = as.numeric(RPL_THEMES)
  )

main_pre_years <- c(2021, 2022)
main_post_years <- c(2023, 2024)

main_county_change <- build_county_change(df, pre_years = main_pre_years, post_years = main_post_years)
main_baseline_fentanyl_df <- build_baseline_fentanyl(df, pre_years = main_pre_years)

main_results <- run_analysis(
  county_change = main_county_change,
  baseline_fentanyl_df = main_baseline_fentanyl_df,
  sdoh_selected = sdoh_selected,
  treatment_density_df = treatment_density_df,
  bup_selected = bup_selected,
  svi_selected = svi_selected,
  analysis_label = "Main analysis",
  pre_label = "2021-2022",
  post_label = "2023-2024"
)

# Sensitivity analysis
sens_pre_years <- 2022
sens_post_years <- 2024

sens_county_change <- build_county_change(df, pre_years = sens_pre_years, post_years = sens_post_years)
sens_baseline_fentanyl_df <- build_baseline_fentanyl(df, pre_years = sens_pre_years)

sens_results <- run_analysis(
  county_change = sens_county_change,
  baseline_fentanyl_df = sens_baseline_fentanyl_df,
  sdoh_selected = sdoh_selected,
  treatment_density_df = treatment_density_df,
  bup_selected = bup_selected,
  svi_selected = svi_selected,
  analysis_label = "Sensitivity analysis",
  pre_label = "2022",
  post_label = "2024"
)

moran_summary_all <- bind_rows(
  main_results$moran_summary,
  sens_results$moran_summary
)

state_cluster_summary_all <- bind_rows(
  main_results$state_cluster_summary,
  sens_results$state_cluster_summary
)

lm_results_all <- bind_rows(
  main_results$lm_results,
  sens_results$lm_results
)

lm_fit_all <- bind_rows(
  main_results$lm_fit,
  sens_results$lm_fit
)

logit_results_all <- bind_rows(
  main_results$logit_results,
  sens_results$logit_results
)

logit_fit_all <- bind_rows(
  main_results$logit_fit,
  sens_results$logit_fit
)

cluster_summary_all <- bind_rows(
  main_results$cluster_summary,
  sens_results$cluster_summary
)

division_summary_all <- bind_rows(
  main_results$division_summary,
  sens_results$division_summary
)

missingness_analysis_all <- bind_rows(
  main_results$missingness_analysis,
  sens_results$missingness_analysis
)

missingness_extreme_all <- bind_rows(
  main_results$missingness_extreme,
  sens_results$missingness_extreme
)

analysis_dataset_all <- bind_rows(
  main_results$analysis_df %>% mutate(analysis = "Main analysis", pre_period = "2021-2022", post_period = "2023-2024", .before = 1),
  sens_results$analysis_df %>% mutate(analysis = "Sensitivity analysis", pre_period = "2022", post_period = "2024", .before = 1)
)

analysis_extreme_dataset_all <- bind_rows(
  main_results$analysis_extreme_df %>% mutate(analysis = "Main analysis", pre_period = "2021-2022", post_period = "2023-2024", .before = 1),
  sens_results$analysis_extreme_df %>% mutate(analysis = "Sensitivity analysis", pre_period = "2022", post_period = "2024", .before = 1)
)

county_change_all <- bind_rows(
  main_results$county_change %>% mutate(analysis = "Main analysis", pre_period = "2021-2022", post_period = "2023-2024", .before = 1),
  sens_results$county_change %>% mutate(analysis = "Sensitivity analysis", pre_period = "2022", post_period = "2024", .before = 1)
)

baseline_fentanyl_all <- bind_rows(
  main_results$baseline_fentanyl_df %>% mutate(analysis = "Main analysis", baseline_period = "2021-2022", .before = 1),
  sens_results$baseline_fentanyl_df %>% mutate(analysis = "Sensitivity analysis", baseline_period = "2022", .before = 1)
)

bup_covariate_all <- bup_selected %>%
  mutate(analysis = "Shared baseline covariate", .before = 1)

sud_covariate_all <- treatment_density_df %>%
  mutate(analysis = "Shared baseline covariate", .before = 1)

wb <- createWorkbook()

addWorksheet(wb, "moran_summary")
writeData(wb, "moran_summary", moran_summary_all)

addWorksheet(wb, "linear_regression_results")
writeData(wb, "linear_regression_results", lm_results_all)

addWorksheet(wb, "linear_model_fit")
writeData(wb, "linear_model_fit", lm_fit_all)

addWorksheet(wb, "logistic_regression_results")
writeData(wb, "logistic_regression_results", logit_results_all)

addWorksheet(wb, "logistic_model_fit")
writeData(wb, "logistic_model_fit", logit_fit_all)

addWorksheet(wb, "cluster_summary")
writeData(wb, "cluster_summary", cluster_summary_all)

addWorksheet(wb, "division_summary")
writeData(wb, "division_summary", division_summary_all)

addWorksheet(wb, "state_cluster_summary")
writeData(wb, "state_cluster_summary", state_cluster_summary_all)

addWorksheet(wb, "missingness_analysis")
writeData(wb, "missingness_analysis", missingness_analysis_all)

addWorksheet(wb, "missingness_extreme")
writeData(wb, "missingness_extreme", missingness_extreme_all)

addWorksheet(wb, "county_change")
writeData(wb, "county_change", county_change_all)

addWorksheet(wb, "baseline_fentanyl")
writeData(wb, "baseline_fentanyl", baseline_fentanyl_all)

addWorksheet(wb, "bup_covariate")
writeData(wb, "bup_covariate", bup_covariate_all)

addWorksheet(wb, "sud_covariate")
writeData(wb, "sud_covariate", sud_covariate_all)

addWorksheet(wb, "analysis_dataset")
writeData(wb, "analysis_dataset", analysis_dataset_all)

addWorksheet(wb, "analysis_extreme_dataset")
writeData(wb, "analysis_extreme_dataset", analysis_extreme_dataset_all)

header_style <- createStyle(
  textDecoration = "bold",
  halign = "center",
  border = "Bottom"
)

sheet_data_list <- list(
  moran_summary = moran_summary_all,
  linear_regression_results = lm_results_all,
  linear_model_fit = lm_fit_all,
  logistic_regression_results = logit_results_all,
  logistic_model_fit = logit_fit_all,
  cluster_summary = cluster_summary_all,
  division_summary = division_summary_all,
  state_cluster_summary = state_cluster_summary_all,
  missingness_analysis = missingness_analysis_all,
  missingness_extreme = missingness_extreme_all,
  county_change = county_change_all,
  baseline_fentanyl = baseline_fentanyl_all,
  bup_covariate = bup_covariate_all,
  sud_covariate = sud_covariate_all,
  analysis_dataset = analysis_dataset_all,
  analysis_extreme_dataset = analysis_extreme_dataset_all
)

for (sheet in names(sheet_data_list)) {
  dat <- sheet_data_list[[sheet]]
  addStyle(
    wb,
    sheet = sheet,
    style = header_style,
    rows = 1,
    cols = seq_len(ncol(dat)),
    gridExpand = TRUE
  )
  setColWidths(wb, sheet = sheet, cols = seq_len(ncol(dat)), widths = "auto")
  freezePane(wb, sheet = sheet, firstRow = TRUE)
}

saveWorkbook(wb, out_path, overwrite = TRUE)
