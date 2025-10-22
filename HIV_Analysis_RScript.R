# ~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
# COMPLETE ANALYSIS SCRIPT: HIV TRENDS IN THE PHILIPPINES
# Purpose: Reproduces the ITS and Granger Causality analyses.
# Instructions:
# 1. Make sure you have the required packages installed:
#    install.packages(c("tidyverse", "lubridate", "readxl", "nlme", "vars", "tseries", "broom.mixed"))
# 2. Place the 'HIV_Analysis_Data.RData' file in your R working directory.
# 3. Run this entire script.
# ~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

# 1. LOAD LIBRARIES
# --------------------------------------------------
library(tidyverse)
library(lubridate)
library(nlme)
library(vars)
library(tseries)
library(broom.mixed) # Essential for tidying GLS models

# 2. DEFINE KEY PARAMETERS
# --------------------------------------------------
# --- Final DOH Intervention Dates ---
doh_intervention_dates <- as.Date(c(
  "2022-12-12",  # Represents the 2022 Policy & Planning Launch
  "2023-10-31",  # Shifting focus: strengthening HIV prevention interventions (Policy Brief)
  "2024-05-19",  # PUT PEOPLE FIRST: Kandila ng Pagkalinga, Liwanag ng Pag-asa
  "2024-12-01"   # Represents the major 2024 push for World AIDS Day
))

# --- Significance Level ---
significance_level <- 0.05

# 3. LOAD PRE-PROCESSED DATA
# --------------------------------------------------
# This loads the 'term_monthly_average' and 'hiv_cases' data frames.
load("HIV_Analysis_Data.RData")
cat("✅ Pre-processed data loaded successfully.\n")

# 4. DEFINE HELPER FUNCTION & MODEL FORMULA FOR ITS
# --------------------------------------------------
# --- Helper Function to Prepare ITS Variables ---
prepare_its_data <- function(df, intervention_dates) {
  df <- df %>% mutate(time = 1:n())
  for (i in seq_along(intervention_dates)) {
    date <- intervention_dates[i]
    df <- df %>%
      mutate(
        !!paste0("intervention_", i) := if_else(Date >= date, 1, 0),
        !!paste0("time_after_", i) := cumsum(!!sym(paste0("intervention_", i)))
      )
  }
  return(df)
}

# --- Dynamically Build the ITS Formula ---
int_terms <- paste0("intervention_", seq_along(doh_intervention_dates))
time_after_terms <- paste0("time_after_", seq_along(doh_intervention_dates))
all_intervention_vars <- c(int_terms, time_after_terms)
its_formula <- as.formula(paste("Value ~ time +", paste(all_intervention_vars, collapse = " + ")))

# 5. RUN ITS ANALYSIS FOR RQ1 (GOOGLE TRENDS)
# --------------------------------------------------
# This section runs the ITS model on each search term individually.
all_term_results <- term_monthly_average %>%
  rename(Value = Avg_Interest) %>%
  group_by(Category, Term_Clean) %>%
  nest() %>%
  mutate(
    data = map(data, ~prepare_its_data(., doh_intervention_dates)),
    model = map(data, ~tryCatch({
      gls(its_formula, data = ., correlation = corARMA(p=1, q=0), method="ML")
    }, error = function(e) { NULL })), # Handle terms with insufficient data
    results = map(model, function(m) { if (!is.null(m)) tidy(m) else tibble() })
  ) %>%
  unnest(results)

# --- Create the Full Results Table for RQ1 ---
coefficient_table_gtrends <- all_term_results %>%
  dplyr::select(Category, Term_Clean, effect = term, estimate, std.error, statistic, p.value) %>%
  arrange(Category, Term_Clean, effect)

cat("\n--- [RQ1] Full Coefficient Table for Google Trends ---\n")
print(coefficient_table_gtrends)

# 6. RUN ITS ANALYSIS FOR RQ2 (HIV CASES)
# --------------------------------------------------
# This section runs the ITS model on the aggregate new HIV cases data.
its_hiv_cases_data <- prepare_its_data(hiv_cases, doh_intervention_dates) %>%
  rename(Value = New_Cases)

its_model_hiv <- tryCatch({
  gls(
    its_formula,
    data = its_hiv_cases_data,
    correlation = corARMA(p = 1, q = 0),
    method = "ML"
  )
}, error = function(e) {
  cat("ERROR running ITS model on HIV cases:", conditionMessage(e), "\n")
  return(NULL)
})

if (!is.null(its_model_hiv)) {
  coefficient_table_hiv <- tidy(its_model_hiv)
  cat("\n--- [RQ2] ITS Results for Impact on New HIV Cases ---\n")
  print(coefficient_table_hiv)
} else {
  cat("\n--- [RQ2] ITS Model for HIV Cases failed to run. ---\n")
  coefficient_table_hiv <- tibble()
}

# 7. RUN GRANGER CAUSALITY ANALYSIS FOR RQ3
# --------------------------------------------------
# --- Part A: Find and Output the Time Lag (from Broad Detection Index) ---
detection_index_broad <- term_monthly_average %>%
  filter(Category == "detection index") %>%
  group_by(Date) %>%
  summarise(Google_Trends = mean(Avg_Interest, na.rm = TRUE))
ccf_data <- detection_index_broad %>%
  inner_join(hiv_cases, by = "Date")
ccf_result_object <- ccf(ccf_data$Google_Trends, ccf_data$New_Cases, lag.max = 12, plot = TRUE, main="CCF Plot: Detection Index vs New Cases")
best_lag_info <- tibble(
  lag = as.vector(ccf_result_object$lag),
  correlation = as.vector(ccf_result_object$acf)
) %>%
  filter(lag > 0) %>%
  slice_max(order_by = abs(correlation), n = 1)

cat("\n--- [RQ3] Nature of the Time-Lagged Relationship (from CCF) ---\n")
print(best_lag_info)

# --- Part B: Automated Granger Test for All Broad Category Indices ---
all_categories <- unique(term_monthly_average$Category)
broad_index_results <- map_dfr(all_categories, function(current_category) {
  broad_index <- term_monthly_average %>%
    filter(Category == current_category) %>%
    group_by(Date) %>%
    summarise(Google_Trends = mean(Avg_Interest, na.rm = TRUE))
  var_data <- broad_index %>%
    inner_join(hiv_cases, by = "Date") %>%
    dplyr::select(-Date) # Ensure dplyr::select if needed
  granger_p_value <- tryCatch({
    if (adf.test(var_data$Google_Trends)$p.value > 0.05 | adf.test(var_data$New_Cases)$p.value > 0.05) { return(NA_real_) }
    lag_selection <- VARselect(var_data, lag.max = 6, type = "const")
    optimal_lags <- lag_selection$selection["AIC(n)"]
    if (optimal_lags == 0) return(NA_real_)
    var_model <- VAR(var_data, p = optimal_lags, type = "const")
    granger_test <- causality(var_model, cause = "Google_Trends")
    granger_test$Granger$p.value
  }, error = function(e) { return(NA_real_) })
  tibble(Category = current_category, granger_p_value = granger_p_value)
})

cat("\n--- [RQ3] Granger Test Results for Each Broad Category Index ---\n")
print(broad_index_results)

# --- Part C: Automated Scanner for Each Individual Term ---
run_granger_test <- function(data) {
  tryCatch({
    colnames(data) <- c("Term_Interest", "New_Cases")
    if (adf.test(data$Term_Interest)$p.value > 0.05 | adf.test(data$New_Cases)$p.value > 0.05) { return(NA_real_) }
    lag_selection <- VARselect(data, lag.max = 6, type = "const")
    optimal_lags <- lag_selection$selection["AIC(n)"]
    if (optimal_lags == 0) return(NA_real_)
    var_model <- VAR(data, p = optimal_lags, type = "const")
    granger_test <- causality(var_model, cause = "Term_Interest")
    return(granger_test$Granger$p.value)
  }, error = function(e) { return(NA_real_) })
}

all_term_granger_results <- term_monthly_average %>%
  inner_join(hiv_cases, by = "Date") %>%
  dplyr::select(Category, Term_Clean, Avg_Interest, New_Cases) %>% # Ensure dplyr::select if needed
  group_by(Category, Term_Clean) %>%
  nest(data = c(Avg_Interest, New_Cases)) %>%
  mutate(granger_p_value = map_dbl(data, run_granger_test))

significant_predictors <- all_term_granger_results %>%
  ungroup() %>%
  dplyr::select(Category, Term_Clean, granger_p_value) %>% # Ensure dplyr::select if needed
  filter(!is.na(granger_p_value)) %>%
  filter(granger_p_value < significance_level) %>%
  arrange(granger_p_value)

cat("\n--- [RQ3] Statistically Significant Predictive Terms (Term-by-Term) ---\n")
print(significant_predictors)

cat("\n✅ Complete Analysis Script Finished.\n")