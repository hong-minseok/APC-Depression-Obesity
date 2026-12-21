source("02_main_analysis.R")

sensitivity <- function(design, covariates = character()) {
  apc <- fit_model(design, c(apc_terms, covariates))
  period <- fit_model(design, c(period_term, covariates))
  list(n = nrow(design$variables), effects = apc_effects(apc, period),
       vs_apc = compare_apc(apc))
}

arguments <- commandArgs(trailingOnly = TRUE)
design <- analysis_design(readRDS(arguments[1]))
results <- list()

results$without_appetite <- sensitivity(update(design, phq5 = phq_without_appetite / 5))
results$binary_obesity <- sensitivity(update(design, outcome = as.integer(bmi >= 25)))
results$without_underweight <- sensitivity(subset(design, bmi >= 18.5))

waves <- sort(unique(design$variables$year))
results$one_survey_omitted <- setNames(lapply(waves, function(wave) {
  remaining <- subset(design, year != wave)
  sensitivity(update(remaining, survey_year = factor(year)))
}), waves)

socioeconomic <- c("education", "income_quartile", "marital_status", "employment")
adjustments <- list(
  complete_cases = character(),
  socioeconomic = socioeconomic,
  health_behaviors = c(socioeconomic, "physical_activity", "smoking", "weekly_hed"))
complete <- subset(design, complete.cases(design$variables[adjustments$health_behaviors]))
results$covariate_adjustment <- lapply(adjustments, sensitivity, design = complete)

dir.create(arguments[2], recursive = TRUE, showWarnings = FALSE)
saveRDS(results, file.path(arguments[2], "sensitivity_analysis.rds"))
