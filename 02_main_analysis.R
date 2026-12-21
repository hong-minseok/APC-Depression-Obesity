library(survey)
library(splines)
options(survey.lonely.psu = "adjust", survey.adjust.domain.lonely = TRUE)

analysis_design <- function(data) {
  design <- svydesign(ids = ~psu, strata = ~stratum, weights = ~weight,
                      data = data[data$design_valid, ])
  design <- subset(design, age >= 20 & age <= 59 & !is.na(sex) &
                   !is.na(phq9) & !is.na(bmi_category))
  update(design,
    outcome = bmi_category,
    phq5 = phq9 / 5,
    sex_centered = sex - 1.5,
    cohort = year - age,
    age10 = (age - 40) / 10,
    period10 = (year - 2019) / 10,
    cohort10 = period10 - age10,
    survey_year = factor(year),
    baseline_age = ns(age, knots = c(30, 40, 50), Boundary.knots = c(20, 60)),
    sex_age = ns(age, knots = c(33, 46), Boundary.knots = c(20, 60)))
}

baseline <- outcome ~ baseline_age * survey_year + sex_centered +
  sex_centered:(sex_age + survey_year) + phq5 + phq5:sex_centered

age_term <- "phq5:age10"
period_term <- "phq5:period10"
cohort_term <- "phq5:cohort10"
apc_terms <- c(age_term, period_term)

model_formula <- function(terms) {
  update(baseline, reformulate(c(".", terms), response = "."))
}

logistic_fit <- function(formula, design) {
  fit <- svyglm(formula, design, family = quasibinomial(),
                control = glm.control(epsilon = 1e-10, maxit = 60))
  stopifnot(fit$converged, !anyNA(coef(fit)))
  list(coefficients = coef(fit), covariance = vcov(fit), df = fit$df.residual)
}

# AIC of Lumley & Scott (2015). Match the inverse Hessian to the mean-one weights
# used for the deviance. Only slopes contribute to the effective parameter count.
ordinal_fit <- function(formula, design) {
  fit <- svyolr(formula, design, control = list(maxit = 1000, reltol = 1e-13))
  stopifnot(isTRUE(fit$convergence == 0))
  slopes <- names(fit$coefficients)
  covariance <- fit$var[slopes, slopes]
  model_cov <- solve(fit$Hessian)[slopes, slopes] * mean(weights(fit$survey.design))
  effective_parameters <- sum(diag(solve(model_cov, covariance)))
  list(coefficients = fit$coefficients, covariance = covariance, df = fit$df.residual,
       AIC = fit$deviance + 2 * effective_parameters)
}

fit_model <- function(design, terms) {
  fit <- if (is.ordered(design$variables$outcome)) ordinal_fit else logistic_fit
  fit(model_formula(terms), design)
}

# Remove the constant and linear trends over equally weighted integer years.
curvature_basis <- function(x, knots, boundaries) {
  spline <- function(x) cbind(1, ns(x, knots = knots, Boundary.knots = boundaries))
  grid <- seq(boundaries[1], boundaries[2])
  linear <- cbind(1, grid - mean(grid))
  spline(x) %*% MASS::Null(crossprod(spline(grid), linear))
}

select_model <- function(design) {
  boundaries <- list(age = c(20, 60), period = c(2014, 2024), cohort = c(1955, 2004))
  axes <- c(age = "age", period = "year", cohort = "cohort")
  for (axis in names(axes)) {
    x <- design$variables[[axes[[axis]]]]
    for (k in 1:3) {
      # Use unweighted quantiles of the primary analysis sample.
      knots <- round(quantile(x, seq_len(k) / (k + 1), names = FALSE))
      basis <- curvature_basis(x, knots, boundaries[[axis]])
      design$variables[[paste0(axis, k)]] <- basis
    }
  }

  grid <- expand.grid(age = 0:3, period = 0:3, cohort = 0:3)
  grid$AIC <- apply(grid, 1, function(counts) {
    curve <- function(axis) {
      if (counts[axis] > 0) paste0("phq5:", axis, counts[axis])
    }
    terms <- c(age_term, curve("age"), period_term, curve("period"), curve("cohort"))
    fit_model(design, terms)$AIC
  })
  grid$time_terms <- 2 + grid$age + grid$period + grid$cohort
  grid$delta_AIC <- grid$AIC - min(grid$AIC)
  eligible <- subset(grid, delta_AIC <= 2)
  selected <- eligible[order(eligible$time_terms, eligible$AIC)[1], ]
  list(comparison = grid, selected = selected)
}

wald <- function(fit, terms, contrast = diag(length(terms))) {
  beta <- contrast %*% fit$coefficients[terms]
  covariance <- contrast %*% fit$covariance[terms, terms, drop = FALSE] %*% t(contrast)
  df <- length(beta)
  statistic <- drop(crossprod(beta, solve(covariance, beta))) / df
  c(F = statistic, df1 = df, df2 = fit$df, p = pf(statistic, df, fit$df, lower.tail = FALSE))
}

ratio <- function(fit, terms, contrast = rep(1, length(terms))) {
  estimate <- sum(contrast * fit$coefficients[terms])
  covariance <- fit$covariance[terms, terms, drop = FALSE]
  se <- sqrt(drop(contrast %*% covariance %*% contrast))
  margin <- qt(0.975, fit$df) * se
  exp(c(ratio = estimate, lower = estimate - margin, upper = estimate + margin))
}

# With C = P - A, a*A + p*P + c*C = (a - c)*A + (p + c)*P.
# At p = 0, a is the sum of the fitted slopes and c is the period slope.
# Fixing p at the period-only estimate subtracts p from both log effects.
apc_effects <- function(apc, period_only, effect = ratio) {
  effects <- rbind(age = effect(apc, apc_terms), cohort = effect(apc, period_term))
  trend <- effect(period_only, period_term)
  list(without_period_trend = effects, period_trend = trend,
       with_period_trend = effects / trend[["ratio"]])
}

# Each row tests the restrictions that the named reduced model imposes on APC.
compare_apc <- function(apc) {
  rbind(None = wald(apc, apc_terms),
        Age = wald(apc, period_term),
        Period = wald(apc, age_term),
        Cohort = wald(apc, apc_terms, rbind(c(1, 1))))
}

time_models <- function(design) {
  terms <- list(None = character(), Age = age_term, Period = period_term,
                Cohort = cohort_term, APC = apc_terms)
  fits <- lapply(terms, fit_model, design = design)
  aic <- sapply(fits, function(fit) fit$AIC)
  vs_apc <- compare_apc(fits$APC)
  vs_none <- rbind(Age = wald(fits$Age, age_term),
                   Period = wald(fits$Period, period_term),
                   Cohort = wald(fits$Cohort, cohort_term),
                   APC = vs_apc["None", ])
  single_axis <- rbind(Age = ratio(fits$Age, age_term),
                       Period = ratio(fits$Period, period_term),
                       Cohort = ratio(fits$Cohort, cohort_term))
  list(n = nrow(design$variables), models = fits, delta_AIC = aic - min(aic),
       vs_none = vs_none, vs_apc = vs_apc, single_axis = single_axis,
       reference = ratio(fits$APC, "phq5"), within_survey = ratio(fits$APC, age_term),
       effects = apc_effects(fits$APC, fits$Period))
}

period_deviations <- function(design) {
  fit <- fit_model(design, c(age_term, "phq5:survey_year"))
  years <- sort(unique(design$variables$year))
  terms <- paste0("survey_year", years[-1], ":phq5")
  # Test all components beyond a straight line, with the first survey as reference.
  nonlinear <- poly(years, length(years) - 1)[-1, -1]
  wald(fit, terms, t(nonlinear))
}

proportional_odds <- function(data) {
  # Stack thresholds within each original PSU to retain covariance across logits.
  stacked <- do.call(rbind, lapply(c(23, 25, 30), function(cutoff) {
    transform(data, threshold = cutoff, above = as.integer(bmi >= cutoff))
  }))
  design <- analysis_design(stacked)
  x <- model.matrix(model_formula(apc_terms), design$variables)[, -1]
  design <- update(design, slopes = x, change25 = x * (threshold == 25),
                   change30 = x * (threshold == 30))
  fit <- logistic_fit(above ~ factor(threshold) + slopes + change25 + change30, design)
  differences <- function(terms) c(paste0("change25", terms), paste0("change30", terms))
  rbind(all_slopes = wald(fit, differences(colnames(x))),
        time_terms = wald(fit, differences(apc_terms)))
}

sex_comparison <- function(design) {
  with_sex <- function(terms) c(terms, paste0("sex_centered:", terms))
  apc <- fit_model(design, with_sex(apc_terms))
  period <- fit_model(design, with_sex(period_term))
  # sex_centered is -0.5 in men and 0.5 in women, so men minus women cancels the main slopes.
  by_sex <- function(main, interaction) apc_effects(apc, period, function(fit, terms) {
    ratio(fit, with_sex(terms), rep(c(main, interaction), each = length(terms)))
  })
  list(n = table(design$variables$sex),
       men = by_sex(1, -0.5),
       women = by_sex(1, 0.5),
       men_to_women = by_sex(0, -1),
       test = wald(apc, paste0("sex_centered:", apc_terms)))
}

if (sys.nframe() == 0L) {
  arguments <- commandArgs(trailingOnly = TRUE)
  data <- readRDS(arguments[1])
  design <- analysis_design(data)
  selection <- select_model(design)
  stopifnot(selection$selected$time_terms == 2)
  results <- list(
    model_selection = selection,
    time_models = time_models(design),
    period_deviations = period_deviations(design),
    proportional_odds = proportional_odds(data),
    sex_comparison = sex_comparison(design))
  dir.create(arguments[2], recursive = TRUE, showWarnings = FALSE)
  saveRDS(results, file.path(arguments[2], "main_analysis.rds"))
}
