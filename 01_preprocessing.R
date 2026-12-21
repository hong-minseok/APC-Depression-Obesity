library(haven)

valid_response <- function(x, values) {
  ifelse(x %in% values, as.numeric(x), NA_real_)
}

read_wave <- function(year, raw_directory) {
  file <- file.path(raw_directory, year, sprintf("hn%02d_all.sas7bdat", year %% 100))
  fields <- c("age", "sex", "wt_itvex", "kstrata", "psu",
              paste0("BP_PHQ_", 1:9), "BD1", "BD1_11", "BD2_1", "BD2_31", "BD2_32",
              "edu", "ho_incm", "marri_2", "EC1_1", "BS3_1",
              "pa_aerobic", "HE_BMI", "HE_prg")
  raw <- read_sas(file, col_select = tidyselect::all_of(fields), encoding = "CP949")
  sex <- valid_response(raw$sex, 1:2)
  phq_items <- sapply(raw[paste0("BP_PHQ_", 1:9)], valid_response, values = 0:3)
  phq9 <- rowSums(phq_items)
  bmi <- ifelse(raw$HE_prg %in% 1, NA_real_, as.numeric(raw$HE_BMI))

  lifetime_drinking <- valid_response(raw$BD1, 1:2)
  drinking_frequency <- valid_response(raw$BD1_11, 1:6)
  drinking_quantity <- valid_response(raw$BD2_1, 1:5)
  heavy_drinking_frequency <- valid_response(ifelse(sex == 1, raw$BD2_31, raw$BD2_32), 1:5)
  abstainer <- lifetime_drinking %in% 1 | drinking_frequency %in% 1
  weekly_hed <- as.integer(heavy_drinking_frequency >= 4)  # Weekly or more often
  inconsistent_skip <- (lifetime_drinking %in% 1 & drinking_frequency %in% 2:6) |
    (abstainer & (!is.na(drinking_quantity) | heavy_drinking_frequency %in% 2:5))
  weekly_hed[abstainer] <- 0L
  weekly_hed[inconsistent_skip] <- NA_integer_

  data.frame(
    year, age = as.numeric(raw$age), sex,
    phq9, phq_without_appetite = phq9 - phq_items[, 5],
    bmi, bmi_category = cut(bmi, c(0, 23, 25, 30, Inf), right = FALSE, ordered_result = TRUE),
    weight = as.numeric(raw$wt_itvex),
    stratum = paste(year, raw$kstrata, sep = ":"),
    psu = paste(year, raw$psu, sep = ":"),
    design_valid = is.finite(raw$wt_itvex) & raw$wt_itvex > 0 &
      !is.na(raw$kstrata) & nzchar(as.character(raw$kstrata)) &
      !is.na(raw$psu) & nzchar(as.character(raw$psu)),
    education = factor(raw$edu, levels = 4:1,
      labels = c("college", "high_school", "middle_or_less", "middle_or_less")),
    income_quartile = factor(raw$ho_incm, levels = 4:1),
    marital_status = factor(raw$marri_2, levels = c(1, 88, 2:4),
      labels = c("married", "never_married", rep("separated_widowed_divorced", 3))),
    employment = factor(raw$EC1_1, levels = 1:2, labels = c("yes", "no")),
    smoking = factor(raw$BS3_1, levels = c(8, 3, 1, 2),
      labels = c("never", "former", "current", "current")),
    weekly_hed = factor(weekly_hed, levels = 0:1, labels = c("no", "yes")),
    physical_activity = factor(raw$pa_aerobic, levels = 0:1, labels = c("no", "yes"))
  )
}

arguments <- commandArgs(trailingOnly = TRUE)
data <- do.call(rbind, lapply(seq(2014, 2024, 2), read_wave, raw_directory = arguments[1]))
dir.create(dirname(arguments[2]), recursive = TRUE, showWarnings = FALSE)
saveRDS(data, arguments[2])
