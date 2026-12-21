# Depressive symptoms and obesity in Korea, 2014–2024

R code for an age–period–cohort (APC) analysis of depressive symptoms and BMI among Korean adults aged 20–59 years.

```text
01_preprocessing.R          Variable definitions and data preparation
02_main_analysis.R          APC model comparison, diagnostics, and estimates by sex
03_sensitivity_analysis.R   Alternative definitions, sample exclusions, and covariate adjustment
```

Verified with R 4.5.3, haven 2.5.5, survey 4.5, tidyselect 1.2.1, splines 4.5.3, and MASS 7.3-66.

Obtain the KNHANES data separately. Place the SAS files for even years from 2014 to 2024 in year-specific folders (e.g., `2014/hn14_all.sas7bdat`). Replace `/path/to/KNHANES` with the parent folder and run these commands from this directory.

```sh
Rscript 01_preprocessing.R /path/to/KNHANES results/data.rds
Rscript 02_main_analysis.R results/data.rds results
Rscript 03_sensitivity_analysis.R results/data.rds results
```

The analysis scripts save two files in `results/`.

- `main_analysis.rds` contains model comparisons, diagnostic tests, and effect estimates overall and by sex.
- `sensitivity_analysis.rds` contains effect estimates and model comparisons for each sensitivity analysis.

MIT License. Copyright © 2026 Hong Minseok.
