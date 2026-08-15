# 01_clinical_survival_analysis.R
# Survival analysis for the 58-patient HCC cohort
# Analyses:
# 1) Clinical response (R vs NR): PFS and OS
# 2) C. butyricum abundance (High vs Low): PFS and OS
# 3) C. sporogenes abundance (High vs Low): PFS and OS
# 4) Serum IPA level (High vs Low): PFS and OS
#
# Required input columns:
# SampleID, Response, PFS_months, PFS_event, OS_months, OS_event,
# C_butyricum, C_sporogenes, IPA
#
# Event coding:
# PFS_event: 1 = progression/death, 0 = censored
# OS_event : 1 = death, 0 = censored

packages <- c("readxl", "dplyr", "survival", "survminer", "ggplot2", "readr")
new_packages <- packages[!(packages %in% installed.packages()[, "Package"])]
if (length(new_packages) > 0) install.packages(new_packages)

library(readxl)
library(dplyr)
library(survival)
library(survminer)
library(ggplot2)
library(readr)

input_file <- "clinical_survival_data.xlsx"
sheet_name <- 1
outdir <- "clinical_survival_results"
dir.create(outdir, showWarnings = FALSE, recursive = TRUE)

dat <- read_excel(input_file, sheet = sheet_name)

required_cols <- c(
  "SampleID", "Response",
  "PFS_months", "PFS_event",
  "OS_months", "OS_event",
  "C_butyricum", "C_sporogenes", "IPA"
)

missing_cols <- setdiff(required_cols, colnames(dat))
if (length(missing_cols) > 0) {
  stop("Missing required columns: ", paste(missing_cols, collapse = ", "))
}

dat <- dat %>%
  mutate(
    Response = factor(toupper(trimws(as.character(Response))), levels = c("NR", "R")),
    PFS_months = as.numeric(PFS_months),
    PFS_event = as.integer(PFS_event),
    OS_months = as.numeric(OS_months),
    OS_event = as.integer(OS_event),
    C_butyricum = as.numeric(C_butyricum),
    C_sporogenes = as.numeric(C_sporogenes),
    IPA = as.numeric(IPA)
  )

if (any(!dat$PFS_event %in% c(0, 1), na.rm = TRUE) ||
    any(!dat$OS_event %in% c(0, 1), na.rm = TRUE)) {
  stop("PFS_event and OS_event must be coded as 0/1.")
}

# Median cutoffs
cutoff_cb  <- median(dat$C_butyricum, na.rm = TRUE)
cutoff_cs  <- median(dat$C_sporogenes, na.rm = TRUE)
cutoff_ipa <- median(dat$IPA, na.rm = TRUE)

dat <- dat %>%
  mutate(
    CB_group = factor(ifelse(C_butyricum >= cutoff_cb, "High", "Low"),
                      levels = c("Low", "High")),
    CS_group = factor(ifelse(C_sporogenes >= cutoff_cs, "High", "Low"),
                      levels = c("Low", "High")),
    IPA_group = factor(ifelse(IPA >= cutoff_ipa, "High", "Low"),
                       levels = c("Low", "High"))
  )

write_csv(
  data.frame(
    Biomarker = c("C. butyricum", "C. sporogenes", "IPA"),
    Median_cutoff = c(cutoff_cb, cutoff_cs, cutoff_ipa)
  ),
  file.path(outdir, "median_cutoffs.csv")
)

write_csv(dat, file.path(outdir, "clinical_survival_analysis_ready.csv"))

run_survival <- function(data, time_var, event_var, group_var,
                         endpoint, comparison_name,
                         legend_title, legend_labels,
                         filename_prefix) {
  
  df <- data %>%
    select(all_of(c(time_var, event_var, group_var))) %>%
    filter(
      !is.na(.data[[time_var]]),
      !is.na(.data[[event_var]]),
      !is.na(.data[[group_var]])
    )
  
  fml <- as.formula(
    paste0("Surv(", time_var, ", ", event_var, ") ~ ", group_var)
  )
  
  fit <- survfit(fml, data = df)
  cox <- coxph(fml, data = df)
  cox_sum <- summary(cox)
  
  lr <- survdiff(fml, data = df)
  logrank_p <- 1 - pchisq(lr$chisq, df = length(lr$n) - 1)
  
  hr <- unname(cox_sum$conf.int[1, "exp(coef)"])
  hr_low <- unname(cox_sum$conf.int[1, "lower .95"])
  hr_high <- unname(cox_sum$conf.int[1, "upper .95"])
  cox_p <- unname(cox_sum$coefficients[1, "Pr(>|z|)"])
  
  med <- surv_median(fit)
  median_text <- paste(
    paste0(med$strata, ": ", round(med$median, 2), " months"),
    collapse = "; "
  )
  
  stats <- data.frame(
    Comparison = comparison_name,
    Endpoint = endpoint,
    N = nrow(df),
    Log_rank_P = logrank_p,
    HR = hr,
    HR_95CI_lower = hr_low,
    HR_95CI_upper = hr_high,
    Cox_P = cox_p,
    Median_survival = median_text
  )
  
  p <- ggsurvplot(
    fit,
    data = df,
    risk.table = TRUE,
    pval = TRUE,
    conf.int = FALSE,
    censor = TRUE,
    xlab = paste0(endpoint, " (months)"),
    ylab = paste0(endpoint, " probability"),
    legend.title = legend_title,
    legend.labs = legend_labels,
    risk.table.height = 0.25,
    break.time.by = 6,
    ggtheme = theme_classic(base_size = 12)
  )
  
  p$plot <- p$plot +
    annotate(
      "text",
      x = Inf, y = 0.18,
      label = sprintf("HR = %.2f (95%% CI %.2f–%.2f)", hr, hr_low, hr_high),
      hjust = 1.05, vjust = 0, size = 3.6
    )
  
  png(file.path(outdir, paste0(filename_prefix, ".png")),
      width = 1800, height = 1600, res = 200)
  print(p)
  dev.off()
  
  pdf(file.path(outdir, paste0(filename_prefix, ".pdf")),
      width = 7.5, height = 7)
  print(p)
  dev.off()
  
  stats
}

results <- bind_rows(
  run_survival(dat, "PFS_months", "PFS_event", "Response",
               "PFS", "Clinical response: R vs NR",
               "Response", c("NR", "R"), "KM_Response_PFS"),
  
  run_survival(dat, "OS_months", "OS_event", "Response",
               "OS", "Clinical response: R vs NR",
               "Response", c("NR", "R"), "KM_Response_OS"),
  
  run_survival(dat, "PFS_months", "PFS_event", "CB_group",
               "PFS", "C. butyricum: High vs Low",
               "C. butyricum", c("Low", "High"), "KM_C_butyricum_PFS"),
  
  run_survival(dat, "OS_months", "OS_event", "CB_group",
               "OS", "C. butyricum: High vs Low",
               "C. butyricum", c("Low", "High"), "KM_C_butyricum_OS"),
  
  run_survival(dat, "PFS_months", "PFS_event", "CS_group",
               "PFS", "C. sporogenes: High vs Low",
               "C. sporogenes", c("Low", "High"), "KM_C_sporogenes_PFS"),
  
  run_survival(dat, "OS_months", "OS_event", "CS_group",
               "OS", "C. sporogenes: High vs Low",
               "C. sporogenes", c("Low", "High"), "KM_C_sporogenes_OS"),
  
  run_survival(dat, "PFS_months", "PFS_event", "IPA_group",
               "PFS", "IPA: High vs Low",
               "IPA", c("Low", "High"), "KM_IPA_PFS"),
  
  run_survival(dat, "OS_months", "OS_event", "IPA_group",
               "OS", "IPA: High vs Low",
               "IPA", c("Low", "High"), "KM_IPA_OS")
)

write_csv(results, file.path(outdir, "survival_summary.csv"))
print(results)

capture.output(
  sessionInfo(),
  file = file.path(outdir, "sessionInfo.txt")
)