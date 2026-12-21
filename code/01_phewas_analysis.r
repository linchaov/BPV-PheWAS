# ============================================================================
# METADATA
# ============================================================================
#
# Author: Chaoyang Lin, MD
# Contact: chaoyanglint@163.com
# Environment: Windows; R 4.6.1
#
# Goal:
#   Define the cohort and BPV groups, fit phenome-wide Cox models, and compute E-values.
# ============================================================================


# ============================================================================
# SETUP
# ============================================================================

library(data.table)
library(broom)
library(dplyr)
library(tidyr)
library(fst)
library(survival)
library(future)
library(future.apply)

bpv_file <- "./data/BPV_Metrics_i0.fst"
baseline_file <- "./data/UKB_Default.rds"
index_file <- "./data/phewas/PheWAS_File_Index.fst"
workers <- 4L
threads_fst(1)
setDTthreads(1)
options(future.globals.maxSize = 6 * 1024^3)


# ============================================================================
# HELPERS
# ============================================================================

common_covariates <- c(
  "Age_i0", "Sex", "Ethnic_White_i0", "Education_College_i0",
  "TownsendDeprivationIndex", "SmokingStatus_i0", "Alcohol_Heavy_i0",
  "PA_MV_Custom_i0", "BMI_i0", "Baseline_AntiHypertensive_i0"
)

# Exclude constant covariates and omit antihypertensive treatment for hypertension (401).
model_covariates <- function(data, spec, phecode) {
  vars <- c(spec[["mean_bp"]], spec[["visits"]], common_covariates)
  if (phecode == "401") vars <- setdiff(vars, "Baseline_AntiHypertensive_i0")
  vars[vapply(data[vars], function(z) length(unique(z[!is.na(z)])) > 1, logical(1))]
}

# Keep disease-free participants and convert follow-up to years.
cox_risk_set <- function(data) {
  data |>
    filter(as.character(Baseline_i0) == "No", is.finite(Time_i0), Time_i0 > 0) |>
    mutate(follow_up = Time_i0 / 365.25)
}

# Fit a Cox model for one outcome (default minimum: 120 incident events).
fit_phewas_cox <- \(analysis_set, model_spec, phecode, check_ph = FALSE, min_events = 120L) {
  covariates <- model_covariates(analysis_set, model_spec, phecode)
  analysis_set <- cox_risk_set(analysis_set) |>
    select(all_of(c("follow_up", "Incident_i0", model_spec[["exposure"]], covariates))) |>
    drop_na()

  if (sum(analysis_set$Incident_i0) < min_events) return(NULL)

  model <- coxph(
    reformulate(c(model_spec[["exposure"]], covariates), "Surv(follow_up, Incident_i0)"),
    data = analysis_set, x = check_ph
  )
  tidy(model, exponentiate = TRUE, conf.int = TRUE) |>
    filter(term == model_spec[["exposure"]]) |>
    transmute(
      n = model$n, n_events = model$nevent, years = sum(analysis_set$follow_up),
      hr = estimate, lower_95 = conf.low, upper_95 = conf.high,
      p = p.value,
      ph_p_exposure = if (check_ph) cox.zph(model)$table[model_spec[["exposure"]], "p"] else NA_real_
    )
}

read_outcome <- function(path) {
  read_fst(path, columns = c("ID", "Baseline_i0", "Incident_i0", "Time_i0"))
}

# Keep non-sex-specific outcomes and point 401, 250, 278.1 to local enhanced files.
read_phewas_index <- function() {
  read_fst(index_file) |>
    filter(file_exists, sex == "Both",
      !category_folder %in% c("12_Pregnancy_Complications", "15_Congenital_Anomalies")) |>
    mutate(full_path = if_else(
      phecode %in% c("401", "250", "278.1"),
      file.path("./work/enhanced_outcomes", paste0(phecode, ".fst")),
      file.path(dirname(index_file), outcome_relative_path)
    ))
}


# Standardize BPV exposures (z-scores) and build model specifications.
prepare_bpv <- function(cohort, metrics) {
  models <- list()
  for (metric in metrics) {
    for (bp_type in c("SBP", "DBP")) {
      exposure <- paste0(bp_type, "V_", metric)
      variable <- paste0(tolower(metric), "_", bp_type, "_0to5y_i0")
      cohort[[paste0(exposure, "_z")]] <- as.numeric(scale(cohort[[variable]]))
      models[[exposure]] <- c(
        exposure = paste0(exposure, "_z"),
        mean_bp = paste0("mean_", bp_type, "_0to5y_i0"),
        visits = paste0("total_", tolower(bp_type), "_visits_0to5y_i0")
      )
    }
  }
  list(cohort = cohort, models = models)
}


# Scripts 02 and 03 source the setup and helpers above.
if (sys.nframe() == 0L) {
  dir.create("./work/enhanced_outcomes", recursive = TRUE, showWarnings = FALSE)

  # ============================================================================
  # COHORT AND BPV GROUPS
  # ============================================================================

  baseline_df <- readRDS(baseline_file)
  stopifnot(!anyDuplicated(baseline_df$ID), !anyNA(baseline_df$ID))
  bp_columns <- grep("0to5y_i0$", metadata_fst(bpv_file)$columnNames, value = TRUE)
  bp <- read_fst(bpv_file, columns = c("ID", bp_columns))
  stopifnot(!anyDuplicated(bp$ID), !anyNA(bp$ID))
  cohort <- inner_join(baseline_df, bp, by = "ID")
  rm(baseline_df)
  cohort <- cohort |>
    mutate(SmokingStatus_i0 = factor(if_else(SmokingStatus_i0 == "Current", "Current", "Non-current"),
      levels = c("Non-current", "Current")), Alcohol_Heavy_i0 = factor(case_when(Alcohol_Units_Week_i0 >=
      15 ~ "Yes", Alcohol_Units_Week_i0 < 15 ~ "No", TRUE ~ NA_character_), levels = c("No", "Yes")))
  required <- c(common_covariates, bp_columns)
  cohort <- cohort |>
    filter(total_sbp_visits_0to5y_i0 >= 3, total_dbp_visits_0to5y_i0 >= 3)
  cohort <- cohort[complete.cases(cohort[required]), ]
  stopifnot(nrow(cohort) > 0, all(vapply(cohort[grep("^(mean|vim|sd|cv|arv)_", names(bp), value = TRUE)],
    function(z) all(is.finite(z)), logical(1))))
  bpv <- prepare_bpv(cohort, c("VIM", "SD", "CV", "ARV"))
  cohort <- bpv$cohort
  models <- bpv$models
  rm(bpv)

  # Ties at the median belong to the low group.
  sbp_med <- median(cohort$vim_SBP_0to5y_i0)
  dbp_med <- median(cohort$vim_DBP_0to5y_i0)
  cohort$BPV_group <- factor(
    paste0(ifelse(cohort$vim_SBP_0to5y_i0 > sbp_med, "H", "L"),
           ifelse(cohort$vim_DBP_0to5y_i0 > dbp_med, "H", "L")),
    levels = c("LL", "HL", "LH", "HH")
  )

  baseline <- c("SBP_BP_i0", "DBP_BP_i0", "Baseline_Hypertension_i0", "Baseline_Diabetes_i0",
                "Baseline_Dyslipidemia_i0", "Date_Assessment_i0")
  metrics <- grep("^(mean|sd|cv|arv|vim|total_.*_visits)_.*0to5y_i0$", names(bp), value = TRUE)
  saveRDS(select(cohort, ID, BPV_group, all_of(c(common_covariates, baseline, metrics))), "./work/analysis_cohort.rds")

  for (code in c("401", "250", "278.1")) {
    name <- c(`401` = "Hypertension", `250` = "Diabetes", `278.1` = "Obesity")[[code]]
    y <- cohort[, c("ID", paste0(c("Baseline_", "Incident_", "Time_"), name, "_i0"))]
    names(y) <- c("ID", "Baseline_i0", "Incident_i0", "Time_i0")
    write_fst(y, file.path("./work/enhanced_outcomes", paste0(code, ".fst")))
  }


  # ============================================================================
  # PHENOME-WIDE COX MODELS
  # ============================================================================

  cohort <- cohort[, unique(c("ID", common_covariates, unname(unlist(models))))]
  phewas_index <- read_phewas_index()
  plan(multisession, workers = workers)
  fits <- future_lapply(seq_len(nrow(phewas_index)), function(i) {
    outcome_df <- read_outcome(phewas_index$full_path[i])
    stopifnot(!anyDuplicated(outcome_df$ID), all(na.omit(as.character(outcome_df$Baseline_i0)) %in% c("Yes", "No")),
      all(na.omit(outcome_df$Incident_i0) %in% c(0, 1)))
    outcome_df <- inner_join(outcome_df, cohort, by = "ID")
    bind_rows(lapply(names(models), function(ex) {
      spec <- models[[ex]]
      fit <- fit_phewas_cox(outcome_df, spec, phewas_index$phecode[i], check_ph = endsWith(ex, "VIM"))
      if (is.null(fit)) return(NULL)
      bind_cols(phewas_index[i, c("phecode", "phenotype", "category")], tibble(exposure = ex), fit)
    }))
  }, future.seed = 2026, future.packages = c("dplyr", "tidyr", "fst", "survival", "broom"))
  plan(sequential)
  all_fits <- bind_rows(fits) |>
    filter(!is.na(p), is.finite(hr), is.finite(lower_95), is.finite(upper_95), hr > 0, lower_95 > 0) |>
    mutate(metric = sub(".*_", "", exposure), bp = sub("_.*", "", exposure))

  # Apply BH FDR separately for SBPV and DBPV VIM, then check concordant secondary metrics (P < 0.05).
  vim <- all_fits |>
    filter(metric == "VIM") |>
    mutate(p_fdr = p.adjust(p, "BH"), .by = bp)
  support <- all_fits |>
    filter(metric != "VIM") |>
    inner_join(select(vim, phecode, bp, vim_hr = hr), by = c("phecode", "bp")) |>
    summarise(supported = any(p < 0.05 & sign(log(hr)) == sign(log(vim_hr))), .by = c(phecode, bp))
  vim <- vim |>
    left_join(support, by = c("phecode", "bp")) |>
    mutate(cross_supported = p_fdr < 0.01 & coalesce(supported, FALSE))

  # ============================================================================
  # E-VALUES FOR SUPPORTED ASSOCIATIONS
  # ============================================================================

  # Convert HR to approximate RR for non-rare outcomes (>15% incidence),
  # then compute the E-value for point estimates and confidence limits.
  hr_to_rr <- \(x, rare) ifelse(rare, x, (1 - 0.5^sqrt(x)) / (1 - 0.5^sqrt(1 / x)))
  evalue_rr <- \(x) {x <- pmax(x, 1 / x); x + sqrt(x * (x - 1))}
  evalue_results <- vim |>
    filter(cross_supported) |>
    mutate(
      event_proportion = n_events / n, rare_outcome = event_proportion <= 0.15,
      rr_equivalent = hr_to_rr(hr, rare_outcome), rr_lower = hr_to_rr(lower_95, rare_outcome),
      rr_upper = hr_to_rr(upper_95, rare_outcome),
      rr_ci_limit = ifelse(hr >= 1, rr_lower, rr_upper), evalue_point = evalue_rr(rr_equivalent),
      evalue_ci_limit = ifelse((hr >= 1 & rr_ci_limit <= 1) | (hr < 1 & rr_ci_limit >= 1),
        1, evalue_rr(rr_ci_limit))
    ) |>
    select(phecode, exposure, evalue_point, evalue_ci_limit)
  vim <- left_join(vim, evalue_results, by = c("phecode", "exposure"))
  vim <- select(vim, phecode, phenotype, category, exposure, bp, n, n_events, years,
                hr, lower_95, upper_95, p, p_fdr, cross_supported, ph_p_exposure,
                evalue_point, evalue_ci_limit)
  write_fst(vim, "./work/phewas_vim.fst")
}
