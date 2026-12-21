# ============================================================================
# METADATA
# ============================================================================
#
# Author: Chaoyang Lin, MD
# Contact: chaoyanglint@163.com
# Environment: Windows; R 4.6.1
#
# Goal:
#   Run two-year lag and time-specific Cox sensitivity analyses.
# ============================================================================


# ============================================================================
# SETUP
# ============================================================================

source("./01_phewas_analysis.r")
vim <- read_fst("./work/phewas_vim.fst")
phewas_index <- read_phewas_index()
bpv <- prepare_bpv(readRDS("./work/analysis_cohort.rds"), "VIM")
models <- bpv$models
cohort <- bpv$cohort[, unique(c("ID", common_covariates, unname(unlist(models))))]
rm(bpv)


# ============================================================================
# TWO-YEAR LAG
# ============================================================================

signals_5y <- vim |>
  filter(cross_supported) |>
  select(exposure, phecode, phenotype, category, ph_p_exposure) |>
  left_join(select(phewas_index, phecode, full_path), by = "phecode")
set.seed(2026)
plan(multisession, workers = workers)
blanking_fit <- future_lapply(seq_len(nrow(signals_5y)), \(i) {
  x <- signals_5y[i, ]
  outcome_data <- read_outcome(x$full_path) |>
    inner_join(cohort, by = "ID") |>
    filter(Time_i0 > 2 * 365.25) |>
    mutate(Time_i0 = Time_i0 - 2 * 365.25)
  fit <- fit_phewas_cox(outcome_data, models[[x$exposure]], x$phecode, min_events = 1L)
  if (!is.null(fit)) bind_cols(x[c("exposure", "phecode")], fit)
}, future.packages = c("dplyr", "fst", "survival", "tidyr", "broom"),
   future.seed = TRUE) |> bind_rows()
plan(sequential)

lagged <- signals_5y |>
  select(-full_path, -ph_p_exposure) |>
  left_join(blanking_fit, by = c("exposure", "phecode")) |>
  group_by(exposure) |>
  mutate(p_fdr = p.adjust(p, "BH")) |>
  ungroup() |>
  select(exposure, phecode, phenotype, category, n, n_events, hr, lower_95, upper_95, p, p_fdr)
saveRDS(lagged, "./work/lag_2y.rds")


# ============================================================================
# TIME-SPECIFIC HAZARD RATIOS
# ============================================================================

ph_signals <- filter(signals_5y, ph_p_exposure < 0.05)

# Split follow-up at 5 years and fit a period-stratified Cox model with a Wald test for time interaction.
fit_piecewise <- \(signal) {
  spec <- models[[signal$exposure]]
  dat <- read_outcome(signal$full_path) |>
    inner_join(cohort, by = "ID")
  covariates <- model_covariates(dat, spec, signal$phecode)
  dat <- cox_risk_set(dat) |>
    select(ID, follow_up, Incident_i0, exposure = all_of(spec[["exposure"]]), all_of(covariates)) |>
    drop_na()
  dat <- survSplit(as.formula("Surv(follow_up, Incident_i0) ~ .", env = asNamespace("survival")), data = dat, cut = 5,
    start = "tstart", end = "follow_up", event = "Incident_i0", episode = "period") |>
    mutate(exposure_0to5 = exposure * (period == 1), exposure_after5 = exposure * (period == 2))
  model <- coxph(reformulate(c("exposure_0to5", "exposure_after5", covariates, "strata(period)"),
    "Surv(tstart, follow_up, Incident_i0)"), dat)
  estimates <- tidy(model, exponentiate = TRUE, conf.int = TRUE) |>
    filter(term %in% c("exposure_0to5", "exposure_after5")) |>
    mutate(period = sub("exposure_", "", term)) |>
    select(period, hr = estimate, lower_95 = conf.low, upper_95 = conf.high) |>
    pivot_wider(names_from = period, values_from = c(hr, lower_95, upper_95))

  # Test whether the 0–5y and >5y log-HRs differ.
  vcov_mat <- vcov(model)[c("exposure_0to5", "exposure_after5"), c("exposure_0to5", "exposure_after5")]
  difference <- coef(model)["exposure_0to5"] - coef(model)["exposure_after5"]
  bind_cols(
    estimates,
    p_time_interaction = 2 * pnorm(-abs(difference / sqrt(vcov_mat[1, 1] + vcov_mat[2, 2] - 2 * vcov_mat[1, 2])))
  )
}

set.seed(2026)
plan(multisession, workers = workers)
ph_piecewise_results <- future_lapply(seq_len(nrow(ph_signals)), \(i) bind_cols(select(ph_signals[i, ],
  -full_path), fit_piecewise(ph_signals[i, ])), future.packages = c("dplyr", "fst", "survival", "tidyr", "broom"),
  future.seed = TRUE) |>
  bind_rows() |>
  arrange(p_time_interaction)
plan(sequential)
saveRDS(ph_piecewise_results, "./work/period_hr.rds")
