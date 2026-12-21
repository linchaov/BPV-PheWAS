# ============================================================================
# METADATA
# ============================================================================
#
# Author: Chaoyang Lin, MD
# Contact: chaoyanglint@163.com
# Environment: Windows; R 4.6.1
#
# Goal:
#   Estimate disease risk across BPV groups and export HH inputs for network analysis.
# ============================================================================


# ============================================================================
# SETUP
# ============================================================================

source("./01_phewas_analysis.r")
library(readr)

cohort <- readRDS("./work/analysis_cohort.rds")
vim <- read_fst("./work/phewas_vim.fst")
index <- read_phewas_index()


# ============================================================================
# DISEASE-SPECIFIC RISK SETS
# ============================================================================

trajectory_covariates <- c(common_covariates, "mean_SBP_0to5y_i0", "total_sbp_visits_0to5y_i0")

trajectory_cohort <- cohort |>
  select(ID, BPV_group, Date_Assessment_i0, all_of(trajectory_covariates))
outcomes <- vim |>
  filter(cross_supported, phecode != "401.1") |>
  distinct(phecode, phenotype, category) |>
  inner_join(select(index, phecode, full_path), by = "phecode") |>
  arrange(category, phecode)
stopifnot(!anyDuplicated(outcomes$phecode))
plan(multisession, workers = workers)
outcome_vectors <- future_lapply(outcomes$full_path, \(path) {
  x <- read_outcome(path)
  j <- match(trajectory_cohort$ID, x$ID)
  status <- as.character(x$Baseline_i0[j])
  incident <- x$Incident_i0[j]
  days <- x$Time_i0[j]
  eligible <- status %in% "No" & !is.na(incident) & is.finite(days) & days > 0
  list(eligible = eligible, event = eligible & incident == 1,
       time = ifelse(eligible, days, NA_real_), baseline = status %in% "Yes")
}, future.seed = TRUE, future.packages = "fst")
plan(sequential)

# Keep the same Phecode order in all four participant-by-disease matrices.
outcome_matrix <- function(field) {
  mat <- do.call(cbind, lapply(outcome_vectors, `[[`, field))
  colnames(mat) <- outcomes$phecode
  mat
}
followup <- list(ID = cohort$ID, eligible = outcome_matrix("eligible"),
                 event = outcome_matrix("event"), time_days = outcome_matrix("time"))
baseline_matrix <- outcome_matrix("baseline")
rm(outcome_vectors)
saveRDS(followup, "./work/disease_followup.rds")


# ============================================================================
# COX MODELS WITH LL AS REFERENCE
# ============================================================================

# Fit a multivariable Cox model comparing HL, LH and HH against LL for one outcome
# (hypertension 401 omits antihypertensive medication adjustment).
fit_disease_cox <- function(k) {
  rows <- which(followup$eligible[, k])
  dat <- trajectory_cohort[rows, ] |>
    mutate(follow_up = followup$time_days[rows, k] / 365.25, event = as.integer(followup$event[rows, k]))
  covs <- setdiff(trajectory_covariates, if (outcomes$phecode[k] == "401")
    "Baseline_AntiHypertensive_i0" else character())
  covs <- covs[vapply(dat[covs], function(x) length(unique(x)) > 1, logical(1))]
  fit <- coxph(reformulate(c("BPV_group", covs), "Surv(follow_up, event)"), data = dat)
  tidy(fit, conf.int = TRUE, exponentiate = TRUE) |>
    filter(grepl("^BPV_group", term)) |>
    transmute(phecode = outcomes$phecode[k], phenotype = outcomes$phenotype[k], category = outcomes$category[k],
      comparison = paste0(sub("BPV_group", "", term), " vs LL"),
      hr = estimate, lower_95 = conf.low, upper_95 = conf.high, p = p.value)
}
plan(multisession, workers = workers)
four_group_hr <- bind_rows(future_lapply(seq_len(nrow(outcomes)), fit_disease_cox, future.seed = 2026))
write_csv(four_group_hr, "./work/bpv_group_hr.csv")
plan(sequential)


# ============================================================================
# NETWORK INPUTS FOR THE HH GROUP
# ============================================================================

hh_dir <- "./work/hh_inputs"
dir.create(hh_dir, showWarnings = FALSE)
stopifnot(identical(trajectory_cohort$ID, followup$ID), !anyDuplicated(followup$ID))
hh_idx <- which(trajectory_cohort$BPV_group == "HH")
hh_elig <- followup$eligible[hh_idx, ]
hh_event <- followup$event[hh_idx, ]
hh_time <- followup$time_days[hh_idx, ]
censor_days <- hh_time
censor_days[!hh_elig | hh_event] <- NA
fwrite(select(outcomes, -full_path), file.path(hh_dir, "diseases.csv"))
hh_df <- trajectory_cohort[hh_idx, ]
hh_df$index <- as.Date(hh_df$Date_Assessment_i0)
hh_df$min_censor_days <- apply(censor_days, 1, min, na.rm = TRUE)
hh_df$max_censor_days <- apply(censor_days, 1, max, na.rm = TRUE)
fwrite(select(hh_df, -ID, -BPV_group, -Date_Assessment_i0), file.path(hh_dir, "participants.csv"))
for (field in c("time_days", "event", "eligible", "baseline")) {
  obj <- switch(field, time_days = hh_time, event = hh_event, eligible = hh_elig, baseline = baseline_matrix[hh_idx, ])
  writeBin(if (field == "time_days")
    as.double(obj) else as.raw(obj), file.path(hh_dir, paste0(field, ".bin")))
}
