# ============================================================================
# METADATA
# ============================================================================
#
# Author: Chaoyang Lin, MD
# Contact: chaoyanglint@163.com
# Environment: Windows; R 4.6.1
#
# Goal:
#   Export Supplementary Tables S06–S17.
# ============================================================================


# ============================================================================
# SETUP
# ============================================================================

library(dplyr)
library(readr)
library(stringr)
library(fst)
library(writexl)

table_id <- tolower(commandArgs(trailingOnly = TRUE))
stopifnot(length(table_id) == 1, table_id %in% sprintf("s%02d", 6:17))
dir.create("./tables", showWarnings = FALSE)
groups <- c("LL", "HL", "LH", "HH")


# ============================================================================
# HELPERS
# ============================================================================

# Read a network CSV, keeping Phecodes as character strings.
network <- function(file) {
  path <- file.path("./work/network", paste0(file, ".csv"))
  ids <- c("phecode", "phecode_d1", "phecode_d2", "x", "y")
  fields <- names(read.csv(path, nrows = 0))
  classes <- ifelse(fields %in% ids, "character", NA_character_)
  read.csv(path, colClasses = classes, na.strings = c("", "NA")) |>
    mutate(across(ends_with("_significance"), as.logical))
}

# Standardize clinical system labels (mapping missing/NULL/"others" to "Other").
system_name <- function(x) {
  if_else(is.na(x) | x %in% c("NULL", "others", ""), "Other", str_to_title(x))
}

number <- function(x) formatC(x, format = "f", digits = 0, big.mark = ",")
label <- function(name, code) paste0(name, " (", code, ")")
effect <- function(x, lo, hi) {
  fmt <- function(value) formatC(value, format = "f", digits = 2, big.mark = ",")
  sprintf("%s (%s–%s)", fmt(x), fmt(lo), fmt(hi))
}

# Exact Poisson confidence limits per 1,000 person-years.
rate <- function(events, years) {
  lo <- ifelse(events == 0, 0, qchisq(.025, 2 * events) / 2)
  hi <- qchisq(.975, 2 * (events + 1)) / 2
  effect(1000 * events / years, 1000 * lo / years, 1000 * hi / years)
}

# Load primary VIM PheWAS results with standardized clinical system names.
vim_results <- function() {
  read_fst("./work/phewas_vim.fst") |>
    mutate(category = system_name(category))
}

# Load lag or piecewise sensitivity results sorted by clinical system, numeric Phecode and BP type.
sensitivity <- function(file) {
  readRDS(file) |>
    mutate(category = system_name(category), BPV = sub("_VIM$", "", exposure)) |>
    arrange(category == "Other", category, as.numeric(phecode), phecode, desc(BPV))
}

# Order both endpoints by clinical category and numeric Phecode.
order_pairs <- function(pairs) {
  codes <- vim_results() |>
    distinct(category, phecode) |>
    arrange(category == "Other", category, as.numeric(phecode), phecode)
  arrange(pairs, match(phecode_d1, codes$phecode), match(phecode_d2, codes$phecode))
}

# Retain statistically significant positive directed disease trajectories.
trajectories <- function() {
  network("trajectory") |>
    filter(trajectory_p_significance, trajectory_beta > 0)
}


# ============================================================================
# S06. BASELINE CHARACTERISTICS ACROSS BPV GROUPS
# ============================================================================

s06 <- function() {
  cohort <- readRDS("./work/analysis_cohort.rds")
  sets <- c(list(Overall = cohort), split(cohort, cohort$BPV_group)[groups])
  names(sets) <- paste0(names(sets), " \nN = ", number(vapply(sets, nrow, integer(1))))

  # Summarize continuous and categorical baseline variables for one cohort slice.
  describe <- function(d) {
    med <- function(x, digits = 1) {
      values <- quantile(x, c(.5, .25, .75), na.rm = TRUE)
      # Use standard half-up rounding for quartiles.
      rounded <- sign(values) * floor(abs(values) * 10^digits + .5) / 10^digits
      q <- sprintf("%.*f", digits, rounded)
      sprintf("%s (%s, %s)", q[1], q[2], q[3])
    }
    avg <- function(x) sprintf("%.1f ± %.1f", mean(x, na.rm = TRUE), sd(x, na.rm = TRUE))
    count <- function(x, value = "Yes") {
      n <- sum(x == value, na.rm = TRUE)
      pct <- 100 * n / sum(!is.na(x))
      sprintf("%s (%.*f%%)", number(n), as.integer(pct < 10), pct)
    }
    with(d, c(
      med(vim_SBP_0to5y_i0), med(sd_SBP_0to5y_i0), med(cv_SBP_0to5y_i0), med(arv_SBP_0to5y_i0),
      med(vim_DBP_0to5y_i0, 2), med(sd_DBP_0to5y_i0, 2), med(cv_DBP_0to5y_i0), med(arv_DBP_0to5y_i0),
      avg(mean_SBP_0to5y_i0), avg(mean_DBP_0to5y_i0),
      med(total_sbp_visits_0to5y_i0, 0), med(total_dbp_visits_0to5y_i0, 0),
      avg(Age_i0), count(Sex, "Female"), count(Sex, "Male"),
      count(Ethnic_White_i0), count(Education_College_i0), med(TownsendDeprivationIndex, 2),
      count(SmokingStatus_i0, "Non-current"), count(SmokingStatus_i0, "Current"),
      count(Alcohol_Heavy_i0), count(PA_MV_Custom_i0), med(BMI_i0), avg(SBP_BP_i0), avg(DBP_BP_i0),
      count(Baseline_Hypertension_i0), count(Baseline_Diabetes_i0),
      count(Baseline_Dyslipidemia_i0), count(Baseline_AntiHypertensive_i0)
    ))
  }
  variables <- c(
    "SBPV-VIM, median (IQR)",
    "SBPV-SD, mmHg, median (IQR)",
    "SBPV-CV, %, median (IQR)",
    "SBPV-ARV, mmHg, median (IQR)",
    "DBPV-VIM, median (IQR)",
    "DBPV-SD, mmHg, median (IQR)",
    "DBPV-CV, %, median (IQR)",
    "DBPV-ARV, mmHg, median (IQR)",
    "Mean SBP, mmHg, mean ± SD",
    "Mean DBP, mmHg, mean ± SD",
    "SBP visits, median (IQR)",
    "DBP visits, median (IQR)",
    "Age, years, mean ± SD",
    "Female, n (%)",
    "Male, n (%)",
    "White ethnicity, n (%)",
    "College education, n (%)",
    "Townsend deprivation index, median (IQR)",
    "Non-current smoker, n (%)",
    "Current smoker, n (%)",
    "Heavy alcohol consumption, n (%)",
    "Healthy physical activity, n (%)",
    "BMI, kg/m², median (IQR)",
    "SBP at baseline, mmHg, mean ± SD",
    "DBP at baseline, mmHg, mean ± SD",
    "Hypertension, n (%)",
    "Diabetes, n (%)",
    "Dyslipidemia, n (%)",
    "Antihypertensive medication use, n (%)"
  )
  bind_cols(tibble(Characteristic = variables), lapply(sets, describe))
}


# ============================================================================
# S07 TO S09. SHARED AND BP-SPECIFIC ASSOCIATIONS
# ============================================================================

# Format shared (S07) or BP-specific (S08–S09) PheWAS tables with incidence rates, HRs and E-values.
discovery <- function(bp) {
  hits <- vim_results() |>
    filter(cross_supported) |>
    add_count(phecode, name = "types")
  x <- hits |>
    filter(types == length(.env$bp), .data$bp == .env$bp[1]) |>
    arrange(category == "Other", category, p, phecode)
  out <- x |>
    transmute(Category = category, `Phenotype (Phecode)` = label(phenotype, phecode),
              Total = n, Events = n_events, `Person-years` = round(years, 2),
              `Incidence rate (95% CI) per 1,000 person-years` = rate(n_events, years))
  for (type in bp) {
    estimates <- filter(hits, .data$bp == type)
    z <- estimates[match(x$phecode, estimates$phecode), ] |>
      transmute(`Adjusted HR (95% CI)` = effect(hr, lower_95, upper_95),
                `P-value` = p, FDR = p_fdr, `E-value (HR)` = round(evalue_point, 2),
                `E-value (CI)` = round(evalue_ci_limit, 2))
    if (length(bp) == 2) names(z) <- paste0(type, "-VIM ", names(z))
    out <- bind_cols(out, z)
  }
  out
}

s07 <- function() discovery(c("SBPV", "DBPV"))
s08 <- function() discovery("SBPV")
s09 <- function() discovery("DBPV")


# ============================================================================
# S10. TWO-YEAR LAG SENSITIVITY ANALYSIS
# ============================================================================

s10 <- function() {
  sensitivity("./work/lag_2y.rds") |>
    transmute(`Phenotype (Phecode)` = label(phenotype, phecode), BPV,
              `Events / Total` = paste(number(n_events), "/", number(n)),
              `HR (95% CI)` = effect(hr, lower_95, upper_95), `P-value` = p, FDR = p_fdr)
}


# ============================================================================
# S11. TIME-SPECIFIC HAZARD RATIOS
# ============================================================================

s11 <- function() {
  sensitivity("./work/period_hr.rds") |>
    transmute(`Phenotype (Phecode)` = label(phenotype, phecode), BPV,
              `VIM PH test P-value` = ph_p_exposure,
              `0–5 years, HR (95% CI)` = effect(hr_0to5, lower_95_0to5, upper_95_0to5),
              `After 5 years, HR (95% CI)` = effect(hr_after5, lower_95_after5, upper_95_after5),
              `Interaction P-value` = p_time_interaction)
}


# ============================================================================
# S12. INCIDENT DISEASE RISK ACROSS BPV GROUPS
# ============================================================================

s12 <- function() {
  hr <- read_csv("./work/bpv_group_hr.csv", col_types = cols(phecode = col_character()))
  followup <- readRDS("./work/disease_followup.rds")
  cohort <- readRDS("./work/analysis_cohort.rds")
  stopifnot(identical(followup$ID, cohort$ID))
  codes <- hr |>
    distinct(phecode, category) |>
    mutate(category = system_name(category)) |>
    arrange(category == "Other", category, phecode)
  bind_rows(lapply(codes$phecode, function(code) {
    fit <- filter(hr, phecode == code)
    title <- label(fit$phenotype[1], code)
    rows <- lapply(groups, function(g) {
      i <- which(followup$eligible[, code] & cohort$BPV_group == g)
      events <- sum(followup$event[i, code])
      years <- sum(followup$time_days[i, code]) / 365.25
      est <- filter(fit, comparison == paste(g, "vs LL"))
      tibble(`Phenotype / BPV group` = paste0("  ", g), Total = length(i), Events = events,
        `Person-years` = round(years, 2), `Incidence rate (95% CI) per 1,000 person-years` = rate(events, years),
        `Adjusted HR (95% CI)` = if (g == "LL") "Reference" else effect(est$hr, est$lower_95, est$upper_95),
        `P-value` = if (g == "LL") "—" else if (est$p < .001) "<0.001" else sprintf("%.3f", est$p))
    })
    bind_rows(tibble(`Phenotype / BPV group` = title), rows)
  }))
}


# ============================================================================
# S13. COMORBIDITY ASSOCIATIONS
# ============================================================================

s13 <- function() {
  pair <- function(x, y) paste(pmin(x, y), pmax(x, y))
  cases <- network("temporal_direction") |>
    transmute(key = pair(x, y), both = nontemporal + forward + reverse)
  network("comorbidity") |>
    filter(comorbidity_p_significance, comorbidity_beta > 0) |>
    order_pairs() |>
    mutate(key = pair(phecode_d1, phecode_d2)) |>
    left_join(cases, by = "key") |>
    transmute(`Disease 1 (Phecode)` = label(disease_d1, phecode_d1),
              `Disease 2 (Phecode)` = label(disease_d2, phecode_d2),
              `Cases with both` = both, `OR (95% CI)` = effect(OR, lower_95, upper_95), FDR = q)
}


# ============================================================================
# S14. TEMPORAL DISEASE TRAJECTORIES
# ============================================================================

s14 <- function() {
  directions <- network("temporal_direction") |>
    select(x, y, forward, reverse, direction_fdr = q)
  trajectories() |>
    order_pairs() |>
    left_join(directions, by = c("phecode_d1" = "x", "phecode_d2" = "y")) |>
    transmute(`Earlier disease, D1 (Phecode)` = label(disease_d1, phecode_d1),
              `Later disease, D2 (Phecode)` = label(disease_d2, phecode_d2),
              `D1 first, n` = forward, `D2 first, n` = reverse, `Direction FDR` = direction_fdr,
              `Matched OR (95% CI)` = effect(OR, lower_95, upper_95), `Model FDR` = q)
}


# ============================================================================
# S15. MODULE MEMBERSHIP AND NETWORK CONNECTIVITY
# ============================================================================

s15 <- function() {
  network("module_membership") |>
    arrange(module, phenotype) |>
    transmute(Module = coalesce(as.character(module), "—"),
              `Phenotype (Phecode)` = label(phenotype, phecode),
              `Incident cases, n` = N_cases_exposed, Degree = degree, Strength = strength)
}


# ============================================================================
# S16. COMPOSITION AND STABILITY OF COMORBIDITY MODULES
# ============================================================================

s16 <- function() {
  modules <- network("module_membership") |> filter(!is.na(module))
  edges <- trajectories()
  stability <- network("module_jaccard")
  bind_rows(lapply(sort(unique(modules$module)), function(i) {
    ids <- modules$phecode[modules$module == i]
    within <- filter(edges, phecode_d1 %in% ids, phecode_d2 %in% ids)
    q <- quantile(stability$best_overlap_jaccard[stability$module == i], c(.5, .25, .75))
    tibble(Module = i, `Phenotypes, n` = length(ids),
      `Trajectory phenotypes, n` = length(union(within$phecode_d1, within$phecode_d2)),
      `Jaccard, median (IQR)` = sprintf("%.3f (%.3f–%.3f)", q[1], q[2], q[3]))
  }))
}


# ============================================================================
# S17. LOUVAIN STABILITY ACROSS RANDOM SEEDS
# ============================================================================

s17 <- function() {
  network("louvain_100_seeds") |>
    arrange(seed) |>
    transmute(`Random seed` = seed, `Weighted modularity (Q)` = Q, `Modules, n` = n_modules,
              `ARI vs reference` = ARI_to_selected)
}


# ============================================================================
# EXPORT THE SELECTED TABLE
# ============================================================================

result <- get(table_id, mode = "function")()
write_xlsx(result, file.path("./tables", paste0(table_id, ".xlsx")))
