# utils.R
# ------------------------------------------------------------------
# Shared functions for the AD longitudinal MCF/AUC analysis.
#
# Centralizes logic that was duplicated across:
#   PAC_data.R, PAC_boot.R, PAC_apoe4.R, PAC_apoe4_boot.R,
#   PACC_CDR.R, PACC_CDR_boot.R, PACC_CDR_apoe_boot.R
#
# Four core pieces (per project notes), in this order below:
#   1. Bootstrap resampling (subject-level, with duplicate-ID handling)
#   2. MCF calculation (per transition-type dataset construction +
#      reda::mcf() call + mapping onto a common time grid)
#   3. LOCF imputation
#   4. AUC via trapezoidal integration (pracma::trapz)
#
# Plus two supporting pieces needed to actually use the above:
#   - weighted MCF summation across transition types
#   - bootstrap percentile confidence intervals
#
# NOT included here (left as a separate decision):
#   - the makeCluster/clusterExport/parLapply parallel-execution
#     boilerplate repeated in the *_boot.R scripts. Wrapping that up
#     safely requires careful handling of clusterExport()'s envir
#     argument, and it isn't one of the four core shared pieces
#     identified, so it's left as-is for now pending a separate
#     decision on whether to centralize it.
# ------------------------------------------------------------------

library(dplyr)
library(reda)
library(boot)
library(pracma)


#### 1. Bootstrap resampling ####

# Identity-style statistic passed to boot::boot(); returns the resampled
# index draw as-is (subject-level resampling, not record-level).
bootstrap_resampling <- function(data, indices) {
  data[indices, drop = FALSE]
}

# Run subject-level bootstrap resampling over a vector of unique IDs.
# Equivalent to the `boot(data = unique_ids, statistic = bootstrap_resampling, R = ...)`
# call repeated in each *_boot.R script.
run_bootstrap_ids <- function(ids, R = 5000, seed = 123) {
  set.seed(seed)
  boot(data = ids, statistic = bootstrap_resampling, R = R)
}

# Reconstruct one bootstrap sample's full dataset from a vector of resampled
# IDs. Subjects drawn more than once get a "_n" suffix appended to their ID
# so the recurrent-event model treats repeated draws as distinct subjects.
# This is the `process_sample()` logic from PAC_boot.R / PAC_apoe4_boot.R /
# PACC_CDR_boot.R / PACC_CDR_apoe_boot.R, unified to take source_data as an
# explicit argument rather than relying on a closure over a global.
reconstruct_bootstrap_sample <- function(resampled_ids, source_data, id_col = "ID") {
  id_count <- list()
  bind_rows(lapply(resampled_ids, function(id) {
    if (is.null(id_count[[id]])) {
      id_count[[id]] <<- 1
    } else {
      id_count[[id]] <<- id_count[[id]] + 1
    }
    matches <- source_data[source_data[[id_col]] == id, ]
    if (id_count[[id]] > 1) {
      matches[[id_col]] <- paste0(id, "_", id_count[[id]] - 1)
    }
    matches
  }))
}


#### 2. MCF calculation ####

# Build one censoring row per subject at their last observed time, with the
# event indicator forced to 0. Standardized here on slice_max(..., with_ties
# = FALSE); the original scripts used either this or an equivalent
# arrange()+slice_tail(n=1) pattern -- functionally the same as long as each
# subject has a unique max time.
make_censor_rows <- function(data, id_col = "ID", time_col, event_col = "event") {
  data %>%
    group_by(.data[[id_col]]) %>%
    slice_max(.data[[time_col]], n = 1, with_ties = FALSE) %>%
    ungroup() %>%
    mutate("{event_col}" := 0)
}

# Build a transition/type-specific dataset with censoring rows added. This
# replicates the "no_event_merged" construction used in every script:
#   (1) all records where type_col == type_value
#   (2) one extra censoring row per subject who had that type (end of follow-up)
#   (3) censoring rows (from `censor_rows`) for subjects who never had that type
build_type_dataset <- function(data, type_value, type_col, id_col = "ID",
                                time_col, event_col = "event", censor_rows) {
  filtered <- data %>% filter(.data[[type_col]] == type_value)

  last_entries <- filtered %>%
    group_by(.data[[id_col]]) %>%
    slice_max(.data[[time_col]], n = 1, with_ties = FALSE) %>%
    ungroup() %>%
    mutate("{event_col}" := 0)

  combined <- bind_rows(filtered, last_entries)

  extra_censor <- censor_rows %>%
    anti_join(combined, by = c(id_col, time_col))

  bind_rows(combined, extra_censor) %>%
    arrange(.data[[id_col]], .data[[time_col]])
}

# Fit the Nelson-Aalen MCF estimator (reda::mcf) for one transition/type
# dataset and return its @MCF slot (data frame with $time, $MCF, ...).
compute_type_mcf <- function(dataset, time_col, id_col = "ID", event_col = "event") {
  formula_str <- paste0("Recur(", time_col, ", ", id_col, ", ", event_col, ") ~ 1")
  mcf_result  <- mcf(stats::as.formula(formula_str), data = dataset)
  mcf_result@MCF
}

# Map a single type's MCF estimate onto a common time grid, producing a
# tidy 3-column frame (time, mcf_values, type) with NA where that type had
# no estimate at a given grid point (to be LOCF-filled afterward).
#
# round_digits: the CDR scripts round both sides to 1 decimal before
# matching (continuous month values don't always land exactly on the grid);
# the PAC/diagnosis scripts match exactly. Pass round_digits = 1 for CDR-style
# matching, leave NULL for exact matching.
map_mcf_to_grid <- function(mcf_est, time_points, type_label, round_digits = NULL) {
  out <- data.frame(
    time       = time_points,
    mcf_values = NA_real_,
    type       = as.character(type_label)
  )
  if (nrow(mcf_est) == 0) return(out)

  grid_match <- if (is.null(round_digits)) time_points else round(time_points, round_digits)
  est_match  <- if (is.null(round_digits)) mcf_est$time else round(mcf_est$time, round_digits)

  match_idx <- match(est_match, grid_match)
  valid     <- !is.na(match_idx)
  out$mcf_values[match_idx[valid]] <- mcf_est$MCF[valid]
  out
}


#### 3. LOCF imputation ####

# Last-observation-carried-forward fill. Replaces the repeated
#   for (j in 2:nrow(filtered_data)) {
#     if (is.na(filtered_data$mcf_values[j])) filtered_data$mcf_values[j] <- filtered_data$mcf_values[j - 1]
#   }
# loop. Position 1 is left untouched if NA, matching the original behavior.
locf_fill <- function(x) {
  for (j in seq_along(x)[-1]) {
    if (is.na(x[j])) x[j] <- x[j - 1]
  }
  x
}

# Apply LOCF within each `type` group of a long-format MCF data frame
# (time, mcf_values, type -- as produced by stacking map_mcf_to_grid()
# outputs), then collapse to a single weighted-sum series across types per
# time point.
#
# weights: either a named vector mapping type -> weight (diagnosis
# transitions), or a function applied to the type column (CDR uses the score
# itself as the weight: weights = as.numeric).
compute_weighted_mcf <- function(mcf_df, weights) {
  filled <- mcf_df %>%
    group_by(type) %>%
    arrange(time, .by_group = TRUE) %>%
    mutate(mcf_values = locf_fill(mcf_values)) %>%
    ungroup()

  weight_vals <- if (is.function(weights)) {
    weights(filled$type)
  } else {
    weights[as.character(filled$type)]
  }

  filled %>%
    mutate(weighted_mcf = as.numeric(mcf_values) * as.numeric(weight_vals)) %>%
    group_by(time) %>%
    summarise(sum_weighted_mcf = sum(weighted_mcf, na.rm = TRUE), .groups = "drop")
}

# Weight scheme for diagnosis transitions (PAC_data.R / PAC_apoe4.R /
# PAC_boot.R / PAC_apoe4_boot.R), matching the original case_when() mapping.
pac_transition_weights <- c(
  CN2MCI = 1,  MCI2AD = 1,
  MCI2CN = -1, AD2MCI = -1,
  CN2AD  = 2,
  AD2CN  = -2
)

# Weight scheme for CDR analysis (PACC_CDR*.R): the CDR score itself is the
# weight, since `type` values there are the CDR scores (0, 0.5, 1, ..., 3).
cdr_weights <- function(type) as.numeric(type)

# End-to-end weighted MCF computation for one dataset (one bootstrap sample,
# one APOE4 stratum, or the full population) across all type values. Wraps
# build_type_dataset() + compute_type_mcf() + map_mcf_to_grid() +
# compute_weighted_mcf() into the single call used repeatedly throughout
# PAC_data.R / PAC_apoe4.R / PACC_CDR.R and all *_boot.R scripts.
#
# Returns NULL if there are no rows or no events at all in `data` -- used by
# the bootstrap scripts to skip empty/degenerate resamples.
#
# DECISION (confirmed): this guard is applied uniformly across all four
# bootstrap call sites (PAC_boot.R, PAC_apoe4_boot.R, PACC_CDR_boot.R,
# PACC_CDR_apoe_boot.R), even though only PACC_CDR_apoe_boot.R's original
# compute_cdr_mcf_sample() included it. The other three scripts had no such
# guard and would call reda::mcf() directly on an all-censored, zero-event
# dataset in this (extremely unlikely with realistic sample sizes) scenario
# -- untested here whether that errors or returns gracefully. We chose to
# apply the guard everywhere as a safety net rather than risk a multi-hour
# 5000-resample bootstrap run crashing on one degenerate sample. Practical
# effect: a sample skipped this way is excluded from that bootstrap's CI
# pool, rather than contributing an all-zero MCF/AUC like the unguarded
# original scripts would. This was a deliberate, discussed trade-off, not
# an oversight -- see verify_utils_PAC_boot.R for how it surfaced.
compute_grouped_mcf <- function(data, type_values, type_col, time_points,
                                 weights, id_col = "ID", time_col,
                                 event_col = "event", round_digits = NULL) {
  if (nrow(data) == 0 || sum(data[[event_col]], na.rm = TRUE) == 0) {
    return(NULL)
  }

  censor_rows <- make_censor_rows(data, id_col, time_col, event_col)

  mcf_long <- bind_rows(lapply(type_values, function(tv) {
    type_data <- build_type_dataset(data, tv, type_col, id_col, time_col, event_col, censor_rows)
    if (sum(type_data[[event_col]], na.rm = TRUE) == 0) {
      return(map_mcf_to_grid(
        data.frame(time = numeric(0), MCF = numeric(0)),
        time_points, tv, round_digits
      ))
    }
    mcf_est <- compute_type_mcf(type_data, time_col, id_col, event_col)
    map_mcf_to_grid(mcf_est, time_points, tv, round_digits)
  }))

  compute_weighted_mcf(mcf_long, weights)
}


#### 4. AUC via trapezoidal integration ####

# Compute AUC (cumulative disease burden) at each tau via pracma::trapz,
# integrating sum_weighted_mcf over time from the start up to tau.
# @param mcf2 data frame with columns time, sum_weighted_mcf
# @param tau_values vector of tau cut points to evaluate AUC at
compute_auc_series <- function(mcf2, tau_values) {
  bind_rows(lapply(tau_values, function(tau) {
    mcf_tau <- subset(mcf2, time <= tau)
    data.frame(tau = tau, auc = pracma::trapz(mcf_tau$time, mcf_tau$sum_weighted_mcf))
  }))
}


#### Supporting: bootstrap percentile confidence intervals ####

# 95% (by default) percentile bootstrap CI for a value column, grouped by a
# key column (e.g. time or tau). Used for both MCF and AUC bootstrap results
# across every *_boot.R script.
compute_percentile_ci <- function(df, group_col, value_col,
                                   probs = c(0.025, 0.975), include_mean = FALSE) {
  if (include_mean) {
    df %>%
      group_by(.data[[group_col]]) %>%
      summarise(
        ci_lower = quantile(.data[[value_col]], probs[1], na.rm = TRUE),
        ci_upper = quantile(.data[[value_col]], probs[2], na.rm = TRUE),
        mean_val = mean(.data[[value_col]], na.rm = TRUE),
        .groups  = "drop"
      )
  } else {
    df %>%
      group_by(.data[[group_col]]) %>%
      summarise(
        ci_lower = quantile(.data[[value_col]], probs[1], na.rm = TRUE),
        ci_upper = quantile(.data[[value_col]], probs[2], na.rm = TRUE),
        .groups  = "drop"
      )
  }
}
