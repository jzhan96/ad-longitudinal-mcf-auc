# analysis/PACC_CDR_apoe_boot.R
# ------------------------------------------------------------------
# APOE4-stratified CDR-change bootstrap CI computation, including the
# between-group difference CI is NOT computed here (the original script
# only produces per-stratum CI -- group-difference significance for CDR
# is assessed visually via the two CI bands, unlike the PAC line's
# PAC_apoe4_boot.R which does compute an explicit difference CI).
#
# Produces results/cdr_apoe_ci.csv and results/cdr_auc_apoe_ci.csv, which
# analysis/PACC_CDR.R reads back in for its APOE4-stratified plots. Run
# this before analysis/PACC_CDR.R.
#
# Resampling structure: resamples ONCE from the full cohort (same pool as
# PACC_CDR_boot.R's population-level bootstrap, including subjects with
# unknown apoe4 status), then stratifies each bootstrap sample into
# apoe4==1/0 -- this preserves group pairing, unlike PAC_apoe4_boot.R's
# two separate stratified bootstraps. Unchanged from the original design.
# (The original script's own comment said "APOE-eligible population", but
# its code didn't actually pre-filter on apoe4 -- this keeps the original
# code's real behavior, which is also the more consistent choice: same
# resampling pool as the population-level bootstrap.)
#
# Parallel structure (makeCluster/clusterExport/parLapply) is unchanged
# from the original -- only the per-worker computation now calls into
# utils.R. Workers load utils.R via source("utils.R") inside
# clusterEvalQ(); run this script with the repo root as your working
# directory.
# ------------------------------------------------------------------

library(dplyr)
library(reda)
library(boot)
library(parallel)
library(pracma)
source("utils.R")

# Load CDR data (the full cohort, same as PACC_CDR_boot.R's population-level
# bootstrap -- resampling from the same pool keeps the population-level and
# APOE4-stratified bootstraps consistent with each other). Subjects with
# unknown apoe4 status are included in the resampling pool, same as the
# original script; they simply don't end up in either stratum once each
# resample is split by apoe4 == 1 / apoe4 == 0 below.
data_apoe <- read.csv("data/cdr_final.csv")

type_values     <- c(0, 0.5, 1, 1.5, 2, 2.5, 3)
cdr_time_points <- sort(unique(data_apoe$month[data_apoe$month <= 255]))

#### Bootstrap Resampling on the Full Cohort ####
# Resample from the full cohort (same pool as the population-level
# bootstrap), then stratify by APOE4 within each bootstrap sample --
# preserves group pairing.
# APOE4 within each bootstrap sample -- preserves group pairing.

num_resamples <- 5000
unique_ids <- unique(data_apoe$ID)
bootstrap_results <- run_bootstrap_ids(unique_ids, R = num_resamples, seed = 123)

num_cores <- detectCores() - 1
cl <- makeCluster(num_cores)
clusterExport(cl, list("data_apoe", "bootstrap_results"))
clusterEvalQ(cl, {
  library(dplyr)
  source("utils.R")
})

final_data_list <- parLapply(cl, 1:num_resamples, function(i) {
  reconstruct_bootstrap_sample(bootstrap_results$t[i, ], data_apoe, id_col = "ID")
})

stopCluster(cl)

#### Parallel: APOE-Stratified CDR MCF + AUC ####

cl <- makeCluster(num_cores)
clusterExport(cl, list("final_data_list", "type_values", "cdr_time_points"))
clusterEvalQ(cl, {
  library(dplyr)
  library(reda)
  library(pracma)
  source("utils.R")
})

# Each worker splits its bootstrap sample into APOE4 strata and computes
# CDR-weighted MCF/AUC for each group via utils.R. round_digits = 1
# matches this script's original rounding behavior.
run_group <- function(group_data) {
  mcf2 <- compute_grouped_mcf(
    data         = group_data,
    type_values  = type_values,
    type_col     = "cdr",
    time_points  = cdr_time_points,
    weights      = cdr_weights,
    id_col       = "ID",
    time_col     = "month",
    event_col    = "event",
    round_digits = 1
  )
  if (is.null(mcf2)) return(NULL)
  list(mcf2 = mcf2, auc_results = compute_auc_series(mcf2, cdr_time_points))
}
clusterExport(cl, "run_group")

bootstrap_apoe_results <- parLapply(cl, final_data_list, function(sample_data) {
  list(
    group1 = run_group(sample_data %>% filter(apoe4 == 1)),
    group0 = run_group(sample_data %>% filter(apoe4 == 0))
  )
})

stopCluster(cl)
cat("Bootstrap APOE CDR MCF complete:", length(bootstrap_apoe_results), "samples\n")

#### Extract Results ####

group1_results <- lapply(bootstrap_apoe_results, function(x) x$group1)
group0_results <- lapply(bootstrap_apoe_results, function(x) x$group0)

# Drop samples skipped by compute_grouped_mcf()'s zero-event guard (see the
# DECISION note in utils.R). Each stratum is filtered independently --
# group1 and group0 don't need matched counts here since, unlike
# PAC_apoe4_boot.R, this script doesn't compute a paired difference CI.
n_skipped_1 <- sum(sapply(group1_results, is.null))
n_skipped_0 <- sum(sapply(group0_results, is.null))
if (n_skipped_1 > 0) cat("NOTE: APOE4 carrier group --", n_skipped_1, "of", num_resamples,
                          "resamples had zero events and were excluded.\n")
if (n_skipped_0 > 0) cat("NOTE: Non-carrier group --", n_skipped_0, "of", num_resamples,
                          "resamples had zero events and were excluded.\n")

group1_results <- group1_results[!sapply(group1_results, is.null)]
group0_results <- group0_results[!sapply(group0_results, is.null)]

mcf_list_1   <- lapply(group1_results, function(x) x$mcf2)
mcf_list_0   <- lapply(group0_results, function(x) x$mcf2)
auc_list_bs1 <- lapply(group1_results, function(x) x$auc_results)
auc_list_bs0 <- lapply(group0_results, function(x) x$auc_results)

#### Compute CI ####

# MCF CI for each stratum
ci_results_1 <- compute_percentile_ci(bind_rows(mcf_list_1), "time", "sum_weighted_mcf")
ci_results_0 <- compute_percentile_ci(bind_rows(mcf_list_0), "time", "sum_weighted_mcf")

# AUC CI for each stratum
auc_ci_1 <- compute_percentile_ci(bind_rows(auc_list_bs1), "tau", "auc", include_mean = TRUE) %>%
  rename(mean_auc = mean_val)
auc_ci_0 <- compute_percentile_ci(bind_rows(auc_list_bs0), "tau", "auc", include_mean = TRUE) %>%
  rename(mean_auc = mean_val)

# Combine all CI into single data frames
combined_ci <- ci_results_1 %>%
  rename(ci_lower_1 = ci_lower, ci_upper_1 = ci_upper) %>%
  full_join(
    ci_results_0 %>%
      rename(ci_lower_0 = ci_lower, ci_upper_0 = ci_upper),
    by = "time"
  )

combined_auc_ci <- auc_ci_1 %>%
  rename(ci_lower_1 = ci_lower, ci_upper_1 = ci_upper, mean_auc_1 = mean_auc) %>%
  full_join(
    auc_ci_0 %>%
      rename(ci_lower_0 = ci_lower, ci_upper_0 = ci_upper, mean_auc_0 = mean_auc),
    by = "tau"
  )

#### Save CI Results ####

write.csv(combined_ci, "results/cdr_apoe_ci.csv", row.names = FALSE)
write.csv(combined_auc_ci, "results/cdr_auc_apoe_ci.csv", row.names = FALSE)
