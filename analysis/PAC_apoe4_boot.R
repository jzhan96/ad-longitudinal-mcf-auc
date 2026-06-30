# analysis/PAC_apoe4_boot.R
# ------------------------------------------------------------------
# APOE4-stratified diagnosis-transition (PAC) bootstrap CI computation,
# including the between-group difference CI.
#
# Produces results/PACC_apoe_ci.csv and results/PACC_auc_apoe_ci.csv,
# which analysis/PAC_apoe4.R reads back in for its plots. Run this
# before analysis/PAC_apoe4.R.
#
# Note: unlike the original script, this reads apoe_1/apoe_0 directly
# from data/AUC_data.csv (filtering on apoe4) instead of from
# results/apoe1.csv / results/apoe0.csv -- removes a circular dependency
# where PAC_apoe4.R needed to run first to produce those files, but also
# needed this script's CI output for its own plots. Both scripts now
# only depend on data/AUC_data.csv.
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
library(tidyr)
library(pracma)
source("utils.R")

data <- read.csv("data/AUC_data.csv")
apoe_1 <- data %>% filter(apoe4 == 1)
apoe_0 <- data %>% filter(apoe4 == 0)

type_values <- c('CN2MCI', 'MCI2AD', 'MCI2CN', 'AD2MCI', 'CN2AD', 'AD2CN')

#### Stratified Bootstrap Resampling ####

num_resamples <- 5000

unique_ids_1 <- unique(apoe_1$ID)
unique_ids_0 <- unique(apoe_0$ID)

bootstrap_results_1 <- run_bootstrap_ids(unique_ids_1, R = num_resamples, seed = 123)
bootstrap_results_0 <- run_bootstrap_ids(unique_ids_0, R = num_resamples, seed = 123)

num_cores <- detectCores() - 1
cl <- makeCluster(num_cores)
clusterExport(cl, list("apoe_1", "apoe_0", "bootstrap_results_1", "bootstrap_results_0"))
clusterEvalQ(cl, {
  library(dplyr)
  source("utils.R")
})

final_data_list_1 <- parLapply(cl, 1:num_resamples, function(i) {
  reconstruct_bootstrap_sample(bootstrap_results_1$t[i, ], apoe_1, id_col = "ID")
})

final_data_list_0 <- parLapply(cl, 1:num_resamples, function(i) {
  reconstruct_bootstrap_sample(bootstrap_results_0$t[i, ], apoe_0, id_col = "ID")
})

stopCluster(cl)

#### Bootstrap: APOE-Stratified Weighted MCF + AUC Computation ####

all_time_points_apoe <- sort(unique(data$months))

cl <- makeCluster(num_cores)
clusterExport(cl, list("final_data_list_1", "final_data_list_0", "type_values", "all_time_points_apoe"))
clusterEvalQ(cl, {
  library(dplyr)
  library(reda)
  library(pracma)
  source("utils.R")
})

# round_digits = 1: per our decision to standardize grid-matching across
# both analysis lines on rounding to 1 decimal (this originally matched
# exactly, with no rounding).
run_sample <- function(sample_data) {
  mcf2 <- compute_grouped_mcf(
    data         = sample_data,
    type_values  = type_values,
    type_col     = "type",
    time_points  = all_time_points_apoe,
    weights      = pac_transition_weights,
    id_col       = "ID",
    time_col     = "months",
    event_col    = "event",
    round_digits = 1
  )
  if (is.null(mcf2)) return(NULL)
  list(mcf2 = mcf2, auc_results = compute_auc_series(mcf2, all_time_points_apoe))
}

bootstrap_full_results_1 <- parLapply(cl, final_data_list_1, run_sample)
bootstrap_full_results_0 <- parLapply(cl, final_data_list_0, run_sample)

stopCluster(cl)

# Drop any resamples skipped by compute_grouped_mcf()'s zero-event guard
# (see the DECISION note in utils.R) before pooling for the CI.
n_skipped_1 <- sum(sapply(bootstrap_full_results_1, is.null))
n_skipped_0 <- sum(sapply(bootstrap_full_results_0, is.null))
if (n_skipped_1 > 0) cat("NOTE: APOE4 carrier group --", n_skipped_1, "of", num_resamples,
                          "resamples had zero events and were excluded.\n")
if (n_skipped_0 > 0) cat("NOTE: Non-carrier group --", n_skipped_0, "of", num_resamples,
                          "resamples had zero events and were excluded.\n")

bootstrap_full_results_1 <- bootstrap_full_results_1[!sapply(bootstrap_full_results_1, is.null)]
bootstrap_full_results_0 <- bootstrap_full_results_0[!sapply(bootstrap_full_results_0, is.null)]

mcf3_list_for_group1 <- lapply(bootstrap_full_results_1, function(x) x$mcf2)
mcf3_list_for_group0 <- lapply(bootstrap_full_results_0, function(x) x$mcf2)
bootstrap_auc_results1 <- lapply(bootstrap_full_results_1, function(x) x$auc_results)
bootstrap_auc_results0 <- lapply(bootstrap_full_results_0, function(x) x$auc_results)

#### Bootstrap: AUC and CI Computation, Including Group Difference ####
#
# NOTE: if n_skipped_1 != n_skipped_0, the two groups have different
# numbers of usable resamples and can no longer be paired index-for-index
# for the difference CI below. With realistic sample sizes this guard
# should essentially never fire (see utils.R), but if it ever does and
# the counts differ, the diff_auc_results / diff_results below would need
# revisiting -- flagging this rather than silently mismatching draws.
if (length(bootstrap_full_results_1) != length(bootstrap_full_results_0)) {
  stop("Carrier and non-carrier groups have different numbers of usable ",
       "bootstrap samples after the zero-event guard -- paired difference ",
       "CI below assumes matched draws. Stopping rather than silently ",
       "mismatching samples; let's decide how to handle this if it happens.")
}

diff_auc_results <- lapply(seq_along(bootstrap_auc_results1), function(i) {
  mcf1 <- bootstrap_auc_results1[[i]]
  mcf0 <- bootstrap_auc_results0[[i]]
  inner_join(mcf1, mcf0, by = "tau", suffix = c("_1", "_0")) %>%
    mutate(sum_diff = auc_1 - auc_0) %>%
    select(tau, sum_diff)
})
combined_auc_diff <- bind_rows(diff_auc_results)

auc_ci_results1 <- compute_percentile_ci(
  bind_rows(bootstrap_auc_results1), "tau", "auc", include_mean = TRUE
) %>% rename(mean_auc = mean_val)

auc_ci_results0 <- compute_percentile_ci(
  bind_rows(bootstrap_auc_results0), "tau", "auc", include_mean = TRUE
) %>% rename(mean_auc = mean_val)

diff_auc_results <- compute_percentile_ci(combined_auc_diff, "tau", "sum_diff")

# Combine AUC CI results for both strata into one data frame
combined_auc_ci <- auc_ci_results1 %>%
  rename(ci_lower_1 = ci_lower, ci_upper_1 = ci_upper, mean_auc_1 = mean_auc) %>%
  full_join(
    auc_ci_results0 %>%
      rename(ci_lower_0 = ci_lower, ci_upper_0 = ci_upper, mean_auc_0 = mean_auc),
    by = "tau"
  ) %>%
  full_join(
    diff_auc_results %>%
      rename(ci_lower_diff = ci_lower, ci_upper_diff = ci_upper),
    by = "tau"
  )

# Compute 95% percentile CI for population at each visit time for each stratum
combined_mcf13 <- bind_rows(mcf3_list_for_group1)
combined_mcf03 <- bind_rows(mcf3_list_for_group0)

diff_results <- lapply(seq_along(mcf3_list_for_group1), function(i) {
  mcf1 <- mcf3_list_for_group1[[i]]
  mcf0 <- mcf3_list_for_group0[[i]]
  inner_join(mcf1, mcf0, by = "time", suffix = c("_1", "_0")) %>%
    mutate(sum_diff = sum_weighted_mcf_1 - sum_weighted_mcf_0) %>%
    select(time, sum_diff)
})
combined_diff <- bind_rows(diff_results)

ci_results1 <- compute_percentile_ci(combined_mcf13, "time", "sum_weighted_mcf")
ci_results0 <- compute_percentile_ci(combined_mcf03, "time", "sum_weighted_mcf")
diff_ci_results <- compute_percentile_ci(combined_diff, "time", "sum_diff")

# Combine Population-level CI results for both strata into one data frame
combined_ci <- ci_results1 %>%
  rename(ci_lower_1 = ci_lower, ci_upper_1 = ci_upper) %>%
  full_join(
    ci_results0 %>%
      rename(ci_lower_0 = ci_lower, ci_upper_0 = ci_upper),
    by = "time"
  ) %>%
  full_join(
    diff_ci_results %>%
      rename(ci_lower_diff = ci_lower, ci_upper_diff = ci_upper),
    by = "time"
  )

write.csv(combined_ci, "results/PACC_apoe_ci.csv", row.names = FALSE)
write.csv(combined_auc_ci, "results/PACC_auc_apoe_ci.csv", row.names = FALSE)
