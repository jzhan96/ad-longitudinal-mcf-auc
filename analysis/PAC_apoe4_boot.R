# analysis/PAC_apoe4_boot.R
# ------------------------------------------------------------------
# APOE4-stratified diagnosis-transition (PAC) bootstrap CI computation,
# including the between-group difference CI.
#
# Produces results/PACC_apoe_ci.csv and results/PACC_auc_apoe_ci.csv,
# which analysis/PAC_apoe4.R reads back in for its plots. Run this
# before analysis/PAC_apoe4.R.
#
# Resampling structure: resamples ONCE from the full eligible population,
# then stratifies each bootstrap sample into apoe4==1/0 -- preserves
# group pairing for valid difference CI, consistent with the manuscript
# methods and with PACC_CDR_apoe_boot.R. This replaces an earlier
# version that ran two separate stratified bootstraps (one per group),
# which was inconsistent with the manuscript description:
#   "stratification into carrier and non-carrier groups was performed
#    within each bootstrap sample after resampling"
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

# Load the full dataset -- resampling from the full population before
# stratifying, consistent with the manuscript bootstrap description.
data <- read.csv("data/AUC_data.csv")

type_values <- c('CN2MCI', 'MCI2AD', 'MCI2CN', 'AD2MCI', 'CN2AD', 'AD2CN')

#### Bootstrap Resampling on the Full Population ####

num_resamples <- 5000
unique_ids    <- unique(data$ID)
bootstrap_results <- run_bootstrap_ids(unique_ids, R = num_resamples, seed = 123)

num_cores <- detectCores() - 1
cl <- makeCluster(num_cores)
clusterExport(cl, list("data", "bootstrap_results"))
clusterEvalQ(cl, {
  library(dplyr)
  source("utils.R")
})

final_data_list <- parLapply(cl, 1:num_resamples, function(i) {
  reconstruct_bootstrap_sample(bootstrap_results$t[i, ], data, id_col = "ID")
})

stopCluster(cl)

#### Bootstrap: APOE-Stratified Weighted MCF + AUC ####

all_time_points <- sort(unique(data$months))

cl <- makeCluster(num_cores)
clusterExport(cl, list("final_data_list", "type_values", "all_time_points"))
clusterEvalQ(cl, {
  library(dplyr)
  library(reda)
  library(pracma)
  source("utils.R")
})

run_group <- function(group_data) {
  mcf2 <- compute_grouped_mcf(
    data         = group_data,
    type_values  = type_values,
    type_col     = "type",
    time_points  = all_time_points,
    weights      = pac_transition_weights,
    id_col       = "ID",
    time_col     = "months",
    event_col    = "event",
    round_digits = 1
  )
  if (is.null(mcf2)) return(NULL)
  list(mcf2 = mcf2, auc_results = compute_auc_series(mcf2, all_time_points))
}
clusterExport(cl, "run_group")

# Each worker splits its bootstrap sample into APOE4 strata and computes
# weighted MCF/AUC for each group -- same draw feeds both groups, ensuring
# valid paired difference CI downstream.
bootstrap_apoe_results <- parLapply(cl, final_data_list, function(sample_data) {
  list(
    group1 = run_group(sample_data %>% filter(apoe4 == 1)),
    group0 = run_group(sample_data %>% filter(apoe4 == 0))
  )
})

stopCluster(cl)
cat("Bootstrap APOE PAC MCF complete:", length(bootstrap_apoe_results), "samples\n")

#### Extract Results ####

group1_results <- lapply(bootstrap_apoe_results, function(x) x$group1)
group0_results <- lapply(bootstrap_apoe_results, function(x) x$group0)

# Drop any resamples where either group had zero events (see the DECISION
# note in utils.R). For the paired difference CI, both groups must be
# dropped together if either is NULL -- mismatched draws would invalidate
# the pairing.
null_either <- mapply(function(g1, g0) is.null(g1) || is.null(g0),
                      group1_results, group0_results)
n_skipped <- sum(null_either)
if (n_skipped > 0) {
  cat("NOTE:", n_skipped, "of", num_resamples,
      "resamples dropped (at least one group had zero events).\n")
}
group1_results <- group1_results[!null_either]
group0_results <- group0_results[!null_either]

mcf3_list_for_group1 <- lapply(group1_results, function(x) x$mcf2)
mcf3_list_for_group0 <- lapply(group0_results, function(x) x$mcf2)
bootstrap_auc_results1 <- lapply(group1_results, function(x) x$auc_results)
bootstrap_auc_results0 <- lapply(group0_results, function(x) x$auc_results)

#### CI Computation ####

# Paired AUC difference (valid because both groups come from the same draw)
diff_auc_results <- lapply(seq_along(bootstrap_auc_results1), function(i) {
  inner_join(bootstrap_auc_results1[[i]],
             bootstrap_auc_results0[[i]],
             by = "tau", suffix = c("_1", "_0")) %>%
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

diff_auc_ci <- compute_percentile_ci(combined_auc_diff, "tau", "sum_diff")

combined_auc_ci <- auc_ci_results1 %>%
  rename(ci_lower_1 = ci_lower, ci_upper_1 = ci_upper, mean_auc_1 = mean_auc) %>%
  full_join(
    auc_ci_results0 %>%
      rename(ci_lower_0 = ci_lower, ci_upper_0 = ci_upper, mean_auc_0 = mean_auc),
    by = "tau"
  ) %>%
  full_join(
    diff_auc_ci %>% rename(ci_lower_diff = ci_lower, ci_upper_diff = ci_upper),
    by = "tau"
  )

# Paired MCF difference
diff_results <- lapply(seq_along(mcf3_list_for_group1), function(i) {
  inner_join(mcf3_list_for_group1[[i]],
             mcf3_list_for_group0[[i]],
             by = "time", suffix = c("_1", "_0")) %>%
    mutate(sum_diff = sum_weighted_mcf_1 - sum_weighted_mcf_0) %>%
    select(time, sum_diff)
})
combined_diff <- bind_rows(diff_results)

ci_results1 <- compute_percentile_ci(
  bind_rows(mcf3_list_for_group1), "time", "sum_weighted_mcf"
)
ci_results0 <- compute_percentile_ci(
  bind_rows(mcf3_list_for_group0), "time", "sum_weighted_mcf"
)
diff_ci_results <- compute_percentile_ci(combined_diff, "time", "sum_diff")

combined_ci <- ci_results1 %>%
  rename(ci_lower_1 = ci_lower, ci_upper_1 = ci_upper) %>%
  full_join(
    ci_results0 %>% rename(ci_lower_0 = ci_lower, ci_upper_0 = ci_upper),
    by = "time"
  ) %>%
  full_join(
    diff_ci_results %>% rename(ci_lower_diff = ci_lower, ci_upper_diff = ci_upper),
    by = "time"
  )

write.csv(combined_ci,     "results/PACC_apoe_ci.csv",     row.names = FALSE)
write.csv(combined_auc_ci, "results/PACC_auc_apoe_ci.csv", row.names = FALSE)
