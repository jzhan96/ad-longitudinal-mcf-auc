# analysis/PACC_CDR_boot.R
# ------------------------------------------------------------------
# Population-level CDR-change bootstrap CI computation.
#
# Produces results/cdr_mcf_ci.csv and results/cdr_auc_ci.csv, which
# analysis/PACC_CDR.R reads back in to plot the population-level CDR
# MCF/AUC curves with 95% bootstrap confidence bands. Run this before
# analysis/PACC_CDR.R.
#
# Parallel structure (makeCluster/clusterExport/parLapply) is unchanged
# from the original script -- only the per-worker computation now calls
# into utils.R. Workers load utils.R via source("utils.R") inside
# clusterEvalQ(); run this script with the repo root as your working
# directory.
# ------------------------------------------------------------------

library(dplyr)
library(reda)
library(boot)
library(parallel)
library(pracma)
source("utils.R")

data        <- read.csv("data/cdr_final.csv")
type_values <- c(0, 0.5, 1, 1.5, 2, 2.5, 3)

#### Bootstrap Resampling Setup ####

num_resamples <- 5000
unique_ids <- unique(data$ID)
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

#### Bootstrap: CDR-Weighted MCF + AUC Computation (Parallel) ####

cdr_time_points <- sort(unique(data$month[data$month <= 255]))

cl <- makeCluster(num_cores)
clusterExport(cl, list("final_data_list", "type_values", "cdr_time_points"))
clusterEvalQ(cl, {
  library(dplyr)
  library(reda)
  library(pracma)
  source("utils.R")
})

# Each worker processes one complete bootstrap sample via utils.R: builds
# the 7 CDR-value datasets, estimates MCF, applies CDR weights, and
# integrates AUC -- all inside compute_grouped_mcf()/compute_auc_series().
#
# round_digits = 1 matches this script's original rounding behavior
# (unlike the non-bootstrap population-level section in PACC_CDR.R, which
# originally matched exactly -- now also standardized to round_digits = 1).
bootstrap_full_results <- parLapply(cl, final_data_list, function(data_sample) {
  mcf2 <- compute_grouped_mcf(
    data         = data_sample,
    type_values  = type_values,
    type_col     = "cdr",
    time_points  = cdr_time_points,
    weights      = cdr_weights,
    id_col       = "ID",
    time_col     = "month",
    event_col    = "event",
    round_digits = 1
  )
  if (is.null(mcf2)) return(NULL)  # degenerate resample: zero events across all 7 CDR values

  list(
    mcf2        = mcf2,
    auc_results = compute_auc_series(mcf2, cdr_time_points)
  )
})

stopCluster(cl)

# Drop any resamples skipped by compute_grouped_mcf()'s zero-event guard
# (see the DECISION note in utils.R) before pooling for the CI.
n_skipped <- sum(sapply(bootstrap_full_results, is.null))
if (n_skipped > 0) {
  cat("NOTE:", n_skipped, "of", num_resamples, "resamples had zero events across",
      "all 7 CDR values and were excluded from the CI pool below.\n")
}
bootstrap_full_results <- bootstrap_full_results[!sapply(bootstrap_full_results, is.null)]
cat("Bootstrap CDR MCF complete:", length(bootstrap_full_results), "usable samples\n")

#### Extract Results and Compute CI ####

mcf3_list   <- lapply(bootstrap_full_results, function(x) x$mcf2)
auc_list_bs <- lapply(bootstrap_full_results, function(x) x$auc_results)

ci_results <- compute_percentile_ci(
  bind_rows(mcf3_list), group_col = "time", value_col = "sum_weighted_mcf"
)

ci_auc_results <- compute_percentile_ci(
  bind_rows(auc_list_bs), group_col = "tau", value_col = "auc", include_mean = TRUE
) %>%
  rename(mean_auc = mean_val)

write.csv(ci_results, "results/cdr_mcf_ci.csv", row.names = FALSE)
write.csv(ci_auc_results, "results/cdr_auc_ci.csv", row.names = FALSE)
