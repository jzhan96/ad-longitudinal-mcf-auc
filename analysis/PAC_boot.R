# analysis/PAC_boot.R
# ------------------------------------------------------------------
# Population-level diagnosis-transition (PAC) bootstrap CI computation.
#
# Produces results/PACC_mcf_ci.csv and results/PACC_mcf_auc_ci.csv, which
# analysis/PAC_data.R reads back in to plot the MCF/AUC curves with 95%
# bootstrap confidence bands. Run this before analysis/PAC_data.R.
#
# Parallel structure (makeCluster/clusterExport/parLapply) is unchanged
# from the original script -- only the per-worker computation now calls
# into utils.R instead of repeating the MCF/AUC/CI logic inline. Workers
# load utils.R themselves via source("utils.R") inside clusterEvalQ();
# this relies on each worker inheriting the master process's working
# directory (the default for local PSOCK clusters) -- run this script
# with the repo root as your working directory, same as everything else.
# ------------------------------------------------------------------

library(dplyr)
library(reda)
library(boot)
library(parallel)
library(pracma)
source("utils.R")

final_data  <- read.csv("data/AUC_data.csv")
type_values <- c('CN2MCI', 'MCI2AD', 'MCI2CN', 'AD2MCI', 'CN2AD', 'AD2CN')

#### Bootstrap Resampling Setup ####

num_resamples <- 5000
unique_ids <- unique(final_data$ID)
bootstrap_results <- run_bootstrap_ids(unique_ids, R = num_resamples, seed = 123)

num_cores <- detectCores() - 1
cl <- makeCluster(num_cores)
clusterExport(cl, list("final_data", "bootstrap_results"))
clusterEvalQ(cl, {
  library(dplyr)
  source("utils.R")
})

final_data_list <- parLapply(cl, 1:num_resamples, function(i) {
  reconstruct_bootstrap_sample(bootstrap_results$t[i, ], final_data, id_col = "ID")
})

stopCluster(cl)

#### Bootstrap: Weighted Cumulative MCF + AUC Calculation ####

all_time_points <- sort(unique(final_data$months))

cl <- makeCluster(num_cores)
clusterExport(cl, list("final_data_list", "type_values", "all_time_points"))
clusterEvalQ(cl, {
  library(dplyr)
  library(reda)
  library(pracma)
  source("utils.R")
})

# Each worker processes one complete bootstrap sample via utils.R:
# builds the 6 transition datasets, estimates MCF, applies PAC weights,
# and integrates AUC -- all inside compute_grouped_mcf()/compute_auc_series().
#
# round_digits = 1: per our decision to standardize grid-matching across
# both analysis lines on rounding to 1 decimal (this section originally
# matched exactly, with no rounding).
bootstrap_full_results <- parLapply(cl, final_data_list, function(data) {
  data <- ungroup(data)

  mcf2 <- compute_grouped_mcf(
    data         = data,
    type_values  = type_values,
    type_col     = "type",
    time_points  = all_time_points,
    weights      = pac_transition_weights,
    id_col       = "ID",
    time_col     = "months",
    event_col    = "event",
    round_digits = 1
  )
  if (is.null(mcf2)) return(NULL)  # degenerate resample: zero events across all 6 types

  tau_start        <- min(mcf2$time)
  tau_end          <- max(mcf2$time)
  tau_values_local <- seq(tau_start, tau_end, by = 0.1)

  list(
    mcf2        = mcf2,
    auc_results = compute_auc_series(mcf2, tau_values_local)
  )
})

stopCluster(cl)

# Drop any resamples skipped by compute_grouped_mcf()'s zero-event guard
# (see the DECISION note in utils.R) before pooling for the CI.
n_skipped <- sum(sapply(bootstrap_full_results, is.null))
if (n_skipped > 0) {
  cat("NOTE:", n_skipped, "of", num_resamples, "resamples had zero events across",
      "all 6 transition types and were excluded from the CI pool below.\n")
}
bootstrap_full_results <- bootstrap_full_results[!sapply(bootstrap_full_results, is.null)]
cat("Bootstrap complete:", length(bootstrap_full_results), "usable samples\n")

mcf3_list_for_group   <- lapply(bootstrap_full_results, function(x) x$mcf2)
bootstrap_auc_results <- lapply(bootstrap_full_results, function(x) x$auc_results)

#### Confidence Interval Computation ####

auc_ci_results <- compute_percentile_ci(
  bind_rows(bootstrap_auc_results), group_col = "tau", value_col = "auc", include_mean = TRUE
) %>%
  rename(mean_auc = mean_val)

ci_results <- compute_percentile_ci(
  bind_rows(mcf3_list_for_group), group_col = "time", value_col = "sum_weighted_mcf"
)

cat("MCF CI rows:", nrow(ci_results), "\n")
cat("AUC CI rows:", nrow(auc_ci_results), "\n")

write.csv(ci_results, "results/PACC_mcf_ci.csv", row.names = FALSE)
write.csv(auc_ci_results, "results/PACC_mcf_auc_ci.csv", row.names = FALSE)
