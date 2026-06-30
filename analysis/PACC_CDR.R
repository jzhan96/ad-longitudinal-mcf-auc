# analysis/PACC_CDR.R
# ------------------------------------------------------------------
# Population-level and APOE4-stratified CDR-change MCF/AUC analysis.
#
# Runs end-to-end on the simulated data in data/cdr_final.csv -- this is
# the runnable counterpart to data_cleaning/PACC_CDR_cleaning.R, which
# documents (but cannot execute, due to private source data) how
# cdr_final.csv's structure was originally derived.
#
# Depends on: utils.R, data/cdr_final.csv, and four bootstrap CI tables
# produced by analysis/PACC_CDR_boot.R and analysis/PACC_CDR_apoe_boot.R
# (results/cdr_mcf_ci.csv, results/cdr_auc_ci.csv, results/cdr_apoe_ci.csv,
# results/cdr_auc_apoe_ci.csv) -- run those first if these don't exist yet.
# ------------------------------------------------------------------

library(dplyr)
library(ggplot2)
library(pracma)
source("utils.R")

final_data <- read.csv("data/cdr_final.csv")

#### CDR-Weighted MCF Analysis ####
# Uses utils.R (centralizes the per-type dataset construction, MCF
# estimation, time-grid mapping, LOCF, and weighted summation that used
# to be duplicated across this file and the other six scripts).

# Define CDR transition values to track
# Each value represents a CDR score that a subject transitioned TO
type_values <- c(0, 0.5, 1, 1.5, 2, 2.5, 3)

# Define common time grid capped at 255 months
# Consistent with truncation applied in main analysis
all_time_points <- sort(unique(
  final_data$month[final_data$month <= 255]
))

# round_digits = 1: per our decision to standardize grid-matching across
# both analysis lines on rounding to 1 decimal (this population-level
# section originally matched exactly, with no rounding -- unlike
# compute_cdr_mcf() further down in this same file, which already rounded).
mcf2 <- compute_grouped_mcf(
  data         = final_data,
  type_values  = type_values,
  type_col     = "cdr",
  time_points  = all_time_points,
  weights      = cdr_weights,
  id_col       = "ID",
  time_col     = "month",
  event_col    = "event",
  round_digits = 1
)

# Load pre-computed bootstrap CI results for population-level CDR analysis
ci_results <- read.csv("results/cdr_mcf_ci.csv")
auc_ci_results <- read.csv("results/cdr_auc_ci.csv")

# Figure: Population-level CDR-weighted MCF with 95% bootstrap CI
q1 <- ggplot(mcf2, aes(x = time)) +
  geom_line(aes(y = sum_weighted_mcf), color = "black") +
  geom_ribbon(aes(ymin = ci_results$ci_lower, ymax = ci_results$ci_upper), alpha = 0.2) +
  labs(
    x = "Time since baseline (months)",
    y = "Time-varying \nmean cumulative disease burden"
  ) +
  theme_minimal(base_size = 13) +
  theme(
    axis.title.x = element_text(size = 18),
    axis.title.y = element_text(size = 18),
    axis.text = element_text(size = 15),
    panel.grid.minor = element_blank(),
    plot.margin = margin(20, 20, 20, 20)
  )

ggsave("plots/pop_mcf_cdr.png", q1, width = 6.2, height = 5.2, dpi = 300, bg = "white")


# Compute AUC at each tau using trapezoidal rule
tau_values <- all_time_points
auc_results <- compute_auc_series(mcf2, tau_values)


# Figure: Population-level CDR AUC with 95% bootstrap 
q2 <- ggplot(auc_results, aes(x = tau, y = auc)) +
  geom_line(color = "black")  +
  geom_ribbon(aes(ymin = auc_ci_results$ci_lower, ymax = auc_ci_results$ci_upper), alpha = 0.2)+
  labs(
    x = "Time since baseline (months)",
    y = "AUC of \ncumulative disease burden"
  ) +
  theme_minimal(base_size = 13) +
  theme(
    axis.title.x = element_text(size = 18),
    axis.title.y = element_text(size = 18),
    axis.text = element_text(size = 15),
    panel.grid.minor = element_blank(),
    plot.margin = margin(20, 20, 20, 20)
  )

ggsave("plots/pop_auc_cdr.png", q2, width = 6.2, height = 5.2, dpi = 300, bg = "white")

#### APOE4 Stratification for CDR Analysis ####

apoe_1 <- final_data %>% filter(apoe4 == 1)
apoe_0 <- final_data %>% filter(apoe4 == 0)

cat("APOE4 carriers:", n_distinct(apoe_1$ID), "subjects\n")
cat("Non-carriers:  ", n_distinct(apoe_0$ID), "subjects\n")

# Save stratified datasets for reference
write.csv(apoe_1, "results/cdr_final_a1.csv", row.names = FALSE)
write.csv(apoe_0, "results/cdr_final_a0.csv", row.names = FALSE)

#### CDR MCF Computation for Each APOE4 Stratum (via utils.R) ####

# Shared time grid for both strata
cdr_time_points <- sort(unique(final_data$month[final_data$month <= 255]))

# round_digits = 1: this already matched compute_cdr_mcf()'s own rounding
# behavior in the original script -- now also consistent with the
# population-level section above.
mcf_12 <- compute_grouped_mcf(
  data         = apoe_1,
  type_values  = type_values,
  type_col     = "cdr",
  time_points  = cdr_time_points,
  weights      = cdr_weights,
  id_col       = "ID",
  time_col     = "month",
  event_col    = "event",
  round_digits = 1
)
mcf_02 <- compute_grouped_mcf(
  data         = apoe_0,
  type_values  = type_values,
  type_col     = "cdr",
  time_points  = cdr_time_points,
  weights      = cdr_weights,
  id_col       = "ID",
  time_col     = "month",
  event_col    = "event",
  round_digits = 1
)

cat("APOE4 carrier MCF computed:", nrow(mcf_12), "time points\n")
cat("Non-carrier MCF computed:  ", nrow(mcf_02), "time points\n")

#### Load CI and Attach to MCF Results ####

ci_result     <- read.csv("results/cdr_apoe_ci.csv")
auc_ci_result <- read.csv("results/cdr_auc_apoe_ci.csv")

mcf_12 <- mcf_12 %>%
  mutate(
    ci_lower = ci_result$ci_lower_1,
    ci_upper = ci_result$ci_upper_1,
    group    = "APOE-\u03b54 carrier"
  )

mcf_02 <- mcf_02 %>%
  mutate(
    ci_lower = ci_result$ci_lower_0,
    ci_upper = ci_result$ci_upper_0,
    group    = "Non-carrier"
  )

mcf_all <- bind_rows(mcf_12, mcf_02)

# Figure: CDR-weighted MCF by APOE4 status with 95% bootstrap CI
z1 <- ggplot(mcf_all,
             aes(x = time, y = sum_weighted_mcf,
                 colour = group, fill = group)) +
  geom_line(size = 1) +
  geom_ribbon(aes(ymin = ci_lower, ymax = ci_upper),
              alpha = 0.18, colour = NA) +
  labs(
    x      = "Time since baseline (months)",
    y      = "Time-varying \nmean cumulative disease burden",
    colour = NULL, fill = NULL
  ) +
  theme_minimal(base_size = 13) +
  theme(
    plot.title           = element_blank(),
    axis.title.x         = element_text(size = 18),
    axis.title.y         = element_text(size = 18),
    axis.text            = element_text(size = 15),
    legend.title         = element_blank(),
    legend.text          = element_text(size = 15),
    panel.grid.minor     = element_blank(),
    plot.margin          = margin(20, 20, 20, 20),
    legend.position      = c(0.02, 0.98),
    legend.justification = c("left", "top")
  )

#### AUC for Each APOE4 Stratum ####

# Use tau from CI results to ensure alignment
tau_vals <- cdr_time_points

# compute_auc_series() comes from utils.R (this file used to define its own
# local copy here, identical to the one in utils.R).
auc_results1 <- compute_auc_series(mcf_12, tau_vals) %>%
  mutate(
    ci_lower = auc_ci_result$ci_lower_1,
    ci_upper = auc_ci_result$ci_upper_1,
    group    = "APOE-\u03b54 carrier"
  )

auc_results0 <- compute_auc_series(mcf_02, tau_vals) %>%
  mutate(
    ci_lower = auc_ci_result$ci_lower_0,
    ci_upper = auc_ci_result$ci_upper_0,
    group    = "Non-carrier"
  )

auc_all <- bind_rows(auc_results1, auc_results0)

# Figure: CDR AUC by APOE4 status with 95% bootstrap CI
z2 <- ggplot(auc_all,
             aes(x = tau, y = auc,
                 colour = group, fill = group)) +
  geom_line(size = 1) +
  geom_ribbon(aes(ymin = ci_lower, ymax = ci_upper),
              alpha = 0.18, colour = NA) +
  labs(
    x      = "Time since baseline (months)",
    y      = "AUC of \ncumulative disease burden",
    colour = NULL, fill = NULL
  ) +
  theme_minimal(base_size = 13) +
  theme(
    plot.title           = element_blank(),
    axis.title.x         = element_text(size = 18),
    axis.title.y         = element_text(size = 18),
    axis.text            = element_text(size = 15),
    legend.title         = element_blank(),
    legend.text          = element_text(size = 15),
    panel.grid.minor     = element_blank(),
    plot.margin          = margin(20, 20, 20, 20),
    legend.position      = c(0.02, 0.98),
    legend.justification = c("left", "top")
  )

ggsave("plots/cdr_mcf.png",
       z1, width = 6.2, height = 5.2, dpi = 300, bg = "white")
ggsave("plots/cdr_auc.png",
       z2, width = 6.2, height = 5.2, dpi = 300, bg = "white")

mcf2 <- mcf2 %>%
  mutate(
    ci_lower = ci_results$ci_lower,
    ci_upper = ci_results$ci_upper
  )
auc_results <- auc_results %>%
  mutate(
    ci_lower = auc_ci_results$ci_lower,
    ci_upper = auc_ci_results$ci_upper
  )

cdr_auc_at_255 <- auc_results %>% 
  filter(tau == max(tau)) %>%
  select(tau, auc, ci_lower, ci_upper)
print(cdr_auc_at_255)

cdr_mcf_at_255 <- mcf2 %>% 
  filter(time == max(time)) %>%
  select(time, sum_weighted_mcf, ci_lower, ci_upper)
print(cdr_mcf_at_255)

cdr_apoe_carrier_at_255 <- mcf_12 %>%
  filter(time == max(time)) %>%
  select(time, sum_weighted_mcf, ci_lower, ci_upper)
print(cdr_apoe_carrier_at_255)

cdr_apoe_noncarrier_at_255 <- mcf_02 %>%
  filter(time == max(time)) %>%
  select(time, sum_weighted_mcf, ci_lower, ci_upper)
print(cdr_apoe_noncarrier_at_255)

cdr_apoe_carrier_at_255auc <- auc_results1 %>%
  filter(tau == max(tau)) %>%
  select(tau, auc, ci_lower, ci_upper)
print(cdr_apoe_carrier_at_255auc)

cdr_apoe_noncarrier_at_255auc <- auc_results0 %>%
  filter(tau == max(tau)) %>%
  select(tau, auc, ci_lower, ci_upper)
print(cdr_apoe_noncarrier_at_255auc)