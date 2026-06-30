# analysis/PAC_data.R
# ------------------------------------------------------------------
# Population-level diagnosis-transition (PAC) MCF/AUC analysis.
#
# Runs end-to-end on the simulated data in data/AUC_data.csv -- this is
# the runnable counterpart to data_cleaning/PAC_data_cleaning.R, which
# documents (but cannot execute, due to private source data) how
# AUC_data.csv's structure was originally derived from five raw cohorts.
#
# Depends on: utils.R, data/AUC_data.csv, results/PACC_mcf_ci.csv and
# results/PACC_mcf_auc_ci.csv (bootstrap CI tables produced by
# analysis/PAC_boot.R -- run that first if these don't exist yet).
# ------------------------------------------------------------------

library(dplyr)
library(ggplot2)
library(pracma)
source("utils.R")

final_data <- read.csv("data/AUC_data.csv")

#### Separate the data into 6 transition events, compute weighted MCF + AUC ####
# Uses utils.R (centralizes the per-type dataset construction, MCF
# estimation, time-grid mapping, LOCF, and weighted summation that used
# to be duplicated across this file and the other six scripts).
#
# round_digits = 1: per our decision to standardize all grid-matching across
# both analysis lines (PAC + CDR) on rounding to 1 decimal, rather than the
# mix of exact/rounded matching that had crept into the original scripts.
type_values <- c('CN2MCI', 'MCI2AD', 'MCI2CN', 'AD2MCI', 'CN2AD', 'AD2CN')

all_time_points <- sort(unique(final_data$months))

write.csv(all_time_points, "results/time.csv", row.names = FALSE)

mcf2 <- compute_grouped_mcf(
  data         = final_data,
  type_values  = type_values,
  type_col     = "type",
  time_points  = all_time_points,
  weights      = pac_transition_weights,
  id_col       = "ID",
  time_col     = "months",
  event_col    = "event",
  round_digits = 1
)

#### Integral Estimation: AUC of Weighted MCF ####

# tau should be bounded by the actual observed time range of MCF
cat("MCF time range:", min(mcf2$time), "to", max(mcf2$time), "months\n")

tau_start  <- min(mcf2$time)
tau_end    <- max(mcf2$time)
tau_values <- seq(tau_start, tau_end, by = 0.1)

auc_results <- compute_auc_series(mcf2, tau_values) %>%
  rename(time = tau)

#### Plot Population-Level MCF and AUC ####

ci_result <- read.csv("results/PACC_mcf_ci.csv")
auc_ci_result <- read.csv("results/PACC_mcf_auc_ci.csv")

# Figure 1(a): Weighted MCF over time with 95% bootstrap CI
p1 <- ggplot(mcf2, aes(x = time)) +
  geom_line(aes(y = sum_weighted_mcf), color = "black") +
  geom_ribbon(aes(ymin = ci_result$ci_lower, ymax = ci_result$ci_upper),
              alpha = 0.2) +
  labs(x = "Time since baseline (months)",
       y = "Time-varying \nmean cumulative disease burden") +
  theme_minimal(base_size = 13) +
  theme(axis.title.x = element_text(size = 18),
        axis.title.y = element_text(size = 18),
        axis.text    = element_text(size = 15),
        panel.grid.minor = element_blank(),
        plot.margin  = margin(20, 20, 20, 20))

# Figure 1(b): AUC of weighted MCF over time with 95% bootstrap CI
p2 <- ggplot(auc_results, aes(x = time, y = auc)) +
  geom_line(color = "black") +
  geom_ribbon(aes(ymin = auc_ci_result$ci_lower, ymax = auc_ci_result$ci_upper),
              alpha = 0.2) +
  labs(x = "Time since baseline (months)",
       y = "AUC of \ncumulative disease burden") +
  theme_minimal(base_size = 13) +
  theme(axis.title.x = element_text(size = 18),
        axis.title.y = element_text(size = 18),
        axis.text    = element_text(size = 15),
        panel.grid.minor = element_blank(),
        plot.margin  = margin(20, 20, 20, 20))

ggsave("plots/population_mcf.png", p1, width = 6.2, height = 5.2, dpi = 300, bg = "white")
ggsave("plots/population_auc.png", p2, width = 6.2, height = 5.2, dpi = 300, bg = "white")

mcf2 <- mcf2 %>%
  mutate(ci_lower = ci_result$ci_lower,
         ci_upper = ci_result$ci_upper)

auc_results <- auc_results %>%
  mutate(ci_lower = auc_ci_result$ci_lower,
         ci_upper = auc_ci_result$ci_upper)

mcf_at_255 <- mcf2 %>%
  filter(time == max(time)) %>%
  select(time, sum_weighted_mcf, ci_lower, ci_upper)
print(mcf_at_255)

auc_at_255 <- auc_results %>%
  filter(time == max(time)) %>%
  select(time, auc, ci_lower, ci_upper)
print(auc_at_255)
