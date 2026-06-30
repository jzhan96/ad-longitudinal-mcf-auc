# analysis/PAC_apoe4.R
# ------------------------------------------------------------------
# APOE4-stratified diagnosis-transition (PAC) MCF/AUC analysis, with
# group-difference (MCF diff, AUC diff/ratio) figures.
#
# Runs end-to-end on the simulated data in data/AUC_data.csv. Depends on
# utils.R and on results/PACC_apoe_ci.csv + results/PACC_auc_apoe_ci.csv
# (bootstrap CI tables produced by analysis/PAC_apoe4_boot.R -- run that
# first if these don't exist yet).
# ------------------------------------------------------------------

library(dplyr)
library(reda)
library(boot)
library(ggplot2)
library(parallel)
library(tidyr)
library(readxl)
library(pracma)
library(stringr)
source("utils.R")

# Load final cleaned dataset
final <- read.csv("data/AUC_data.csv")  

#### Stratify Data by APOE4 Carrier Status ####

# Split into APOE4 carriers and non-carriers
apoe_1 <- final %>%
  filter(apoe4 == 1)

apoe_0 <- final %>%
  filter(apoe4 == 0)

#### APOE4 Carrier Analysis ####
# Save stratified dataset for reference and accuracy checking
write.csv(apoe_1, "results/apoe1.csv", row.names = FALSE)

type_values <- c('CN2MCI', 'MCI2AD', 'MCI2CN', 'AD2MCI', 'CN2AD', 'AD2CN')

# Define common time grid for APOE4 carrier analysis (shared with non-carriers below)
apoe_1_points <- sort(unique(final$months))

# round_digits = 1: per our decision to standardize grid-matching across both
# analysis lines on rounding to 1 decimal.
mcf_12 <- compute_grouped_mcf(
  data         = apoe_1,
  type_values  = type_values,
  type_col     = "type",
  time_points  = apoe_1_points,
  weights      = pac_transition_weights,
  id_col       = "ID",
  time_col     = "months",
  event_col    = "event",
  round_digits = 1
)

#### Non-APOE4 Carrier Analysis ####
# Save stratified dataset for reference and accuracy checking
write.csv(apoe_0, "results/apoe0.csv", row.names = FALSE)

# Use same time grid as APOE4 carriers to ensure comparability
apoe_0_points <- apoe_1_points

mcf_02 <- compute_grouped_mcf(
  data         = apoe_0,
  type_values  = type_values,
  type_col     = "type",
  time_points  = apoe_0_points,
  weights      = pac_transition_weights,
  id_col       = "ID",
  time_col     = "months",
  event_col    = "event",
  round_digits = 1
)

#### CI Results and Group Difference ####
# Load pre-computed bootstrap CI results
ci_result <- read.csv("results/PACC_apoe_ci.csv")
auc_ci_result <- read.csv("results/PACC_auc_apoe_ci.csv")

# Compute point-wise MCF difference between APOE4 carriers and non-carriers
diff <- inner_join(
  mcf_12 %>% select(time, sum_weighted_mcf),
  mcf_02 %>% select(time, sum_weighted_mcf),
  by = "time",
  suffix = c("_1", "_0")
) %>%
  mutate(mcf_diff = sum_weighted_mcf_1 - sum_weighted_mcf_0) %>%
  select(time, mcf_diff)

# Determine significant time points where CI does not include zero
significant <- ifelse(ci_result$ci_lower_diff > 0 | ci_result$ci_upper_diff < 0, TRUE, FALSE)

diff_results <- data.frame(
  time = diff$time,
  mcf_diff = diff$mcf_diff,
  ci_lower = ci_result$ci_lower_diff,
  ci_upper = ci_result$ci_upper_diff,
  significant = significant
)

# Attach CI and group labels to each stratum's MCF
mcf_12 <- mcf_12 %>%
  mutate(
    ci_lower = ci_result$ci_lower_1,
    ci_upper = ci_result$ci_upper_1,
    group    = "APOE-ε4 carrier"
  )

mcf_02 <- mcf_02 %>%
  mutate(
    ci_lower = ci_result$ci_lower_0,
    ci_upper = ci_result$ci_upper_0,
    group    = "Non-carrier"
  )

mcf_all <- bind_rows(mcf_12, mcf_02)

# Figure : MCF curves for both groups with 95% bootstrap CI
p3 <- ggplot(mcf_all,
             aes(x = time,
                 y = sum_weighted_mcf,
                 colour = group,
                 fill   = group)) +
  geom_line(size = 1) +
  geom_ribbon(aes(ymin = ci_lower, ymax = ci_upper),
              alpha = 0.18, colour = NA) +
  labs(
    x = "Time since baseline (months)",
    y = "Time-varying \nmean cumulative disease burden",
    colour = NULL,
    fill   = NULL
  ) +
  theme_minimal(base_size = 13) +
  theme(
    plot.title  = element_blank(),           
    axis.title.x = element_text(size = 18),  
    axis.title.y = element_text(size = 18),
    axis.text    = element_text(size = 15),
    legend.title = element_blank(),
    legend.text  = element_text(size = 15),
    panel.grid.minor = element_blank(),
    plot.margin = margin(20, 20, 20, 20),
    
    legend.position = c(0.02, 0.98),
    legend.justification = c("left", "top")
  )

# Figure: MCF difference with significant time points highlighted in red
p4 <- ggplot(diff_results, aes(x = time)) +
  geom_line(aes(y = mcf_diff), color = "black") +
  geom_ribbon(aes(ymin = ci_lower, ymax = ci_upper),
              alpha = 0.2) +
  geom_point(
    data = subset(diff_results, significant == TRUE),
    aes(y = mcf_diff),
    color = "red", size = 1.2
  ) +
  labs(
    x = "Time since baseline (months)",
    y = "Difference in Time-varying mean cumulative \ndisease burden (APOE-ε4 carriers-non-carriers)"
  ) +
  theme_minimal(base_size = 13) +
  theme(
    plot.title = element_blank(),     
    axis.title.x = element_text(size = 18),
    axis.title.y = element_text(size = 18),
    axis.text    = element_text(size = 15),
    panel.grid.minor = element_blank(),
    plot.margin  = margin(20, 20, 20, 20)
  )

ggsave("plots/pop_mcf_apoe.png", p3, width = 6.2, height = 5.2, dpi = 300, bg = "white")
ggsave("plots/diff_apoe4.png", p4, width = 6.2, height = 5.2, dpi = 300, bg = "white")


#### Integral Estimation: AUC for Each Stratum ####
tau_values <- apoe_0_points

# Compute AUC for non-carriers and APOE4 carriers
auc_results0 <- compute_auc_series(mcf_02, tau_values)
auc_results1 <- compute_auc_series(mcf_12, tau_values)

auc_tau13 <- auc_results1 %>%
  mutate(
    ci_lower = auc_ci_result$ci_lower_1,
    ci_upper = auc_ci_result$ci_upper_1,
    group    = "APOE-ε4 carrier"
  )

auc_tau03 <- auc_results0 %>%
  mutate(
    ci_lower = auc_ci_result$ci_lower_0,
    ci_upper = auc_ci_result$ci_upper_0,
    group    = "Non-carrier"
  )

auc_all <- bind_rows(auc_tau13, auc_tau03)

# Figure : AUC curves for both groups with 95% bootstrap CI
p5<-ggplot(auc_all,
           aes(x = tau,
               y = auc,
               colour = group,
               fill   = group)) +
  geom_line(size = 1) +
  geom_ribbon(aes(ymin = ci_lower, ymax = ci_upper),
              alpha = 0.18, colour = NA) +
  labs(
    x = "Time since baseline (months)",
    y = "AUC of \ncumulative disease burden",
    colour = NULL,
    fill   = NULL
  ) +
  theme_minimal(base_size = 13) +
  theme(
    plot.title  = element_blank(),        
    axis.title.x = element_text(size = 18),
    axis.title.y = element_text(size = 18),
    axis.text    = element_text(size = 15),
    legend.title = element_blank(),
    legend.text  = element_text(size = 15),
    panel.grid.minor = element_blank(),
    plot.margin = margin(20, 20, 20, 20),
    legend.position = c(0.02, 0.98),
    legend.justification = c("left", "top")
  )

ggsave("plots/pop_auc_apoe.png", p5, width = 6.2, height = 5.2, dpi = 300, bg = "white")

#### AUC Ratio and Difference Between Groups ####
z <- 1.96

df <- auc_ci_result %>%
  transmute(
    tau,
    auc1      = mean_auc_1,
    auc0      = mean_auc_0,
    ci_lower1 = ci_lower_1,
    ci_upper1 = ci_upper_1,
    ci_lower0 = ci_lower_0,
    ci_upper0 = ci_upper_0
  ) %>%
  mutate(
    se1       = (ci_upper1 - ci_lower1) / (2 * z),
    se0       = (ci_upper0 - ci_lower0) / (2 * z),
    diff_mean = auc1 - auc0,
    sed       = sqrt(se1^2 + se0^2),
    diff_lo   = diff_mean - z * sed,
    diff_hi   = diff_mean + z * sed
  )

# AUC ratio on log scale to ensure positivity of CI bounds
eps <- 1e-8
df <- df %>%
  mutate(
    a1             = pmax(abs(auc1), eps),
    a0             = pmax(abs(auc0), eps),
    lr_mean        = log(a1) - log(a0),
    var_lr         = (se1 / a1)^2 + (se0 / a0)^2,
    lr_lo          = lr_mean - z * sqrt(var_lr),
    lr_hi          = lr_mean + z * sqrt(var_lr),
    ratio_mean     = exp(lr_mean),
    ratio_lo       = exp(lr_lo),
    ratio_hi       = exp(lr_hi)
  )

# Figure: AUC difference over time
p_diff <- ggplot(df %>% filter(tau >= 36), aes(x = tau, y = diff_mean)) +
  geom_hline(yintercept = 0, linetype = "dashed", color = "grey50") +
  geom_ribbon(aes(ymin = diff_lo, ymax = diff_hi), alpha = 0.18) +
  geom_line(linewidth = 1.1, color = "black") +
  labs(
    x = "Time since baseline (months)",
    y = "AUC difference between\nAPOE-\u03b54 carriers & non-carriers"  
  ) +
  scale_x_continuous(
    breaks = seq(36, 252, by = 36),
    limits = c(36, 270)
  ) +
  theme_minimal(base_size = 13) +
  theme(
    axis.title.x     = element_text(size = 15),
    axis.title.y     = element_text(size = 15),
    axis.text        = element_text(size = 15),
    panel.grid.minor = element_blank(),
    plot.margin      = margin(20, 40, 20, 20)  
  )

p_ratio <- ggplot(df %>% filter(tau >= 36), aes(x = tau, y = ratio_mean)) +
  geom_hline(yintercept = 1, linetype = "dashed", color = "grey50") +
  geom_ribbon(aes(ymin = ratio_lo, ymax = ratio_hi), alpha = 0.18) +
  geom_line(linewidth = 1.1, color = "black") +
  labs(
    x = "Time since baseline (months)",
    y = "AUC ratio between\nAPOE-\u03b54 carriers & non-carriers"  
  ) +
  scale_x_continuous(
    breaks = seq(36, 252, by = 36),
    limits = c(36, 270)
  ) +                                           
  theme_minimal(base_size = 13) +
  theme(
    axis.title.x     = element_text(size = 15),
    axis.title.y     = element_text(size = 15),
    axis.text        = element_text(size = 15),
    panel.grid.minor = element_blank(),
    plot.margin      = margin(20, 40, 20, 20)
  )

ggsave("plots/auc_diff.png",
       p_diff,  width = 6.2, height = 5.2, dpi = 300, bg = "white")
ggsave("plots/auc_ratio.png",
       p_ratio, width = 6.2, height = 5.2, dpi = 300, bg = "white")

apoe_mcf_at_255_carrier <- mcf_12 %>% 
  filter(time == max(time)) %>%
  select(time, sum_weighted_mcf, ci_lower, ci_upper)
print(apoe_mcf_at_255_carrier)

apoe_mcf_at_255_noncarrier <- mcf_02 %>% 
  filter(time == max(time)) %>%
  select(time, sum_weighted_mcf, ci_lower, ci_upper)
print(apoe_mcf_at_255_noncarrier)

apoe_auc_at_255_carrier <- auc_tau13 %>% 
  filter(tau == max(tau)) %>%
  select(tau, auc, ci_lower, ci_upper)
print(apoe_auc_at_255_carrier)

apoe_auc_at_255_noncarrier <- auc_tau03 %>% 
  filter(tau == max(tau)) %>%
  select(tau, auc, ci_lower, ci_upper)
print(apoe_auc_at_255_noncarrier)

apoe_auc_diff_at_255 <- df %>%
  filter(tau == max(tau)) %>%
  select(tau, diff_mean, diff_lo, diff_hi)
print(apoe_auc_diff_at_255)

first_sig_mcf <- df %>%
  filter(diff_lo > 0 | diff_hi < 0) %>%
  slice(1)
print(first_sig_mcf)