# analysis/hazard_model.R
# ------------------------------------------------------------------
# Age-adjusted Cox proportional-hazards profile for APOE4 carrier status,
# across a range of administrative censoring times tau. Complements the
# MCF/AUC framework with a more conventional time-to-event summary: the
# hazard ratio for converting from a normal baseline to MCI/Dementia,
# re-estimated at each tau to see how the APOE4 effect's significance
# evolves over the follow-up period.
#
# Runs end-to-end on data/hazard_data.csv, a simulated stand-in for
# PACC_merged_BIOCARD.csv (see data/simulate_hazard_data.R). Depends on
# results/PACC_apoe_ci.csv (produced by analysis/PAC_apoe4_boot.R) to
# locate the months where the MCF difference between APOE4 groups first
# becomes significant -- those months are added to the tau grid below so
# the HR profile specifically covers that transition.
#
# Differences from the original script (flagged, not silently fixed):
#   - library(ggplot2) was missing in the original (it only worked if a
#     prior script in the same session had already loaded it) -- added.
#   - The original built the plot (p6) but never called ggsave() on it --
#     added, so plots/hazard_ratio_apoe4.png is actually produced.
#   - special_points (the two annotated HR values at tau = 36 and 60
#     months) were hardcoded as literal numbers (1.744791, 1.849593) in
#     the original -- now pulled directly from hr_df so the plot can
#     never silently go stale relative to the data it's plotting.
# ------------------------------------------------------------------

library(survival)
library(dplyr)
library(tidyr)
library(broom)
library(ggplot2)

#### Load Data ####
data_merge <- read.csv("data/hazard_data.csv")

#### Define Time-to-Event and Status Variables ####

# For each subject, find the first visit where diagnosis is MCI or Dementia
# If no such visit exists, use the last observed time as censoring time
data_clean <- data_merge %>%
  arrange(ID, MOFROMBL) %>%
  group_by(ID) %>%
  mutate(
    event_diag = !(diagnosis %in% c("Normal", "Impaired not MCI")),
    time2event = if (any(event_diag)) {
      # Time to first MCI/Dementia diagnosis
      rep(MOFROMBL[which(event_diag)[1]], n())
    } else {
      # No event: use last observed time as censoring
      rep(last(MOFROMBL), n())
    },
    status = ifelse(any(event_diag), 1, 0)
  ) %>%
  ungroup() %>%
  select(-event_diag)

#### Remove Non-Normal Baseline Subjects ####

# Identify subjects whose earliest visit already shows MCI or Dementia
# These are excluded as they do not have a normal baseline
patients_to_remove <- data_clean %>%
  group_by(ID) %>%
  filter(MOFROMBL == min(MOFROMBL)) %>%
  ungroup() %>%
  filter(diagnosis %in% c("MCI", "Dementia")) %>%
  pull(ID)

cat("Subjects removed due to non-normal baseline:", length(patients_to_remove), "\n")

# Select variables needed for survival analysis and apply exclusion
data_clean2 <- data.frame(
  ID         = data_clean$ID,
  months     = data_clean$MOFROMBL,
  age        = data_clean$AgeAtPACBaseline,
  diagnosis  = data_clean$diagnosis,
  time2event = data_clean$time2event,
  status     = data_clean$status,
  apoe       = data_clean$apoe
) %>%
  filter(!ID %in% patients_to_remove)

cat("Subjects remaining after exclusion:", n_distinct(data_clean2$ID), "\n")

#### Prepare One Row Per Subject for Cox Model ####

# Fill APOE within subject (some visits may have missing APOE)
# Keep only the baseline visit (earliest MOFROMBL)
# Define APOE4 carrier status: genotypes 24, 34, 44 are carriers
apoe_data <- data_clean2 %>%
  group_by(ID) %>%
  fill(apoe, .direction = "downup") %>%
  arrange(months) %>%
  slice(1) %>%
  ungroup() %>%
  filter(!is.na(apoe)) %>%
  mutate(apoe4 = ifelse(apoe %in% c(24, 34, 44), 1, 0))

cat("Subjects with APOE data:", nrow(apoe_data), "\n")
cat("APOE4 carriers:  ", sum(apoe_data$apoe4 == 1), "\n")
cat("Non-carriers:    ", sum(apoe_data$apoe4 == 0), "\n")

#### Load Significant Time Points from MCF Difference ####

# Load bootstrap CI results for MCF difference between APOE4 groups
ci_result <- read.csv("results/PACC_apoe_ci.csv")

# A time point is significant if its 95% CI for the difference excludes zero
significant <- ifelse(
  ci_result$ci_lower_diff > 0 | ci_result$ci_upper_diff < 0,
  TRUE, FALSE
)

# Find transitions from non-significant to significant
# These time points mark when APOE4 group difference first becomes detectable
transition_to_true  <- which(!significant[-length(significant)] & significant[-1]) + 1
transition_times    <- ci_result$time[transition_to_true]

cat("Non-sig to sig transition times:", transition_times, "\n")

# Combine with fixed clinical time points every 2 years up to 17 years
# to ensure regular coverage of the follow-up period
transition_times <- sort(unique(c(
  transition_times,
  seq(36, 255, by = 24)
)))

cat("Total tau values for HR profile:", length(transition_times), "\n")

#### Hazard Ratio Profile Across Censoring Times ####

# For each tau, administratively censor follow-up at tau
# and fit an age-adjusted Cox model to extract APOE4 HR

hr_df <- bind_rows(lapply(transition_times, function(tau) {

  # Apply administrative censoring at tau
  dat_tau <- apoe_data %>%
    mutate(
      time2event_cens = pmin(time2event, tau),
      status_cens     = ifelse(time2event > tau, 0, status)
    )

  # Skip if fewer than 20 events (EPV>=10 criterion: 2 covariates x 10 = 20)
  if (sum(dat_tau$status_cens) < 20) return(NULL)

  # Fit age-adjusted Cox model
  fit <- coxph(Surv(time2event_cens, status_cens) ~ apoe4 + age,
               data = dat_tau)

  # Extract APOE4 coefficient and compute HR with 95% Wald CI
  co <- tidy(fit) %>% filter(term == "apoe4")

  data.frame(
    time  = tau,
    HR    = exp(co$estimate),
    lower = exp(co$estimate - 1.96 * co$std.error),
    upper = exp(co$estimate + 1.96 * co$std.error)
  )
}))

cat("HR profile computed for", nrow(hr_df), "time points\n")

#### Plot Hazard Ratio Profile ####

hr_first_sig <- hr_df %>%
  filter(lower > 1) %>%
  slice(1)
print(hr_first_sig)

hr_at_60 <- hr_df %>%
  filter(time == 60)
print(hr_at_60)

hr_at_max <- hr_df %>%
  filter(time == max(time))
print(hr_at_max)

# Annotated points at 36 and 60 months -- pulled directly from hr_df rather
# than hardcoded, so the plot can't silently go stale if the upstream data
# or model changes. Only included if hr_df actually has a row at that tau
# (it might not, if too few events had accrued by then to fit the model).
special_points <- hr_df %>%
  filter(time %in% c(36, 60)) %>%
  transmute(
    time,
    HR,
    label = paste0("\u03c4 = ", time, " months")
  )

p6 <- ggplot(hr_df %>% filter(time >= 36),
       aes(x = time, y = HR)) +
  geom_ribbon(aes(ymin = lower, ymax = upper),
              alpha = 0.2, fill = "steelblue") +
  geom_line(linewidth = 1.1, colour = "steelblue") +
  geom_hline(yintercept = 1, linetype = "dashed", colour = "grey40") +

  geom_point(data = special_points,
             aes(x = time, y = HR),
             color = "red", size = 3) +

  geom_text(data = special_points %>% filter(time == 36),
            aes(x = time, y = HR, label = label),
            color = "red", size = 5,
            vjust = 2.5, hjust = -0.1) +
  geom_text(data = special_points %>% filter(time == 60),
            aes(x = time, y = HR, label = label),
            color = "red", size = 5,
            vjust = -1, hjust = 0) +

  scale_x_continuous(
    "Censoring time \u03c4 (months)",
    breaks = seq(36, 252, by = 36),
    limits = c(36, 270)
  ) +
  scale_y_continuous(limits = c(0.8, 3.5)) +
  ylab("Hazard Ratio \nfor APOE-\u03b54 (age-adjusted)") +
  theme_minimal(base_size = 18) +
  theme(axis.text.x = element_text(angle = 0, hjust = 0.5))

ggsave("plots/hazard_ratio_apoe4.png", p6, width = 8, height = 6, dpi = 300, bg = "white")
