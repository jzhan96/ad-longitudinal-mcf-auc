# =============================================================================
# simulate_data.R
# Simulate longitudinal Alzheimer's disease data for portfolio demonstration
#
# This script generates synthetic data that mirrors the structure of the
# real multi-cohort dataset (PAC: ADCS, AIBL, BIOCARD, WRAP, BLSA) used
# in the original analysis. Column names, distributions, and transition
# logic are designed to match the real pipeline inputs.
#
# Outputs:
#   data/AUC_data.csv      — PAC diagnosis-transition dataset (for 02–05)
#   data/cdr_final.csv     — CDR-change dataset (for 06–08)
#
# Author: Jiyue Zhang
# =============================================================================

set.seed(42)

library(dplyr)
library(tidyr)

# -----------------------------------------------------------------------------
# Parameters
# -----------------------------------------------------------------------------

N_SUBJECTS   <- 400          # number of unique subjects
TIME_CUTOFF  <- 255          # months, consistent with real analysis
SITES        <- c("ADCS", "AIBL", "BIOCARD", "WRAP", "BLSA")

# Diagnosis states
DX_STATES <- c("Normal", "Impaired not MCI", "MCI", "Dementia")

# Transition probability matrix (row = from, col = to)
# Rows: Normal, Impaired not MCI, MCI, Dementia
# Reflects realistic but simplified AD progression probabilities
TRANS_PROB <- matrix(
  c(0.80, 0.08, 0.10, 0.02,   # from Normal
    0.10, 0.70, 0.15, 0.05,   # from Impaired not MCI
    0.08, 0.07, 0.65, 0.20,   # from MCI
    0.02, 0.02, 0.06, 0.90),  # from Dementia
  nrow = 4, byrow = TRUE,
  dimnames = list(DX_STATES, DX_STATES)
)

# CDR transition probability: CDR tends to worsen over time
CDR_VALUES <- c(0, 0.5, 1, 1.5, 2, 2.5, 3)

# -----------------------------------------------------------------------------
# Helper: simulate one subject's longitudinal visits
# -----------------------------------------------------------------------------

simulate_subject <- function(id, site, apoe_val, baseline_age,
                             apoe4_carrier, start_dx) {

  # Random number of visits: 3–12, spaced ~6–24 months apart
  n_visits  <- sample(3:12, 1)
  intervals <- sample(c(6, 12, 18, 24), n_visits - 1, replace = TRUE)
  months    <- c(0, cumsum(intervals))
  months    <- months[months <= TIME_CUTOFF]
  n_visits  <- length(months)

  # Simulate diagnosis trajectory using Markov chain
  # APOE4 carriers have elevated worsening probability
  dx_seq <- character(n_visits)
  dx_seq[1] <- start_dx
  for (v in 2:n_visits) {
    current <- dx_seq[v - 1]
    probs   <- TRANS_PROB[current, ]
    # APOE4 carriers: shift 5% probability mass toward worsening
    if (apoe4_carrier == 1 && current != "Dementia") {
      worse_states <- switch(current,
        "Normal"          = c("MCI", "Dementia"),
        "Impaired not MCI"= c("MCI", "Dementia"),
        "MCI"             = "Dementia",
        character(0)
      )
      if (length(worse_states) > 0) {
        for (ws in worse_states) probs[ws] <- probs[ws] + 0.025
        probs <- probs / sum(probs)
      }
    }
    dx_seq[v] <- sample(DX_STATES, 1, prob = probs)
  }

  # Simulate CDR trajectory (loosely correlated with diagnosis)
  cdr_seq <- numeric(n_visits)
  cdr_start <- switch(start_dx,
    "Normal"           = 0,
    "Impaired not MCI" = sample(c(0, 0.5), 1, prob = c(0.7, 0.3)),
    "MCI"              = sample(c(0.5, 1),  1, prob = c(0.6, 0.4)),
    "Dementia"         = sample(c(1, 1.5),  1, prob = c(0.5, 0.5))
  )
  cdr_seq[1] <- cdr_start
  for (v in 2:n_visits) {
    prev <- cdr_seq[v - 1]
    # CDR can stay, worsen by 0.5, or (rarely) improve
    delta <- sample(c(-0.5, 0, 0.5, 1),
                    1,
                    prob = c(0.05, 0.55, 0.30, 0.10))
    new_cdr <- max(0, min(3, prev + delta))
    # Snap to valid CDR values
    cdr_seq[v] <- CDR_VALUES[which.min(abs(CDR_VALUES - new_cdr))]
  }

  data.frame(
    ID       = id,
    site     = site,
    months   = months,
    month    = months,           # CDR pipeline uses 'month'
    age      = baseline_age,
    apoe     = apoe_val,
    apoe4    = apoe4_carrier,
    diagnosis= dx_seq,
    cdr      = cdr_seq,
    stringsAsFactors = FALSE
  )
}

# -----------------------------------------------------------------------------
# Generate subject-level metadata
# -----------------------------------------------------------------------------

subject_meta <- data.frame(
  ID           = paste0("SIM", sprintf("%04d", 1:N_SUBJECTS)),
  site         = sample(SITES, N_SUBJECTS, replace = TRUE),
  baseline_age = round(runif(N_SUBJECTS, min = 55, max = 85), 1),
  # APOE genotype: realistic population frequencies
  apoe         = sample(c(22, 23, 24, 33, 34, 44),
                        N_SUBJECTS,
                        replace = TRUE,
                        prob    = c(0.02, 0.22, 0.05, 0.37, 0.28, 0.02)),
  # Baseline diagnosis: mostly Normal/Impaired at enrollment
  start_dx     = sample(DX_STATES,
                        N_SUBJECTS,
                        replace = TRUE,
                        prob    = c(0.55, 0.20, 0.20, 0.05)),
  stringsAsFactors = FALSE
) %>%
  mutate(
    apoe4 = case_when(
      apoe %in% c(24, 34, 44) ~ 1L,
      TRUE                    ~ 0L
    )
  )

# Introduce ~10% missing APOE (mirrors real data)
missing_apoe_idx <- sample(1:N_SUBJECTS, size = round(N_SUBJECTS * 0.10))
subject_meta$apoe[missing_apoe_idx]  <- NA
subject_meta$apoe4[missing_apoe_idx] <- NA

# -----------------------------------------------------------------------------
# Simulate all subjects
# -----------------------------------------------------------------------------

raw_list <- vector("list", N_SUBJECTS)
for (i in 1:N_SUBJECTS) {
  raw_list[[i]] <- simulate_subject(
    id           = subject_meta$ID[i],
    site         = subject_meta$site[i],
    apoe_val     = subject_meta$apoe[i],
    baseline_age = subject_meta$baseline_age[i],
    apoe4_carrier= ifelse(is.na(subject_meta$apoe4[i]), 0, subject_meta$apoe4[i]),
    start_dx     = subject_meta$start_dx[i]
  )
}
raw_data <- bind_rows(raw_list)

# -----------------------------------------------------------------------------
# Build AUC_data.csv  (PAC diagnosis-transition pipeline input)
# Mirrors the output of 01_data_merge_clean.R in the real analysis
# -----------------------------------------------------------------------------

# Exclude subjects whose baseline diagnosis is MCI or Dementia
patients_to_remove <- raw_data %>%
  group_by(ID) %>%
  filter(months == min(months)) %>%
  ungroup() %>%
  filter(diagnosis %in% c("MCI", "Dementia")) %>%
  pull(ID)

pac_data <- raw_data %>%
  filter(!ID %in% patients_to_remove) %>%
  group_by(ID) %>%
  arrange(months) %>%
  # Define 6 transition types between consecutive visits
  mutate(type = case_when(
    diagnosis == "MCI"     & lag(diagnosis) %in% c("Normal","Impaired not MCI") ~ "CN2MCI",
    diagnosis %in% c("Normal","Impaired not MCI") & lag(diagnosis) == "MCI"     ~ "MCI2CN",
    diagnosis == "Dementia"& lag(diagnosis) %in% c("Normal","Impaired not MCI") ~ "CN2AD",
    diagnosis %in% c("Normal","Impaired not MCI") & lag(diagnosis) == "Dementia"~ "AD2CN",
    diagnosis == "Dementia"& lag(diagnosis) == "MCI"                            ~ "MCI2AD",
    diagnosis == "MCI"     & lag(diagnosis) == "Dementia"                       ~ "AD2MCI",
    TRUE ~ "0"
  )) %>%
  mutate(
    is_last = row_number() == n(),
    event   = ifelse(type != "0", 1L, 0L)
  ) %>%
  filter(is_last | event == 1) %>%
  ungroup()

# Add censoring rows for subjects whose last record is also an event
extra_censor_pac <- pac_data %>%
  filter(is_last & event == 1) %>%
  mutate(event = 0L, type = "0")

AUC_data <- bind_rows(pac_data, extra_censor_pac) %>%
  arrange(ID, months) %>%
  select(ID, site, months, age, apoe, apoe4, diagnosis, type, event, is_last)

# -----------------------------------------------------------------------------
# Build cdr_final.csv  (CDR-change pipeline input)
# Mirrors the output of the CDR data preparation block in PACC_CDR.R
# -----------------------------------------------------------------------------

cdr_data <- raw_data %>%
  group_by(ID) %>%
  arrange(month) %>%
  mutate(
    event   = ifelse(cdr != lag(cdr, default = first(cdr)), 1L, 0L),
    is_last = row_number() == n()
  ) %>%
  filter(is_last | event == 1) %>%
  ungroup()

extra_censor_cdr <- cdr_data %>%
  filter(is_last & event == 1) %>%
  mutate(event = 0L, cdr = NA_real_)

cdr_final <- bind_rows(cdr_data, extra_censor_cdr) %>%
  arrange(ID, month) %>%
  select(ID, site, month, age, apoe, apoe4, diagnosis, cdr, event, is_last)

# -----------------------------------------------------------------------------
# Save outputs
# -----------------------------------------------------------------------------

if (!dir.exists("data")) dir.create("data")

write.csv(AUC_data,  "data/AUC_data.csv",  row.names = FALSE)
write.csv(cdr_final, "data/cdr_final.csv", row.names = FALSE)

cat("=== Simulation complete ===\n")
cat("AUC_data  :", nrow(AUC_data),  "rows,", n_distinct(AUC_data$ID),  "subjects\n")
cat("cdr_final :", nrow(cdr_final), "rows,", n_distinct(cdr_final$ID), "subjects\n")
cat("Files saved to data/\n")
