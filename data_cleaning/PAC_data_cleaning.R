# data_cleaning/PAC_data_cleaning.R
# ------------------------------------------------------------------
# METHODOLOGY REFERENCE -- NOT RUNNABLE AS-IS.
#
# This script documents how data/AUC_data.csv (the simulated dataset used
# throughout this portfolio's analysis/ scripts) was originally derived:
# merging five raw cohorts (ACS, AIBL, BIOCARD, WRAP, plus the PAC main
# dataset), reconciling BIOCARD's separate 5-year-gap follow-up records
# via an age-based temporal alignment, deriving diagnosis-transition
# events, and excluding subjects with a non-normal baseline diagnosis.
#
# It reads from private, unpublished source files (raw cohort exports,
# a .rda survival object, an internal demographics spreadsheet) that are
# not included in this repository and cannot be shared. It is kept here
# as a record of the cleaning logic, not as code you can execute.
#
# data/AUC_data.csv reproduces the OUTPUT structure of this script
# (same columns: ID, months, diagnosis, apoe, age, type, event, is_last,
# apoe4) using simulated data, so the downstream analysis/ scripts run
# end-to-end without needing this file at all.
# ------------------------------------------------------------------

# Load required libraries
library(dplyr)
library(reda)
library(boot)
library(ggplot2)
library(parallel)
library(tidyr)
library(readxl)
library(pracma)
library(stringr)

# Load primary PAC multi-site dataset
data_merge <- read.csv("C:/Users/laila/OneDrive/Desktop/daisy/PAC_Demo_Clinical_Cognitive.csv")

#### Merge the BIOCARD 5-year gap data ####

# Load BIOCARD early follow-up data and demographic information
load("C:/Users/laila/OneDrive/Desktop/daisy/clinical_merge/dat_surv.rda")
BIOCARD_corre <- read_excel("C:/Users/laila/OneDrive/Desktop/daisy/clinical_merge/BIOCARD_Demographics_2023.02.18.xlsx")

# Merge BIOCARD survival data with demographic table by SUBJECT_ID
# Standardize variable names and recode diagnosis labels and sex
dat_surv <- dat_surv %>% rename(SUBJECT_ID = Study.ID)
merged <- merge(dat_surv, BIOCARD_corre, by = "SUBJECT_ID") %>%
  rename(
    onsetage = onset.age,
    diagnosis = diag,
    ID = JHUANONID
  ) %>%
  mutate(diagnosis = case_when(
    diagnosis == "NORMAL" ~ "Normal",
    diagnosis == "DEMENTIA" ~ "Dementia",
    diagnosis == "IMPAIRED NOT MCI" ~ "Impaired not MCI",
    TRUE ~ diagnosis  
  ))%>%
  mutate(site = "BIOCARD") %>%
  mutate(gender = as.character(gender)) %>%
  mutate(Sex = case_when(
    gender == "F" ~ 2,
    gender == "M" ~ 1
  )) %>%
  select(Sex, onsetage, diagnosis, ID, site)

# Remove rows with missing or empty diagnosis from PAC data
data<- data_merge %>%
  mutate(across(diagnosis, ~ na_if(., ""))) %>%
  filter(!is.na(diagnosis))

# Filter BIOCARD records from PAC data to avoid duplication during merge
# Only retain BIOCARD IDs from dat_surv that already exist in PAC data
data_biocard <- data %>% filter(site == "BIOCARD")
filtered_merged <- semi_join(merged, data_biocard, by = "ID")

# Combine BIOCARD early data with PAC data
data_merge1 <- bind_rows(filtered_merged, data)

# Identify IDs appearing across multiple sites to avoid ID collision
# Append site suffix to duplicate IDs to create unique identifiers
duplicates <- data_merge1 %>%
  group_by(ID) %>%
  filter(n_distinct(site) > 1)

data_merge1 <- data_merge1 %>%
  mutate(ID_new = ifelse(ID %in% duplicates$ID, paste0(ID, "_", site), ID))

# Compute months from baseline (MOFROMBL) for BIOCARD early records
# where MOFROMBL is missing, back-calculate using onset age and baseline age
data_merge2 <- data_merge1 %>%
  mutate(onsetage = replace_na(onsetage, NA)) %>%
  group_by(ID_new) %>%
  # Carry forward the first non-missing baseline age within each subject
  mutate(AgeAtPACBaseline = ifelse(is.na(AgeAtPACBaseline),
                                   first(na.omit(AgeAtPACBaseline)),
                                   # Only impute MOFROMBL if missing AND onset age is after baseline age
                                   AgeAtPACBaseline)) %>%
  mutate(
    MOFROMBL = ifelse(
      is.na(MOFROMBL) & !is.na(onsetage) & AgeAtPACBaseline < onsetage,
      12 * (onsetage-AgeAtPACBaseline),
      MOFROMBL
    )
  ) %>%
  ungroup() %>%
  # Remove remaining records with no valid time reference
  filter(!is.na(MOFROMBL)) 

# Save merged dataset for downstream analysis
write.csv(data_merge2, "C:/Users/laila/OneDrive/Desktop/daisy/result/Jiyue_AD_R_code/PACC_merged_BIOCARD.csv", row.names = FALSE)

####Basic  Data Cleaning####
# Identify and remove patients whose baseline diagnosis is MCI or Dementia
# Only patients who were Normal or Impaired-not-MCI at baseline are retained
patients_to_remove <- data_merge2 %>%
  group_by(ID_new) %>%
  filter(MOFROMBL == min(MOFROMBL)) %>%  
  ungroup() %>%
  filter(diagnosis %in% c("MCI", "Dementia")) %>%
  pull(ID_new)

cat("Patients removed due to non-normal baseline:", 
    length(unique(patients_to_remove)), "\n")

# Select variables needed for downstream analysis and apply exclusion
data_clean <- data.frame(
  ID = data_merge2$ID_new,
  months= data_merge2$MOFROMBL,
  diagnosis = data_merge2$diagnosis,
  apoe = data_merge2$apoe,
  age = data_merge2$AgeAtPACBaseline
) %>%
  filter(!ID %in% patients_to_remove) 

cat("Unique subjects after baseline cleaning:", 
    n_distinct(data_clean$ID), "\n")

# Define diagnostic transition types and assign binary event indicator
# Transitions are defined between consecutive visits within each subject
data_clean2 <- data_clean %>%
  group_by(ID) %>%
  arrange(months) %>%
  mutate(type = case_when(
    diagnosis == 'MCI' & lag(diagnosis) %in% c('Normal', 'Impaired not MCI') ~ "CN2MCI",
    diagnosis %in% c('Normal', 'Impaired not MCI') & lag(diagnosis) == 'MCI' ~ "MCI2CN",
    diagnosis == 'Dementia' & lag(diagnosis) %in% c('Normal', 'Impaired not MCI') ~ "CN2AD",
    diagnosis %in% c('Normal', 'Impaired not MCI') & lag(diagnosis) == 'Dementia' ~ "AD2CN",
    diagnosis == 'Dementia' & lag(diagnosis) == 'MCI' ~ "MCI2AD",
    diagnosis == 'MCI' & lag(diagnosis) == 'Dementia' ~ "AD2MCI",
    TRUE ~ "0"
  )) %>%
  # Flag the last observation per subject for censoring purposes
  mutate(is_last = row_number() == n()) %>%
  mutate(event = ifelse(!is.na(type) & type != "0", 1, 0)) %>%
  # Retain only event records and the final observation (censoring point)
  filter(is_last | event == 1)

# For subjects whose last record is also an event,
# add an extra censoring row to properly close the follow-up
additional_rows <- data_clean2 %>%
  filter(is_last & event == 1) %>%
  mutate(event = 0,
         weighted = 0)

# Combine event records and additional censoring rows, sort by ID and time
final_data <- bind_rows(data_clean2, additional_rows) %>%
  group_by(ID) %>%
  fill(apoe, .direction = "downup") %>%
  ungroup() %>%
  mutate(
    apoe4 = case_when(
      apoe %in% c(24, 34, 44) ~ 1,
      is.na(apoe)             ~ NA_real_,  
      TRUE                    ~ 0
    )
  ) %>%
  arrange(ID, months)

# Fill missing APOE values within each subject using adjacent records,
# then exclude subjects with no APOE information available
# Define APOE4 carrier status: genotypes 24, 34, 44 are considered carriers
TIME_CUTOFF <- 255
final_data <- final_data %>%
  filter(months <= TIME_CUTOFF)

# Descriptive statistics for the final analytic sample

cat("Final records in analytic dataset:", nrow(final_data), "\n")
cat("Final unique subjects:", n_distinct(final_data$ID), "\n")

# Save final cleaned dataset for MCF and AUC analysis
write.csv(final_data, "C:/Users/laila/OneDrive/Desktop/daisy/result/Jiyue_AD_R_code/AUC_data.csv", row.names = FALSE)


followup_time_diag <- final_data %>%
  group_by(ID) %>%
  summarise(followup = max(months), .groups = "drop")

data_table1_diag <- final_data %>%
  group_by(ID) %>%
  arrange(months) %>%
  slice(1) %>%
  ungroup() %>%
  mutate(
    baseline_dx=diagnosis
  )%>%
  left_join(followup_time_diag, by = "ID")

summary_diag_total <- data_table1_diag %>%
  summarise(
    n             = n(),
    age_mean      = round(mean(age, na.rm = TRUE), 1),
    age_sd        = round(sd(age, na.rm = TRUE), 1),
    followup_mean = round(mean(followup, na.rm = TRUE), 1),
    followup_sd   = round(sd(followup, na.rm = TRUE), 1),
    pct_apoe4     = round(mean(apoe4 == 1, na.rm = TRUE) * 100, 1),
    n_apoe_missing = sum(is.na(apoe4)),           
    pct_apoe_missing = round(mean(is.na(apoe4)) * 100, 1),  
    pct_CN        = round(mean(baseline_dx %in% c("Normal", "Impaired not MCI"), na.rm = TRUE) * 100, 1),
    pct_MCI       = round(mean(baseline_dx == "MCI", na.rm = TRUE) * 100, 1),
    pct_AD        = round(mean(baseline_dx == "Dementia", na.rm = TRUE) * 100, 1)
  ) %>%
  mutate(group = "Total")

summary_diag_apoe <- bind_rows(
  data_table1_diag %>%
    filter(!is.na(apoe4)) %>%
    group_by(apoe4) %>%
    summarise(
      n             = n(),
      age_mean      = round(mean(age, na.rm = TRUE), 1),
      age_sd        = round(sd(age, na.rm = TRUE), 1),
      followup_mean = round(mean(followup, na.rm = TRUE), 1),
      followup_sd   = round(sd(followup, na.rm = TRUE), 1),
      pct_CN        = round(mean(baseline_dx %in% c("Normal", "Impaired not MCI"), na.rm = TRUE) * 100, 1),
      pct_MCI       = round(mean(baseline_dx == "MCI", na.rm = TRUE) * 100, 1),
      pct_AD        = round(mean(baseline_dx == "Dementia", na.rm = TRUE) * 100, 1),
      .groups       = "drop"
    ) %>%
    mutate(group = ifelse(apoe4 == 1, "APOE4 Carrier", "Non-carrier")),

  data_table1_diag %>%
    filter(is.na(apoe4)) %>%
    summarise(
      n             = n(),
      age_mean      = round(mean(age, na.rm = TRUE), 1),
      age_sd        = round(sd(age, na.rm = TRUE), 1),
      followup_mean = round(mean(followup, na.rm = TRUE), 1),
      followup_sd   = round(sd(followup, na.rm = TRUE), 1),
      pct_CN        = round(mean(baseline_dx %in% c("Normal", "Impaired not MCI"), na.rm = TRUE) * 100, 1),
      pct_MCI       = round(mean(baseline_dx == "MCI", na.rm = TRUE) * 100, 1),
      pct_AD        = round(mean(baseline_dx == "Dementia", na.rm = TRUE) * 100, 1)
    ) %>%
    mutate(group = "APOE Unknown", apoe4 = NA_real_)
)

summary_diag <- bind_rows(
  summary_diag_total,
  summary_diag_apoe
) %>%
  select(group, n, age_mean, age_sd,
         followup_mean, followup_sd,
         pct_apoe4, pct_CN, pct_MCI, pct_AD)

print(summary_diag)
write.csv(summary_diag,  "C:/Users/laila/OneDrive/Desktop/daisy/result/Jiyue_AD_R_code/original data/summary_diag.csv", row.names = FALSE)
