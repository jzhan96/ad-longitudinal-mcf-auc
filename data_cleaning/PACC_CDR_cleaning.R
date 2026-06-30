# data_cleaning/PACC_CDR_cleaning.R
# ------------------------------------------------------------------
# METHODOLOGY REFERENCE -- NOT RUNNABLE AS-IS.
#
# This script documents how data/cdr_final.csv (the simulated dataset
# used by the CDR-line analysis/ scripts) was originally derived:
# standardizing CDR scores across four sites (ACS, AIBL, BIOCARD, WRAP),
# merging in BIOCARD's separate 5-year-gap follow-up records via the
# same age-based temporal alignment used in the PAC line, deriving
# CDR-change events, and computing summary statistics.
#
# It reads from private, unpublished source files (raw site exports,
# a .rda survival object, an internal demographics spreadsheet) that are
# not included in this repository and cannot be shared. It is kept here
# as a record of the cleaning logic, not as code you can execute.
#
# data/cdr_final.csv reproduces the OUTPUT structure of this script
# (same columns: site, ID, month, diagnosis, apoe, cdr, event, is_last,
# age, apoe4) using simulated data, so the downstream analysis/ scripts
# run end-to-end without needing this file at all.
# ------------------------------------------------------------------

library(dplyr)
library(readxl)
library(stringr)
library(ggplot2)

#### Load and Standardise Site-Specific CDR Data ####

# Load CDR data from each site and standardise column names
# BLSA excluded as it has no CDR values (see commented code below)
ACS <- read.csv("C:/Users/laila/OneDrive/Desktop/daisy/clinical_merge/ACS_merge.csv") %>%
  rename(ID = OASIS_Subject_ID, month = MOFROMBL) %>%
  select(ID, cdr, month, PAC_VisitNo) %>%
  mutate(site = "ACS")

AIBL <- read.csv("C:/Users/laila/OneDrive/Desktop/daisy/clinical_merge/AIBL_merge.csv") %>%
  rename(ID = AIBL.Id,
         cdr = Neuropsych.CDR.score,
         month = MOFROMBL,
         PAC_VisitNo = PAC_VISITNO) %>%
  select(ID, cdr, month, PAC_VisitNo) %>%
  mutate(site = "AIBL")

BIOCARD <- read.csv("C:/Users/laila/OneDrive/Desktop/daisy/clinical_merge/BIOCARD_merge.csv") %>%
  select(ID = JHUANONID,
         cdr = CDRGLOB,
         month = MOFROMBL,
         PAC_VisitNo = PAC_VISITNO) %>%
  mutate(site = "BIOCARD")

WRAP <- read.csv("C:/Users/laila/OneDrive/Desktop/daisy/clinical_merge/WRAP_merge.csv") %>%
  select(ID = Reggieid,
         cdr = CDRRating,
         month = MOFROMBL,
         PAC_VisitNo = PAC_VISITNO) %>%
  mutate(site = "WRAP")
# BLSA excluded — no CDR values available

#### Load and Merge BIOCARD 5-Year Gap Data ####
data_merge <- read.csv("C:/Users/laila/OneDrive/Desktop/daisy/PAC_Demo_Clinical_Cognitive.csv")

load("C:/Users/laila/OneDrive/Desktop/daisy/clinical_merge/dat_surv.rda")

BIOCARD_corre <- read_excel("C:/Users/laila/OneDrive/Desktop/daisy/clinical_merge/BIOCARD_Demographics_2023.02.18.xlsx")
dat_surv <- dat_surv %>% rename(SUBJECT_ID = Study.ID)
merged <- merge(dat_surv, BIOCARD_corre, by = "SUBJECT_ID") %>%
  rename(
    AgeAtPACBaseline = onset.age,
    diagnosis = diag,
    ID = JHUANONID
  ) %>%
  mutate(diagnosis = str_to_title(diagnosis),
         diagnosis = case_when(
           diagnosis == "Impaired Not Mci" ~ "Impaired not MCI",
           diagnosis == "Mci" ~ "MCI",
           TRUE ~ diagnosis
         ))%>%
  mutate(site = "BIOCARD") %>%
  mutate(gender = as.character(gender)) %>%
  mutate(Sex = case_when(
    gender == "F" ~ 2,
    gender == "M" ~ 1
  )) %>%
  select(Sex, AgeAtPACBaseline, diagnosis, ID, site)

# Combine BIOCARD early data with PAC data
# Back-calculate MOFROMBL for BIOCARD early records using age difference
data_merge2 <- bind_rows(merged, data_merge) %>%
  group_by(ID) %>%
  mutate(
    first_non_na_AgeAtEntry = ifelse(
      all(is.na(AgeAtEntry)), 
      NA_real_,  # Use NA_real_ as the default for numeric data
      first(na.omit(AgeAtEntry))
    ),
    MOFROMBL = ifelse(
      is.na(MOFROMBL),
      ifelse(
        AgeAtPACBaseline < first_non_na_AgeAtEntry,
        12 * (-AgeAtPACBaseline + first_non_na_AgeAtEntry),
        12 * (AgeAtPACBaseline - first_non_na_AgeAtEntry)
      ),
      MOFROMBL
    ),
    MOFROMBL = ifelse(is.na(MOFROMBL), 0, MOFROMBL)
  ) 

duplicates <- data_merge2%>%
  group_by(ID) %>%
  filter(n_distinct(site) > 1)

data_merge2<- data_merge2 %>%
  mutate(ID_new = ifelse(ID %in% duplicates$ID, paste0(ID, "_", site), ID)) %>%
  ungroup() %>%
  select(-ID) 

####Basic  Data Cleaning####
# Filter out NA months, round to 1 decimal, select required columns
data2<- data_merge2 %>%
  filter(!is.na(MOFROMBL)) %>%
  rename(month = MOFROMBL,
         ID = ID_new) %>%
  select(site, ID, month, diagnosis,PAC_VisitNo,apoe, AgeAtPACBaseline) %>%
  mutate(month = round(month, 1))

# Combine all site-specific CDR datasets
# Ensure ID is character type across all sites to prevent merge issues
list_of_b <- list(ACS, AIBL, BIOCARD, WRAP)
list_of_b <- lapply(list_of_b, function(df) {
  df %>%
    mutate(ID = as.character(ID))  
})
data3 <- bind_rows(list_of_b) %>%
  mutate(
    ID = as.character(ID),
    month = round(month, 1)
  ) %>%
  mutate(
    ID = ifelse(ID %in% duplicates$ID, 
                paste0(ID, "_", site), 
                ID)
  )

# Left join CDR data onto main dataset by site, ID, month, and visit number
data4 <- data2 %>%
  left_join(data3%>% select(site, ID, month, cdr, PAC_VisitNo)
            , by = c("site", "ID", "month", "PAC_VisitNo")) %>%
  filter(!is.na(cdr)) 

# Remove invalid CDR codes and define CDR change events
# A CDR change event occurs when CDR differs from the previous visit
data4 <- data4 %>%
  group_by(ID) %>%
  arrange(month) %>% 
  filter(!cdr %in% c(999, 666, 777)) %>%
  mutate(event = ifelse(cdr != lag(cdr, default = first(cdr)), 1, 0)) %>%
  mutate(is_last = row_number() == n()) %>%
  filter(is_last | event == 1) %>%
  ungroup()

# For subjects whose last record is also an event,
# add an extra censoring row to properly close follow-up
additional_rows <- data4 %>%
  filter(is_last & event == 1) %>%
  mutate(event = 0,
         cdr = 0)

final_data <- bind_rows(data4, additional_rows) %>%
  mutate(cdr = ifelse(event == 0, NA, cdr)) %>%
  mutate(age = AgeAtPACBaseline) %>%
  arrange(ID) %>% 
  select(-AgeAtPACBaseline) %>%
  group_by(ID) %>%
  fill(apoe, .direction = "downup") %>%
  ungroup() %>%
  mutate(
    apoe4 = case_when(
      apoe %in% c(24, 34, 44) ~ 1,
      is.na(apoe)             ~ NA_real_,  
      TRUE                    ~ 0
    )
  )

followup_time_cdr <- final_data %>%
  group_by(ID) %>%
  summarise(followup = max(month), .groups = "drop")

data_table1_cdr <- final_data %>%
  group_by(ID) %>%
  arrange(month) %>%
  slice(1) %>%
  ungroup() %>%
  mutate(
    baseline_cdr = case_when(
      cdr == 0   ~ "CDR 0",
      cdr == 0.5 ~ "CDR 0.5",
      cdr >= 1   ~ "CDR ≥1"
    )
  ) %>%
  left_join(followup_time_cdr, by = "ID")

summary_cdr_total <- data_table1_cdr %>%
  summarise(
    n             = n(),
    age_mean      = round(mean(age, na.rm = TRUE), 1),
    age_sd        = round(sd(age, na.rm = TRUE), 1),
    followup_mean = round(mean(followup, na.rm = TRUE), 1),
    followup_sd   = round(sd(followup, na.rm = TRUE), 1),
    pct_apoe4     = round(mean(apoe4 == 1, na.rm = TRUE) * 100, 1),
    pct_cdr0      = round(mean(baseline_cdr == "CDR 0", na.rm = TRUE) * 100, 1),
    pct_cdr05     = round(mean(baseline_cdr == "CDR 0.5", na.rm = TRUE) * 100, 1),
    pct_cdr1plus  = round(mean(baseline_cdr == "CDR ≥1", na.rm = TRUE) * 100, 1)
  ) %>%
  mutate(group = "Total")

summary_cdr_apoe <- bind_rows(
  data_table1_cdr %>%
  filter(!is.na(apoe4)) %>%
  group_by(apoe4) %>%
  summarise(
    n             = n(),
    age_mean      = round(mean(age, na.rm = TRUE), 1),
    age_sd        = round(sd(age, na.rm = TRUE), 1),
    followup_mean = round(mean(followup, na.rm = TRUE), 1),
    followup_sd   = round(sd(followup, na.rm = TRUE), 1),
    pct_cdr0      = round(mean(baseline_cdr == "CDR 0", na.rm = TRUE) * 100, 1),
    pct_cdr05     = round(mean(baseline_cdr == "CDR 0.5", na.rm = TRUE) * 100, 1),
    pct_cdr1plus  = round(mean(baseline_cdr == "CDR ≥1", na.rm = TRUE) * 100, 1),
    .groups       = "drop"
  ) %>%
  mutate(group = ifelse(apoe4 == 1, "APOE4 Carrier", "Non-carrier")),
  
  data_table1_cdr %>%
    filter(is.na(apoe4)) %>%
    summarise(
      n             = n(),
      age_mean      = round(mean(age, na.rm = TRUE), 1),
      age_sd        = round(sd(age, na.rm = TRUE), 1),
      followup_mean = round(mean(followup, na.rm = TRUE), 1),
      followup_sd   = round(sd(followup, na.rm = TRUE), 1),
      pct_cdr0      = round(mean(baseline_cdr == "CDR 0", na.rm = TRUE) * 100, 1),
      pct_cdr05     = round(mean(baseline_cdr == "CDR 0.5", na.rm = TRUE) * 100, 1),
      pct_cdr1plus  = round(mean(baseline_cdr == "CDR ≥1", na.rm = TRUE) * 100, 1),
      .groups       = "drop"
    ) %>%
    mutate(group = "APOE Unknown", apoe4 = NA_real_))

summary_cdr <- bind_rows(
  summary_cdr_total,
  summary_cdr_apoe
) %>%
  mutate(analysis = "CDR-based") %>%
  select(analysis, group, n, age_mean, age_sd,
         followup_mean, followup_sd,
         pct_apoe4, pct_cdr0, pct_cdr05, pct_cdr1plus)

# Save final CDR dataset for MCF analysis
write.csv(final_data, "C:/Users/laila/OneDrive/Desktop/daisy/result/Jiyue_AD_R_code/original data/cdr_final.csv", row.names = FALSE)
write.csv(summary_cdr,  "C:/Users/laila/OneDrive/Desktop/daisy/result/Jiyue_AD_R_code/original data/summary_cdr.csv", row.names = FALSE)
