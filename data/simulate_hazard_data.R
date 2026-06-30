# data/simulate_hazard_data.R
# ------------------------------------------------------------------
# Generates data/hazard_data.csv: a simulated stand-in for
# PACC_merged_BIOCARD.csv (the merged multi-cohort dataset that
# data_cleaning/PAC_data_cleaning.R produces and hazard_model.R reads
# directly, before any diagnosis-transition or CDR-transition derivation
# happens). Kept separate from simulate_data.R because hazard_model.R
# needs different columns (continuous follow-up months, age, the raw
# diagnosis text, and a per-visit APOE genotype with some missingness)
# than AUC_data.csv / cdr_final.csv need.
#
# Columns: ID, MOFROMBL (months since baseline), AgeAtPACBaseline,
# diagnosis (Normal / Impaired not MCI / MCI / Dementia), apoe (genotype,
# some visits missing -- hazard_model.R fills these within-subject).
# ------------------------------------------------------------------

library(dplyr)

set.seed(42)

n_subjects   <- 300
genotypes    <- c(22, 23, 24, 33, 34, 44)
geno_weights <- c(0.02, 0.12, 0.10, 0.55, 0.18, 0.03)  # roughly population-realistic

simulate_subject <- function(id) {
  age0  <- round(runif(1, 55, 80), 1)
  apoe  <- sample(genotypes, 1, prob = geno_weights)
  apoe4 <- apoe %in% c(24, 34, 44)

  n_visits <- sample(3:8, 1)
  months   <- sort(round(c(0, cumsum(sample(seq(6, 18, by = 6), n_visits - 1, replace = TRUE))), 1))

  # Faster expected progression for APOE4 carriers (for the simulated data to
  # show a plausible, non-degenerate hazard ratio profile -- not derived from
  # the real cohort data in any way).
  hazard_scale <- if (apoe4) 0.018 else 0.010
  event_month  <- rexp(1, rate = hazard_scale)

  diagnosis <- ifelse(months >= event_month,
                       sample(c("MCI", "Dementia"), 1, prob = c(0.7, 0.3)),
                       "Normal")
  # Occasionally start as "Impaired not MCI" instead of "Normal" pre-event
  if (runif(1) < 0.1) {
    diagnosis[diagnosis == "Normal"] <- "Impaired not MCI"
  }

  # Each visit has its own genotype reading; ~15% missing per visit (filled
  # within-subject downstream via fill(apoe, .direction = "downup"))
  apoe_visit <- rep(apoe, n_visits)
  apoe_visit[runif(n_visits) < 0.15] <- NA

  data.frame(
    ID                = paste0("SUBJ", id),
    MOFROMBL          = months,
    AgeAtPACBaseline  = age0,
    diagnosis         = diagnosis,
    apoe              = apoe_visit
  )
}

hazard_data <- bind_rows(lapply(1:n_subjects, simulate_subject))

write.csv(hazard_data, "data/hazard_data.csv", row.names = FALSE)
cat("data/hazard_data.csv written:", nrow(hazard_data), "rows,",
    n_subjects, "subjects\n")
