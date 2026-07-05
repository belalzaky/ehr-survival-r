# build_survival_data.R
#
# Lap 1 — build a one-row-per-patient survival dataset for time-to-hypertension,
# using the synthetic EHR data from the sibling "synthea-ehr" project.
#
# ── What is "survival analysis"? ──────────────────────────────────────────
#
# Survival analysis studies TIME UNTIL AN EVENT happens (here: a hypertension
# diagnosis). Not every patient in the data actually gets the event during
# the period we can observe them — some patients just stop showing up (their
# last encounter passes) before ever being diagnosed. We can't pretend they
# "never" get hypertension; we only know they didn't get it *yet, as far as
# we observed them*. This is called "censoring", and every row in our output
# will have:
#   time  — how many days we followed this patient
#   event — 1 if we saw the diagnosis happen, 0 if we stopped watching first
#           (censored)
#
# ── 1. Make sure the `survival` package is installed ──────────────────────
#
# `survival` ships with base R on many systems, but not always. This checks
# if it's already installed, and only installs it if it's missing — so
# re-running this script doesn't re-download anything.

if (!requireNamespace("survival", quietly = TRUE)) {
  install.packages("survival")
}
library(survival)   # gives us Surv() and related conventions for later laps

# ── 2. Read the raw Synthea CSV exports ────────────────────────────────────
#
# We reuse the same raw CSVs that the synthea-ehr project's ehr.db was built
# from, rather than duplicating the data into this project. `read.csv()` is
# base R's built-in CSV reader — no extra package needed.
#
# stringsAsFactors = FALSE keeps text columns (like DESCRIPTION) as plain
# character strings instead of R's older "factor" type, which is what you
# want for filtering/matching text.

data_dir <- path.expand("~/Documents/synthea-ehr/data")

patients   <- read.csv(file.path(data_dir, "patients.csv"),   stringsAsFactors = FALSE)
encounters <- read.csv(file.path(data_dir, "encounters.csv"), stringsAsFactors = FALSE)
conditions <- read.csv(file.path(data_dir, "conditions.csv"), stringsAsFactors = FALSE)

# ── 3. Parse the date columns ──────────────────────────────────────────────
#
# `as.Date()` turns a text column into a real Date object, so we can later
# subtract two dates and get a number of days back.
#
# Gotcha: encounters.csv stores full timestamps like "2010-01-23T17:45:28Z",
# while conditions.csv and patients.csv store plain dates like "2001-05-01".
# as.Date() can't parse the timestamp format directly, so for encounters we
# first chop off everything after the date part with substr(x, 1, 10).

encounters$START_DATE <- as.Date(substr(encounters$START, 1, 10))
conditions$START_DATE <- as.Date(conditions$START)
patients$BIRTHDATE    <- as.Date(patients$BIRTHDATE)

# ── 4. Find each patient's observation window ──────────────────────────────
#
# `aggregate()` is base R's "group by + summarise" tool. The formula
# `START_DATE ~ PATIENT` means: "group rows by PATIENT, and summarise their
# START_DATE column". FUN = min / FUN = max pick the earliest / latest date
# in each group.
#
# origin_df:  each patient's FIRST encounter date — this is day 0 of their
#             follow-up ("time" will be measured from here).
# last_df:    each patient's LAST encounter date — if they're never
#             diagnosed, this is where their follow-up gets cut off
#             (censored).

origin_df <- aggregate(START_DATE ~ PATIENT, data = encounters, FUN = min)
names(origin_df) <- c("patient_id", "origin_date")

last_df <- aggregate(START_DATE ~ PATIENT, data = encounters, FUN = max)
names(last_df) <- c("patient_id", "last_encounter_date")

# ── 5. Find each patient's first hypertension diagnosis (if any) ───────────
#
# We only keep rows where DESCRIPTION is exactly "Hypertension" (that's the
# real condition string in this dataset — confirmed by inspecting
# conditions.csv). Patients who never appear in this filtered table simply
# never got the diagnosis.
#
# If a patient somehow has more than one "Hypertension" row (e.g. it was
# recorded again at a later encounter), we want the EARLIEST one — that's
# the actual moment the event happened.

htn_conditions <- conditions[conditions$DESCRIPTION == "Hypertension", ]
htn_df <- aggregate(START_DATE ~ PATIENT, data = htn_conditions, FUN = min)
names(htn_df) <- c("patient_id", "htn_date")

# ── 6. Flag diabetes and obesity (baseline covariates for later laps) ─────
#
# These are simple "ever diagnosed" flags — 1 if the condition appears
# anywhere in the patient's record, 0 otherwise. That's a simplification
# (it ignores exactly *when* the diagnosis happened relative to hypertension)
# but it's fine for Lap 1; later laps could turn these into time-varying
# covariates instead.
#
# "Diabetes" here is Synthea's short label for its diabetes module, which
# uses SNOMED code 44054006 = Diabetes mellitus type 2.
# Obesity has two severity variants in this dataset, so we match either.

diabetes_ids <- unique(conditions$PATIENT[conditions$DESCRIPTION == "Diabetes"])

obesity_labels <- c(
  "Body mass index 30+ - obesity (finding)",
  "Body mass index 40+ - severely obese (finding)"
)
obesity_ids <- unique(conditions$PATIENT[conditions$DESCRIPTION %in% obesity_labels])

# ── 7. Start assembling the output, one row per patient ───────────────────
#
# We start from `origin_df` (only patients who have at least one encounter —
# without an encounter we have no origin date, so we can't compute a
# follow-up time for them at all) and `merge()` the other pieces onto it.
#
# merge() is base R's SQL-style JOIN. `all.x = TRUE` means "keep every row
# from the left table even if there's no match on the right" — exactly what
# we want for htn_df, since most patients WON'T have a hypertension row, and
# that absence is meaningful (it means event = 0), not an error.

surv_df <- merge(origin_df, last_df, by = "patient_id")                 # inner join: every patient has both, by construction
surv_df <- merge(surv_df, htn_df, by = "patient_id", all.x = TRUE)      # left join: NA htn_date means "never diagnosed"

# ── 8. Compute event and time ───────────────────────────────────────────────
#
# is.na(htn_date) is TRUE for patients with no hypertension diagnosis.
# ifelse(condition, value_if_TRUE, value_if_FALSE) picks the right value
# for each row in one vectorised step (no loop needed).
#
# event: 1 if they DO have a diagnosis date (not NA), 0 otherwise.
# time:  days from origin to whichever date marks the end of follow-up —
#        the diagnosis date if event = 1, the last encounter date if
#        censored (event = 0).

surv_df$event <- ifelse(is.na(surv_df$htn_date), 0, 1)

end_date   <- ifelse(surv_df$event == 1, surv_df$htn_date, surv_df$last_encounter_date)
end_date   <- as.Date(end_date, origin = "1970-01-01")  # ifelse() strips the Date class, so we restore it here
surv_df$time <- as.numeric(end_date - surv_df$origin_date)

# ── 9b. Clamp a rare one-day rounding artifact ─────────────────────────────
#
# encounters.csv stores full timestamps ("2010-01-23T17:45:28Z") but
# conditions.csv stores plain dates ("2010-01-23") with no time-of-day.
# When a patient is diagnosed with hypertension AT their very first
# encounter, truncating the encounter's timestamp down to a date can very
# occasionally land one calendar day later than the condition's own date
# stamp for that same visit — giving time = -1, which is meaningless (you
# can't be diagnosed before you're first observed). This affects a small
# number of patients; we treat them as diagnosed on day 0 of follow-up
# rather than dropping them.

n_negative <- sum(surv_df$time < 0)
if (n_negative > 0) {
  cat("Note:", n_negative, "patient(s) had a time of -1 day",
      "(diagnosis and first encounter landed on the same visit but different",
      "date stamps) — clamped to 0.\n\n")
  surv_df$time[surv_df$time < 0] <- 0
}

# ── 9. Add covariates: age, sex, diabetes, obesity ─────────────────────────
#
# Age is calculated AT THE ORIGIN DATE (their first encounter), not today —
# that's the correct baseline age for a survival model, since it's a
# snapshot of the patient at the start of their follow-up.
# 365.25 accounts for leap years when converting days to years.

surv_df <- merge(surv_df, patients[, c("Id", "BIRTHDATE", "GENDER")],
                  by.x = "patient_id", by.y = "Id")

surv_df$age <- floor(as.numeric(surv_df$origin_date - surv_df$BIRTHDATE) / 365.25)
surv_df$sex <- surv_df$GENDER

surv_df$diabetes <- ifelse(surv_df$patient_id %in% diabetes_ids, 1, 0)
surv_df$obesity  <- ifelse(surv_df$patient_id %in% obesity_ids, 1, 0)

# ── 10. Keep only the columns we actually want, in the requested order ────

surv_df <- surv_df[, c("patient_id", "time", "event", "age", "sex", "diabetes", "obesity")]

# ── 11. Sanity check + summary ──────────────────────────────────────────────
#
# table() counts how many rows fall into each value of a column — a quick
# way to see how many patients had the event vs. were censored.

cat("Event vs censored breakdown:\n")
print(table(event = surv_df$event))

cat("\nMedian follow-up time (days):", median(surv_df$time), "\n")
cat("Total patients in surv_df:", nrow(surv_df), "\n")

# ── 12. Save the output ────────────────────────────────────────────────────
#
# row.names = FALSE stops write.csv from adding an extra unnamed index
# column at the start of the file.

write.csv(surv_df, "survival_data.csv", row.names = FALSE)
cat("\nSaved: survival_data.csv\n")
