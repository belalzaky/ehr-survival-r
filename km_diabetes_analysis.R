# km_diabetes_analysis.R
#
# Lap 2 — Kaplan-Meier survival curves for time-to-hypertension, overall and
# split by diabetes status, plus a log-rank test comparing the two groups.
# Builds on surv_df from Lap 1 (build_survival_data.R / survival_data.csv).
#
# ── What is a Kaplan-Meier curve? ──────────────────────────────────────────
#
# A Kaplan-Meier (KM) curve estimates, at every point in time, the
# probability that a patient has NOT yet had the event (here: has not yet
# been diagnosed with hypertension) — i.e. their "survival probability".
# It starts at 1.0 (100% event-free at time 0) and steps DOWN each time
# someone in the data has the event. Censored patients (event = 0) don't
# pull the curve down — they just stop contributing information after their
# last-known date, which is exactly what our `time`/`event` columns encode.

library(survival)

# ── 1. Load the Lap 1 output ────────────────────────────────────────────────

surv_df <- read.csv("survival_data.csv", stringsAsFactors = FALSE)

# ── 2. Build the survival object ────────────────────────────────────────────
#
# Surv(time, event) is the survival package's core data structure: it packs
# the follow-up time and event indicator into one object that every model-
# fitting function below (survfit, survdiff) expects as its response.
# event = 1 means "diagnosed" (an actual observed event); event = 0 means
# "censored" (we stopped watching before it happened, if it ever does).

surv_obj <- Surv(surv_df$time, surv_df$event)

# ── 3. Fit the OVERALL Kaplan-Meier estimate ────────────────────────────────
#
# `~ 1` on the right-hand side means "no grouping variable" — fit one single
# curve using everybody. survfit() does all the KM step-function math for
# us; we just hand it the formula and the data.

fit_overall <- survfit(surv_obj ~ 1, data = surv_df)

# print() on a survfit object gives a compact summary table, including the
# median survival time (the time at which the curve crosses 50%) and its
# 95% confidence interval, IF the curve actually reaches 50%.
cat("── Overall KM summary ──\n")
print(fit_overall)

# ── 4. Plot the overall curve and save it as a PNG ──────────────────────────
#
# png() opens a graphics file; every plot() call after it draws into that
# file instead of on-screen; dev.off() closes and finalises the file. This
# is the standard base-R pattern for saving any plot to disk.
#
# conf.int = TRUE (the default) also draws dashed 95% confidence bands
# around the curve, which is standard practice for KM plots.

png("km_overall.png", width = 800, height = 600)
plot(
  fit_overall,
  xlab = "Time since first encounter (days)",
  ylab = "Probability of remaining hypertension-free",
  main = "Overall Kaplan-Meier curve: time to hypertension diagnosis",
  col  = "steelblue",
  lwd  = 2,
  conf.int = TRUE
)
dev.off()
cat("\nSaved: km_overall.png\n")

# ── 5. Fit KM STRATIFIED by diabetes status ─────────────────────────────────
#
# `~ diabetes` tells survfit() to fit one KM curve PER VALUE of `diabetes`
# (0 = non-diabetic, 1 = diabetic) instead of one curve for everyone. The
# result holds both curves, and printing/plotting it automatically shows
# them side by side / overlaid.

fit_diabetes <- survfit(surv_obj ~ diabetes, data = surv_df)

cat("\n── KM summary by diabetes status ──\n")
print(fit_diabetes)

# ── 6. Plot both curves on one chart with a legend ──────────────────────────
#
# col = c("darkgreen", "firebrick") assigns the first colour to the first
# group survfit() lists (diabetes = 0) and the second colour to the second
# group (diabetes = 1) — survfit always orders groups by the sorted value
# of the grouping variable, so 0 comes before 1.
#
# legend() draws the little colour-key box; its `legend =` labels must be
# given in the SAME order as the colours above so they match correctly.

png("km_by_diabetes.png", width = 800, height = 600)
plot(
  fit_diabetes,
  xlab = "Time since first encounter (days)",
  ylab = "Probability of remaining hypertension-free",
  main = "Kaplan-Meier curves: time to hypertension, by diabetes status",
  col  = c("darkgreen", "firebrick"),
  lwd  = 2,
  conf.int = FALSE   # two sets of confidence bands at once gets cluttered — omit for readability
)
legend(
  "bottomleft",
  legend = c("Non-diabetic", "Diabetic"),
  col    = c("darkgreen", "firebrick"),
  lwd    = 2,
  bty    = "n"        # no box around the legend
)
dev.off()
cat("\nSaved: km_by_diabetes.png\n")

# ── 7. Log-rank test: do the two curves differ significantly? ─────────────
#
# survfit() only ESTIMATES the curves — it doesn't tell you whether the
# difference between them could just be random noise. survdiff() runs the
# log-rank test, which compares the two groups' event timing directly and
# gives a chi-squared statistic and a p-value.
#
# Same formula as the stratified survfit() above, just handed to a
# different function.

logrank <- survdiff(surv_obj ~ diabetes, data = surv_df)

cat("\n── Log-rank test: diabetic vs non-diabetic ──\n")
print(logrank)

# ── 8. Plain-language interpretation ────────────────────────────────────────
#
# survdiff() gives a p-value directly in its printed output ($pvalue in the
# object). We pull it out here to talk about it explicitly.

p_value <- logrank$pvalue

cat("\n── Plain-language summary ──\n")

# Median survival time: the time at which 50% of patients have had the
# event. If FEWER than half of all patients ever have the event during the
# study (which is common — many are censored well before the curve gets
# that low), the curve never crosses 50%, and the "median" is undefined
# (survfit reports it as NA). That's not a bug — it just means "most
# patients in this dataset hadn't been diagnosed by the time we stopped
# watching them," which is a real and useful finding on its own.

overall_median <- summary(fit_overall)$table["median"]
if (is.na(overall_median)) {
  cat("Overall median survival time: NOT REACHED — fewer than half of all\n")
  cat("patients were ever diagnosed with hypertension during their observed\n")
  cat("follow-up, so the KM curve never drops to 50%.\n")
} else {
  cat("Overall median survival time:", overall_median, "days\n")
}

cat("\nLog-rank test p-value:", format.pval(p_value, digits = 3), "\n")
if (p_value < 0.05) {
  cat("This is below the conventional 0.05 threshold, so the difference\n")
  cat("between the diabetic and non-diabetic curves is UNLIKELY to be due to\n")
  cat("chance alone — diabetic patients appear to develop hypertension on a\n")
  cat("genuinely different timeline than non-diabetic patients (check\n")
  cat("km_by_diabetes.png: whichever curve drops faster/lower is reaching\n")
  cat("hypertension sooner / more often).\n")
} else {
  cat("This is above the conventional 0.05 threshold, so we do NOT have\n")
  cat("strong evidence that the two curves differ — any visual gap between\n")
  cat("them in km_by_diabetes.png could plausibly be due to chance rather\n")
  cat("than a real difference in how quickly diabetic vs non-diabetic\n")
  cat("patients develop hypertension.\n")
}
