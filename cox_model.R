# cox_model.R
#
# Lap 3 — a Cox proportional-hazards model for time-to-hypertension, adjusting
# for age, sex, diabetes, and obesity together, plus a check of whether the
# model's core assumption actually holds in this data.
# Builds on surv_df from Lap 1 (survival_data.csv).
#
# ── What does Cox regression add over Lap 2's KM curves? ───────────────────
#
# Lap 2's Kaplan-Meier curves compared diabetic vs non-diabetic patients
# RAW — with no adjustment for anything else. But diabetic patients in this
# data might also, on average, be older, or more often obese — and older,
# obese patients get hypertension faster REGARDLESS of diabetes. So Lap 2's
# gap between the curves could be partly (or entirely) explained by age and
# obesity riding along with diabetes, not diabetes itself.
#
# Cox regression asks a sharper question: "holding age, sex, and obesity
# fixed, does diabetes status alone still change how fast someone develops
# hypertension?" Its output is a HAZARD RATIO (HR) per covariate — how much
# a one-unit increase (or, for a yes/no covariate, going from "no" to "yes")
# multiplies your instantaneous risk of the event at any moment, versus
# everyone else with the same values on the other covariates.
#   HR = 1   -> no effect
#   HR > 1   -> higher risk (faster time to event)
#   HR < 1   -> lower risk (slower time to event)

library(survival)

# ── 1. Load the Lap 1 output ────────────────────────────────────────────────

surv_df <- read.csv("survival_data.csv", stringsAsFactors = FALSE)

# ── 2. Fit the Cox model ────────────────────────────────────────────────────
#
# The formula reads just like lm()/glm(): outcome ~ predictors. Surv(time,
# event) on the left is the same survival object idea from Lap 2, just built
# inline this time instead of as a separate variable.
#
# `sex` is the text column "M"/"F" straight from Lap 1 — coxph() (like most
# R modelling functions) automatically converts a character/text predictor
# into a factor internally, using alphabetical order to decide the
# reference level. "F" sorts before "M", so the model reports the effect of
# being male RELATIVE TO female (a coefficient called "sexM").

cox_fit <- coxph(Surv(time, event) ~ age + sex + diabetes + obesity, data = surv_df)

cat("── Cox model summary (raw R output) ──\n")
print(summary(cox_fit))

# ── 3. Build a clean hazard-ratio table ─────────────────────────────────────
#
# summary(cox_fit)$conf.int already contains the hazard ratio (as
# "exp(coef)") and its 95% confidence interval bounds for every covariate.
# summary(cox_fit)$coefficients holds the p-value in its last column.
# We pull the pieces we want out of each and glue them into one small,
# readable table instead of the denser default printout above.

hr_table <- data.frame(
  covariate = rownames(summary(cox_fit)$coefficients),
  HR        = summary(cox_fit)$conf.int[, "exp(coef)"],
  CI_lower  = summary(cox_fit)$conf.int[, "lower .95"],
  CI_upper  = summary(cox_fit)$conf.int[, "upper .95"],
  p_value   = summary(cox_fit)$coefficients[, "Pr(>|z|)"]
)
rownames(hr_table) <- NULL   # drop R's auto row names, we already have a covariate column

# round() just makes the printed numbers less noisy — the fitted model
# itself is unaffected, this is purely for display.
hr_table$HR       <- round(hr_table$HR, 2)
hr_table$CI_lower <- round(hr_table$CI_lower, 2)
hr_table$CI_upper <- round(hr_table$CI_upper, 2)
hr_table$p_value  <- format.pval(hr_table$p_value, digits = 3)

cat("\n── Hazard ratio table ──\n")
print(hr_table, row.names = FALSE)

# ── 4. Plain-language interpretation ────────────────────────────────────────
#
# We reference the table above by row so this stays readable even if you
# reorder the formula's predictors later.

diabetes_hr <- hr_table$HR[hr_table$covariate == "diabetes"]

cat("\n── Plain-language interpretation ──\n")
cat("age:       each extra year of age at baseline multiplies hypertension\n")
cat("           risk by the 'age' HR above, holding sex/diabetes/obesity fixed.\n")
cat("           HR > 1 here means older patients develop hypertension faster.\n\n")
cat("sexM:      the HR compares men to women (the reference level), holding\n")
cat("           age/diabetes/obesity fixed.\n\n")
cat("diabetes:  HR =", diabetes_hr, "— this is diabetes's effect on hypertension\n")
cat("           risk AFTER adjusting for age, sex, and obesity. Compare this to\n")
cat("           Lap 2's unadjusted log-rank result (p = 5.46e-08, a large raw\n")
cat("           gap between the two KM curves): if this adjusted HR is smaller\n")
cat("           than the raw Lap 2 gap suggested, it means part of that gap was\n")
cat("           really age/obesity riding along with diabetes, not diabetes\n")
cat("           acting alone. If the HR and its p-value here are still clearly\n")
cat("           above 1 and significant, diabetes has its OWN independent\n")
cat("           association with faster hypertension onset, beyond what\n")
cat("           age/sex/obesity already explain.\n\n")
cat("obesity:   same idea — HR for having an obesity diagnosis at any point,\n")
cat("           holding the other three covariates fixed.\n")

# ── 5. Limitation carried forward from Lap 2 ────────────────────────────────
#
# We are NOT fixing this in Lap 3 — just naming it clearly so it doesn't
# get lost.

cat("\n── Limitation (unchanged from Lap 2) ──\n")
cat("`diabetes` (and `obesity`) are 'ever diagnosed, at any point in the\n")
cat("record' flags, not baseline-at-origin measurements. For some patients,\n")
cat("diabetes may have been diagnosed AFTER hypertension, not before — so\n")
cat("this Cox model can't claim diabetes clearly PRECEDES and CAUSES the\n")
cat("hypertension risk it's associated with, only that the two are linked.\n")
cat("A cleaner future lap would rebuild diabetes/obesity as time-varying\n")
cat("covariates (using their own diagnosis dates), not fix that here.\n")

# ── 6. Check the proportional-hazards assumption ────────────────────────────
#
# Cox regression assumes each covariate's effect on risk is CONSTANT over
# time (that's what "proportional hazards" means — the hazard ratio doesn't
# change as follow-up time goes on). cox.zph() tests this assumption per
# covariate (and overall, in the "GLOBAL" row) by checking whether the
# model's Schoenfeld residuals drift with time — if a covariate's true
# effect actually grows or shrinks over the follow-up period, its residuals
# will show a trend instead of sitting flat, and cox.zph() flags that with
# a small p-value.

zph <- cox.zph(cox_fit)

cat("\n── Proportional-hazards assumption check (cox.zph) ──\n")
print(zph)

# A p-value < 0.05 for any row below means THAT covariate's effect is not
# staying constant over time — the model's assumption is questionable for
# it specifically. The "GLOBAL" row is the overall test across all
# covariates at once.
cat("\nReading the table above: any row (including GLOBAL) with p < 0.05\n")
cat("suggests that covariate's hazard ratio isn't actually constant over\n")
cat("the whole follow-up period — the proportional-hazards assumption is\n")
cat("questionable for it. p >= 0.05 means no strong evidence against the\n")
cat("assumption for that covariate.\n")

# ── 7. Save the Schoenfeld residual plots ───────────────────────────────────
#
# plot() on a cox.zph object draws one panel per covariate — the residuals
# (y-axis) against time (x-axis), with a smoothed trend line. A flat,
# horizontal trend line means "constant effect over time, assumption OK"; a
# clearly sloped or curved line means "effect is changing over time,
# assumption violated" for that covariate.
#
# par(mfrow = c(2, 2)) arranges the next plots into a 2x2 grid on one page
# instead of one plot per page — we have 4 covariates (age, sexM, diabetes,
# obesity), so a 2x2 grid fits all of them onto a single saved image.

png("cox_ph_check.png", width = 900, height = 700)
par(mfrow = c(2, 2))
plot(zph)
dev.off()
cat("\nSaved: cox_ph_check.png\n")
