# forest_plot.R
#
# Lap 4 — no new modelling. This just re-fits the Lap 3 Cox model (cheap;
# takes a fraction of a second) so we have its hazard ratios and confidence
# intervals in hand, then draws them as a "forest plot" — the standard way
# a set of hazard ratios gets presented in a write-up, so a reader can see
# at a glance which effects are real (CI doesn't cross 1) and how big they
# are relative to each other.
#
# ── What is a forest plot, and why the log scale? ──────────────────────────
#
# Each row is one covariate: a point at its hazard ratio (HR), with a
# horizontal line ("whisker") spanning its 95% confidence interval. A
# vertical dashed line marks HR = 1 (no effect). If a covariate's whisker
# crosses that line, its effect isn't statistically distinguishable from
# "no effect" — exactly what we saw for age and sex in Lap 3.
#
# Hazard ratios are drawn on a LOG scale (not a plain 0-to-N scale) because
# HR = 0.5 (half the risk) and HR = 2 (double the risk) are equally sized
# effects in opposite directions — a log scale makes them visually
# symmetric around 1, whereas a plain linear scale would visually squash
# every "protective" effect (HR < 1) into a tiny sliver near zero.

library(survival)

# ── 1. Load data and re-fit the Lap 3 model ─────────────────────────────────

surv_df  <- read.csv("survival_data.csv", stringsAsFactors = FALSE)
cox_fit  <- coxph(Surv(time, event) ~ age + sex + diabetes + obesity, data = surv_df)

# ── 2. Pull out HR + CI per covariate (same approach as Lap 3) ─────────────

hr_table <- data.frame(
  covariate = rownames(summary(cox_fit)$coefficients),
  HR        = summary(cox_fit)$conf.int[, "exp(coef)"],
  CI_lower  = summary(cox_fit)$conf.int[, "lower .95"],
  CI_upper  = summary(cox_fit)$conf.int[, "upper .95"]
)

# Friendlier labels for the plot than the raw model term names.
hr_table$label <- c("Age (per year)", "Sex: Male vs Female", "Diabetes (ever)", "Obesity (ever)")

# ── 3. Draw the forest plot ─────────────────────────────────────────────────
#
# We build this with base R's plot() + segments() + points() rather than a
# dedicated forest-plot package, since it's only 4 rows and keeps the
# dependency list exactly the same as every earlier lap (just `survival`).
#
# The plotting logic:
#   - one horizontal row per covariate, evenly spaced on the y-axis
#   - x-axis is HR on a log scale (log = "x")
#   - segments() draws each covariate's CI whisker
#   - points() draws the HR point estimate on top of its whisker
#   - abline(v = 1) draws the "no effect" reference line

n <- nrow(hr_table)
y_positions <- n:1   # top row = first covariate in the table, reading top-to-bottom

png("hazard_ratios.png", width = 800, height = 500)

# Default margins don't leave enough room on the left for our (long)
# covariate labels, so they'd get clipped by the edge of the image.
# par(mar = c(bottom, left, top, right)) sets margin size in "lines of
# text" — we widen the left margin from its default of ~4 to 11.
par(mar = c(5, 11, 4, 2))

# Set up blank axes first (type = "n" draws nothing yet), sized to fit the
# widest confidence interval with a little padding on each side.
x_range <- range(c(hr_table$CI_lower, hr_table$CI_upper))
plot(
  NA, NA,
  xlim = c(x_range[1] * 0.85, x_range[2] * 1.15),
  ylim = c(0.5, n + 0.5),
  log  = "x",
  yaxt = "n",                      # suppress default y-axis; we draw our own labels
  xlab = "Hazard ratio (log scale, 95% CI)",
  ylab = "",
  main = "Cox model: hazard ratios for time to hypertension diagnosis"
)

# Reference line at HR = 1 (no effect), drawn first so points/whiskers sit on top.
abline(v = 1, lty = 2, col = "grey40")

# CI whiskers.
segments(
  x0 = hr_table$CI_lower, x1 = hr_table$CI_upper,
  y0 = y_positions,        y1 = y_positions,
  lwd = 2, col = "steelblue"
)

# Point estimates.
points(hr_table$HR, y_positions, pch = 15, cex = 1.6, col = "steelblue")

# Covariate labels on the left (our own y-axis, since yaxt = "n" hid the default one).
axis(2, at = y_positions, labels = hr_table$label, las = 1)

dev.off()
cat("Saved: hazard_ratios.png\n")
