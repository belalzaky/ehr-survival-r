# EHR Survival Analysis: Time to Hypertension in R

My first R project — a four-lap survival analysis of time-to-hypertension diagnosis, built on the same [Synthea](https://github.com/synthetichealth/synthea) synthetic patient data used in [synthea-ehr](https://github.com/belalzaky/synthea-ehr) and [ehr-ml](https://github.com/belalzaky/ehr-ml). Where ehr-ml asked "does this patient have hypertension?", this project asks a different question: "how long does it take?" — and whether that timeline differs by diabetes status, once you adjust for who's more likely to be diagnosed sooner just from being older or heavier.

> Pharmacology BSc at King's College London. Full write-up and interactive version: [belalzaky.uk](https://belalzaky.uk) · [Substack](https://belalzaky.substack.com) · [LinkedIn](https://www.linkedin.com/in/belalzaky)

---

## What this project does

Four laps, each building on the last:

| Lap | Script | What it does |
|---|---|---|
| 1 | `build_survival_data.R` | Builds `survival_data.csv` — one row per patient: `time` (days from first encounter to hypertension diagnosis, or to last encounter if never diagnosed), `event` (1 = diagnosed, 0 = censored), plus `age`, `sex`, `diabetes`, `obesity` |
| 2 | `km_diabetes_analysis.R` | Kaplan-Meier curves, overall and split by diabetes status; log-rank test |
| 3 | `cox_model.R` | Cox proportional-hazards model adjusting for all four covariates at once; checks whether the model's core assumption actually holds |
| 4 | `forest_plot.R` | No new modelling — just a clean hazard-ratio forest plot for the write-up |

Data source: the raw Synthea CSV exports in `../synthea-ehr/data/` (this project reuses them rather than duplicating the data).

---

## Key finding

**302 of 1,171 patients (25.8%) were diagnosed with hypertension during their observed follow-up; the rest (869) were censored** — we simply stopped watching them (their last encounter) before it happened, if it ever will.

The unadjusted Kaplan-Meier comparison (Lap 2) showed diabetic patients developing hypertension much faster than non-diabetic patients (log-rank p = 5.46e-08). The obvious worry is confounding: diabetic patients might just be older or more often obese, and *that* could be doing the real work. Adjusting for age, sex, and obesity in a Cox model (Lap 3) barely changed the story:

| Covariate | Hazard ratio | 95% CI | p-value |
|---|---|---|---|
| Age (per year) | 1.00 | 0.99 – 1.01 | 0.399 |
| Sex: Male vs Female | 0.91 | 0.73 – 1.15 | 0.445 |
| **Diabetes (ever)** | **2.38** | **1.73 – 3.29** | **1.35e-07** |
| Obesity (ever) | 1.41 | 1.12 – 1.77 | 0.0039 |

![Hazard ratios](hazard_ratios.png)

Diabetic patients have **~2.4× the instantaneous risk** of a hypertension diagnosis at any given moment, holding age, sex, and obesity fixed — diabetes carries its own independent signal, not just a proxy for being older or heavier. Obesity holds up too (1.4×). Age and sex show no significant *average* effect once the other three are in the model.

**The crucial nuance:** age's flat, non-significant coefficient (p = 0.399) is not the same as "age doesn't matter." Checking the model's proportional-hazards assumption (`cox.zph`) showed it fails hard — globally (p < 2e-16), and for age specifically (p = 2.7e-16), whose Schoenfeld residuals show a clear declining trend over follow-up time rather than sitting flat. Age's true effect on hypertension risk isn't constant — it's likely strong early in follow-up and weaker (or reversed) later — and averaging a time-varying effect into one static coefficient can wash it out entirely, making a real effect look like no effect. Diabetes and obesity show milder violations (p = 0.024 and 0.0019) — some drift, but less dramatic than age's.

---

## What I learned & limitations

### 1. Synthetic data means the relationships are designed in, not discovered

Synthea generates patients by executing probabilistic disease modules — a diabetic patient has an encoded probability of also getting flagged for hypertension. The diabetes → hypertension link this project found is real *in the sense that it's really in the data*, but it can't be read as a discovery about real physiology; it's closer to a check that this pipeline can recover a relationship the simulator was built to produce. A rigorous next version would re-run the same pipeline on real (de-identified, IRB-approved) EHR data, where the relationship — if it exists — would have to survive missing data, coding inconsistencies, and confounders Synthea doesn't model.

### 2. `diabetes` and `obesity` are "ever diagnosed, at any point" flags, not baseline measurements

Lap 1 flagged a patient as diabetic if that diagnosis appears *anywhere* in their record — including after their hypertension diagnosis. That risks two related biases: immortal-time bias (a patient can only "become" diabetic if they survive/stay in the data long enough to be diagnosed, silently favouring longer-followed patients) and reverse time-ordering (crediting diabetes with predicting hypertension when, for some patients, hypertension actually came first). A rigorous next version would anchor these covariates at baseline only — either diabetes status *at the origin date* (first encounter), or rebuilt as proper time-varying covariates using each condition's own diagnosis date, so a patient only "counts" as diabetic from the date they actually were.

### 3. The proportional-hazards assumption failed — so these hazard ratios are time-averaged and can mislead

Cox regression assumes each covariate's effect on risk stays constant across the whole follow-up period. `cox.zph` showed that assumption failing globally, and for age most dramatically — its effect changes shape over time rather than holding steady, and the single "HR = 1.00, not significant" summary papers over that entirely. A rigorous next version would stratify by the offending covariate (fit separate baseline hazards per age band), model time-varying coefficients directly (e.g. `cox.zph`-informed splines, or splitting follow-up into time bands with `survSplit()`), rather than trust one static HR per covariate for the entire period.

### 4. The diabetic stratum is small — 76 patients

44 events out of 76 diabetic patients is enough to detect a large effect (which is what we found), but confidence intervals from a stratum this size are wide by nature, and the estimate is more sensitive to a handful of unusual patients than a larger stratum would be. A rigorous next version would either pool more patients (a larger Synthea run) or explicitly report power/precision caveats alongside the estimate.

### 5. No competing-risks handling — death is not modelled as a competing event

This model treats "censored" and "never had the event" as the same thing, but some censored patients may have died before they could be diagnosed with hypertension — a fundamentally different reason for not observing the event than "still at risk, just not diagnosed yet." Standard Kaplan-Meier/Cox methods silently assume censoring is uninformative about the event, which death violates. A rigorous next version would fit a competing-risks model (e.g. Fine-Gray subdistribution hazards, via the `cmprsk` or `survival::survfit` competing-risks extensions), treating death and hypertension diagnosis as distinct, competing outcomes.

### 6. No external validation

Every number in this project comes from one Synthea-generated cohort. There is no held-out cohort, no different data-generation seed, no real-world dataset to check whether these hazard ratios generalise even within synthetic data, let alone beyond it. A rigorous next version would validate the same pipeline against an independently generated Synthea cohort (different seed/version) before trusting the specific magnitudes reported here.

### 7. Correlation ≠ causation

Even setting aside the synthetic-data caveat above: an observational association between diabetes and faster hypertension onset — however statistically solid within this dataset — is not evidence that diabetes *causes* hypertension to arrive sooner. Unmeasured confounders (diet, socioeconomic status, healthcare access, family history — none of which Synthea encodes here) could drive both. A rigorous next version would need a causal framework (e.g. target trial emulation, instrumental variables, or at minimum a directed acyclic graph laying out assumed causal structure) before making any causal claim, which this project deliberately does not.

---

## How to run

```bash
# From this project's directory
Rscript build_survival_data.R      # Lap 1 -> survival_data.csv
Rscript km_diabetes_analysis.R     # Lap 2 -> km_overall.png, km_by_diabetes.png
Rscript cox_model.R                # Lap 3 -> cox_ph_check.png
Rscript forest_plot.R              # Lap 4 -> hazard_ratios.png
```

Each script installs the `survival` package automatically if it isn't already present — no other dependencies needed.

---

## Stack

R · `survival` package (base R otherwise: `read.csv`, `aggregate`, `merge`) · [Synthea](https://synthetichealth.github.io/synthea/) synthetic EHR (1,171 patients)
