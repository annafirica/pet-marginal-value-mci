# Analysis plan, v3: does molecular imaging earn its cost?

**Full title.** *Does molecular imaging earn its cost? Quantifying the marginal predictive value of PET
over structural MRI and cognitive measures for progression in MCI.*

**Written:** 3 October 2026, before any v3 model was fitted. The SHA-256 of this file at the time of
writing is recorded in `design/PLAN_HASHES.txt`. That is a self-kept timestamp, not a third-party
registration; this project does not describe itself as pre-registered.

**What came before.** v1 (plan fixed 29 September 2026, before any v1 model) and v2 (designed after
v1 results) are kept as reported. v3 was designed after v1 and v2 results were known. Every v3
analysis is therefore labelled *secondary*, *sensitivity* or *exploratory*, never *primary*. The
v1 primary result stays the project's only pre-specified primary result. The status of every
analysis is listed in `design/ANALYSIS_REGISTER.md`.

---

## 1. The question, made answerable

"Earn its cost" needs three things the earlier versions did not have:

1. **A realistic comparator.** What a clinic would already know before deciding to order PET.
2. **A decision.** An action taken above a risk threshold, so that a scan can be judged by whether it
   changes who is classified as high risk, not only by a change in AUC.
3. **A price.** A sourced per-scan cost, so the benefit of the extra correct classifications can be
   set against what the scans cost.

The project does **not** assert what a correct classification is worth, and does not estimate
QALYs. The cost answer is therefore a **break-even value**: the amount one would need to value each
additional net correct classification for PET to pay for itself. The word "cost-effective" is not
used.

## 2. Samples

The per-tracer common samples from v2, unchanged:

| Sample | Built by | n | Events (24-month progression) |
| --- | --- | --- | --- |
| Amyloid | `03_build_dataset.py` with `PMV_PET=amy` | 599 | 90 |
| FDG | `03_build_dataset.py` with `PMV_PET=fdg` | 762 | 131 |

Inclusion, prediction origin `t0` (latest of the index visit and every predictor date), ±365-day
measurement window, 730-day outcome window and single-visit event rule are unchanged from v1. The
two samples are analysed separately and never pooled: the tracers measure different biology and the
samples differ in era and case mix.

## 3. Comparators

Both comparators are fitted in the same subjects with the same folds, so a difference between
them is not a difference in case mix.

| Name | Variables | Represents |
| --- | --- | --- |
| **Research** | age, sex, education, ADAS-Cog 13, FAQ, MMSE, Logical Memory II delayed, CDR-SB, hippocampal, entorhinal, middle and inferior temporal volume (ICV-scaled), field strength, FreeSurfer version | A research-grade work-up. Identical to v2 rung L5 and v1 set B, so v3 connects directly to earlier results |
| **Clinic** | age, sex, education, MMSE, FAQ, hippocampal volume (ICV-scaled), field strength, FreeSurfer version | A brief work-up: one cognitive screen, one informant-rated functional questionnaire, and the single most established MRI volume |

Choices and their stated reasons:

- **MMSE, not MoCA.** ADNI collected MoCA only from ADNI-GO onward, so using it would drop the ADNI1
  participants from the FDG sample. MMSE is available in both samples.
- **CDR-SB is not in the clinic comparator.** It requires a trained rater and a semi-structured
  interview with an informant. This is an assumption about a lower-resource setting, not a claim
  about how all clinics practise.
- **Acquisition covariates (field strength, FreeSurfer version) stay in both.** They correct the
  volume measurement and are not clinical information.
- **The clinic comparator is restricted to people who also had the research battery.** This keeps
  the two comparators on identical subjects. It means the clinic analysis does not use extra people
  who had only the brief battery. That is a limitation, accepted for comparability.

## 4. Models

Unchanged from v2: L2-penalised logistic regression, standardised inputs, penalty chosen by 5-fold
inner CV on **log-loss** from the v1 grid, outer repeated stratified 5-fold CV with 20 repeats
(seeds 0–19). Out-of-fold predictions are averaged over repeats for each subject. Research-comparator
predictions are taken from the v2 run (`derived/ladder_oof_*.npz`) rather than refitted, so v2 and
v3 use identical numbers. No other learner is added.

## 5. Analyses

### 5.1 Carried forward unchanged

- v1 primary and the v1 sensitivity analyses (window, event rule, clock anchor, boosting,
  leave-one-site-out, CSF/APOE set) — `04_model.py`, `05_secondary.py`.
- v1 OASIS-3 frozen-model transportability check (descriptive) — `06_oasis3.py`.
- v2 ladder and the refitting bootstrap — `08_ladder.py`, `09_refit_bootstrap.py`.

### 5.2 Key secondary A: PET increment over the clinic comparator

For each tracer: clinic vs clinic + PET. Report ΔAUC, Δlog-loss, ΔBrier (paired bootstrap over
subjects, B = 2,000, out-of-fold predictions fixed), the in-sample likelihood-ratio test of the PET
term (association only), and calibration slope and intercept of both models.

### 5.3 Key secondary B: decision and break-even analysis

For each tracer × comparator (4 combinations). Define, at decision threshold *t*:

- a person is classified **high risk** when the strategy's predicted risk ≥ *t*;
- net benefit **NB = TP/n − (FP/n)·t/(1−t)** (Vickers & Elkin), in units of net true positives per person.

Three strategies:

| Strategy | Who is scanned | Risk used for classification |
| --- | --- | --- |
| **S0 No PET** | nobody | comparator model |
| **S1 Universal PET** | everyone | comparator + PET model |
| **S2 Targeted PET** | people whose comparator-model risk is in the intermediate band | comparator + PET model if scanned, comparator model otherwise |

**Primary threshold t = 20%.** No established 24-month action threshold exists. 20% is the
midpoint of the 10–40% range fixed in v1. Thresholds 10%, 30% and 40% are sensitivity analyses.

**Intermediate band = comparator-model risk in [t/2, 2t]**, i.e. 10–40% at t = 20%. The rule is
fixed: half to double the threshold. Narrow ([t/1.5, 1.5t]) and wide ([t/3, 3t]) bands are
sensitivity analyses. The band is applied to out-of-fold predictions, so a person's eligibility for
a scan never depends on their own outcome.

**Reported for each strategy:** net benefit, sensitivity, specificity, scans per 1,000 people,
and versus S0: ΔNB (net true positives per 1,000), cost per person, and

- **break-even value V\* = (cost per scan × scans per person) / ΔNB**: the value per net true
  positive at which the strategy's extra cost equals its benefit;
- **incremental net monetary benefit INMB(V) = V·ΔNB − cost per person**, and the **acceptability
  curve**: the proportion of bootstrap resamples with INMB(V) > 0, for V from $0 to $1,000,000;
- **targeted vs universal**: NB(S1) − NB(S2), the cost difference, and the break-even value for
  going from targeted to universal.

**Uncertainty:** paired bootstrap over subjects (B = 2,000), the same resamples for every strategy.
V\* gets a percentile interval only when the lower bound of ΔNB is above zero; otherwise it is
reported as *not bounded*, because a ratio with a denominator that can reach zero has no finite
interval. The acceptability curve carries the uncertainty in that case.

**Costs** (`config/costs.yaml`, sources in `design/COST_SOURCES.md`): CY2026 Medicare hospital
outpatient national payments. Amyloid PET = PET/CT (CPT 78814) + florbetapir (A9586) = **$3,286.56**
(florbetapir is the tracer for 500 of 599 amyloid-sample scans), range $3,045.59–$3,404.93 across the
three amyloid agents. FDG PET = CPT 78608 with FDG packaged = **$1,460.92**. Not included: the
physician professional fee (not verified), patient costs, downstream care. Illustrative ×1.5 and ×2
multipliers, marked as unsourced, show how V\* scales; V\* is linear in cost.

### 5.4 Sensitivity analyses of 5.2–5.3

- Thresholds 10/30/40%; narrow and wide bands; low/high cost.
- Amyloid sample: excluding the 21 participants whose amyloid result was disclosed before their
  outcome window closed.

### 5.5 Secondary (sensitivity of design): time-to-event

Addresses the exclusion of participants whose 24-month outcome could not be resolved (amyloid 257,
FDG 175).

- **Cohort:** per tracer, each participant's earliest complete, not-yet-demented candidate index
  visit, *without* requiring a resolvable outcome. (The binary analysis takes the earliest
  *resolvable* candidate, which conditions on follow-up.)
- **Time:** days from `t0` to the first dementia diagnosis; censored at the last diagnosis visit;
  administratively censored at 730 days. The horizon is not extended.
- **Model:** ridge-penalised Cox regression (`scikit-survival`), penalty from the grid in
  `config/analysis.yaml` chosen by 3-fold inner CV, outer stratified 5-fold CV × 5 repeats.
- **Estimands:** Δ Uno's C (truncated at 730 days) and Δ cumulative/dynamic AUC at 730 days, for PET
  over each comparator, with a paired bootstrap over subjects (B = 1,000).
- **Reading:** agreement in sign and approximate size with the binary analysis supports it.
  Disagreement is reported, not reconciled.

### 5.6 Exploratory: plasma p-tau217

Plasma p-tau217 is the realistic lower-cost alternative to PET.

- **Assay:** Fujirebio Lumipulse G1200, `pT217_F`, pg/mL; log-transformed.
- **Subsample:** analysis-set participants with plasma measured within ±365 days of the index visit
  and no later than `t0`, so `t0` and the outcome are unchanged.
- **Models, within that subsample:** clinic; clinic + plasma; clinic + PET; clinic + plasma + PET.
- **Contrasts:** ΔPET given clinic + plasma (does PET add anything once a blood test is known);
  Δplasma given clinic; ΔPET given clinic; and the non-nested comparison clinic + PET vs clinic +
  plasma.
- **Rule:** if the subsample has fewer than 40 events, results are reported as intervals and
  described as exploratory only, with no directional conclusion.
- **Sensitivity:** excluding plasma rows flagged in the Batch 3 QC note of the ADNI methods document.
- **No cost analysis for plasma.** No Medicare payment rate for a plasma p-tau217 test could be
  verified.

## 6. Reading rules (fixed now)

For each tracer × comparator, at t = 20%:

1. **ΔNB(S2 vs S0) or ΔNB(S1 vs S0) has a 95% interval above zero.** Report: "PET improves
   classification by X net true positives per 1,000; it earns its cost if a net true positive is
   valued at V\* or more."
2. **Both intervals include zero.** Report: "No reliable improvement in classification at this
   threshold. Under this analysis PET cannot be shown to earn its cost; the break-even value is not
   bounded." The acceptability curve is still shown.
3. **NB(S1) − NB(S2) has an interval that includes zero.** Report targeted scanning as achieving
   comparable classification with fewer scans, and give the cost per extra net true positive of
   scanning everyone.
4. **Results at 10/30/40% differ in direction from 20%.** Report that the conclusion depends on the
   threshold. Do not pick a threshold after the fact.
5. **Clinic and research comparators differ.** Report both. Neither replaces the other.

## 7. Not done, deliberately

- No additional learners, no deep learning, no feature engineering of the PET signal.
- No horizon extension and no pooling of tracers.
- No assertion of a dollar value for a correct classification; no QALYs.
- No new subgroup analyses.

## 8. Deviations

Any change to this plan after v3 models are run is logged here with the date and reason.

| Date | Change | Reason |
| --- | --- | --- |
| 2026-10-03 | Added a refitting bootstrap (`16_refit_decision.py`, B = 200, one CV repeat per resample) for the primary-threshold decision contrasts | Added **after** the v3 results were seen, because several net-benefit intervals have lower bounds close to zero and the fixed-prediction bootstrap ignores refitting variability. It adds a source of variability the plan ignored, so it is expected to widen intervals rather than narrow them. The plan's fixed-prediction intervals are still reported as specified |
| 2026-10-03 | Survival metrics: for the censoring-distribution argument of the IPCW estimators only, administrative censoring is placed at 730.5 days instead of 730 | Implementation detail found while coding, before any survival model was fitted: with everyone event-free censored at exactly 730 days the censoring curve reaches zero and the estimators are undefined. Test times and tau (729 days) are unchanged |
| 2026-10-03 | **Error correction** (found by an independent code review): break-even intervals now treat bootstrap resamples with no gain in net benefit as "never breaks even" (+∞) instead of a negative or undefined ratio | The earlier code understated the upper limits (e.g. FDG research, targeted: $196,507 → $249,476). Point estimates unchanged |
| 2026-10-03 | **Error correction** (same review): the refitting bootstraps (`16_refit_decision.py`, and v2's `09_refit_bootstrap.py`) now group the *inner* tuning folds by subject as well as the outer folds; both were rerun | With ungrouped inner folds, copies of one resampled subject could sit in both inner training and validation folds, biasing the penalty towards too little shrinkage. Superseded outputs are not reported |
