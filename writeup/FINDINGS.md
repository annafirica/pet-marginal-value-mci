# Does molecular imaging earn its cost?

*Quantifying the marginal predictive value of PET over structural MRI and cognitive measures for
24-month progression from mild cognitive impairment (MCI) to dementia. ADNI, tabular snapshot of
September 28, 2026.*

## Summary

**Samples.** Two per-tracer samples of MCI participants with a resolvable 24-month outcome:
- **Amyloid PET:** n = 599, 90 progressed to dementia.
- **FDG PET:** n = 762, 131 progressed.

The two samples differ in size, era and case mix, so the two tracers are **not** compared head to
head.

**Design.** PET was added to two baselines: a research-grade work-up and a brief clinic work-up. Each
tracer was then judged on three questions:
1. Does it improve discrimination?
2. Does it change who is classified as high risk at a decision threshold?
3. What would one net true positive (a progressor correctly flagged, after charging for false alarms) have to be worth for the scan to pay for itself at CY2026
   Medicare outpatient prices?

**Answer at the primary 20% threshold.** In this cohort, **neither tracer has a demonstrated,
robust classification gain that would let it earn its cost for 24-month prognosis.** FDG comes
closest; amyloid does not come close.

- **FDG PET improved classification under the planned analysis.** Against the research work-up it added **+11.5 net true
  positives per 1,000 people (95% CI +2.0 to +22.0)**; against the brief clinic work-up, +16.4 (+3.9
  to +29.5) when everyone is scanned.
  - Scanning only people at intermediate risk (10–40%) kept all of that gain against the research
    work-up and most of it against the clinic work-up, with **a third to a half of the scans**.
  - The resulting **break-even value is about $43,000–$48,000 per net true positive**
    (upper 95% limits about $250,000–$265,000).
  - **This gain is not robust to model-refitting uncertainty.** A refitting bootstrap (added after
    the results were seen) gives intervals that include zero: research, targeted −4.0 to +18.7; clinic,
    targeted −3.3 to +25.6; 86% and 91.5% of resamples positive. The FDG gain and its break-even value
    should be read as **suggestive, not established**.
- **Amyloid PET's classification gain could not be distinguished from zero**: +0.8 (−5.8 to +6.7)
  against the research work-up; +7.1 (−4.6 to +19.2) for targeted scanning against the clinic
  work-up. **Under this analysis amyloid PET cannot be shown to earn its cost for 24-month
  prognosis.** Its break-even value has no finite upper limit.
- **Most results depend on the threshold.** At 10% the amyloid interval against the research
  work-up excludes zero. That is an isolated result among 32 contrasts. At 30% FDG's does not. No threshold is privileged after the fact (§C4).
- **The secondary time-to-event analysis agrees in direction and size** with the binary analysis
  (§C6).
- **Plasma p-tau217 was too sparse to judge** (100 people and about 15 events per sample). It is
  reported descriptively (§C7).

**What "earns its cost" means here.** The project does not decide what a correct classification is
worth and does not estimate QALYs. It reports the value at which the scan would break even, and how
certain that is. That is a statement about **prognosis only**. Amyloid PET's main present-day
clinical role, establishing amyloid status, is a diagnostic use and is not evaluated here.

**Overall answer to the title question.** Not demonstrably, for 24-month prognosis in ADNI:
- FDG PET used selectively is the most promising candidate.
- Its benefit is small (on the order of 10 net true positives per 1,000 people) and uncertain.
- At CY2026 Medicare prices it pays for itself only if one net true positive is valued in the
  tens of thousands of dollars or more.

**Evidence status.** The only pre-specified primary result is the v1 analysis (Part A). Everything
in Part C was specified in `design/ANALYSIS_PLAN.md` before it was run, but after earlier results
were known, so it is **secondary**. The plan's file hash is recorded, and every deviation is logged
in it. `design/ANALYSIS_REGISTER.md` gives the status of every analysis.

---

## Part C. Decision and cost analysis (v3)

### C1. Design in brief

| Element | Choice (fixed before running) |
| --- | --- |
| Research comparator | demographics, ADAS-Cog 13, FAQ, MMSE, Logical Memory II, CDR-SB, four MRI volumes, field strength, FreeSurfer version (= v2 rung L5) |
| Brief clinic comparator | demographics, MMSE, FAQ, hippocampal volume, field strength, FreeSurfer version |
| Model | ridge logistic regression, penalty tuned on log-loss in inner CV, 20 × 5-fold outer CV |
| Decision rule | classify as high risk if predicted 24-month risk ≥ 20% (sensitivity: 10, 30, 40%) |
| Strategies | no PET; universal PET; targeted PET only when the comparator-model risk is in [t/2, 2t] (10–40% at t = 20%) |
| Benefit metric | net benefit (Vickers & Elkin), in net true positives per person |
| Prices (CY2026 Medicare outpatient) | amyloid PET/CT + florbetapir $3,286.56 (range $3,045.59–$3,404.93 by tracer); FDG brain PET $1,460.92 |
| Cost answer | break-even value V\* = scan cost per person ÷ gain in net benefit; acceptability curves across V |
| Uncertainty | paired bootstrap over subjects, B = 2,000; plus a refitting bootstrap (B = 200), added after results |

Sources and verification status of every price are in `design/COST_SOURCES.md`. The physician
professional fee could not be verified and is excluded, which understates cost. Break-even values
are linear in cost, so they rescale directly.

### C2. Does PET improve discrimination?

![PET increment over each comparator](../figures/fig6_increment_two_comparators.png)

### Table 2. PET increment in discrimination, probabilistic accuracy and calibration

| Tracer      | Comparator   | n / events   |   AUC without |   AUC with | ΔAUC (95% CI)             | Δlog-loss (95% CI)           | ΔBrier (95% CI)              | LR test p   | Cal. slope without / with   | Cal. intercept without / with   |
|:------------|:-------------|:-------------|--------------:|-----------:|:--------------------------|:-----------------------------|:-----------------------------|:------------|:----------------------------|:--------------------------------|
| Amyloid PET | Research     | 599 / 90     |         0.871 |      0.882 | +0.012 (−0.000 to +0.024) | +0.0078 (−0.0004 to +0.0168) | +0.0009 (−0.0022 to +0.0042) | 0.001       | 1.06 / 1.05                 | +0.07 / +0.06                   |
| Amyloid PET | Brief clinic | 599 / 90     |         0.826 |      0.846 | +0.020 (+0.001 to +0.040) | +0.0141 (+0.0021 to +0.0261) | +0.0038 (−0.0006 to +0.0082) | <0.001      | 1.05 / 1.05                 | +0.06 / +0.07                   |
| FDG PET     | Research     | 762 / 131    |         0.847 |      0.862 | +0.015 (+0.003 to +0.028) | +0.0124 (+0.0034 to +0.0216) | +0.0032 (−0.0000 to +0.0065) | <0.001      | 1.06 / 1.05                 | +0.07 / +0.06                   |
| FDG PET     | Brief clinic | 762 / 131    |         0.797 |      0.832 | +0.034 (+0.011 to +0.060) | +0.0251 (+0.0101 to +0.0397) | +0.0073 (+0.0022 to +0.0124) | <0.001      | 1.03 / 1.05                 | +0.05 / +0.06                   |

Positive Δ = PET better. Paired bootstrap over subjects (B = 2,000) with out-of-fold predictions held fixed. LR test: in-sample association of the PET term, not a prediction claim.

- **PET adds more over the brief clinic work-up than over the research work-up, for both tracers.**
  That is expected: a fuller battery already captures part of what PET measures.
- **The full research battery itself adds more discrimination over the clinic work-up than PET
  does.** Its ΔAUC is +0.044 (+0.017 to +0.074) in the amyloid sample and +0.050 (+0.023 to +0.076)
  in the FDG sample, from `clinic_contrasts_*.csv`. This is descriptive only: the battery's cost was
  not analyzed.
- **Calibration is good for every model** (slopes 1.03–1.06, intercepts near zero), so the
  threshold-based analysis below is legitimate.

![Calibration, brief clinic work-up](../figures/fig10_calibration_clinic.png)

### C3. Does PET change who is classified as high risk?

![Decision strategies](../figures/fig7_decision_strategies.png)

### Table 3. No, universal and targeted PET at a 20% risk threshold

| Tracer      | Comparator   | Strategy         |   Scans / 1,000 |   Sensitivity |   Specificity |   Net benefit | Δ net TP / 1,000 (95% CI)   | Refit 95% interval   | Break-even value per net TP    |
|:------------|:-------------|:-----------------|----------------:|--------------:|--------------:|--------------:|:----------------------------|:---------------------|:-------------------------------|
| Amyloid PET | Research     | S0 No PET        |               0 |          0.74 |          0.85 |        0.0801 | reference                   |                      |                                |
| Amyloid PET | Research     | S1 Universal PET |           1,000 |          0.73 |          0.86 |        0.081  | +0.8 (−5.8 to +6.7)         | −6.3 to +13.8        | $3,937,299 (not bounded)       |
| Amyloid PET | Research     | S2 Targeted PET  |             255 |          0.73 |          0.86 |        0.081  | +0.8 (−5.8 to +6.7)         | −6.3 to +10.5        | $1,005,687 (not bounded)       |
| Amyloid PET | Brief clinic | S0 No PET        |               0 |          0.61 |          0.84 |        0.0584 | reference                   |                      |                                |
| Amyloid PET | Brief clinic | S1 Universal PET |           1,000 |          0.67 |          0.83 |        0.0647 | +6.3 (−5.4 to +18.8)        | −8.9 to +18.8        | $524,973 (not bounded)         |
| Amyloid PET | Brief clinic | S2 Targeted PET  |             336 |          0.67 |          0.84 |        0.0655 | +7.1 (−4.6 to +19.2)        | −8.8 to +20.5        | $155,435 (not bounded)         |
| FDG PET     | Research     | S0 No PET        |               0 |          0.74 |          0.8  |        0.085  | reference                   |                      |                                |
| FDG PET     | Research     | S1 Universal PET |           1,000 |          0.79 |          0.81 |        0.0965 | +11.5 (+2.0 to +22.0)       | −4.0 to +18.7        | $127,225 ($66,461 to $742,147) |
| FDG PET     | Research     | S2 Targeted PET  |             337 |          0.79 |          0.81 |        0.0965 | +11.5 (+2.0 to +22.0)       | −4.0 to +18.7        | $42,909 ($22,654 to $249,476)  |
| FDG PET     | Brief clinic | S0 No PET        |               0 |          0.65 |          0.77 |        0.065  | reference                   |                      |                                |
| FDG PET     | Brief clinic | S1 Universal PET |           1,000 |          0.73 |          0.78 |        0.0814 | +16.4 (+3.9 to +29.5)       | −3.0 to +28.9        | $89,058 ($49,476 to $371,917)  |
| FDG PET     | Brief clinic | S2 Targeted PET  |             472 |          0.72 |          0.79 |        0.0794 | +14.4 (+2.6 to +27.2)       | −3.3 to +25.6        | $47,812 ($25,527 to $264,171)  |

Targeted = scan only if comparator-model risk is in [10%, 40%]. Net TP = net true positives (true positives minus false positives weighted by t/(1−t)). Costs per scan: amyloid $3,287, FDG $1,461 (CY2026 Medicare outpatient). 'Not bounded' = the net-benefit interval includes zero, so the break-even value has no finite upper limit. Refit interval: bootstrap that re-tunes and refits the models in each resample (B = 200, added after results; see deviations).

How to read the table:

- **The two uncertainty columns answer different questions.** "Δ net TP (95% CI)" is the analysis
  specified in the plan: subjects resampled, fitted predictions held fixed. "Refit 95% interval"
  re-tunes and refits every model inside each of 200 resamples. It was added after results were
  seen; it is coarser, uses one CV repeat per resample, and includes model-selection variability.
  - **Every refit interval includes zero.** That includes the FDG contrasts whose planned intervals
    exclude it.
  - The refit intervals are centered lower (for example FDG research, mean +6.5 versus +11.5).
    Predictions from a single CV repeat are noisier than the 20-repeat average, which costs some
    classification accuracy. So this is not purely a sampling effect. Both are reported, and neither
    is chosen after the fact.

- **Universal and targeted are identical against the research work-up** at 20%, for both tracers.
  Everyone whose classification PET changes already sits in the 10–40% band. Scanning outside it
  adds cost and no change.
- **Against the brief clinic work-up, targeting loses little.** For FDG, universal scanning adds
  +2.0 net true positives per 1,000 over targeted (−1.0 to +6.2) at about twice the number of scans.
  For amyloid, targeted scanning is no worse than universal.
- **Where PET helps, it does so by catching progressors.** FDG against the research work-up:
  +9.2 true positives and −9.2 false positives per 1,000. Against the clinic work-up, with
  universal scanning: +14.4 and −7.9. Full counts are in `decision_strategies.csv`.

### C4. Sensitivity to the threshold, the band and the price

![Threshold sensitivity](../figures/fig9_threshold_sensitivity.png)

**Threshold.** The 20% conclusion does not hold uniformly:

| | 10% | 20% | 30% | 40% |
| --- | --- | --- | --- | --- |
| Amyloid, research | **+8.7 (+0.9, +17.4)** | +0.8 (−5.8, +6.7) | +4.3 (−5.7, +15.0) | −10.0 (−21.2, +0.6) |
| Amyloid, clinic (targeted) | +2.8 (−5.2, +10.8) | +7.1 (−4.6, +19.2) | +3.1 (−9.8, +16.2) | +7.8 (−8.9, +23.9) |
| FDG, research | +6.7 (−1.2, +14.6) | **+11.5 (+2.0, +22.0)** | −2.6 (−13.7, +8.6) | +2.6 (−7.9, +14.0) |
| FDG, clinic (targeted) | +6.0 (−3.5, +15.9) | **+14.4 (+2.6, +27.2)** | +9.0 (−6.4, +25.3) | **+17.9 (+3.1, +33.7)** |

*Net true positives per 1,000 versus no PET, targeted strategy (95% CI). Bold: interval excludes zero.*

Under the plan's reading rule 4, the conclusion is **threshold-dependent**. Against the clinic
work-up, FDG's planned interval excludes zero at 20% and 40% but not at 10% or 30%. Against the
research work-up it excludes zero only at 20%. The amyloid interval excludes zero only at 10%
against the research work-up. None of the refit intervals at 20% exclude zero. Thirty-two strategy contrasts were examined
(two tracers × two comparators × four thresholds × two strategies). With that many, an isolated
interval excluding zero (amyloid at 10%) should not be over-read.

**Band.** Narrowing the band to 13–30% cut FDG scans further with a small loss of benefit: research
+9.5 (+0.3 to +19.7) with 186 scans per 1,000. Widening it to 7–60% changed nothing except adding
scans. **Price.** Sourced low and high amyloid prices move the break-even value by about −7% to +4%
(Table 4). The illustrative ×1.5 and ×2 multipliers scale it proportionally.

### Table 4. Break-even value per net true positive across cost scenarios (20% threshold)

| Tracer, comparator, strategy             | low             | base            | high            | illustrative x1.5   | illustrative x2.0   |
|:-----------------------------------------|:----------------|:----------------|:----------------|:--------------------|:--------------------|
| Amyloid PET, Brief clinic, Targeted PET  | $144,038 (nb)   | $155,435 (nb)   | $161,033 (nb)   | $233,152 (nb)       | $310,870 (nb)       |
| Amyloid PET, Brief clinic, Universal PET | $486,482 (nb)   | $524,973 (nb)   | $543,881 (nb)   | $787,460 (nb)       | $1,049,946 (nb)     |
| Amyloid PET, Research, Targeted PET      | $931,951 (nb)   | $1,005,687 (nb) | $1,041,909 (nb) | $1,508,531 (nb)     | $2,011,375 (nb)     |
| Amyloid PET, Research, Universal PET     | $3,648,617 (nb) | $3,937,299 (nb) | $4,079,106 (nb) | $5,905,948 (nb)     | $7,874,598 (nb)     |
| FDG PET, Brief clinic, Targeted PET      | $47,812         | $47,812         | $47,812         | $71,718             | $95,624             |
| FDG PET, Brief clinic, Universal PET     | $89,058         | $89,058         | $89,058         | $133,587            | $178,115            |
| FDG PET, Research, Targeted PET          | $42,909         | $42,909         | $42,909         | $64,364             | $85,819             |
| FDG PET, Research, Universal PET         | $127,225        | $127,225        | $127,225        | $190,838            | $254,451            |

low/base/high = sourced CY2026 Medicare outpatient prices (amyloid: florbetaben / florbetapir / flutemetamol; FDG has one price). ×1.5 and ×2 are illustrative and unsourced. (nb) = not bounded.

**Disclosure.** Excluding the 21 amyloid-sample participants whose amyloid status was disclosed
before their outcome window closed: research +0.9 (−6.1 to +7.4); clinic targeted +4.8 (−6.9 to
+16.9). The conclusion is unchanged.

### C5. Does PET earn its cost?

![Acceptability curves](../figures/fig8_acceptability.png)

**FDG.**
- **Status:** the break-even values below rest on the planned analysis. Under the refitting
  bootstrap the FDG gain could be zero, which would make them unbounded. Read them as "if the
  planned estimate is right".
- **Break-even values:**
  - Targeted FDG PET breaks even if one net true positive is valued at **≈ $43,000 against
    the research work-up** (95% CI $22,700–$249,500), or **≈ $48,000 against the brief clinic
    work-up** ($25,500–$264,200).
  - Universal scanning needs ≈ $127,000 and ≈ $89,000 respectively.
- **Acceptability:** at $100,000 per net true positive, targeted FDG breaks even in 91%
  (research) and 89% (clinic) of bootstrap resamples (fig. 8). That proportion describes
  sampling uncertainty under this model; it is not a probability that PET is worthwhile.

**Amyloid.**
- **No bounded break-even value**, because the gain in net benefit could be zero.
- **Point estimates:** ≈ $1.0 million (research, targeted) and ≈ $155,000 (clinic, targeted).
- **Acceptability:** even at $1 million, targeted amyloid PET breaks even in only about half of
  resamples against the research work-up (50%), and 85% against the clinic work-up.

**What this does not say.** Whether $43,000 per net true positive is "worth it" depends
on what a correct 24-month risk classification changes for a patient. That includes trial
eligibility, planning, treatment decisions and the harms of a false alarm, none of which are
measured here. The analysis supplies the price of certainty, not its value.

### C6. Time-to-event analysis (secondary)

The binary analysis excludes participants whose 24-month status could not be resolved. The
time-to-event analysis keeps them:

| Sample | Participants added | Total n |
| --- | --- | --- |
| Amyloid | 183 | 782 |
| FDG | 128 | 890 |

None of the added participants progressed within the window (by construction, an observed
progression is a resolved outcome). So the analysis adds follow-up time, not events.

![Binary vs time-to-event](../figures/fig11_binary_vs_survival.png)

### Table 5. Time-to-event analysis (secondary)

| Tracer      | Comparator   | n / events   | Uno's C without / with   | ΔUno's C (95% CI)         | ΔAUC at 730 d (95% CI)    |
|:------------|:-------------|:-------------|:-------------------------|:--------------------------|:--------------------------|
| Amyloid PET | Research     | 782 / 90     | 0.843 / 0.851            | +0.008 (−0.002 to +0.019) | +0.008 (−0.003 to +0.020) |
| Amyloid PET | Brief clinic | 782 / 90     | 0.802 / 0.823            | +0.021 (+0.004 to +0.042) | +0.021 (+0.002 to +0.043) |
| FDG PET     | Research     | 890 / 131    | 0.823 / 0.834            | +0.011 (+0.001 to +0.020) | +0.013 (+0.002 to +0.022) |
| FDG PET     | Brief clinic | 890 / 131    | 0.776 / 0.804            | +0.027 (+0.006 to +0.049) | +0.036 (+0.014 to +0.058) |

Includes participants with partial follow-up who are excluded from the binary analysis; events are unchanged. Ridge Cox, 5-fold CV × 5 repeats; bootstrap B = 1,000 with risk scores fixed.

The time-to-event increments match the binary ones in sign and approximate size for all four
tracer × comparator combinations. The amyloid-over-research interval includes zero in both
analyses.

This is a partial check on the exclusion of unresolved participants:
- it adds follow-up time but no events;
- it still excludes participants with no diagnosis visit after `t0` (74 amyloid, 47 FDG);
- it tests discrimination only, not the decision analysis.

Within those limits, it gives no sign that the exclusion drives the binary results. One amyloid
event falls on exactly day 730. It counts as an event in the binary analysis but as event-free at
τ = 729 days in the time-to-event AUC. The time-to-event bootstrap uses the full-sample censoring
distribution in every resample.

### C7. Plasma p-tau217 (exploratory)

Plasma p-tau217 (Fujirebio Lumipulse) is the realistic cheaper alternative to amyloid PET.

- **Sample:** only 100 participants per sample had plasma drawn within a year of the index visit and
  no later than the prediction origin, with 15 (amyloid) and 14 (FDG) events. That is below the
  plan's 40-event threshold, so these results are **descriptive only**.
- **Intervals are wide:** they span roughly ±0.05 to ±0.10 AUC, wider than every effect discussed
  above (`results/tables/table6_plasma.md`).
- **Correlation:** log p-tau217 correlated with amyloid Centiloid at Spearman ρ = 0.68 in the
  amyloid subsample.
- **No price:** no Medicare payment rate for a plasma p-tau217 test could be verified, so plasma has
  no cost analysis.

A properly powered plasma-versus-PET comparison needs more plasma draws close to the PET scans than
this ADNI snapshot provides.

### C8. Limitations specific to Part C

- **Design status.** Secondary analyses designed after earlier results, in one cohort. Not
  confirmatory.
- **Threshold and multiplicity.**
  - The 20% threshold is a convention, not an established clinical action threshold.
  - Results are threshold-dependent, and 32 strategy contrasts were examined.
- **Uncertainty.**
  - The planned intervals hold the fitted models fixed.
  - The refitting bootstrap (B = 200, one CV repeat per resample) includes refitting variability,
    and under it no decision gain, FDG or amyloid, is distinguishable from zero.
- **Clinic comparator.**
  - It is defined by assumption, not from observed clinic practice.
  - It is fitted in people who also had the research battery.
- **Costs.**
  - Medicare outpatient payment only, transcribed by SNMMI from the CMS final rule and not checked
    against CMS files directly.
  - No professional fee, patient costs or downstream costs.
- **Optimism.** Out-of-fold predictions are averaged over 20 CV repeats, which acts like a small
  ensemble. A single deployed model may do slightly worse than the planned estimates.
- **Benefit metric.** Net benefit weights a false positive by the threshold odds (1:4 at 20%) and
  nothing else.
- **Outcome.** ADNI clinical diagnosis, partly built from the same cognitive scales used as
  predictors (see Part B, §B3).

---

## Part B. The comparator ladder

### B1. Design

Rungs are cumulative: L0 age, sex, education → L1 + ADAS-Cog 13 → L2 + FAQ → L3 + MMSE and Logical
Memory II → L4 + CDR sum-of-boxes → L5 + structural MRI (four regions, ICV-scaled, field strength
and FreeSurfer version). At each rung the model with PET is compared with the model without, on
the same subjects and folds. Tuning is on log-loss. 20 repeats × 5 folds. Basis for the ordering
is in `design/ANALYSIS_REGISTER.md`.

### B2. The PET increment at every rung

![Increment by rung](../figures/fig1_increment_by_rung.png)

**FDG PET** (n = 762, 131 events)

| Baseline already contains | ΔAUC (95% CI) | Δlog-loss (95% CI) | LR test p |
| --- | --- | --- | --- |
| L0 demographics | +0.250 (+0.188, +0.310) | +0.069 (+0.045, +0.094) | < 0.001 |
| L1 + ADAS-Cog 13 | +0.049 (+0.025, +0.074) | +0.029 (+0.013, +0.045) | < 0.001 |
| L2 + FAQ | +0.030 (+0.009, +0.051) | +0.021 (+0.007, +0.036) | < 0.001 |
| L3 + MMSE, Logical Memory II | +0.025 (+0.008, +0.043) | +0.017 (+0.005, +0.030) | < 0.001 |
| L4 + CDR-SB | +0.022 (+0.006, +0.039) | +0.016 (+0.004, +0.029) | < 0.001 |
| **L5 + MRI** | **+0.015 (+0.003, +0.028)** | **+0.012 (+0.003, +0.022)** | < 0.001 |

**Amyloid PET** (n = 599, 90 events)

| Baseline already contains | ΔAUC (95% CI) | Δlog-loss (95% CI) | LR test p |
| --- | --- | --- | --- |
| L0 demographics | +0.195 (+0.113, +0.276) | +0.038 (+0.017, +0.060) | < 0.001 |
| L1 + ADAS-Cog 13 | +0.030 (+0.008, +0.055) | +0.013 (−0.000, +0.025) | < 0.001 |
| L2 + FAQ | +0.012 (−0.002, +0.027) | +0.008 (−0.002, +0.019) | < 0.001 |
| L3 + MMSE, Logical Memory II | +0.011 (−0.002, +0.025) | +0.007 (−0.003, +0.016) | 0.002 |
| L4 + CDR-SB | +0.011 (−0.000, +0.023) | +0.006 (−0.003, +0.015) | 0.003 |
| **L5 + MRI** | **+0.012 (−0.000, +0.024)** | **+0.008 (−0.000, +0.017)** | 0.001 |

Reading these by the rule fixed in the design note: at every rung from L2 up the likelihood-ratio
test is clear, while the ΔAUC, Δlog-loss and ΔBrier are small. For amyloid the AUC and log-loss
intervals include zero from L2 up. The honest description is *PET carries information that
improves discrimination only slightly at the richest rungs*, not "PET helps" and not "PET does
nothing". FDG's increment is larger than amyloid's at every rung, but the two samples differ
(n and case mix), so this is not a head-to-head comparison.

The ΔBrier intervals include zero at L3 and above for FDG and at every rung above L0 for
amyloid (full values in `results/ladder_contrasts_*.csv`).

![AUC with and without PET](../figures/fig2_auc_ladder.png)

### B3. What the shrinking increment means

Two explanations fit the pattern, and this data set cannot rank them:

1. **Redundancy.** Cognitive and functional scales already reflect much of what PET measures.
2. **Circularity.** ADNI's diagnostic criteria use MMSE, Logical Memory II and CDR, so adding them
   gives the model part of the outcome definition (L3 and L4 are the criteria-defining rungs).

A third, changing case mix across rungs, is ruled out by design: every rung is scored on the same
subjects and folds.

Separating 1 from 2 requires an outcome defined independently of those instruments, such as
autopsy, a blinded consensus panel, or a cohort whose dementia diagnosis does not use them.

**Order dependence.** MRI's own increment disappears once PET is present:

| | ΔAUC (95% CI) | LR p |
| --- | --- | --- |
| FDG cohort: MRI given L4 | +0.005 (−0.006, +0.017) | 0.028 |
| FDG cohort: MRI given L4 + PET | −0.002 (−0.009, +0.005) | 0.233 |
| Amyloid cohort: MRI given L4 | −0.004 (−0.012, +0.004) | 0.514 |
| Amyloid cohort: MRI given L4 + PET | −0.004 (−0.011, +0.004) | 0.297 |

The value of a modality depends on what precedes it in the model. No single "value of MRI" or
"value of PET" exists.

### B4. Calibration

![Calibration](../figures/fig3_calibration.png)

In v1 every ridge model had a calibration slope of 1.5 to 3.2. Tuning the penalty on AUC is
scale-invariant, so it chose heavy shrinkage and compressed the predicted probabilities.

| Model | Tuned on AUC: slope | Tuned on log-loss: slope | Log-loss-tuned intercept |
| --- | --- | --- | --- |
| FDG, L5 + MRI | 1.32 | 1.06 | 0.07 |
| FDG, L5 + MRI + PET | 1.24 | 1.05 | 0.06 |
| Amyloid, L5 + MRI | 1.59 | 1.06 | 0.07 |
| Amyloid, L5 + MRI + PET | 1.49 | 1.05 | 0.06 |

The slopes are fitted to out-of-fold predictions, so they describe the cross-validated model, not
a new cohort. The residual slope of about 1.05 means predictions are slightly too compressed at the
extremes; octile bins contain 75 to 95 participants and the extreme octiles are noisy.

### B5. Uncertainty: refitting bootstrap

The ladder intervals in B2 resample subjects but hold each fitted model fixed, so they ignore the
variability that comes from refitting. For the richest-baseline contrast (L5 with vs without PET),
the bootstrap below redraws subjects, then re-tunes and refits both models on each resample. Both
the outer folds and the inner tuning folds are grouped by original subject, so duplicated subjects
never straddle a split. It uses one CV repeat per resample (the ladder uses 20), so the interval is
coarser but more honest. *(Corrected 3 Oct 2026: the first run did not group the inner tuning
folds; see the deviations in `design/ANALYSIS_PLAN.md` §8. These are the rerun results.)*

| | B | ΔAUC mean (95% interval) | resamples with ΔAUC > 0 | Δlog-loss mean (95% interval) | resamples with Δlog-loss > 0 |
| --- | --- | --- | --- | --- | --- |
| FDG, n = 762 | 300 | +0.015 (+0.003, +0.033) | 99.3% | +0.012 (+0.0016, +0.024) | 98.7% |
| Amyloid, n = 599 | 200 | +0.010 (−0.008, +0.028) | 88.5% | +0.006 (−0.0045, +0.019) | 85.0% |

Refitting widens the FDG ΔAUC interval (+0.003 to +0.028 becomes +0.003 to +0.033).
- **FDG:** the ΔAUC and Δlog-loss intervals both still exclude zero.
- **Amyloid:** the intervals include zero on both measures.

The proportion of resamples with a positive ΔAUC (99.3% FDG, 88.5%
amyloid) is descriptive, not a posterior probability. This concerns discrimination. Whether that
small gain changes classification at a threshold is a separate question, answered in Part C, where
it is not robust to refitting.

### B6. Does PET change who gets flagged?

Sensitivity, specificity, PPV and NPV for the L5 model with and without PET at four risk
thresholds are in `results/ladder_thresholds_*.csv`. Highlights:

| Tracer, threshold | Extra people flagged | Extra true progressors flagged |
| --- | --- | --- |
| FDG, 10% | −17 | +3 |
| FDG, 20% | 0 | +7 |
| FDG, 30% | +8 | +1 |
| FDG, 40% | +12 | +6 |
| Amyloid, 10% | −7 | +4 |
| Amyloid, 20% | −7 | −1 |
| Amyloid, 30% | +14 | +6 |
| Amyloid, 40% | −1 | −4 |

Counts are net differences between the with-PET and without-PET model, computed from out-of-fold
predictions; they are small relative to 90 and 131 events and change sign across
thresholds for amyloid.

![Decision curve](../figures/fig4_decision_curve.png)

Across 10–40%, the with-PET model has higher net benefit at 10 of 13 thresholds for FDG (mean
+0.0051) and 9 of 13 for amyloid (mean +0.0014). Net benefit is measured in true positives per
person at the threshold's harm weighting; +0.005 corresponds to roughly 5 net true positives per
1,000 people. This describes whether PET changes *risk stratification*. Whether that is worth a scan
depends on cost, access and what the risk estimate changes in management, none of which is
analyzed here.

### B7. Amyloid-disclosure sensitivity

21 of the 599 amyloid-sample participants had amyloid results disclosed before their outcome
window closed (ADNI4). Excluding them (n = 578): ΔAUC +0.012 (0.000, +0.026), essentially
unchanged. There is no disclosure field for the FDG sample.

### B8. Cohort

![Cohort flow](../figures/fig5_cohort_flow.png)

### B9. Limitations specific to Part B

- Development-sample analysis; hypotheses came from Part A.
- Six rung contrasts per tracer, strongly correlated; no multiplicity correction.
- The FDG sample includes ADNI1 participants, so the two tracers' samples differ in era and case
  mix as well as size.
- Excluded 24-month outcomes that could not be resolved (amyloid 257, FDG 175). A time-to-event
  analysis would keep them; it has not been done.
- Predictive value is not clinical value; no cost or treatment-effect claim is made.
- The circularity caveat in B3 applies to every rung from L3 up.

---

## Part A. The first analysis (v1), kept as reported

**Short answer of v1:** with cognition and MRI already in the model, adding PET gave ΔAUC +0.011 in
530 participants (78 events), too imprecise to resolve.

---

### A1. The primary result

Adding amyloid PET to a model that already has cognitive testing and structural MRI:

| | AUC without PET | AUC with PET | ΔAUC | 95% CI | bootstrap *p* | DeLong *p* |
| --- | --- | --- | --- | --- | --- | --- |
| **Amyloid PET** | 0.875 | 0.886 | **+0.011** | −0.003 to +0.025 | 0.115 | 0.133 |
| **FDG PET** | 0.875 | 0.886 | +0.011 | −0.003 to +0.026 | 0.126 | 0.137 |

The v1 decision rule, written before any v1 model was fitted, assigned this interval — contains zero, upper bound above
0.02 — to a single fixed conclusion: **this cohort cannot resolve an increment of the size that
would matter.** The interval half-width is 0.014. That is the honest ceiling on what 78 events
can tell you.

This is not the same as "PET is useless." It is "a study this size cannot distinguish a
worthless scan from a modestly useful one," and saying which of those it is would require
roughly four times the events.

**Decision curve.** Across the 10–40% risk range fixed in the v1 plan, the model with amyloid PET was
above the model without at 9 of 13 thresholds (mean Δ net benefit +0.0011). The plan required
dominance across the *entire* range before calling the scan worthwhile. It was not met. (v2 drops
the "earns its cost" framing: a net-benefit curve shows whether PET changes risk stratification, not
whether it is worth its price.)

---

### A2. The comparator contrast

Set A — age, sex, education, MMSE, CDR sum-of-boxes, ADAS-Cog 13, FAQ, Logical Memory — reached
**AUC 0.880 on its own**, and adding MRI to it changed nothing (ΔAUC −0.005, CI −0.017 to +0.007).

That is suspicious. ADNI's own criteria for MCI and mild dementia use the Clinical Dementia Rating
(CDR), MMSE and Logical Memory II (ADNI procedures manual, as read for this project), so a baseline
containing them partly encodes the outcome. I first described CDR-SB and FAQ as "instruments
clinicians use to make the diagnosis"; FAQ is not a cutoff criterion in the manuals I checked, and
the "lite" set below still kept MMSE and Logical Memory II, which are. The contrast is therefore
not "diagnosis-free vs diagnosis-laden" but "fewer vs more of the scales", and v2's ladder replaces it.

Removing CDR-SB and FAQ:

| Baseline | ΔAUC for adding amyloid PET | 95% CI | *p* |
| --- | --- | --- | --- |
| Full cognition + MRI *(v1 plan)* | +0.011 | −0.003 to +0.025 | 0.115 |
| Cognition without CDR-SB/FAQ + MRI *(post-hoc)* | **+0.023** | **+0.006 to +0.041** | 0.005 |

PET's measured value more than doubles and the interval clears zero. Same patients, same folds,
same model; only the comparator changed.

**This is labeled post-hoc and does not replace the primary result.** It was added after seeing
set A's performance. It survived all three sensitivity variants (+0.026, +0.017, +0.028), and it
motivated the ladder: the PET increment clearly depends on what the comparator contains.

---

### A3. Everything else, briefly

**No difference between amyloid and FDG was detected here** (which is not the same as showing they are interchangeable). Head to head, ΔAUC = −0.0001 (CI −0.013 to
+0.013). The two raw measures correlate only weakly (Spearman −0.23), yet the risk rankings they
produce agree almost perfectly (Spearman 0.95). Using both together adds +0.008 over either
alone (CI −0.003 to +0.019) — still not resolvable.

**No subgroup benefits more.** All four subgroups fixed in the plan — APOE ε4 carriage, amyloid near
the positivity threshold, middle hippocampal tertile, age tertiles — gave intervals containing
zero, and every difference-of-differences test between complementary subgroups was null
(*p* = 0.62, 0.23, 0.95). The largest subgroup event count was 63. This analysis could not have
detected a moderate interaction and did not.

**Adjustment shrinks the increment.** Adding study phase and tracer to both sides moves ΔAUC from
+0.011 to +0.006 (CI −0.007 to +0.019), so part of the raw increment tracks acquisition era
rather than biology.

**Generalization holds for the baseline.** Leave-one-site-out across 56 sites: ΔAUC +0.009
(CI −0.004 to +0.024). Training on ADNI1/GO/2 and testing on ADNI3 (n = 132): AUC 0.870 without
PET, 0.873 with.

**Ridge beat gradient boosting** (AUC 0.886 vs 0.875), as planned. Boosting was far better
calibrated (slope 1.06 vs 1.65).

**Calibration failed the v1 gate.** Every v1 ridge model had a calibration slope outside
the 0.8–1.25 band (1.5–3.2; set A was 3.2), meaning predicted probabilities are too tightly
clustered. v2 traces this to tuning on AUC (see B4). Decision curves are reported before and after recalibration, as the plan required.
**Discrimination results here are usable; the predicted probabilities are not.**

**Incorporation bias from amyloid disclosure was not operative in v1.** 86 analysis-set participants have amyloid-disclosure
records, but **zero** were disclosed before their outcome window closed. No ADNI4 participant
entered the analysis set.

### Sensitivity analyses

| Variation | n | events | ΔAUC(C − B) | 95% CI |
| --- | --- | --- | --- | --- |
| **Primary** | 530 | 78 | +0.011 | −0.003 to +0.025 |
| Window ±180 d | 507 | 73 | +0.013 | +0.000 to +0.026 |
| Two-visit event rule | 507 | 55 | +0.010 | −0.001 to +0.021 |
| Index-anchored clock | 534 | 59 | +0.006 | −0.005 to +0.019 |
| Gradient boosting | 530 | 78 | +0.012 | −0.010 to +0.037 |
| Leave-one-site-out | 530 | 78 | +0.009 | −0.004 to +0.024 |
| + CSF and APOE (set D) | 426 | 67 | +0.015 | −0.001 to +0.031 |

Every variant points the same way: a small positive point estimate whose interval includes zero.

**One prediction I got wrong.** I expected the index-anchored design (sensitivity 6) to *inflate*
PET's apparent value through look-ahead leakage. It went the other way (+0.006 vs +0.011).
Index-anchoring also shifts the outcome window earlier, capturing 59 events instead of 78, so it
changes case mix as well as leakage and does not isolate the bias it was meant to measure. That
is a design flaw in the sensitivity analysis, not a finding.

---

### A4. OASIS-3 cross-cohort transportability check

The ADNI model was frozen — coefficients, scaler and penalty all estimated on the 530 ADNI
subjects, written to `results/oasis3_frozen_coefficients.csv`, then applied unchanged.

Three ADNI variables have no OASIS-3 counterpart: ADAS-Cog 13 (OASIS uses the NACC UDS battery),
FDG PET (OASIS-3 has amyloid and tau only), and the ADNI acquisition covariates. The transported
sets are therefore reduced, and the ADNI reference numbers below were re-derived on the *same*
reduced set so that shrinkage is not confused with transport failure.

| | n | events | AUC without PET | AUC with PET | ΔAUC | 95% CI |
| --- | --- | --- | --- | --- | --- | --- |
| ADNI, cross-validated | 530 | 78 | 0.859 | 0.871 | +0.012 | −0.002 to +0.027 |
| **OASIS-3, frozen model, ±365 d** | 67 | 12 | 0.903 | 0.886 | −0.016 | −0.065 to +0.026 |
| OASIS-3, frozen model, ±730 d | 101 | 15 | 0.879 | 0.853 | −0.026 | −0.063 to +0.005 |

**The baseline model traveled well.** Discrimination held (AUC 0.88–0.90) and calibration was
close to ideal in the wider-window set (slope 1.21, intercept 0.03) despite FreeSurfer 5.3 in
OASIS against 7.x in ADNI — regional volumes differ by 0.5 to 0.8 standard deviations between
cohorts, which shifts the intercept but leaves the ranking intact.

**Adding amyloid did not help, and the point estimate went negative in both windows.** With 12–15
events this cannot resolve anything; the interval is five times wider than the effect being
looked for. It is consistent with the ADNI null and nothing stronger should be read into it.

The word "validated" is not used anywhere in this project. The outcome definitions are not the
same instrument — ADNI uses the site clinician's diagnosis code, OASIS-3's equivalent field is
mostly blank so dementia here is CDR global ≥ 1 — and that alone disqualifies the comparison from
being a validation.

---

### A5. What v1 left open

1. **More events.** 78 is the binding constraint on every result above. Pooling ADNI with NACC
   would be the cheapest route to roughly 300.
2. **A comparator-sensitivity analysis.** Report the increment against more than one baseline. v2 does.
3. **An outcome that is not a clinician's judgment.** Autopsy or a blinded consensus panel would
   remove the incorporation-bias path entirely rather than bounding it.

### A6. Limitations

- The estimand is conditional on having been scanned. PET recipients in ADNI convert less often
  than the cognition-only cohort, so this measures PET's value among people who were scanned, not
  among all MCI patients.
- ADNI is not a memory clinic. Participants are research volunteers at specialist centres.
- The bootstrap treats fitted models as given and does not propagate refitting variability, so
  intervals are somewhat narrower than a fully nested bootstrap would give. Repeat-to-repeat
  spread is reported alongside every estimate for this reason.
- Requiring both tracers for the common sample cost 215 subjects (865 with amyloid → 650 with
  both). v2 replaces this with one sample per tracer.
