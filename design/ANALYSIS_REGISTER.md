# Analysis register

Every analysis in the project, its status, when its specification was fixed relative to seeing
results, the script that runs it, and where its output lives. Use this table to decide how much
weight a result can bear.

**Status definitions**

| Status | Meaning |
| --- | --- |
| **Planned primary** | Specified in the v1 plan before any v1 model was fitted. The only confirmatory-style result in the project |
| **Planned secondary / sensitivity (v1)** | Also specified in the v1 plan before fitting |
| **Secondary (post-v1 plan)** | Specified in writing before it was run, but after earlier results were known. Hypothesis-generating in principle; reported with full intervals |
| **Sensitivity (post-v1 plan)** | As above, testing whether a secondary result depends on one choice |
| **Exploratory** | Specified before running, but too small or too indirect to support a conclusion. Reported descriptively |
| **Post-hoc** | Chosen after seeing results it relates to. Never used for a headline claim |

No analysis is externally registered. "Planned" means a written plan existed before fitting.

| ID | Analysis | Status | Fixed | Script | Output |
| --- | --- | --- | --- | --- | --- |
| P1 | ΔAUC for amyloid PET over cognition + MRI, both-tracer sample (n = 530, 78 events) | **Planned primary** | v1 plan, 29 Sep 2026 | `04_model.py primary` | `model_contrasts_primary.csv` |
| P2 | ΔAUC for FDG PET, same sample | Planned co-primary | v1 plan | `04_model.py primary` | same |
| V1-S | Window ±180 d, two-visit event rule, index-anchored clock, boosting, leave-one-site-out, phase hold-out, + CSF/APOE | Planned sensitivity (v1) | v1 plan | `03`, `04` | `model_contrasts_*.csv`, `generalization_primary.csv` |
| V1-2 | Subgroups, amyloid vs FDG head-to-head, site/scanner adjustment | Planned secondary (v1) | v1 plan | `05_secondary.py` | `secondary_*.csv` |
| V1-3 | OASIS-3 frozen-model transportability check | Planned secondary (v1), descriptive | v1 plan | `06_oasis3.py` | `oasis3_*.csv` |
| PH1 | "Cognition-lite" comparator (no CDR-SB/FAQ) | **Post-hoc** | after v1 results | `04_model.py` | `model_contrasts_primary.csv` |
| V2-1 | Comparator ladder L0–L5, per-tracer samples, log-loss tuning, three estimands | Secondary (post-v1 plan) | § "v2 ladder design" below, 30 Sep 2026 | `08_ladder.py` | `ladder_*.csv` |
| V2-2 | Refitting bootstrap, L5 contrast | Sensitivity (post-v1 plan) | § "v2 ladder design" below | `09_refit_bootstrap.py` | `refit_bootstrap_*.csv` |
| V3-A | PET increment over the brief clinic comparator | **Key secondary** (post-v1 plan) | `ANALYSIS_PLAN.md`, 3 Oct 2026 | `11_clinic_comparator.py` | `clinic_*.csv` |
| V3-B | No / universal / targeted PET decision analysis, break-even value, acceptability curves, at 20% | **Key secondary** (post-v1 plan) | `ANALYSIS_PLAN.md` | `12_decision_cost.py` | `decision_*.csv` |
| V3-B-s | Thresholds 10/30/40%; narrow and wide bands; low/high cost; illustrative ×1.5/×2 cost; disclosure exclusion | Sensitivity (post-v1 plan) | `ANALYSIS_PLAN.md` | `12_decision_cost.py` | `decision_*.csv` |
| V3-B-r | Refitting bootstrap of the primary-threshold decision contrasts | Sensitivity, **added after v3 results** (logged deviation) | 3 Oct 2026, after results | `16_refit_decision.py` | `refit_decision_*.csv` |
| V3-C | Time-to-event (ridge Cox), Uno's C and AUC at 730 d | Secondary / sensitivity (post-v1 plan) | `ANALYSIS_PLAN.md` | `13_survival.py` | `survival_*.csv` |
| V3-D | Plasma p-tau217 vs PET, clinic comparator | **Exploratory** | `ANALYSIS_PLAN.md` | `14_plasma.py` | `plasma_*.csv` |

Deviations from any plan are logged in that plan's deviations table.


---

## v1 analysis plan (fixed in advance, not externally registered)

I wrote the v1 plan (v1.0, September 29, 2026) before fitting any v1 outcome model. Its fixed
items are reproduced in the table below. I never deposited it with a third party, so I call it an
*analysis plan fixed in advance*, not a pre-registration.

| Item | Fixed value |
| --- | --- |
| Primary estimand | ΔAUC(C − B): cross-validated AUC with amyloid PET minus AUC without, same subjects, same folds |
| Co-primary | ΔAUC(C′ − B) for FDG PET |
| Outcome | MCI → dementia within 730 days of the prediction origin |
| Prediction origin `t0` | Latest of the index visit date and every predictor measurement date |
| Feature sets | A (8 vars) ⊂ B (+MRI, 14) ⊂ C (+amyloid, 15); C′ (+FDG), C″ (both), D (+CSF/APOE) |
| Primary model | L2 logistic regression, `C` grid fixed in advance, tuned by inner CV |
| Secondary model | Gradient-boosted trees, included to test rather than to win |
| Validation | Repeated stratified 5-fold CV, 20 repeats, seeds 0–19; plus leave-one-site-out and phase-held-out |
| Inference | Paired bootstrap over subjects, 2,000 resamples; DeLong as cross-check |
| Decision rules | Four intervals mapped to four fixed conclusions, written before any model was fitted |

**Decision rule triggered.** The observed interval (−0.0028, +0.0249) contains zero with an upper
bound above 0.02, which the plan assigned to: *"This cohort cannot resolve an increment of the size
that would matter; the interval width is quoted in the abstract."*

**v1 deviations** (logged with dates in the plan):
1. `t0` redefined to include the index visit date. This was decided before any outcome model was
   fitted, and it is strictly more conservative.
2. Boosting was run with 5 outer repeats instead of 20, for compute cost. Ridge kept all 20.
3. A post-hoc "cognition-lite" contrast (PH1) was added after seeing that set A alone reached
   AUC 0.88. It is labeled post-hoc everywhere and does not replace the planned primary.
4. Sensitivity 6 was reinterpreted. Index-anchoring changes which events are captured as well as
   removing the leakage path, so it does not isolate leakage.

## v2 ladder design (written after v1 results; development-sample analysis)

Rungs are cumulative and were fixed before v2 ran. Every rung within one tracer's analysis is scored
on the same subjects and folds, with tuning on log-loss.

| Rung | Adds | Basis for its position |
| --- | --- | --- |
| L0 | age, sex, education | none |
| L1 | ADAS-Cog 13 | A research battery. Listed among ADNI assessments but not a cutoff criterion in the manuals checked |
| L2 | FAQ | A functional scale. Not a cutoff criterion in the manuals checked, though functional status informs the clinical judgment of dementia |
| L3 | MMSE, Logical Memory II delayed recall | **Criteria-defining.** ADNI1 manual: MCI requires MMSE 24–30 and education-adjusted Logical Memory II cutoffs; mild AD requires MMSE 20–26 |
| L4 | CDR sum-of-boxes | **Criteria-defining.** ADNI1 manual: MCI requires CDR 0.5; mild AD CDR 0.5 or 1 (L4 = v1 set A) |
| L5 | structural MRI (four regions, ICV-scaled, plus field strength and FreeSurfer version) | (L5 = v1 set B) |

The v2 refitting-bootstrap correction (inner tuning folds grouped by subject, rerun 3 Oct 2026) is
logged in `ANALYSIS_PLAN.md` §8.
