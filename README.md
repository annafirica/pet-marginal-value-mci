# Does molecular imaging earn its cost?

**Quantifying the marginal predictive value of PET over structural MRI and cognitive measures for
progression in mild cognitive impairment (MCI).**

A patient with MCI has already had cognitive testing and an MRI. Does a PET scan on top of that
change their 24-month dementia risk enough to change what happens next? And is it worth the price?

I measured:

- what amyloid and FDG PET add over two baselines (a research work-up and a brief clinic work-up)
- whether that changes who gets flagged as high risk
- scanning everyone vs. scanning only people at intermediate risk
- the break-even value at CY2026 Medicare prices

![Decision strategies](figures/fig7_decision_strategies.png)

## Result

ADNI, MCI participants with a resolvable 24-month outcome. Amyloid sample: n = 599, 90
progressions. FDG sample: n = 762, 131 progressions. At a 20% risk threshold:

| | Gain in classification vs no PET, targeted scanning (net true positives / 1,000, 95% CI) | Same, refitting bootstrap | Scans per 1,000 | Break-even value per net true positive |
| --- | --- | --- | --- | --- |
| **FDG PET**, research work-up | +11.5 (+2.0 to +22.0) | −4.0 to +18.7 | 337 | $42,909 ($22,700–$249,500) |
| **FDG PET**, brief clinic work-up | +14.4 (+2.6 to +27.2) | −3.3 to +25.6 | 472 | $47,812 ($25,500–$264,200) |
| **Amyloid PET**, research work-up | +0.8 (−5.8 to +6.7) | −6.3 to +10.5 | 255 | not bounded |
| **Amyloid PET**, brief clinic work-up | +7.1 (−4.6 to +19.2) | −8.8 to +20.5 | 336 | not bounded |

*Break-even values use the planned estimate. If the FDG gain is zero (possible under the refitting
interval), there is no break-even value.*

**Answer: not demonstrably, for 24-month prognosis.**

- FDG PET improves classification in the planned analysis. Used selectively, it breaks even at about
  $43,000–$48,000 per net true positive.
- That gain is fragile. With model-refitting uncertainty included, the interval crosses zero. I added
  that sensitivity analysis after seeing the results, so treat FDG as suggestive, not shown.
- Amyloid PET: no classification gain detected at this n.

Also:

- Scanning only people at 10–40% risk keeps all (research work-up) or most (clinic work-up) of the
  FDG gain with a third to a half of the scans. Break-even drops by about 2–3×.
- Results move with the threshold (10/30/40% reported). I didn't pick a favorite after the fact.
- A time-to-event analysis that keeps partial follow-up agrees with the binary one.
- Plasma p-tau217 was too sparse to say anything (≈15 events per sample).

Not claimed: what a correct classification is worth, or cost-effectiveness (QALYs). This is
prognosis only. Amyloid PET for diagnosis (establishing amyloid status) is a separate question.

→ **[Full findings](writeup/FINDINGS.md)** · [Analysis plan](design/ANALYSIS_PLAN.md) ·
[Analysis register](design/ANALYSIS_REGISTER.md) · [Cost sources](design/COST_SOURCES.md) ·
[Assumptions, limitations, interpretation](design/ASSUMPTIONS_AND_LIMITATIONS.md) ·
[Technical notes](docs/TECHNICAL_NOTES.md)

## Evidence status

| Part | What | Status |
| --- | --- | --- |
| v1 | PET over cognition + MRI, both-tracer sample (n = 530, 78 events): amyloid ΔAUC +0.011 (−0.003 to +0.025); FDG +0.011 (−0.003 to +0.026) | **Planned primary / co-primary.** Plan fixed before any model; not externally registered |
| v2 | Comparator ladder, per-tracer samples, calibration fix | Secondary, designed after v1 |
| v3 | Clinic comparator, decision and break-even analysis, time-to-event | Secondary, specified in a hashed plan before running, after v1/v2 results |
| v3 | Refitting bootstrap of the decision contrasts | Sensitivity, **added after v3 results** (logged deviation) |
| v3 | Plasma p-tau217 | Exploratory, descriptive only |

## Key design choices

- **Prediction origin.** The 24-month clock starts at the latest of the index visit and every
  predictor date. No predictor comes from after t0.
- **Same subjects, same folds.** Comparisons are nested and scored on identical people and CV folds.
  Differences come from the added scan, not case mix.
- **Calibration.** Penalties tuned on log-loss instead of AUC. Calibration slopes ≈ 1.05, which
  threshold-based decisions need.
- **Decision analysis.** Net benefit (Vickers & Elkin) for no, universal and targeted PET. The
  intermediate band is set by rule: half to double the threshold.
- **Cost.** Break-even = scan cost per person ÷ gain in net benefit. Acceptability curves over the
  value of a correct classification. Every CY2026 Medicare price is quoted and sourced.
- **Uncertainty.** Paired bootstrap over subjects, shared across strategies. Refitting bootstraps
  with subject-grouped folds. Ratios get an interval only when the denominator is bounded away from
  zero.

## Repository layout

```
config/       analysis.yaml (thresholds, bands, comparators, seeds), costs.yaml (sourced prices)
design/       plans (v1, v2, v3 + as-written copy + hashes), analysis register, cost sources,
              assumptions & limitations
docs/         technical notes
scripts/
  pmv_common.py          CV, metrics, paired bootstrap, DeLong, LR test
  pmv_v3.py              decision strategies, vectorized bootstrap, break-even, acceptability
  01_inventory_adni.py   raw-table inventory
  03_build_dataset.py    cohort construction (PMV_PET=both|amy|fdg; sensitivity variants;
                         time-to-event cohort; plasma)
  04_model.py            v1 primary + sensitivity        05_secondary.py   v1 secondary
  06_oasis3.py           OASIS-3 transportability check   07_summary.py     v1 summary table
  08_ladder.py           v2 comparator ladder             09_refit_bootstrap.py  v2 refit bootstrap
  10_figures.py          v1/v2 figures
  11_clinic_comparator.py  v3 PET over the brief clinic work-up
  12_decision_cost.py      v3 no / universal / targeted PET, break-even, acceptability
  13_survival.py           v3 time-to-event (ridge Cox, Uno's C, AUC at 730 d)
  14_plasma.py             v3 plasma p-tau217 (exploratory)
  15_figures_v3.py, 17_tables.py   v3 figures and publication tables
  16_refit_decision.py     refitting bootstrap of the decision contrasts
  check_repo.py            verifies quoted numbers, cost arithmetic, plan hash, no subject data
  run_all.sh               reproduces everything
results/      aggregate CSVs and results/tables/ (Markdown + CSV) — safe to commit
figures/      fig1–fig11
writeup/      FINDINGS.md (full report: Part C v3, Part B v2, Part A v1)
data/, derived/   raw and subject-level data — gitignored, never committed
```

## Reproducing

```bash
python3.11 -m venv .venv && source .venv/bin/activate
pip install -r requirements.txt
# raw downloads (not redistributable):
#   data/adni_raw/    ADNI tabular snapshot, files ending _28Sep2026.csv
#   data/oasis3_raw/  OASIS-3 download, structure unchanged
export PMV_PROJECT=$PWD
bash scripts/run_all.sh                 # about 3 h on 2 cores
PMV_REFIT=1 bash scripts/run_all.sh     # plus refitting bootstraps (several hours more)
python3 scripts/check_repo.py
```

Seeds are fixed throughout. Package versions are pinned in `requirements.txt` and recorded in
`results/environment.txt`.

## Data availability

ADNI and OASIS-3 are distributed under data use agreements that prohibit redistribution. This
repository holds code, configuration, aggregate results and documentation only.

- ADNI: [adni.loni.usc.edu](https://adni.loni.usc.edu). Snapshot of September 28, 2026.
- OASIS-3: [oasis-brains.org](https://www.oasis-brains.org).

## Main limitations

- One cohort, all research volunteers. v2 and v3 were designed after seeing earlier results.
- The outcome (ADNI clinical diagnosis) partly depends on the same cognitive scales used as
  predictors.
- Each tracer has its own sample, so amyloid vs. FDG isn't a head-to-head comparison.
- Costs are Medicare outpatient payments only, no professional fee, as transcribed by SNMMI from
  the CMS final rule. Check CMS Addendum B before citing them. Medicare covers FDG PET for MCI only
  inside approved trials, so the FDG price is a reference price.
- No value is placed on a correct classification.

Full list: [design/ASSUMPTIONS_AND_LIMITATIONS.md](design/ASSUMPTIONS_AND_LIMITATIONS.md).

## Related work

Two recent preprints by Choe use the same ADNI setting (24-month MCI progression):

- Choe S. (2026). Standardized comparison of clinical, cognitive, genetic, neuroimaging, and fluid
  biomarkers for predicting 24-month progression from mild cognitive impairment to Alzheimer's disease. *medRxiv*.
  [doi:10.64898/2026.08.03.26359630](https://doi.org/10.64898/2026.08.03.26359630) (PMC13484793).
  Compares each modality alone and all of them combined.
- Choe S. (2026). Systematic modality ablation of multimodal machine learning for predicting
  24-month progression from mild cognitive impairment to Alzheimer's disease. *medRxiv*.
  [doi:10.64898/2026.09.01.26360413](https://doi.org/10.64898/2026.09.01.26360413).
  Removes one modality at a time and measures the drop in discrimination. Cognitive assessment
  matters most.

Both are about discrimination. My question is narrower and more applied: given the cognitive
testing and MRI a patient already has, does PET change who gets flagged as high risk, and does it
pay for itself?
