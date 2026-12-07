# Technical notes

What I'd point to in this project, and where to find it in the code.

1. **The target is the increment.** Every comparison is nested and scored on the same subjects and
   folds (`pmv_common.run_cv`; folds depend only on the outcome and seed). A difference between two
   models comes from the added predictors, not from who happened to land in which fold.

2. **No leakage through dates.** `t0` is the latest of the index visit and every predictor date, and
   the 24-month window starts there. Nothing used as a predictor is measured after t0
   (`03_build_dataset.py`).

3. **Calibration fix.** In v1 I tuned ridge on AUC. AUC is scale-invariant, so tuning picked heavy
   shrinkage and calibration slopes landed at 1.5–3.2. Tuning on log-loss brought them to ≈ 1.05
   (side by side in `ladder_tuning_comparison_*.csv`). The decision analysis depends on this.

4. **Three estimands, reported separately.**
   - discrimination: ΔAUC
   - probabilistic accuracy: Δlog-loss, ΔBrier (both proper scoring rules)
   - association: likelihood-ratio test

   Each result is described in terms of the one it actually measures.

5. **Decision analysis.** Net benefit for no, universal and targeted PET. The intermediate-risk band
   is set by rule (half to double the threshold) and applied to out-of-fold predictions
   (`pmv_v3.classify`).

6. **Cost without made-up numbers.**
   - break-even value per net true positive
   - incremental net monetary benefit
   - acceptability curves
   - CY2026 Medicare prices only, each sourced (`config/costs.yaml`, `design/COST_SOURCES.md`)

   A break-even value gets an interval only if its denominator is bounded away from zero. Otherwise
   the ratio's interval is meaningless.

7. **Paired, vectorized bootstrap.** One matrix of multinomial resampling weights per sample, shared
   by every strategy, threshold and comparator, so all differences are paired. 2,000 resamples run
   as matrix products in seconds (`pmv_v3.bootstrap_weights`).

8. **Refitting bootstraps.** Grouped CV inside each resample, so a duplicated subject never ends up
   in both training and test (`09_refit_bootstrap.py`, `16_refit_decision.py`). This picks up
   model-selection variability that a plain bootstrap misses.

9. **Survival analysis.**
   - ridge Cox
   - Uno's C and time-dependent AUC
   - a fix for administrative censoring pushing the censoring distribution to zero
     (`13_survival.py`)

10. **Checks.**
    - the v3 plan is hashed before running, with an as-written copy and a deviations log you can diff
    - an analysis register labels every result primary / secondary / exploratory / post-hoc
    - `scripts/check_repo.py` confirms the numbers in the write-up match the result files, and that
      no subject-level data is in committed folders
    - scikit-learn changed versions mid-project; I reran and confirmed bit-identical results
      (`results/environment.txt`)

11. **Nulls stay nulls.** Amyloid PET's decision gain isn't distinguishable from zero at the primary
    threshold. Plasma p-tau217 was too sparse to judge. Both are reported that way.
