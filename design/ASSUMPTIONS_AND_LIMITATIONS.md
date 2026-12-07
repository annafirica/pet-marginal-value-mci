# Assumptions, limitations and interpretation guide

## Assumptions the results depend on

| # | Assumption | Where it enters | What happens if it is wrong |
| --- | --- | --- | --- |
| 1 | ADNI's clinical diagnosis of dementia is a valid outcome | every analysis | The outcome partly reuses MMSE, Logical Memory II and CDR, which are also predictors (circularity). This tends to understate what any non-cognitive marker, PET included, adds |
| 2 | Participants with an unresolvable 24-month outcome are missing at random given the predictors | binary analyses | Partly checked by the time-to-event analysis: it keeps them (adding follow-up, not events) and agrees on discrimination. It still excludes people with no diagnosis visit after t0 and does not re-test the decision analysis |
| 3 | Out-of-fold predictions approximate performance in new people from the same population | all discrimination and decision results | Not a substitute for external validation. The OASIS-3 check is descriptive |
| 4 | A 20% 24-month risk is a sensible point at which to act | decision analysis | No established threshold exists; 10/30/40% are reported, and results are threshold-dependent |
| 5 | Net benefit captures the trade-off between true and false positives | decision analysis | It weights a false positive by t/(1−t) and nothing else. Real harms (anxiety, unnecessary treatment) are not modeled |
| 6 | CY2026 Medicare hospital outpatient payment is a reasonable price for a scan | break-even | Excludes the professional fee (unverified), commercial prices and patient costs. Break-even values are proportional to cost, so readers can rescale. Also, Medicare NCD 220.6.13 covers FDG PET in dementia for distinguishing frontotemporal dementia from Alzheimer's disease, and for MCI only within approved clinical trials, so the FDG price is a reference price for this use, not a statement that the use is reimbursed |
| 7 | The brief clinic comparator represents a lower-resource work-up | clinic analyses | A modeling assumption, not observed practice. Fitted only in people who also had the research battery |
| 8 | ADNI volunteers resemble patients seen in memory clinics | external validity | ADNI participants are research volunteers at specialist centres, with higher education than typical clinic populations (Table 1) |

## Limitations

**Design**
- One cohort. v2 and v3 were designed after v1 results were known; only v1 has a planned primary.
- The two tracers are analyzed in different samples (different era, size and case mix), so tracer
  differences are not head-to-head comparisons.
- Many contrasts across tracers, comparators, thresholds, strategies and estimands. No multiplicity
  correction; the register and the threshold table make the number visible.

**Statistics**
- Out-of-fold predictions are averaged over 20 CV repeats, which acts like a small ensemble; a single
  deployed model may perform slightly worse than these estimates.
- Main intervals treat fitted predictions as fixed. Refitting bootstraps exist for the headline
  contrasts only, with modest B.
- 90 and 131 events limit precision; subgroup and plasma analyses are underpowered.
- Calibration is assessed on out-of-fold predictions within ADNI, not in an external population.

**Measurement**
- FreeSurfer volumes depend on scanner and software; field strength and FreeSurfer version are
  adjusted for, not harmonized.
- Plasma p-tau217 has a documented Batch 3 QC note in ADNI4. A sensitivity analysis excludes those
  rows.

**Costs**
- Prices transcribed by a professional society from the CMS final rule; CMS files were not read
  directly.
- The professional fee, patient costs and downstream costs are not included.
- No value is assigned to a correct classification; no QALYs.

## Interpretation guide

| If you read… | It means | It does not mean |
| --- | --- | --- |
| "ΔAUC +0.015 (+0.003 to +0.028)" | Adding PET ranks progressors above non-progressors slightly more often, in this cohort, with this comparator | That PET is clinically useful, or that the gain transfers to other cohorts |
| "LR test p < 0.001" | PET is associated with progression after adjusting for the comparator | That PET improves predictions; association and prediction are different estimands |
| "+11.5 net true positives per 1,000" | At a 20% threshold, PET-based classification yields the equivalent of 11.5 more correctly flagged progressors per 1,000 people, after charging for extra false positives | 11.5 lives saved or 11.5 changed treatments |
| "Break-even value $43,000" | If one net true positive is worth $43,000 or more to you, the scans pay for themselves | That PET is cost-effective; no value has been asserted |
| "not bounded" | The net-benefit interval includes zero, so the break-even value could be infinite | That the point estimate is wrong; it is too uncertain to bound |
| "Share of bootstrap resamples in which PET breaks even" | A summary of sampling uncertainty under this model | A probability that PET is worthwhile |
| "Targeted = universal" | Everyone whose classification PET would change already lies in the intermediate-risk band | That PET has no value outside the band in general; only at this threshold |
| "Exploratory / descriptive only" | Too few events to support a direction | Evidence of no effect |

## Wording rules used throughout

- Never "validated" (the OASIS-3 check is a transportability check), never "pre-registered" (nothing
  was externally registered), never "cost-effective" (no QALYs, no value threshold).
- Every interval is reported at full width; no result is described by its point estimate alone.
- Post-hoc and added-after-results analyses are labeled where they appear.
