### Table 1. Baseline characteristics

| Sample      | Group            |   n | Age, y     |   Female, % | Education, y   | MMSE       | FAQ      | CDR-SB        | ADAS-Cog 13   | PET                   |   APOE ε4 carrier, % (of known) |
|:------------|:-----------------|----:|:-----------|------------:|:---------------|:-----------|:---------|:--------------|:--------------|:----------------------|--------------------------------:|
| Amyloid PET | All              | 599 | 72.8 (7.9) |          43 | 16.2 (2.6)     | 27.9 (1.8) | 1 [0–4]  | 1.0 [0.5–2.0] | 14.9 (7.0)    | Centiloid 23 [-2–76]  |                              44 |
| Amyloid PET | Progressed       |  90 | 74.4 (7.6) |          43 | 16.3 (2.3)     | 26.7 (2.0) | 6 [2–10] | 2.5 [1.5–3.0] | 22.5 (7.6)    | Centiloid 78 [43–108] |                              67 |
| Amyloid PET | Did not progress | 509 | 72.5 (7.9) |          42 | 16.1 (2.7)     | 28.1 (1.7) | 1 [0–3]  | 1.0 [0.5–1.5] | 13.5 (5.9)    | Centiloid 14 [-3–67]  |                              40 |
| FDG PET     | All              | 762 | 73.0 (7.6) |          41 | 16.1 (2.7)     | 27.8 (1.8) | 1 [0–4]  | 1.5 [1.0–2.0] | 15.6 (6.7)    | SUVR 1.22 (0.14)      |                              47 |
| FDG PET     | Progressed       | 131 | 74.3 (7.4) |          41 | 16.1 (2.5)     | 26.9 (1.8) | 5 [2–8]  | 2.0 [1.5–3.0] | 21.9 (6.9)    | SUVR 1.11 (0.12)      |                              68 |
| FDG PET     | Did not progress | 631 | 72.8 (7.6) |          41 | 16.1 (2.7)     | 28.0 (1.7) | 1 [0–3]  | 1.0 [0.5–2.0] | 14.2 (5.9)    | SUVR 1.24 (0.13)      |                              42 |

Mean (SD) or median [IQR]. Progressed = dementia diagnosis within 730 days of the prediction origin.


### Table 2. PET increment in discrimination, probabilistic accuracy and calibration

| Tracer      | Comparator   | n / events   |   AUC without |   AUC with | ΔAUC (95% CI)             | Δlog-loss (95% CI)           | ΔBrier (95% CI)              | LR test p   | Cal. slope without / with   | Cal. intercept without / with   |
|:------------|:-------------|:-------------|--------------:|-----------:|:--------------------------|:-----------------------------|:-----------------------------|:------------|:----------------------------|:--------------------------------|
| Amyloid PET | Research     | 599 / 90     |         0.871 |      0.882 | +0.012 (−0.000 to +0.024) | +0.0078 (−0.0004 to +0.0168) | +0.0009 (−0.0022 to +0.0042) | 0.001       | 1.06 / 1.05                 | +0.07 / +0.06                   |
| Amyloid PET | Brief clinic | 599 / 90     |         0.826 |      0.846 | +0.020 (+0.001 to +0.040) | +0.0141 (+0.0021 to +0.0261) | +0.0038 (−0.0006 to +0.0082) | <0.001      | 1.05 / 1.05                 | +0.06 / +0.07                   |
| FDG PET     | Research     | 762 / 131    |         0.847 |      0.862 | +0.015 (+0.003 to +0.028) | +0.0124 (+0.0034 to +0.0216) | +0.0032 (−0.0000 to +0.0065) | <0.001      | 1.06 / 1.05                 | +0.07 / +0.06                   |
| FDG PET     | Brief clinic | 762 / 131    |         0.797 |      0.832 | +0.034 (+0.011 to +0.060) | +0.0251 (+0.0101 to +0.0397) | +0.0073 (+0.0022 to +0.0124) | <0.001      | 1.03 / 1.05                 | +0.05 / +0.06                   |

Positive Δ = PET better. Paired bootstrap over subjects (B = 2,000) with out-of-fold predictions held fixed. LR test: in-sample association of the PET term, not a prediction claim.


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


### Table 5. Time-to-event analysis (secondary)

| Tracer      | Comparator   | n / events   | Uno's C without / with   | ΔUno's C (95% CI)         | ΔAUC at 730 d (95% CI)    |
|:------------|:-------------|:-------------|:-------------------------|:--------------------------|:--------------------------|
| Amyloid PET | Research     | 782 / 90     | 0.843 / 0.851            | +0.008 (−0.002 to +0.019) | +0.008 (−0.003 to +0.020) |
| Amyloid PET | Brief clinic | 782 / 90     | 0.802 / 0.823            | +0.021 (+0.004 to +0.042) | +0.021 (+0.002 to +0.043) |
| FDG PET     | Research     | 890 / 131    | 0.823 / 0.834            | +0.011 (+0.001 to +0.020) | +0.013 (+0.002 to +0.022) |
| FDG PET     | Brief clinic | 890 / 131    | 0.776 / 0.804            | +0.027 (+0.006 to +0.049) | +0.036 (+0.014 to +0.058) |

Includes participants with partial follow-up who are excluded from the binary analysis; events are unchanged. Ridge Cox, 5-fold CV × 5 repeats; bootstrap B = 1,000 with risk scores fixed.


### Table 6. Plasma p-tau217 versus PET (exploratory)

| Tracer sample   | Contrast                   | Subset                 | n / events   | ΔAUC (95% CI)             | Status                                    |
|:----------------|:---------------------------|:-----------------------|:-------------|:--------------------------|:------------------------------------------|
| Amyloid PET     | PET | clinic + plasma      | all                    | 100 / 15     | −0.011 (−0.050 to +0.028) | descriptive only (events below threshold) |
| Amyloid PET     | PET | clinic + plasma      | excluding Batch 3 flag | 97 / 12      | −0.005 (−0.051 to +0.040) | descriptive only (events below threshold) |
| Amyloid PET     | plasma | clinic            | all                    | 100 / 15     | +0.020 (−0.049 to +0.090) | descriptive only (events below threshold) |
| Amyloid PET     | plasma | clinic            | excluding Batch 3 flag | 97 / 12      | +0.027 (−0.059 to +0.121) | descriptive only (events below threshold) |
| Amyloid PET     | PET | clinic               | all                    | 100 / 15     | +0.007 (−0.060 to +0.071) | descriptive only (events below threshold) |
| Amyloid PET     | PET | clinic               | excluding Batch 3 flag | 97 / 12      | +0.021 (−0.062 to +0.096) | descriptive only (events below threshold) |
| Amyloid PET     | PET vs plasma (non-nested) | all                    | 100 / 15     | −0.013 (−0.059 to +0.035) | descriptive only (events below threshold) |
| Amyloid PET     | PET vs plasma (non-nested) | excluding Batch 3 flag | 97 / 12      | −0.007 (−0.057 to +0.045) | descriptive only (events below threshold) |
| FDG PET         | PET | clinic + plasma      | all                    | 100 / 14     | +0.027 (−0.021 to +0.078) | descriptive only (events below threshold) |
| FDG PET         | plasma | clinic            | all                    | 100 / 14     | −0.003 (−0.082 to +0.058) | descriptive only (events below threshold) |
| FDG PET         | PET | clinic               | all                    | 100 / 14     | +0.029 (−0.014 to +0.071) | descriptive only (events below threshold) |
| FDG PET         | PET vs plasma (non-nested) | all                    | 100 / 14     | +0.032 (−0.045 to +0.126) | descriptive only (events below threshold) |

Fewer than 40 events in each subsample: by the rule fixed in the plan, these are descriptive only and support no directional conclusion.
