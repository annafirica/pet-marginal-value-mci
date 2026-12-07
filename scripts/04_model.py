"""
04_model.py - the primary nested feature-set comparison.

Implements the Models / Metrics / Inference sections of the v1 analysis plan (summarized in design/ANALYSIS_REGISTER.md).

The output that matters is a DIFFERENCE between nested feature sets with a paired bootstrap
interval, not any single model's accuracy. Every set is scored on the same subjects and the same
folds; hyperparameters are tuned by inner cross-validation inside each training fold, so no
hyperparameter, scaler statistic or threshold is ever chosen using held-out data.

Usage:  python3 04_model.py [tag]          (default tag: primary)
        PMV_FAST=1 python3 04_model.py ... (skip boosting and leave-one-site-out; used for the
                                            sensitivity variants, where only the contrast matters)
"""
import os, sys
from pathlib import Path
import numpy as np, pandas as pd
sys.path.insert(0, str(Path(__file__).parent))
from pmv_common import (RESULTS, DERIVED, SETS, SET_D, LITE, MR, run_cv, metrics, recalibrate,
                        net_benefit, paired_bootstrap, delong_test, verify_delong,
                        N_REPEATS_RIDGE, N_REPEATS_BOOST, tuned)
from sklearn.model_selection import LeaveOneGroupOut
from sklearn.metrics import roc_auc_score

TAG  = sys.argv[1] if len(sys.argv) > 1 else "primary"
FAST = os.environ.get("PMV_FAST", "0") == "1"
DATA = DERIVED / f"adni_analysis_dataset_{TAG}.csv"
assert DATA.exists(), f"Dataset not found: {DATA}  (run 03_build_dataset.py first)"

df = pd.read_csv(DATA)
y  = df["converted"].to_numpy(int)
print(f"dataset: {DATA.name}   n={len(df)}  converters={y.sum()} ({y.mean()*100:.1f}%)  "
      f"sites={df.site.nunique()}")

rows, oofs, boot_rows = [], {}, []

def score(name, cols, kind="ridge", reps=N_REPEATS_RIDGE, model_label=None, key=None):
    aucs, p = run_cv(df[cols].to_numpy(float), y, kind, reps)
    oofs[key or name] = p  # `key` separates a set's identity from its display label
    m = metrics(y, p)
    m.update({"set": name, "n_features": len(cols), "n": len(y), "events": int(y.sum()),
              "model": model_label or kind, "auc_repeat_mean": float(aucs.mean()),
              "auc_repeat_sd": float(aucs.std(ddof=1)),
              "auc_repeat_min": float(aucs.min()), "auc_repeat_max": float(aucs.max())})
    rows.append(m)
    return m

# verson 1 feature sets
for name, cols in SETS.items():
    m = score(name, cols)
    print(f"  {name:28s} AUC {m['AUC']:.3f}  (repeat mean {m['auc_repeat_mean']:.3f} "
          f"sd {m['auc_repeat_sd']:.3f})  cal slope {m['cal_slope']:.2f}")

# POST-HOC (chosen after seeing verson 1 results)
# CDR sum-of-boxes and the FAQ are instruments clinicians use to decide whether a patient is
# demented, so including them in the baseline partly encodes the outcome and raises the bar PET
# has to clear. Refitting without them asks what PET adds to a baseline that does not already
# contain the diagnostic instruments. Labeled post-hoc everywhere it appears.
for name, cols in LITE.items():
    m = score(name, cols, model_label="ridge (POST-HOC)")
    print(f"  {name:28s} AUC {m['AUC']:.3f}  cal slope {m['cal_slope']:.2f}   [POST-HOC]")

# contrasts
CONTRASTS = [("B  + MRI", "C  + amyloid PET", "PRIMARY  amyloid over MRI+cognition"),
             ("B  + MRI", "C' + FDG PET",     "CO-PRIMARY  FDG over MRI+cognition"),
             ("A  cognition+demographics", "B  + MRI", "SECONDARY  MRI over cognition"),
             ("C  + amyloid PET", "C\" + both tracers", "SECONDARY  FDG on top of amyloid"),
             ("B-lite  + MRI", "C-lite  + amyloid PET", "POST-HOC  amyloid over cognition-lite+MRI")]
for small, big, lab in CONTRASTS:
    b = paired_bootstrap(y, oofs[small], oofs[big], seed=1)
    b.update(delong_test(y, oofs[small], oofs[big]))
    b.update({"contrast": lab, "smaller_set": small, "larger_set": big,
              "auc_small": roc_auc_score(y, oofs[small]), "auc_big": roc_auc_score(y, oofs[big])})
    boot_rows.append(b)
    print(f"  {lab:42s} dAUC {b['delta']:+.4f}  95% CI [{b['lo']:+.4f}, {b['hi']:+.4f}]  "
          f"boot p={b['boot_p']:.3f}  DeLong p={b['delong_p']:.3f}")

# decision curve
# v1 calibration gate: a model whose out-of-fold calibration slope is outside
# [0.8, 1.25] is miscalibrated, and its decision curve is shown before AND after recalibration.
th = np.round(np.arange(0.05, 0.505, 0.025), 3)
dc = net_benefit(y, oofs["B  + MRI"], th).rename(columns={"net_benefit": "NB_B"})
dc["NB_C"] = net_benefit(y, oofs["C  + amyloid PET"], th)["net_benefit"]
dc["NB_C_minus_B"] = dc.NB_C - dc.NB_B
dc["NB_B_recal"] = net_benefit(y, recalibrate(y, oofs["B  + MRI"]), th)["net_benefit"]
dc["NB_C_recal"] = net_benefit(y, recalibrate(y, oofs["C  + amyloid PET"]), th)["net_benefit"]
dc["NB_C_minus_B_recal"] = dc.NB_C_recal - dc.NB_B_recal
band = dc[(dc.threshold >= 0.10) & (dc.threshold <= 0.40)]
print(f"  decision curve 10-40%: C above B at {int((band.NB_C_minus_B > 0).sum())}/{len(band)} "
      f"thresholds, mean dNB {band.NB_C_minus_B.mean():+.4f}; recalibrated "
      f"{int((band.NB_C_minus_B_recal > 0).sum())}/{len(band)}, mean "
      f"{band.NB_C_minus_B_recal.mean():+.4f} (recalibration is fitted on the same predictions, "
      f"so it is optimistic)")

# secondary model class
for name in ([] if FAST else ["A  cognition+demographics", "B  + MRI", "C  + amyloid PET"]):
    m = score(name, SETS[name], "boost", N_REPEATS_BOOST, model_label="boosting",
              key="boosting" + name)
    print(f"  [boost] {name:22s} AUC {m['AUC']:.3f}  cal slope {m['cal_slope']:.2f}")
if not FAST:
    b = paired_bootstrap(y, oofs["boostingB  + MRI"], oofs["boostingC  + amyloid PET"], seed=2)
    b.update(delong_test(y, oofs["boostingB  + MRI"], oofs["boostingC  + amyloid PET"]))
    b.update({"contrast": "PRIMARY, boosting  amyloid over MRI+cognition",
              "smaller_set": "boosting B", "larger_set": "boosting C",
              "auc_small": roc_auc_score(y, oofs["boostingB  + MRI"]),
              "auc_big": roc_auc_score(y, oofs["boostingC  + amyloid PET"])})
    boot_rows.append(b)
    print(f"  {'PRIMARY, boosting':42s} dAUC {b['delta']:+.4f}  "
          f"95% CI [{b['lo']:+.4f}, {b['hi']:+.4f}]")

# set D (CSF + APOE subsample)
dd = df[df.in_D == 1].reset_index(drop=True)
yD = dd["converted"].to_numpy(int)
if yD.sum() >= 20:
    _, pC = run_cv(dd[SETS["C  + amyloid PET"]].to_numpy(float), yD, "ridge", N_REPEATS_RIDGE)
    _, pD = run_cv(dd[SET_D].to_numpy(float), yD, "ridge", N_REPEATS_RIDGE)
    b = paired_bootstrap(yD, pC, pD, seed=3); b.update(delong_test(yD, pC, pD))
    b.update({"contrast": f"SECONDARY  CSF+APOE over C (n={len(dd)}, events={int(yD.sum())})",
              "smaller_set": "C on D-sample", "larger_set": "D",
              "auc_small": roc_auc_score(yD, pC), "auc_big": roc_auc_score(yD, pD)})
    boot_rows.append(b)
    print(f"  set D (n={len(dd)}, ev={int(yD.sum())}): C {b['auc_small']:.3f} -> D "
          f"{b['auc_big']:.3f}  dAUC {b['delta']:+.4f} [{b['lo']:+.4f}, {b['hi']:+.4f}]")

# harder generalization
gen = []
for name in ([] if FAST else ["B  + MRI", "C  + amyloid PET"]):
    X = df[SETS[name]].to_numpy(float)
    p = np.zeros(len(y))
    for tr, te in LeaveOneGroupOut().split(X, y, groups=df.site):
        if y[tr].sum() < 5:
            p[te] = y[tr].mean(); continue
        m = tuned("ridge", 0); m.fit(X[tr], y[tr]); p[te] = m.predict_proba(X[te])[:, 1]
    oofs["SITE " + name] = p
    gen.append({"check": "leave-one-site-out", "set": name, "AUC": roc_auc_score(y, p), "n": len(y)})
    tr = df.PHASE.isin(["ADNI1", "ADNIGO", "ADNI2"]).to_numpy(); te = ~tr
    if y[te].sum() >= 5:
        m = tuned("ridge", 0); m.fit(X[tr], y[tr])
        gen.append({"check": "phase-held-out (train 1/GO/2, test 3/4)", "set": name,
                    "AUC": roc_auc_score(y[te], m.predict_proba(X[te])[:, 1]), "n": int(te.sum())})
for g in gen:
    print(f"  [{g['check']}] {g['set']:20s} AUC {g['AUC']:.3f}  (n={g['n']})")
if not FAST:
    bs = paired_bootstrap(y, oofs["SITE B  + MRI"], oofs["SITE C  + amyloid PET"], seed=4)
    bs.update({"contrast": "PRIMARY, leave-one-site-out", "smaller_set": "SITE B",
               "larger_set": "SITE C", "delong_z": np.nan, "delong_p": np.nan,
               "auc_small": roc_auc_score(y, oofs["SITE B  + MRI"]),
               "auc_big": roc_auc_score(y, oofs["SITE C  + amyloid PET"])})
    boot_rows.append(bs)
    print(f"  {'PRIMARY, leave-one-site-out':42s} dAUC {bs['delta']:+.4f}  "
          f"95% CI [{bs['lo']:+.4f}, {bs['hi']:+.4f}]")

# write
verify_delong(y, oofs["C  + amyloid PET"])
print("  [check] DeLong AUC reproduces sklearn AUC exactly")
pd.DataFrame(rows).to_csv(RESULTS / f"model_performance_{TAG}.csv", index=False)
pd.DataFrame(boot_rows).to_csv(RESULTS / f"model_contrasts_{TAG}.csv", index=False)
dc.to_csv(RESULTS / f"decision_curve_{TAG}.csv", index=False)
if gen:
    pd.DataFrame(gen).to_csv(RESULTS / f"generalization_{TAG}.csv", index=False)
np.save(DERIVED / f"oof_predictions_{TAG}.npy", np.vstack([oofs[k] for k in SETS]))
print(f"\nSaved to {RESULTS}")
