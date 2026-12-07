"""
11_clinic_comparator.py - v3 key secondary A (design/ANALYSIS_PLAN.md 5.2).

PET increment over the clinic comparator (MMSE, FAQ, hippocampal volume + demographics and
acquisition covariates), in the same per-tracer sample and folds as the v2 research comparator.

Usage:  python3 11_clinic_comparator.py amy|fdg
Writes: results/clinic_performance_{tracer}.csv, results/clinic_contrasts_{tracer}.csv,
        results/clinic_calibration_bins_{tracer}.csv, derived/clinic_oof_{tracer}.npz
"""
import sys
from pathlib import Path
import numpy as np, pandas as pd
sys.path.insert(0, str(Path(__file__).parent))
from pmv_common import RESULTS, DERIVED, run_cv, metrics, paired_bootstrap_multi, lr_test
from pmv_v3 import CFG
from sklearn.metrics import roc_auc_score

TRACER = sys.argv[1]; assert TRACER in ("amy", "fdg")
PET = CFG["pet_variable"][TRACER]
df = pd.read_csv(DERIVED / f"adni_analysis_dataset_{CFG['samples'][TRACER]}.csv")
y = df["converted"].to_numpy(int)
CLIN, RES = CFG["comparators"]["clinic"], CFG["comparators"]["research"]
assert set(CLIN) <= set(RES), "clinic comparator must be a subset of the research comparator"
assert df[RES + [PET]].notna().all().all()
print(f"{TRACER}: n={len(y)} events={y.sum()}  clinic comparator: {CLIN}")

oof, perf = {}, []
for key, cols in [("clinic", CLIN), ("clinic + PET", CLIN + [PET])]:
    aucs, p = run_cv(df[cols].to_numpy(float), y, "ridge", CFG["seed_repeats"], CFG["scoring"])
    oof[key] = p
    m = metrics(y, p); m.update({"tracer": TRACER, "model": key, "n": len(y), "events": int(y.sum()),
                                 "auc_repeat_sd": float(aucs.std(ddof=1))})
    perf.append(m)
    print(f"  {key:14s} AUC {m['AUC']:.3f}  Brier {m['Brier']:.4f}  slope {m['cal_slope']:.2f}  int {m['cal_intercept']:+.2f}")

b = paired_bootstrap_multi(y, oof["clinic"], oof["clinic + PET"], B=CFG["bootstrap_B"], seed=301)
l = lr_test(df, y, CLIN, CLIN + [PET])
con = {"tracer": TRACER, "comparator": "clinic", "n": len(y), "events": int(y.sum()),
       "AUC_without": roc_auc_score(y, oof["clinic"]), "AUC_with": roc_auc_score(y, oof["clinic + PET"]), **b, **l}
print(f"  PET | clinic: dAUC {b['d_auc']:+.4f} [{b['auc_lo']:+.4f},{b['auc_hi']:+.4f}]  "
      f"dLogLoss {b['d_logloss']:+.4f} [{b['logloss_lo']:+.4f},{b['logloss_hi']:+.4f}]  LR p {l['lr_p']:.2g}")

# research comparator vs clinic comparator, without PET: what the extra battery buys
z = np.load(DERIVED / f"ladder_oof_{TRACER}.npz")
assert (z["y"] == y).all(), "v2 out-of-fold predictions are not aligned with this dataset"
b2 = paired_bootstrap_multi(y, oof["clinic"], z["L5_+_MRI"], B=CFG["bootstrap_B"], seed=302)
con2 = {"tracer": TRACER, "comparator": "research minus clinic (no PET)", "n": len(y), "events": int(y.sum()),
        "AUC_without": roc_auc_score(y, oof["clinic"]), "AUC_with": roc_auc_score(y, z["L5_+_MRI"]), **b2}
print(f"  research battery over clinic: dAUC {b2['d_auc']:+.4f} [{b2['auc_lo']:+.4f},{b2['auc_hi']:+.4f}]")

bins = []
for key in oof:
    q = pd.qcut(oof[key], 8, duplicates="drop")
    g = pd.DataFrame({"p": oof[key], "y": y, "q": q}).groupby("q", observed=True).agg(
        predicted=("p", "mean"), observed=("y", "mean"), n=("y", "size")).reset_index(drop=True)
    g["model"] = key; g["tracer"] = TRACER; bins.append(g)

pd.DataFrame(perf).to_csv(RESULTS / f"clinic_performance_{TRACER}.csv", index=False)
pd.DataFrame([con, con2]).to_csv(RESULTS / f"clinic_contrasts_{TRACER}.csv", index=False)
pd.concat(bins).to_csv(RESULTS / f"clinic_calibration_bins_{TRACER}.csv", index=False)
np.savez(DERIVED / f"clinic_oof_{TRACER}.npz", y=y, clinic=oof["clinic"], clinic_PET=oof["clinic + PET"])
print("saved")
