"""
09_refit_bootstrap.py - bootstrap that REFITS the models, for the headline contrast only.

v1's paired bootstrap resampled fixed out-of-fold predictions, so its intervals ignore the
variability of refitting the models. Here the whole procedure is repeated inside each bootstrap
resample: draw subjects with replacement, split into folds GROUPED by original subject (so a
duplicated subject is never in both a training and a test fold, in the outer folds or in the inner
tuning folds), tune on log-loss in the training
folds, predict the held-out folds, then compute the AUC / log-loss difference on the resample.

Expensive, so it runs for one contrast per tracer (L5 vs L5 + PET), one CV repeat per resample,
and a modest B. With B this small the 2.5th/97.5th percentiles are coarse; read the interval as a
cross-check on the fixed-prediction bootstrap, not as a replacement for it.

Usage: python3 09_refit_bootstrap.py fdg|amy [B]
"""
import sys
from pathlib import Path
import numpy as np, pandas as pd
sys.path.insert(0, str(Path(__file__).parent))
from pmv_common import RESULTS, DERIVED, MR, tuned_grouped, log_loss_mean
from sklearn.model_selection import StratifiedGroupKFold
from sklearn.metrics import roc_auc_score

TRACER = sys.argv[1]; B = int(sys.argv[2]) if len(sys.argv) > 2 else 300
PET = "CENTILOIDS" if TRACER == "amy" else "FDG_SUVR"
df = pd.read_csv(DERIVED / f"adni_analysis_dataset_pet_{TRACER}.csv")
y_all = df.converted.to_numpy(int)
BASE = ["age", "female", "PTEDUCAT", "ADAS13", "FAQTOTAL", "MMSCORE", "LDELTOTAL", "CDRSB"] + MR
X0 = df[BASE].to_numpy(float); X1 = df[BASE + [PET]].to_numpy(float)
n = len(df); rng = np.random.default_rng(2026)
print(f"{TRACER}: n={n} events={y_all.sum()}  B={B}", flush=True)

def oof(X, y, groups, seed):
    p = np.zeros(len(y))
    for tr, te in StratifiedGroupKFold(5, shuffle=True, random_state=seed).split(X, y, groups):
        m = tuned_grouped(seed, "neg_log_loss"); m.fit(X[tr], y[tr], groups=groups[tr])
        p[te] = m.predict_proba(X[te])[:, 1]
    return p

d_auc, d_ll = [], []
for b in range(B):
    idx = rng.integers(0, n, n)
    y = y_all[idx]
    if y.sum() < 10:
        continue
    p0 = oof(X0[idx], y, idx, b); p1 = oof(X1[idx], y, idx, b)
    d_auc.append(roc_auc_score(y, p1) - roc_auc_score(y, p0))
    d_ll.append(log_loss_mean(y, p0) - log_loss_mean(y, p1))
    if (b + 1) % 25 == 0:
        a = np.array(d_auc)
        print(f"  {b+1}/{B}  dAUC mean {a.mean():+.4f}  [{np.percentile(a,2.5):+.4f}, {np.percentile(a,97.5):+.4f}]",
              flush=True)
a, l = np.array(d_auc), np.array(d_ll)
out = {"tracer": TRACER, "n": n, "events": int(y_all.sum()), "B": len(a),
       "dAUC_mean": a.mean(), "dAUC_lo": np.percentile(a, 2.5), "dAUC_hi": np.percentile(a, 97.5),
       "dAUC_frac_positive": float((a > 0).mean()),
       "dLogLoss_mean": l.mean(), "dLogLoss_lo": np.percentile(l, 2.5), "dLogLoss_hi": np.percentile(l, 97.5),
       "dLogLoss_frac_positive": float((l > 0).mean())}
pd.DataFrame([out]).to_csv(RESULTS / f"refit_bootstrap_{TRACER}.csv", index=False)
print("done", {k: (round(v, 4) if isinstance(v, float) else v) for k, v in out.items()})
