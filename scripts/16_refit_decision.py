"""
16_refit_decision.py - refitting bootstrap for the headline v3 decision contrasts.

Added after the v3 results were seen (logged as a deviation in design/ANALYSIS_PLAN.md section 8).
It is expected to widen intervals rather than narrow them: the fixed-prediction bootstrap in
12_decision_cost.py ignores the variability of re-tuning and refitting the models, which in v2
widened the AUC intervals by roughly a third to a half.

Each resample: draw subjects with replacement; 5-fold CV grouped by original subject (a duplicated
subject never straddles train and test, in the outer folds or in the inner tuning folds); tune on log-loss; fit comparator and comparator + PET for
BOTH comparators; compute net benefit of no / universal / targeted PET at the primary threshold and
band on the resample. One CV repeat per resample.

Usage: python3 16_refit_decision.py amy|fdg [B]
Output: results/refit_decision_{tracer}.csv (summary) and derived/refit_decision_draws_{tracer}.csv
"""
import sys
from pathlib import Path
import numpy as np, pandas as pd
sys.path.insert(0, str(Path(__file__).parent))
from pmv_common import RESULTS, DERIVED, tuned_grouped
from pmv_v3 import CFG, COSTS, classify, strategy_stats
from sklearn.model_selection import StratifiedGroupKFold

TRACER = sys.argv[1]; B = int(sys.argv[2]) if len(sys.argv) > 2 else 200
PET = CFG["pet_variable"][TRACER]; D = CFG["decision"]; T0 = D["primary_threshold"]
df = pd.read_csv(DERIVED / f"adni_analysis_dataset_{CFG['samples'][TRACER]}.csv")
y_all = df.converted.to_numpy(int); n = len(df)
X = {c: (df[CFG["comparators"][c]].to_numpy(float), df[CFG["comparators"][c] + [PET]].to_numpy(float))
     for c in ("research", "clinic")}
rng = np.random.default_rng(2027 + (TRACER == "fdg"))
cost = COSTS["per_scan"][TRACER]["base"]
print(f"{TRACER}: n={n} events={y_all.sum()} B={B}", flush=True)

def oof(Xm, y, groups, seed):
    p = np.zeros(len(y))
    for tr, te in StratifiedGroupKFold(5, shuffle=True, random_state=seed).split(Xm, y, groups):
        m = tuned_grouped(seed, CFG["scoring"]); m.fit(Xm[tr], y[tr], groups=groups[tr]); p[te] = m.predict_proba(Xm[te])[:, 1]
    return p

draws = []
for b in range(B):
    idx = rng.integers(0, n, n); y = y_all[idx]
    if y.sum() < 10:
        continue
    for comp, (X0, X1) in X.items():
        p0 = oof(X0[idx], y, idx, b); p1 = oof(X1[idx], y, idx, b)
        st = {k: strategy_stats(y, *v, T0) for k, v in classify(p0, p1, T0, D["band_rule"]).items()}
        nb0 = st["S0 No PET"]["NB"]
        for k in ("S1 Universal PET", "S2 Targeted PET"):
            draws.append({"b": b, "comparator": comp, "strategy": k, "dNB": st[k]["NB"] - nb0,
                          "scan_rate": st[k]["scan_rate"]})
    if (b + 1) % 25 == 0:
        pd.DataFrame(draws).to_csv(DERIVED / f"refit_decision_draws_{TRACER}.csv", index=False)
        print(f"  {b+1}/{B}", flush=True)

d = pd.DataFrame(draws); d.to_csv(DERIVED / f"refit_decision_draws_{TRACER}.csv", index=False)
out = []
for (comp, k), g in d.groupby(["comparator", "strategy"]):
    out.append({"tracer": TRACER, "comparator": comp, "strategy": k, "threshold": T0, "B": len(g),
                "dNB_mean_per_1000": 1000 * g.dNB.mean(), "dNB_lo": 1000 * np.percentile(g.dNB, 2.5),
                "dNB_hi": 1000 * np.percentile(g.dNB, 97.5), "frac_dNB_pos": float((g.dNB > 0).mean()),
                "scans_per_1000_mean": 1000 * g.scan_rate.mean()})
pd.DataFrame(out).to_csv(RESULTS / f"refit_decision_{TRACER}.csv", index=False)
print(pd.DataFrame(out).round(3).to_string(index=False))
