"""
13_survival.py - v3 secondary analysis (design/ANALYSIS_PLAN.md 5.5): time-to-event.

Keeps participants whose 24-month outcome could not be resolved, using their partial follow-up.
Administrative censoring at 730 days; the horizon is NOT extended.

Model : ridge-penalized Cox (scikit-survival CoxPHSurvivalAnalysis) on standardized predictors,
        penalty chosen by 3-fold inner CV (Harrell's C, the estimator's own score), outer stratified
        5-fold CV x 5 repeats. Out-of-fold linear predictors are averaged over repeats.
Metrics: Uno's C truncated at tau, and the cumulative/dynamic AUC at tau, tau = 729 days (just
        inside the 730-day administrative censoring time, as the estimators require).
Uncertainty: paired bootstrap over subjects, risk scores fixed.

Usage : python3 13_survival.py amy|fdg
"""
import sys, warnings
from pathlib import Path
import numpy as np, pandas as pd
sys.path.insert(0, str(Path(__file__).parent))
from pmv_common import RESULTS, DERIVED
from pmv_v3 import CFG
from sklearn.pipeline import Pipeline
from sklearn.preprocessing import StandardScaler
from sklearn.model_selection import StratifiedKFold, GridSearchCV, KFold
from sksurv.linear_model import CoxPHSurvivalAnalysis
from sksurv.util import Surv
from sksurv.metrics import concordance_index_ipcw, cumulative_dynamic_auc
warnings.filterwarnings("ignore")

TRACER = sys.argv[1]; assert TRACER in ("amy", "fdg")
PET = CFG["pet_variable"][TRACER]; SC = CFG["survival"]
TAU = SC["horizon_days"] - 1
df = pd.read_csv(DERIVED / f"adni_survival_{CFG['samples'][TRACER]}.csv")
assert df.time_days.max() <= SC["horizon_days"] and (df.time_days > 0).all()
ys = Surv.from_arrays(event=df.event.astype(bool).to_numpy(), time=df.time_days.to_numpy(float))
ev = df.event.to_numpy(int)
# The IPCW estimators need a censoring survival function that stays above zero over the test times.
# Everyone still event-free at 730 days is administratively censored at exactly 730, which drives the
# Kaplan-Meier censoring curve to zero there. For the censoring-distribution ("train") argument only,
# administrative censoring is placed half a day later (730.5); test times are unchanged and tau is
# 729, so no comparison uses the shifted value.
t_cens = df.time_days.to_numpy(float).copy()
t_cens[(ev == 0) & (t_cens >= SC["horizon_days"])] = SC["horizon_days"] + 0.5
ys_cens = Surv.from_arrays(event=df.event.astype(bool).to_numpy(), time=t_cens)
print(f"{TRACER}: n={len(df)}  events={ev.sum()}  censored before {SC['horizon_days']} d: "
      f"{int(((ev == 0) & (df.time_days < SC['horizon_days'])).sum())}")

def cox():
    return GridSearchCV(Pipeline([("sc", StandardScaler()), ("cox", CoxPHSurvivalAnalysis())]),
                        {"cox__alpha": SC["alpha_grid"]}, cv=KFold(3, shuffle=True, random_state=0), n_jobs=1)

def oof_risk(cols):
    X = df[cols].to_numpy(float); out = np.zeros((SC["repeats"], len(df)))
    for r in range(SC["repeats"]):
        for tr, te in StratifiedKFold(5, shuffle=True, random_state=r).split(X, ev):
            m = cox().fit(X[tr], ys[tr]); out[r, te] = m.predict(X[te])
    return out.mean(axis=0)

def score(idx, risk):
    yy = ys[idx]
    c = concordance_index_ipcw(ys_cens, yy, risk[idx], tau=TAU)[0]
    a = cumulative_dynamic_auc(ys_cens, yy, risk[idx], times=[TAU])[0][0]
    return c, a

risk = {}
for comp in ("research", "clinic"):
    cols = CFG["comparators"][comp]
    assert df[cols + [PET]].notna().all().all()
    risk[comp] = oof_risk(cols); risk[comp + " + PET"] = oof_risk(cols + [PET])

full = np.arange(len(df)); perf = []
for k, r in risk.items():
    c, a = score(full, r)
    perf.append({"tracer": TRACER, "model": k, "n": len(df), "events": int(ev.sum()), "uno_C": c, "AUC_730": a})
    print(f"  {k:18s} Uno C {c:.3f}  AUC(730 d) {a:.3f}")

B = 1000; rng = np.random.default_rng(500 + (TRACER == "fdg"))
draws = {comp: [] for comp in ("research", "clinic")}
for b in range(B):
    k = rng.integers(0, len(df), len(df))
    if ev[k].sum() < 5:
        continue
    for comp in draws:
        try:
            c0, a0 = score(k, risk[comp]); c1, a1 = score(k, risk[comp + " + PET"])
            draws[comp].append((c1 - c0, a1 - a0))
        except ValueError:
            pass
con = []
for comp in draws:
    d = np.array(draws[comp])
    c0, a0 = score(full, risk[comp]); c1, a1 = score(full, risk[comp + " + PET"])
    con.append({"tracer": TRACER, "comparator": comp, "n": len(df), "events": int(ev.sum()),
                "d_unoC": c1 - c0, "unoC_lo": np.percentile(d[:, 0], 2.5), "unoC_hi": np.percentile(d[:, 0], 97.5),
                "d_AUC730": a1 - a0, "AUC730_lo": np.percentile(d[:, 1], 2.5), "AUC730_hi": np.percentile(d[:, 1], 97.5),
                "B": len(d)})
    print(f"  PET | {comp:8s}: dUnoC {c1-c0:+.4f} [{con[-1]['unoC_lo']:+.4f},{con[-1]['unoC_hi']:+.4f}]  "
          f"dAUC730 {a1-a0:+.4f} [{con[-1]['AUC730_lo']:+.4f},{con[-1]['AUC730_hi']:+.4f}]")

pd.DataFrame(perf).to_csv(RESULTS / f"survival_performance_{TRACER}.csv", index=False)
pd.DataFrame(con).to_csv(RESULTS / f"survival_contrasts_{TRACER}.csv", index=False)
print("saved")
