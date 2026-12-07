"""
08_ladder.py - the v2 comparator ladder. See "v2 ladder design" in design/ANALYSIS_REGISTER.md for what was fixed in advance.

For one tracer's common sample, fit nested models L0..L5 and L0+PET..L5+PET on identical folds and
report the PET increment at every rung with three estimands (discrimination, proper scoring rules,
association). Inner tuning is on log-loss so the penalty is chosen for probability quality, not
just ranking.

Usage:  python3 08_ladder.py amy      # amyloid ladder, sample from PMV_PET=amy
        python3 08_ladder.py fdg      # FDG ladder,     sample from PMV_PET=fdg
"""
import sys
from pathlib import Path
import numpy as np, pandas as pd
sys.path.insert(0, str(Path(__file__).parent))
from pmv_common import (RESULTS, DERIVED, run_cv, metrics, paired_bootstrap_multi, lr_test,
                        net_benefit, N_REPEATS_RIDGE, MR)
from sklearn.metrics import roc_auc_score

TRACER = sys.argv[1] if len(sys.argv) > 1 else "amy"
assert TRACER in ("amy", "fdg")
PET = "CENTILOIDS" if TRACER == "amy" else "FDG_SUVR"
TAG = f"pet_{TRACER}"
df = pd.read_csv(DERIVED / f"adni_analysis_dataset_{TAG}.csv")
y = df["converted"].to_numpy(int)
print(f"{TRACER} ladder   n={len(df)}  events={y.sum()} ({y.mean()*100:.1f}%)  "
      f"sites={df.site.nunique()}  PET variable: {PET}")

# rungs, fixed in design/ANALYSIS_REGISTER.md
RUNGS = {
    "L0 demographics": ["age", "female", "PTEDUCAT"],
    "L1 + ADAS-Cog 13": ["ADAS13"],
    "L2 + FAQ": ["FAQTOTAL"],
    "L3 + MMSE, Logical Memory II": ["MMSCORE", "LDELTOTAL"],
    "L4 + CDR-SB": ["CDRSB"],
    "L5 + MRI": MR,
}
cum, LADDER = [], {}
for name, add in RUNGS.items():
    cum = cum + add
    LADDER[name] = list(cum)

SCORING = "neg_log_loss"
def fit(name, cols, scoring=SCORING):
    aucs, p = run_cv(df[cols].to_numpy(float), y, "ridge", N_REPEATS_RIDGE, scoring)
    m = metrics(y, p)
    m.update({"model": name, "n_features": len(cols), "n": len(y), "events": int(y.sum()),
              "tuning": scoring, "auc_repeat_sd": float(aucs.std(ddof=1))})
    return p, m

oof, perf = {}, []
for name, cols in LADDER.items():
    for with_pet in (False, True):
        key = name + (" + PET" if with_pet else "")
        oof[key], m = fit(key, cols + ([PET] if with_pet else []))
        perf.append(m)
        print(f"  {key:42s} AUC {m['AUC']:.3f}  Brier {m['Brier']:.4f}  cal slope {m['cal_slope']:.2f}")

# PET increment at every rung
contrasts = []
print(f"\nPET increment at each rung ({TRACER})   [positive = PET better]")
print(f"  {'rung':32s} {'dAUC (95% CI)':26s} {'dLogLoss':10s} {'dBrier':9s} {'LR p':8s}")
for i, (name, cols) in enumerate(LADDER.items()):
    b = paired_bootstrap_multi(y, oof[name], oof[name + " + PET"], seed=10 + i)
    l = lr_test(df, y, cols, cols + [PET])
    row = {"tracer": TRACER, "rung": name, "n": len(y), "events": int(y.sum()),
           "AUC_without": roc_auc_score(y, oof[name]),
           "AUC_with": roc_auc_score(y, oof[name + " + PET"]), **b, **l}
    contrasts.append(row)
    print(f"  {name:32s} {b['d_auc']:+.4f} [{b['auc_lo']:+.4f},{b['auc_hi']:+.4f}]  "
          f"{b['d_logloss']:+.4f}    {b['d_brier']:+.4f}   {l['lr_p']:.4f}")

# order dependence
# ΔMRI given L4 alone, versus ΔMRI given L4 + PET. Same modality, different preceding information.
L4, L5 = list(LADDER)[4], list(LADDER)[5]
order = []
for lab, s, bg, cs, cb, sd in [
    ("MRI | L4", oof[L4], oof[L5], LADDER[L4], LADDER[L5], 50),
    ("MRI | L4 + PET", oof[L4 + " + PET"], oof[L5 + " + PET"], LADDER[L4] + [PET], LADDER[L5] + [PET], 51)]:
    b = paired_bootstrap_multi(y, s, bg, seed=sd); l = lr_test(df, y, cs, cb)
    order.append({"tracer": TRACER, "comparison": lab, **b, **l})
    print(f"\n  increment of {lab:16s} dAUC {b['d_auc']:+.4f} [{b['auc_lo']:+.4f},{b['auc_hi']:+.4f}]  LR p={l['lr_p']:.4f}")

# calibration fix, demonstrated
# v1 tuned on AUC. Refit the two headline models that way on THIS sample so the comparison is
# like for like, and report the calibration slope each tuning rule produces.
tun = []
for key, cols in [(L5, LADDER[L5]), (L5 + " + PET", LADDER[L5] + [PET])]:
    _, m_auc = fit(key, cols, "roc_auc")
    m_ll = [m for m in perf if m["model"] == key][0]
    for m, rule in [(m_auc, "AUC (v1 rule)"), (m_ll, "log-loss (v2 rule)")]:
        tun.append({"tracer": TRACER, "model": key, "tuned_on": rule, "AUC": m["AUC"],
                    "Brier": m["Brier"], "cal_slope": m["cal_slope"], "cal_intercept": m["cal_intercept"]})
tun = pd.DataFrame(tun)
print("\nCalibration by tuning rule:")
print(tun.round(3).to_string(index=False))

# calibration bins, for the figure
bins = []
for key in (L5, L5 + " + PET"):
    p = oof[key]
    q = pd.qcut(p, 8, duplicates="drop")
    g = pd.DataFrame({"p": p, "y": y, "q": q}).groupby("q", observed=True).agg(
        predicted=("p", "mean"), observed=("y", "mean"), n=("y", "size"))
    g["model"] = key; g["tracer"] = TRACER
    bins.append(g.reset_index(drop=True))
bins = pd.concat(bins)

# decision curve and thresholds
th = np.round(np.arange(0.05, 0.505, 0.025), 3)
dc = net_benefit(y, oof[L5], th).rename(columns={"net_benefit": "NB_without"})
dc["NB_with"] = net_benefit(y, oof[L5 + " + PET"], th)["net_benefit"]
dc["NB_diff"] = dc.NB_with - dc.NB_without; dc["tracer"] = TRACER
band = dc[(dc.threshold >= 0.10) & (dc.threshold <= 0.40)]
print(f"\nDecision curve 10-40%: with-PET above without at {int((band.NB_diff > 0).sum())}/{len(band)} "
      f"thresholds, mean dNB {band.NB_diff.mean():+.4f}")

def at_threshold(p, t):
    pos = p >= t
    tp = int(((y == 1) & pos).sum()); fp = int(((y == 0) & pos).sum())
    fn = int(((y == 1) & ~pos).sum()); tn = int(((y == 0) & ~pos).sum())
    return {"sensitivity": tp / max(tp + fn, 1), "specificity": tn / max(tn + fp, 1),
            "PPV": tp / max(tp + fp, 1), "NPV": tn / max(tn + fn, 1), "flagged": int(pos.sum()),
            "TP": tp, "FP": fp, "FN": fn, "TN": tn}
thr = []
for t in (0.10, 0.20, 0.30, 0.40):
    a, b_ = at_threshold(oof[L5], t), at_threshold(oof[L5 + " + PET"], t)
    thr.append({"tracer": TRACER, "threshold": t,
                **{f"{k}_without": v for k, v in a.items()},
                **{f"{k}_with": v for k, v in b_.items()},
                "extra_flagged": b_["flagged"] - a["flagged"],
                "extra_true_positives": b_["TP"] - a["TP"]})
thr = pd.DataFrame(thr)
print("\nThreshold table (L5 without vs with PET):")
print(thr[["threshold", "sensitivity_without", "sensitivity_with", "specificity_without",
           "specificity_with", "PPV_without", "PPV_with", "extra_flagged", "extra_true_positives"]]
      .round(3).to_string(index=False))

# disclosure sensitivity
d = df.get("disclosed_in_window")
if d is not None and d.sum() > 0:
    keep = np.where(d.to_numpy() == 0)[0]
    b = paired_bootstrap_multi(y, oof[L5], oof[L5 + " + PET"], seed=77, idx=keep)
    print(f"\nExcluding {int(d.sum())} with amyloid disclosed before window close "
          f"(n={len(keep)}): dAUC {b['d_auc']:+.4f} [{b['auc_lo']:+.4f},{b['auc_hi']:+.4f}]")
    pd.DataFrame([{"tracer": TRACER, "excluded": int(d.sum()), "n": len(keep), **b}]).to_csv(
        RESULTS / f"ladder_disclosure_sensitivity_{TRACER}.csv", index=False)
else:
    print("\nNo participant had amyloid disclosed before their window closed.")

# write
pd.DataFrame(perf).to_csv(RESULTS / f"ladder_performance_{TRACER}.csv", index=False)
pd.DataFrame(contrasts).to_csv(RESULTS / f"ladder_contrasts_{TRACER}.csv", index=False)
pd.DataFrame(order).to_csv(RESULTS / f"ladder_order_dependence_{TRACER}.csv", index=False)
tun.to_csv(RESULTS / f"ladder_tuning_comparison_{TRACER}.csv", index=False)
bins.to_csv(RESULTS / f"ladder_calibration_bins_{TRACER}.csv", index=False)
dc.to_csv(RESULTS / f"ladder_decision_curve_{TRACER}.csv", index=False)
thr.to_csv(RESULTS / f"ladder_thresholds_{TRACER}.csv", index=False)
np.savez(DERIVED / f"ladder_oof_{TRACER}.npz", y=y, **{k.replace(" ", "_"): v for k, v in oof.items()})
print(f"\nSaved to {RESULTS}")
