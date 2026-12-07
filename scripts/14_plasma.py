"""
14_plasma.py - v3 EXPLORATORY analysis (design/ANALYSIS_PLAN.md 5.6): plasma p-tau217 vs PET.

Subsample: analysis-set participants with plasma p-tau217 (Fujirebio Lumipulse, pT217_F, pg/mL)
drawn within +/-365 days of the index visit and no later than t0, so t0 and the outcome are
unchanged. log(pT217_F) is the predictor. Comparator: the clinic comparator.

If the subsample has fewer than config plasma.min_events_for_inference events, the output is
labeled descriptive-only and no directional statement is made in the write-up.

Usage: python3 14_plasma.py amy|fdg
"""
import sys
from pathlib import Path
import numpy as np, pandas as pd
sys.path.insert(0, str(Path(__file__).parent))
from pmv_common import RESULTS, DERIVED, run_cv, metrics, paired_bootstrap_multi, lr_test
from pmv_v3 import CFG
from sklearn.metrics import roc_auc_score

TRACER = sys.argv[1]; assert TRACER in ("amy", "fdg")
PET = CFG["pet_variable"][TRACER]; PL = CFG["plasma"]
df = pd.read_csv(DERIVED / f"adni_analysis_dataset_{CFG['samples'][TRACER]}.csv")
ok = df.pT217_F.notna() & (pd.to_datetime(df.date_plasma) <= pd.to_datetime(df.t0))
d = df[ok].reset_index(drop=True).copy()
d["log_pT217"] = np.log(d.pT217_F)
y = d.converted.to_numpy(int)
status = "inferential" if y.sum() >= PL["min_events_for_inference"] else "descriptive only (events below threshold)"
print(f"{TRACER}: plasma subsample n={len(d)}  events={y.sum()}  -> {status}")

CL = CFG["comparators"]["clinic"]
models = {"clinic": CL, "clinic + plasma": CL + ["log_pT217"], "clinic + PET": CL + [PET],
          "clinic + plasma + PET": CL + ["log_pT217", PET]}
oof, perf = {}, []
for k, cols in models.items():
    aucs, p = run_cv(d[cols].to_numpy(float), y, "ridge", CFG["seed_repeats"], CFG["scoring"])
    oof[k] = p; m = metrics(y, p)
    m.update({"tracer": TRACER, "model": k, "n": len(d), "events": int(y.sum()), "status": status})
    perf.append(m); print(f"  {k:24s} AUC {m['AUC']:.3f}")

pairs = [("PET | clinic + plasma", "clinic + plasma", "clinic + plasma + PET", True),
         ("plasma | clinic", "clinic", "clinic + plasma", True),
         ("PET | clinic", "clinic", "clinic + PET", True),
         ("PET vs plasma (non-nested)", "clinic + plasma", "clinic + PET", False)]
con = []
for i, (lab, a, b, nested) in enumerate(pairs):
    for subset, idx in (("all", None), ("excluding Batch 3 flag", np.where(d.plasma_batch3_flag.to_numpy() == 0)[0])):
        if subset != "all" and d.plasma_batch3_flag.sum() == 0:
            continue
        bt = paired_bootstrap_multi(y, oof[a], oof[b], B=CFG["bootstrap_B"], seed=600 + i, idx=idx)
        row = {"tracer": TRACER, "contrast": lab, "subset": subset, "status": status,
               "n": len(d) if idx is None else len(idx), "events": int(y.sum() if idx is None else y[idx].sum()), **bt}
        if nested and subset == "all":
            row.update(lr_test(d, y, models[a], models[b]))
        con.append(row)
        print(f"  {lab:28s} [{subset}] dAUC {bt['d_auc']:+.3f} [{bt['auc_lo']:+.3f},{bt['auc_hi']:+.3f}]")

desc = {"tracer": TRACER, "n": len(d), "events": int(y.sum()),
        "spearman_logpT217_PET": float(d[["log_pT217", PET]].corr("spearman").iloc[0, 1]),
        "batch3_flagged": int(d.plasma_batch3_flag.sum()), "status": status}
print("  Spearman(log p-tau217, PET) =", round(desc["spearman_logpT217_PET"], 3))
pd.DataFrame(perf).to_csv(RESULTS / f"plasma_performance_{TRACER}.csv", index=False)
pd.DataFrame(con).to_csv(RESULTS / f"plasma_contrasts_{TRACER}.csv", index=False)
pd.DataFrame([desc]).to_csv(RESULTS / f"plasma_descriptive_{TRACER}.csv", index=False)
print("saved")
