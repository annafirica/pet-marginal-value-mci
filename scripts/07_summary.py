"""
07_summary.py - collapse every contrast file into one table.

This is the file to read first: one row per comparison per design variant, with the interval and
its half-width, so a reader can see at a glance that every variant points the same way and how
wide the intervals are.
"""
import sys
from pathlib import Path
import pandas as pd
sys.path.insert(0, str(Path(__file__).parent))
from pmv_common import RESULTS

VARIANTS = {"primary": "Primary (window +/-365 d, origin-anchored)",
            "win180": "S1  window +/-180 d",
            "twovisit": "S4  two-visit event rule",
            "idxanchor": "S6  index-anchored clock"}
rows = []
for tag, label in VARIANTS.items():
    f = RESULTS / f"model_contrasts_{tag}.csv"
    if not f.exists():
        continue
    c = pd.read_csv(f); p = pd.read_csv(RESULTS / f"model_performance_{tag}.csv")
    for _, r in c.iterrows():
        rows.append({"variant": label, "n": int(p.n.iloc[0]), "events": int(p.events.iloc[0]),
                     "contrast": r.contrast, "AUC_smaller": round(r.auc_small, 4),
                     "AUC_larger": round(r.auc_big, 4), "delta_AUC": round(r.delta, 4),
                     "CI_low": round(r.lo, 4), "CI_high": round(r.hi, 4),
                     "CI_halfwidth": round((r.hi - r.lo) / 2, 4),
                     "bootstrap_p": round(r.boot_p, 4),
                     "delong_p": (round(r.delong_p, 4) if pd.notna(r.delong_p) else None)})
for f, label in [("oasis3_contrasts.csv", "OASIS-3 check (+/-365 d)"),
                 ("oasis3_contrasts_w730.csv", "OASIS-3 check (+/-730 d)")]:
    if (RESULTS / f).exists():
        o = pd.read_csv(RESULTS / f)
        perf = pd.read_csv(RESULTS / f.replace("contrasts", "performance"))
        for _, r in o.iterrows():
            m = perf[perf.cohort.str.contains("OASIS", na=False)]
            rows.append({"variant": label, "n": int(m.n.iloc[0]) if len(m) else None,
                         "events": int(m.events.iloc[0]) if len(m) else None,
                         "contrast": r.comparison, "AUC_smaller": None, "AUC_larger": None,
                         "delta_AUC": round(r.delta, 4), "CI_low": round(r.lo, 4),
                         "CI_high": round(r.hi, 4), "CI_halfwidth": round((r.hi - r.lo) / 2, 4),
                         "bootstrap_p": round(r.boot_p, 4), "delong_p": None})
s = pd.DataFrame(rows)
s.to_csv(RESULTS / "SUMMARY_all_contrasts.csv", index=False)
key = s[s.contrast.str.contains("PRIMARY  amyloid|POST-HOC|T-C", na=False)]
print(key.to_string(index=False))
print(f"\nSaved {RESULTS / 'SUMMARY_all_contrasts.csv'}  ({len(s)} rows)")
