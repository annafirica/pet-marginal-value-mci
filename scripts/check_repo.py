"""
check_repo.py - end-of-task checks: (1) headline numbers quoted in the docs match results/*.csv,
(2) no subject-level columns or files in committed locations, (3) figures exist and are non-trivial.
Exit code 1 on any failure.
"""
import re, sys
from pathlib import Path
import pandas as pd
ROOT = Path(__file__).resolve().parents[1]; R = ROOT / "results"
docs = (ROOT / "README.md").read_text() + (ROOT / "writeup" / "FINDINGS.md").read_text()
fails = []
def check(name, ok, detail=""):
    print(("PASS " if ok else "FAIL ") + name + (f"  {detail}" if detail and not ok else ""))
    if not ok: fails.append(name)
def quoted(x, nd=3, sign=True):
    s = f"{x:+.{nd}f}" if sign else f"{x:.{nd}f}"
    return s.replace("-", "−")

# 1. every ladder cell in the FINDINGS tables equals the CSV
for t, label in (("fdg", "FDG"), ("amy", "Amyloid")):
    c = pd.read_csv(R / f"ladder_contrasts_{t}.csv")
    for _, r in c.iterrows():
        cell = f"{quoted(r.d_auc)} ({quoted(r.auc_lo)}, {quoted(r.auc_hi)})"
        cell = cell.replace("−0.000", "−0.000")
        check(f"{label} {r.rung} dAUC cell in docs", cell in docs or cell.replace("+0.000", "+0.000") in docs, cell)
        cell2 = f"{quoted(r.d_logloss)} ({quoted(r.logloss_lo)}, {quoted(r.logloss_hi)})"
        check(f"{label} {r.rung} dLogLoss cell in docs", cell2 in docs, cell2)
# 2. sample sizes
for t, n, e in (("fdg", 762, 131), ("amy", 599, 90)):
    c = pd.read_csv(R / f"ladder_contrasts_{t}.csv")
    check(f"{t} n/events = {n}/{e}", set(c.n) == {n} and set(c.events) == {e})
# 3. calibration slopes quoted (1.05 / 1.06 after, 1.24-1.59 before)
for t in ("fdg", "amy"):
    tu = pd.read_csv(R / f"ladder_tuning_comparison_{t}.csv")
    for _, r in tu.iterrows():
        check(f"{t} {r.model} {r.tuned_on[:3]} slope {r.cal_slope:.2f} in docs", f"{r.cal_slope:.2f}" in docs, f"{r.cal_slope:.2f}")
# 4. decision curve summaries
for t, k, m in (("fdg", 10, 0.0051), ("amy", 9, 0.0014)):
    d = pd.read_csv(R / f"ladder_decision_curve_{t}.csv"); d = d[(d.threshold >= .1 - 1e-9) & (d.threshold <= .4 + 1e-9)]
    check(f"{t} DC {k}/13, mean {m}", int((d.NB_diff > 0).sum()) == k and len(d) == 13 and abs(d.NB_diff.mean() - m) < 6e-5)
# 5. threshold table counts
for t, rows in (("fdg", {0.1: (-17, 3), 0.2: (0, 7), 0.3: (8, 1), 0.4: (12, 6)}), ("amy", {0.1: (-7, 4), 0.2: (-7, -1), 0.3: (14, 6), 0.4: (-1, -4)})):
    th = pd.read_csv(R / f"ladder_thresholds_{t}.csv").set_index("threshold")
    for k, (a, b) in rows.items():
        check(f"{t} threshold {k} extra flagged/TP", (th.loc[k, "extra_flagged"], th.loc[k, "extra_true_positives"]) == (a, b))
# 6. disclosure sensitivity
d = pd.read_csv(R / "ladder_disclosure_sensitivity_amy.csv").iloc[0]
check("amy disclosure n=578, dAUC +0.012", int(d.n) == 578 and f"{d.d_auc:+.3f}" == "+0.012")
# 7. no subject-level data in results/ or docs
bad = {"RID", "PTID", "subject", "Subject", "OASISID", "ID", "IMAGEUID"}
for f in R.glob("*.csv"):
    cols = set(pd.read_csv(f, nrows=0).columns)
    check(f"no subject id column in {f.name}", not (cols & bad), str(cols & bad))
    if len(pd.read_csv(f)) > 5000: check(f"{f.name} small", False, "suspiciously many rows")
check("no derived/ or data/ tracked-looking files in results", not any(p.suffix in (".npz", ".parquet") for p in R.rglob("*")))
gi = (ROOT / ".gitignore").read_text()
check("gitignore covers data/ and derived/", "data/" in gi and "derived/" in gi)
# 8. wording
for w in ("cost-effective", "pre-registered", "externally validated", "Almost none", "most papers"):
    hits = [m for m in re.finditer(re.escape(w), docs)]
    allowed = w in ("cost-effective", "pre-registered")  # only inside the explicit "we dropped this" sentences
    ok = (not hits) or allowed and all("not" in docs[max(0, m.start()-160):m.end()+160].lower() or "drops" in docs[max(0, m.start()-160):m.end()+160].lower() or "never" in docs[max(0,m.start()-160):m.end()+160].lower() for m in hits)
    check(f'wording: "{w}"', ok)
# 8b. refit bootstrap numbers quoted in FINDINGS
for t in ("fdg", "amy"):
    r = pd.read_csv(R / f"refit_bootstrap_{t}.csv").iloc[0]
    cell = f"{quoted(r.dAUC_mean)} ({quoted(r.dAUC_lo)}, {quoted(r.dAUC_hi)})"
    check(f"{t} refit dAUC cell in docs", cell in docs, cell)
    check(f"{t} refit frac positive in docs", f"{r.dAUC_frac_positive:.1%}" in docs)
# 10. v3 numbers quoted in the write-up
import numpy as np
S = pd.read_csv(R / "decision_strategies.csv")
def nb(t, c, st, thr=0.2, band="primary"):
    return S[(S.tracer == t) & (S.comparator == c) & (S.strategy == st) & (S.threshold == thr) & (S.band == band)].iloc[0]
def one(x): return f"{x:+.1f}".replace("-", "−")
for t, c, st in [("fdg", "research", "S2 Targeted PET"), ("fdg", "clinic", "S1 Universal PET"),
                 ("fdg", "clinic", "S2 Targeted PET"), ("amy", "research", "S2 Targeted PET"),
                 ("amy", "clinic", "S2 Targeted PET")]:
    r = nb(t, c, st); cell = f"{one(r.dNB_per_1000)} ({one(r.dNB_lo)} to {one(r.dNB_hi)})"
    check(f"v3 {t} {c} {st} dNB in docs", cell in docs, cell)
for t, c in [("amy", "research"), ("amy", "clinic"), ("fdg", "research"), ("fdg", "clinic")]:
    for thr in (0.1, 0.2, 0.3, 0.4):
        r = nb(t, c, "S2 Targeted PET", thr); cell = f"{one(r.dNB_per_1000)} ({one(r.dNB_lo)}, {one(r.dNB_hi)})"
        check(f"v3 threshold table {t} {c} {thr}", cell in docs, cell)
for t, c in [("fdg", "research"), ("fdg", "clinic")]:
    r = nb(t, c, "S2 Targeted PET")
    for v in (r.breakeven_lo, r.breakeven_hi):
        check(f"v3 breakeven bound {t} {c} {v:,.0f} quoted (to $100)", f"${round(v, -2):,.0f}" in docs, f"${round(v, -2):,.0f}")
A = pd.read_csv(R / "decision_acceptability.csv")
for t, c, st, v, q in [("fdg", "research", "S2 Targeted PET", 100000, "91%"), ("fdg", "clinic", "S2 Targeted PET", 100000, "89%"),
                       ("amy", "research", "S2 Targeted PET", 1000000, "50%"), ("amy", "clinic", "S2 Targeted PET", 1000000, "85%")]:
    x = A[(A.tracer == t) & (A.comparator == c) & (A.strategy == st) & (A.value_per_net_TP == v)].P_INMB_pos.iloc[0]
    check(f"v3 acceptability {t} {c} at {v}: {q}", f"{100*x:.0f}%" == q, f"{100*x:.1f}%")
for t in ("amy", "fdg"):
    cc = pd.read_csv(R / f"clinic_contrasts_{t}.csv").set_index("comparator").loc["research minus clinic (no PET)"]
    check(f"v3 research-over-clinic {t}", f"{quoted(cc.d_auc)} ({quoted(cc.auc_lo)} to {quoted(cc.auc_hi)})" in docs)
    sa = pd.read_csv(R / f"adni_survival_attrition_pet_{t}.csv")
    check(f"v3 survival n {t}", f"| {int(sa.subjects.iloc[1]):,} |".replace(",", "") in docs.replace(",", ""))
    pdsc = pd.read_csv(R / f"plasma_descriptive_{t}.csv").iloc[0]
    check(f"v3 plasma n/events {t}", int(pdsc.n) == 100 and int(pdsc.events) == {"amy": 15, "fdg": 14}[t])
check("v3 Spearman 0.68", f"{pd.read_csv(R / 'plasma_descriptive_amy.csv').spearman_logpT217_PET.iloc[0]:.2f}" == "0.68")
for t in ("amy", "fdg"):
    if (R / f"refit_decision_{t}.csv").exists():
        for _, r in pd.read_csv(R / f"refit_decision_{t}.csv").iterrows():
            cell = f"{one(r.dNB_lo)} to {one(r.dNB_hi)}"
            check(f"v3 refit {t} {r.comparator} {r.strategy} in docs", cell in docs, cell)
readme = (ROOT / "README.md").read_text()
for t, c, lab in [("fdg", "research", "**FDG PET**, research"), ("fdg", "clinic", "**FDG PET**, brief clinic"),
                  ("amy", "research", "**Amyloid PET**, research"), ("amy", "clinic", "**Amyloid PET**, brief clinic")]:
    row = [l for l in readme.splitlines() if l.startswith(f"| {lab}")]
    r = nb(t, c, "S2 Targeted PET"); q = pd.read_csv(R / f"refit_decision_{t}.csv").query("comparator == @c and strategy == 'S2 Targeted PET'").iloc[0]
    ok = len(row) == 1 and f"{one(r.dNB_per_1000)} ({one(r.dNB_lo)} to {one(r.dNB_hi)})" in row[0] \
         and f"{one(q.dNB_lo)} to {one(q.dNB_hi)}" in row[0] and f"| {r.scans_per_1000:.0f} |" in row[0]
    check(f"README results row {t} {c}", ok, row[0] if row else "row missing")
# the plan as written still matches its recorded hash
import hashlib
h = hashlib.sha256((ROOT / "design" / "ANALYSIS_PLAN.as_written.md").read_bytes()).hexdigest()
check("plan as written matches recorded hash", h in (ROOT / "design" / "PLAN_HASHES.txt").read_text())
for f in ("analysis.yaml", "costs.yaml"):
    h = hashlib.sha256((ROOT / "config" / f).read_bytes()).hexdigest()
    check(f"config/{f} unchanged since plan", h in (ROOT / "design" / "PLAN_HASHES.txt").read_text())
# cost inputs: arithmetic of the per-scan totals
import yaml
C = yaml.safe_load((ROOT / "config" / "costs.yaml").read_text())
comp = C["components"]
check("cost: amyloid base = 78814 + A9586", abs(C["per_scan"]["amy"]["base"] - comp["cpt_78814_pet_ct_limited_area"]["amount"] - comp["hcpcs_A9586_florbetapir"]["amount"]) < 0.005)
check("cost: amyloid low = 78814 + Q9983", abs(C["per_scan"]["amy"]["low"] - comp["cpt_78814_pet_ct_limited_area"]["amount"] - comp["hcpcs_Q9983_florbetaben"]["amount"]) < 0.005)
check("cost: amyloid high = 78814 + Q9982", abs(C["per_scan"]["amy"]["high"] - comp["cpt_78814_pet_ct_limited_area"]["amount"] - comp["hcpcs_Q9982_flutemetamol"]["amount"]) < 0.005)
check("cost: FDG = 78608", C["per_scan"]["fdg"]["base"] == comp["cpt_78608_brain_pet_metabolic"]["amount"])
# no subject-level column in results/tables either
for f in (R / "tables").glob("*.csv"):
    check(f"no id column in tables/{f.name}", not (set(pd.read_csv(f, nrows=0).columns) & {"RID", "PTID"}))

# 9. figures
for f in ("fig1_increment_by_rung", "fig2_auc_ladder", "fig3_calibration", "fig4_decision_curve", "fig5_cohort_flow",
          "fig6_increment_two_comparators", "fig7_decision_strategies", "fig8_acceptability",
          "fig9_threshold_sensitivity", "fig10_calibration_clinic", "fig11_binary_vs_survival"):
    p = ROOT / "figures" / f"{f}.png"; check(f"{f}.png exists", p.exists() and p.stat().st_size > 20000)
print(f"\n{len(fails)} failure(s)"); sys.exit(1 if fails else 0)
