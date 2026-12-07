"""
17_tables.py - publication tables (Markdown + CSV) in results/tables/.

Table 1 is computed from the subject-level analysis datasets but writes only group summaries
(counts, means, SDs, medians, percentages); no row can be traced to a participant. Every other
table is assembled from aggregate CSVs in results/.
"""
import sys
from pathlib import Path
import numpy as np, pandas as pd
sys.path.insert(0, str(Path(__file__).parent))
from pmv_common import RESULTS, DERIVED
from pmv_v3 import CFG, COSTS

OUT = RESULTS / "tables"; OUT.mkdir(exist_ok=True)
T0 = CFG["decision"]["primary_threshold"]
NAME = {"amy": "Amyloid PET", "fdg": "FDG PET"}; CN = {"research": "Research", "clinic": "Brief clinic"}

def f(x, d=3, sign=True):
    if pd.isna(x): return "–"
    s = f"{x:+.{d}f}" if sign else f"{x:.{d}f}"
    return s.replace("-", "−")
def ci(m, lo, hi, d=3, sign=True):
    return f"{f(m, d, sign)} ({f(lo, d, sign)} to {f(hi, d, sign)})"
def money(x):
    return "–" if pd.isna(x) else f"${x:,.0f}"
def write(df, name, title, note=""):
    df.to_csv(OUT / f"{name}.csv", index=False)
    md = f"### {title}\n\n" + df.to_markdown(index=False) + (f"\n\n{note}\n" if note else "\n")
    (OUT / f"{name}.md").write_text(md); print("wrote", name)
    return md

parts = []
# Table 1: baseline characteristics
rows = []
for t in ("amy", "fdg"):
    d = pd.read_csv(DERIVED / f"adni_analysis_dataset_{CFG['samples'][t]}.csv")
    pet = CFG["pet_variable"][t]
    for g, lab in ((d, "All"), (d[d.converted == 1], "Progressed"), (d[d.converted == 0], "Did not progress")):
        ms = lambda c, k=1: f"{g[c].mean():.{k}f} ({g[c].std():.{k}f})"
        md = lambda c, k=1: f"{g[c].median():.{k}f} [{g[c].quantile(.25):.{k}f}–{g[c].quantile(.75):.{k}f}]"
        rows.append({"Sample": NAME[t], "Group": lab, "n": len(g),
                     "Age, y": ms("age"), "Female, %": f"{100*g.female.mean():.0f}",
                     "Education, y": ms("PTEDUCAT"), "MMSE": ms("MMSCORE"), "FAQ": md("FAQTOTAL", 0),
                     "CDR-SB": md("CDRSB"), "ADAS-Cog 13": ms("ADAS13"),
                     "PET": (f"Centiloid {md(pet, 0)}" if t == "amy" else f"SUVR {ms(pet, 2)}"),
                     "APOE ε4 carrier, % (of known)": f"{100*(g.APOE4.dropna() > 0).mean():.0f}"})
parts.append(write(pd.DataFrame(rows), "table1_baseline", "Table 1. Baseline characteristics",
    "Mean (SD) or median [IQR]. Progressed = dementia diagnosis within 730 days of the prediction origin."))

# Table 2: discrimination and calibration
rows = []
for t in ("amy", "fdg"):
    lp = pd.read_csv(RESULTS / f"ladder_performance_{t}.csv").set_index("model")
    cp = pd.read_csv(RESULTS / f"clinic_performance_{t}.csv").set_index("model")
    lc = pd.read_csv(RESULTS / f"ladder_contrasts_{t}.csv").iloc[-1]
    cc = pd.read_csv(RESULTS / f"clinic_contrasts_{t}.csv").query("comparator == 'clinic'").iloc[0]
    for comp, perf, k0, k1, c in (("research", lp, "L5 + MRI", "L5 + MRI + PET", lc), ("clinic", cp, "clinic", "clinic + PET", cc)):
        rows.append({"Tracer": NAME[t], "Comparator": CN[comp], "n / events": f"{int(c.n)} / {int(c.events)}",
                     "AUC without": f"{perf.loc[k0,'AUC']:.3f}", "AUC with": f"{perf.loc[k1,'AUC']:.3f}",
                     "ΔAUC (95% CI)": ci(c.d_auc, c.auc_lo, c.auc_hi),
                     "Δlog-loss (95% CI)": ci(c.d_logloss, c.logloss_lo, c.logloss_hi, 4),
                     "ΔBrier (95% CI)": ci(c.d_brier, c.brier_lo, c.brier_hi, 4),
                     "LR test p": ("<0.001" if c.lr_p < 0.001 else f"{c.lr_p:.3f}"),
                     "Cal. slope without / with": f"{perf.loc[k0,'cal_slope']:.2f} / {perf.loc[k1,'cal_slope']:.2f}",
                     "Cal. intercept without / with": f"{perf.loc[k0,'cal_intercept']:+.2f} / {perf.loc[k1,'cal_intercept']:+.2f}".replace("-", "−")})
parts.append(write(pd.DataFrame(rows), "table2_discrimination",
    "Table 2. PET increment in discrimination, probabilistic accuracy and calibration",
    "Positive Δ = PET better. Paired bootstrap over subjects (B = 2,000) with out-of-fold predictions held fixed. "
    "LR test: in-sample association of the PET term, not a prediction claim."))

# Table 3: decision analysis, primary
s = pd.read_csv(RESULTS / "decision_strategies.csv")
p = s[(s.threshold == T0) & (s.band == "primary")]
rf = {t: pd.read_csv(RESULTS / f"refit_decision_{t}.csv") for t in ("amy", "fdg")
      if (RESULTS / f"refit_decision_{t}.csv").exists()}
rows = []
for _, r in p.iterrows():
    row = {"Tracer": NAME[r.tracer], "Comparator": CN[r.comparator], "Strategy": r.strategy,
           "Scans / 1,000": f"{r.scans_per_1000:,.0f}", "Sensitivity": f"{r.sensitivity:.2f}",
           "Specificity": f"{r.specificity:.2f}", "Net benefit": f"{r.NB:.4f}"}
    if r.strategy == "S0 No PET":
        row.update({"Δ net TP / 1,000 (95% CI)": "reference", "Refit 95% interval": "", "Break-even value per net TP": ""})
    else:
        row["Δ net TP / 1,000 (95% CI)"] = ci(r.dNB_per_1000, r.dNB_lo, r.dNB_hi, 1)
        if r.tracer in rf:
            q = rf[r.tracer].query("comparator == @r.comparator and strategy == @r.strategy").iloc[0]
            row["Refit 95% interval"] = f"{f(q.dNB_lo, 1)} to {f(q.dNB_hi, 1)}"
        else:
            row["Refit 95% interval"] = "pending"
        if pd.isna(r.breakeven_V):
            row["Break-even value per net TP"] = "never (no gain)"
        elif pd.isna(r.breakeven_lo):
            row["Break-even value per net TP"] = f"{money(r.breakeven_V)} (not bounded)"
        else:
            row["Break-even value per net TP"] = f"{money(r.breakeven_V)} ({money(r.breakeven_lo)} to {money(r.breakeven_hi)})"
    rows.append(row)
parts.append(write(pd.DataFrame(rows), "table3_decision",
    f"Table 3. No, universal and targeted PET at a {T0:.0%} risk threshold",
    f"Targeted = scan only if comparator-model risk is in [{T0*CFG['decision']['band_rule'][0]:.0%}, "
    f"{T0*CFG['decision']['band_rule'][1]:.0%}]. Net TP = net true positives (true positives minus false positives "
    f"weighted by t/(1−t)). Costs per scan: amyloid {money(COSTS['per_scan']['amy']['base'])}, FDG "
    f"{money(COSTS['per_scan']['fdg']['base'])} (CY2026 Medicare outpatient). 'Not bounded' = the net-benefit "
    "interval includes zero, so the break-even value has no finite upper limit. Refit interval: bootstrap that "
    "re-tunes and refits the models in each resample (B = 200, added after results; see deviations)."))

# Table 4: break-even across cost scenarios
c = pd.read_csv(RESULTS / "decision_breakeven_costs.csv")
c["value"] = [("never" if pd.isna(v) else money(v) + ("" if pd.notna(lo) else " (nb)")) for v, lo in zip(c.breakeven_V, c.breakeven_lo)]
c["key"] = c.tracer.map(NAME) + ", " + c.comparator.map(CN) + ", " + c.strategy.str.replace(r"S\d ", "", regex=True)
w = c.pivot_table(index="key", columns="cost_scenario", values="value", aggfunc="first").reset_index()
w = w[["key"] + [k for k in ("low", "base", "high", "illustrative x1.5", "illustrative x2.0") if k in w]]
parts.append(write(w.rename(columns={"key": "Tracer, comparator, strategy"}), "table4_breakeven_costs",
    f"Table 4. Break-even value per net true positive across cost scenarios ({T0:.0%} threshold)",
    "low/base/high = sourced CY2026 Medicare outpatient prices (amyloid: florbetaben / florbetapir / flutemetamol; FDG has one "
    "price). ×1.5 and ×2 are illustrative and unsourced. (nb) = not bounded."))

# Table 5: time-to-event
rows = []
for t in ("amy", "fdg"):
    sv = pd.read_csv(RESULTS / f"survival_contrasts_{t}.csv"); sp = pd.read_csv(RESULTS / f"survival_performance_{t}.csv").set_index("model")
    for _, r in sv.iterrows():
        rows.append({"Tracer": NAME[t], "Comparator": CN[r.comparator], "n / events": f"{int(r.n)} / {int(r.events)}",
                     "Uno's C without / with": f"{sp.loc[r.comparator,'uno_C']:.3f} / {sp.loc[r.comparator + ' + PET','uno_C']:.3f}",
                     "ΔUno's C (95% CI)": ci(r.d_unoC, r.unoC_lo, r.unoC_hi),
                     "ΔAUC at 730 d (95% CI)": ci(r.d_AUC730, r.AUC730_lo, r.AUC730_hi)})
parts.append(write(pd.DataFrame(rows), "table5_survival", "Table 5. Time-to-event analysis (secondary)",
    "Includes participants with partial follow-up who are excluded from the binary analysis; events are unchanged. "
    "Ridge Cox, 5-fold CV × 5 repeats; bootstrap B = 1,000 with risk scores fixed."))

# Table 6: plasma (exploratory)
rows = []
for t in ("amy", "fdg"):
    pc = pd.read_csv(RESULTS / f"plasma_contrasts_{t}.csv")
    for _, r in pc.iterrows():
        rows.append({"Tracer sample": NAME[t], "Contrast": r.contrast, "Subset": r.subset,
                     "n / events": f"{int(r.n)} / {int(r.events)}", "ΔAUC (95% CI)": ci(r.d_auc, r.auc_lo, r.auc_hi),
                     "Status": r.status})
parts.append(write(pd.DataFrame(rows), "table6_plasma", "Table 6. Plasma p-tau217 versus PET (exploratory)",
    "Fewer than 40 events in each subsample: by the rule fixed in the plan, these are descriptive only and support no "
    "directional conclusion."))

(OUT / "ALL_TABLES.md").write_text("\n\n".join(parts))
print("wrote ALL_TABLES.md")
