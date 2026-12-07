"""
15_figures_v3.py - v3 figures, from aggregate results only (never subject-level data).

Encoding: color = tracer (blue amyloid, orange FDG; the palette validated for v2), marker / line
style = strategy or comparator, always also named in a legend or direct label. Text is ink, never a
series color. Every estimate is drawn with its 95% bootstrap interval.
"""
import sys
from pathlib import Path
import numpy as np, pandas as pd
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import matplotlib.ticker
from matplotlib.lines import Line2D
sys.path.insert(0, str(Path(__file__).parent))
from pmv_common import RESULTS
from pmv_v3 import CFG

FIG = RESULTS.parent / "figures"; FIG.mkdir(exist_ok=True)
SURF, INK, INK2, GRID, GRAY = "#fcfcfb", "#0b0b0b", "#52514e", "#e6e5e1", "#9a9892"
COL = {"amy": "#2a78d6", "fdg": "#eb6834"}
NAME = {"amy": "Amyloid PET", "fdg": "FDG PET"}
CNAME = {"research": "Research work-up", "clinic": "Brief clinic work-up"}
plt.rcParams.update({"figure.facecolor": SURF, "axes.facecolor": SURF, "savefig.facecolor": SURF,
    "text.color": INK, "axes.labelcolor": INK2, "xtick.color": INK2, "ytick.color": INK2,
    "axes.edgecolor": GRID, "font.size": 10.5, "axes.titlesize": 11.5, "axes.titleweight": "bold",
    "axes.spines.top": False, "axes.spines.right": False})
T0 = CFG["decision"]["primary_threshold"]

def tidy(ax, axis="x"):
    ax.grid(axis=axis, color=GRID, lw=0.8); ax.set_axisbelow(True); ax.tick_params(length=0)
    for s in ("left", "bottom"): ax.spines[s].set_color(GRID)

def save(fig, name):
    fig.savefig(FIG / name, dpi=200, bbox_inches="tight"); plt.close(fig); print("built", name)

# fig6: PET increment over each comparator
def fig_increment():
    rows = []
    for t in ("amy", "fdg"):
        r = pd.read_csv(RESULTS / f"ladder_contrasts_{t}.csv").iloc[-1]
        c = pd.read_csv(RESULTS / f"clinic_contrasts_{t}.csv").query("comparator == 'clinic'").iloc[0]
        for comp, x in (("research", r), ("clinic", c)):
            rows.append({"tracer": t, "comp": comp, **{k: x[k] for k in
                         ("d_auc", "auc_lo", "auc_hi", "d_logloss", "logloss_lo", "logloss_hi")}})
    d = pd.DataFrame(rows)
    fig, axes = plt.subplots(1, 2, figsize=(10.6, 3.6), sharey=True)
    ylab = [f"{NAME[t]}\nover {CNAME[c].lower()}" for t in ("amy", "fdg") for c in ("research", "clinic")]
    for ax, (k, title) in zip(axes, (("auc", "Gain in AUC"), ("logloss", "Gain in log-loss"))):
        for i, (_, r) in enumerate(d.iterrows()):
            mk = "o" if r.comp == "research" else "D"
            ax.plot([r[f"{k}_lo"], r[f"{k}_hi"]], [i, i], color=COL[r.tracer], lw=2, solid_capstyle="round")
            ax.plot(r[f"d_{k}"], i, mk, ms=7, color=COL[r.tracer], mec=SURF, mew=1.4)
        ax.axvline(0, color=INK2, lw=1); ax.set_yticks(range(len(d))); ax.set_yticklabels(ylab)
        ax.invert_yaxis(); ax.set_title(title, loc="left"); ax.set_xlabel("PET minus no PET (95% CI)"); tidy(ax)
        ax.xaxis.set_major_locator(matplotlib.ticker.MaxNLocator(6))
    h = [Line2D([0], [0], marker="o", color=INK2, lw=0, label=CNAME["research"]),
         Line2D([0], [0], marker="D", color=INK2, lw=0, label=CNAME["clinic"])]
    fig.legend(handles=h, loc="upper right", ncol=2, frameon=False, bbox_to_anchor=(0.99, 1.04))
    fig.tight_layout(); save(fig, "fig6_increment_two_comparators.png")

# fig7: decision strategies at the primary threshold
def fig_strategies():
    s = pd.read_csv(RESULTS / "decision_strategies.csv")
    s = s[(s.threshold == T0) & (s.band == "primary") & (s.strategy != "S0 No PET")]
    fig, ax = plt.subplots(figsize=(9.2, 5.0)); labels = []; i = 0
    for t in ("amy", "fdg"):
        for c in ("research", "clinic"):
            for st, mk in (("S1 Universal PET", "o"), ("S2 Targeted PET", "D")):
                r = s[(s.tracer == t) & (s.comparator == c) & (s.strategy == st)].iloc[0]
                rf = RESULTS / f"refit_decision_{t}.csv"
                if rf.exists(): # refitting-bootstrap interval (added after results), thin and gray
                    q = pd.read_csv(rf).query("comparator == @c and strategy == @st").iloc[0]
                    ax.plot([q.dNB_lo, q.dNB_hi], [i + 0.28, i + 0.28], color=GRAY, lw=1.2, solid_capstyle="butt")
                ax.plot([r.dNB_lo, r.dNB_hi], [i, i], color=COL[t], lw=2, solid_capstyle="round")
                ax.plot(r.dNB_per_1000, i, mk, ms=7, color=COL[t], mec=SURF, mew=1.4)
                ax.text(1.02, i, f"{r.scans_per_1000:,.0f} scans / 1,000", transform=ax.get_yaxis_transform(),
                        va="center", fontsize=8.5, color=INK2)
                labels.append(f"{NAME[t]}, {CNAME[c].lower()}: {st.split(' ', 1)[1].replace(' PET', '').lower()} PET"); i += 1
            i += 0.6
    pos = []; j = 0
    for t in range(2):
        for c in range(2):
            pos += [j, j + 1]; j += 2.6
    ax.set_yticks(pos); ax.set_yticklabels(labels, fontsize=9); ax.invert_yaxis()
    ax.axvline(0, color=INK2, lw=1)
    ax.set_xlabel(f"Net true positives per 1,000 people versus no PET  (threshold {T0:.0%}, 95% CI)")
    ax.set_title("Does PET change who is classified as high risk?", loc="left"); tidy(ax)
    h = [Line2D([0], [0], color=INK2, lw=2, label="95% CI, planned analysis (predictions fixed)"),
         Line2D([0], [0], color=GRAY, lw=1.2, label="95% interval, refitting bootstrap (added after results)"),
         Line2D([0], [0], marker="o", color=INK2, lw=0, label="Universal"),
         Line2D([0], [0], marker="D", color=INK2, lw=0, label="Targeted")]
    ax.legend(handles=h, loc="upper center", bbox_to_anchor=(0.45, -0.16), ncol=2, frameon=False, fontsize=8.5)
    save(fig, "fig7_decision_strategies.png")

# fig8: acceptability curves
def fig_acceptability():
    a = pd.read_csv(RESULTS / "decision_acceptability.csv")
    fig, axes = plt.subplots(2, 2, figsize=(10.4, 6.6), sharex=True, sharey=True)
    for i, t in enumerate(("amy", "fdg")):
        for j, c in enumerate(("research", "clinic")):
            ax = axes[i, j]; g = a[(a.tracer == t) & (a.comparator == c)]
            for st, ls in (("S2 Targeted PET", "-"), ("S1 Universal PET", (0, (4, 2)))):
                h = g[g.strategy == st]
                ax.plot(h.value_per_net_TP / 1000, h.P_INMB_pos, ls=ls, color=COL[t], lw=2,
                        label=st.split(" ", 1)[1])
            ax.axhline(0.5, color=GRID, lw=1); ax.set_ylim(-0.02, 1.02)
            ax.set_title(f"{NAME[t]}, {CNAME[c].lower()}", loc="left", fontsize=10.5); tidy(ax, "both")
            if i == 1: ax.set_xlabel("Value placed on one net true positive ($ thousands)")
            if j == 0: ax.set_ylabel("Share of bootstrap resamples\nin which PET breaks even")
            ax.legend(frameon=False, loc="upper left", fontsize=9)
    fig.suptitle(f"Cost-acceptability at a {T0:.0%} threshold (CY2026 Medicare outpatient prices)",
                 x=0.01, ha="left", fontweight="bold", fontsize=11.5)
    fig.tight_layout(); save(fig, "fig8_acceptability.png")

# fig9: threshold sensitivity
def fig_thresholds():
    s = pd.read_csv(RESULTS / "decision_strategies.csv")
    s = s[(s.band == "primary") & (s.strategy != "S0 No PET")]
    fig, axes = plt.subplots(2, 2, figsize=(10.4, 6.4), sharex=True, sharey=True)
    for i, t in enumerate(("amy", "fdg")):
        for j, c in enumerate(("research", "clinic")):
            ax = axes[i, j]
            for st, mk, off in (("S1 Universal PET", "o", -0.006), ("S2 Targeted PET", "D", 0.006)):
                g = s[(s.tracer == t) & (s.comparator == c) & (s.strategy == st)].sort_values("threshold")
                x = g.threshold + off
                ax.vlines(x, g.dNB_lo, g.dNB_hi, color=COL[t], lw=2)
                ax.plot(x, g.dNB_per_1000, mk, ms=6, color=COL[t], mec=SURF, mew=1.2, label=st.split(" ", 1)[1])
            ax.axhline(0, color=INK2, lw=1); ax.set_xticks(CFG["decision"]["thresholds"])
            ax.set_xticklabels([f"{x:.0%}" for x in CFG["decision"]["thresholds"]])
            ax.set_title(f"{NAME[t]}, {CNAME[c].lower()}", loc="left", fontsize=10.5); tidy(ax, "y")
            if i == 1: ax.set_xlabel("Risk threshold for acting")
            if j == 0: ax.set_ylabel("Net true positives per 1,000\nversus no PET (95% CI)")
    h = [Line2D([0], [0], marker="o", color=INK2, lw=0, label="Universal PET"),
         Line2D([0], [0], marker="D", color=INK2, lw=0, label="Targeted PET")]
    fig.legend(handles=h, loc="upper right", ncol=2, frameon=False, bbox_to_anchor=(0.99, 1.03))
    fig.tight_layout(); save(fig, "fig9_threshold_sensitivity.png")

# fig10: calibration of the clinic models
def fig_calibration():
    fig, axes = plt.subplots(1, 2, figsize=(10.2, 4.8), sharex=True, sharey=True)
    for ax, t in zip(axes, ("amy", "fdg")):
        c = pd.read_csv(RESULTS / f"clinic_calibration_bins_{t}.csv")
        pf = pd.read_csv(RESULTS / f"clinic_performance_{t}.csv").set_index("model")
        top = float(max(c.predicted.max(), c.observed.max())) * 1.08
        ax.plot([0, 0.7], [0, 0.7], ls=(0, (4, 3)), color=INK2, lw=1)
        for m, colr in (("clinic", GRAY), ("clinic + PET", COL[t])):
            g = c[c.model == m]
            ax.plot(g.predicted, g.observed, "-o", color=colr, lw=2, ms=6, mec=SURF, mew=1.2,
                    label=f"{'Without' if m == 'clinic' else 'With'} PET (slope {pf.loc[m, 'cal_slope']:.2f})")
        ax.set_title(f"{NAME[t]} sample, brief clinic work-up", loc="left")
        ax.set_xlabel("Predicted 24-month risk (octiles)"); ax.legend(frameon=False, loc="upper left")
        ax.set_xlim(0, top); ax.set_ylim(0, top); ax.set_aspect("equal", adjustable="box"); tidy(ax, "both")
    axes[0].set_ylabel("Observed progression rate")
    fig.tight_layout(); save(fig, "fig10_calibration_clinic.png")

# fig11: binary vs time-to-event
def fig_survival():
    rows = []
    for t in ("amy", "fdg"):
        sv = pd.read_csv(RESULTS / f"survival_contrasts_{t}.csv")
        bn = {"research": pd.read_csv(RESULTS / f"ladder_contrasts_{t}.csv").iloc[-1],
              "clinic": pd.read_csv(RESULTS / f"clinic_contrasts_{t}.csv").query("comparator=='clinic'").iloc[0]}
        for c in ("research", "clinic"):
            s = sv[sv.comparator == c].iloc[0]
            rows.append((t, c, "Binary 24-month (ΔAUC)", bn[c].d_auc, bn[c].auc_lo, bn[c].auc_hi, "o"))
            rows.append((t, c, "Time-to-event (ΔAUC at 730 d)", s.d_AUC730, s.AUC730_lo, s.AUC730_hi, "s"))
    fig, ax = plt.subplots(figsize=(8.8, 4.6)); labels = []
    for i, (t, c, k, m, lo, hi, mk) in enumerate(rows):
        y = i + (i // 2) * 0.5
        ax.plot([lo, hi], [y, y], color=COL[t], lw=2); ax.plot(m, y, mk, ms=7, color=COL[t], mec=SURF, mew=1.3)
        labels.append((y, f"{NAME[t]}, {CNAME[c].lower()}: {k}"))
    ax.set_yticks([a for a, _ in labels]); ax.set_yticklabels([b for _, b in labels], fontsize=9)
    ax.invert_yaxis(); ax.axvline(0, color=INK2, lw=1); ax.set_xlabel("PET minus no PET (95% CI)")
    ax.set_title("Binary outcome vs time-to-event analysis", loc="left"); tidy(ax)
    save(fig, "fig11_binary_vs_survival.png")

for f in (fig_increment, fig_strategies, fig_acceptability, fig_thresholds, fig_calibration, fig_survival):
    try:
        f()
    except FileNotFoundError as e:
        print("skipped", f.__name__, "-", e.filename)
