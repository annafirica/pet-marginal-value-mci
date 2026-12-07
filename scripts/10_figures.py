"""
10_figures.py - figures for the README and write-up. Reads aggregate results only (never
subject-level data), so it runs on the committed repository.

Color: tracer identity uses two categorical slots (blue = amyloid, orange = FDG), validated
for color-vision separation; "without PET" is always a neutral gray so that the colored mark is
always the PET model. Text is always ink, never the series color.
"""
import sys
from pathlib import Path
import numpy as np, pandas as pd
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
sys.path.insert(0, str(Path(__file__).parent))
from pmv_common import RESULTS

FIG = RESULTS.parent / "figures"; FIG.mkdir(exist_ok=True)
SURF, INK, INK2, GRID, GRAY = "#fcfcfb", "#0b0b0b", "#52514e", "#e6e5e1", "#9a9892"
COL = {"amy": "#1a56a0", "fdg": "#852525"}
NAME = {"amy": "Amyloid PET", "fdg": "FDG PET"}
plt.rcParams.update({"figure.facecolor": SURF, "axes.facecolor": SURF, "savefig.facecolor": SURF,
    "text.color": INK, "axes.labelcolor": INK2, "xtick.color": INK2, "ytick.color": INK2,
    "axes.edgecolor": GRID, "font.size": 10.5, "axes.titlesize": 11.5, "axes.titleweight": "bold",
    "axes.spines.top": False, "axes.spines.right": False, "axes.grid": False})
SHORT = {"L0 demographics": "Demographics", "L1 + ADAS-Cog 13": "+ ADAS-Cog 13", "L2 + FAQ": "+ FAQ",
         "L3 + MMSE, Logical Memory II": "+ MMSE, Logical Memory", "L4 + CDR-SB": "+ CDR-SB", "L5 + MRI": "+ MRI"}

def load(kind):
    return {t: pd.read_csv(RESULTS / f"ladder_{kind}_{t}.csv") for t in ("amy", "fdg")
            if (RESULTS / f"ladder_{kind}_{t}.csv").exists()}
con, perf, dcv, cal, tun = (load(k) for k in ("contrasts", "performance", "decision_curve",
                                               "calibration_bins", "tuning_comparison"))
def style_x(ax):
    ax.grid(axis="x", color=GRID, lw=0.8); ax.set_axisbelow(True); ax.tick_params(length=0)
    for s in ("left", "bottom"): ax.spines[s].set_color(GRID)

# 1. increment by rung
def fig_increment():
    fig, axes = plt.subplots(1, 2, figsize=(11.2, 4.6), sharey=True)
    rungs = list(SHORT)[1:]                              # L0 is ~10x larger; stated in the note
    ypos = {r: i for i, r in enumerate(rungs)}
    for ax, (key, lab, unit) in zip(axes, [("auc", "Gain in AUC when PET is added", "AUC"),
                                           ("logloss", "Gain in log-loss when PET is added", "log-loss")]):
        for t, off in (("amy", -0.13), ("fdg", 0.13)):
            if t not in con: continue
            d = con[t].set_index("rung")
            for r in rungs:
                y = ypos[r] + off; m, lo, hi = d.loc[r, f"d_{key}"], d.loc[r, f"{key}_lo"], d.loc[r, f"{key}_hi"]
                ax.plot([lo, hi], [y, y], color=COL[t], lw=2, solid_capstyle="round", zorder=2)
                ax.plot(m, y, "o", ms=7, color=COL[t], mec=SURF, mew=1.5, zorder=3)
        ax.axvline(0, color=INK2, lw=1, zorder=1)
        ax.set_yticks(range(len(rungs))); ax.set_yticklabels([SHORT[r] for r in rungs]); ax.invert_yaxis()
        ax.set_title(lab, loc="left"); ax.set_xlabel(f"Improvement in {unit}  (95% CI; positive = PET better)")
        style_x(ax)
    axes[0].set_ylabel("Information already in the model", labelpad=8)
    h = [Line2D([0], [0], marker="o", color=COL[t], lw=2, ms=7, label=NAME[t]) for t in con]
    fig.legend(handles=h, loc="upper right", frameon=False, ncol=2, bbox_to_anchor=(0.99, 1.0))
    l0 = "; ".join(f"{NAME[t]} {con[t].set_index('rung').loc['L0 demographics','d_auc']:+.3f}" for t in con)
    fig.text(0.01, -0.02, f"Demographics-only baseline not shown (AUC gain: {l0}); it is an order of magnitude larger.  "
             "Rows are cumulative: each adds to everything above it. Intervals treat fitted predictions as fixed.",
             fontsize=8.5, color=INK2, ha="left")
    fig.tight_layout(rect=(0, 0.02, 1, 0.94)); fig.savefig(FIG / "fig1_increment_by_rung.png", dpi=200, bbox_inches="tight"); plt.close(fig)

# 2. AUC ladder (dumbbells)
def fig_auc_ladder():
    fig, axes = plt.subplots(1, len(perf), figsize=(5.6 * len(perf), 4.4), sharey=True, sharex=True)
    axes = np.atleast_1d(axes)
    for ax, t in zip(axes, perf):
        p = perf[t].set_index("model")
        for i, r in enumerate(SHORT):
            a0, a1 = p.loc[r, "AUC"], p.loc[r + " + PET", "AUC"]
            ax.plot([a0, a1], [i, i], color=GRID, lw=3, solid_capstyle="round", zorder=1)
            ax.plot(a0, i, "o", ms=7, color=GRAY, mec=SURF, mew=1.5, zorder=3)
            ax.plot(a1, i, "o", ms=7, color=COL[t], mec=SURF, mew=1.5, zorder=3)
        ax.set_yticks(range(len(SHORT))); ax.set_yticklabels(list(SHORT.values())); ax.invert_yaxis()
        ax.set_title(f"{NAME[t]}  (n = {int(p.n.iloc[0])}, events = {int(p.events.iloc[0])})", loc="left")
        ax.set_xlabel("Cross-validated AUC"); style_x(ax)
    h = [Line2D([0], [0], marker="o", color=GRAY, lw=0, ms=7, label="Without PET"),
         Line2D([0], [0], marker="o", color=INK2, lw=0, ms=7, label="With PET (colored)")]
    axes[-1].legend(handles=h, loc="upper left", frameon=False, bbox_to_anchor=(0.0, 0.62))
    axes[0].set_ylabel("Information already in the model", labelpad=8)
    fig.tight_layout(); fig.savefig(FIG / "fig2_auc_ladder.png", dpi=200, bbox_inches="tight"); plt.close(fig)

# 3. calibration
def fig_calibration():
    fig, axes = plt.subplots(1, len(cal), figsize=(5.4 * len(cal), 4.9), sharey=True, sharex=True)
    axes = np.atleast_1d(axes)
    for ax, t in zip(axes, cal):
        c = cal[t]; top = float(max(c.predicted.max(), c.observed.max())) * 1.08
        ax.plot([0, top], [0, top], ls=(0, (4, 3)), color=INK2, lw=1, zorder=1)
        for mdl, colr, lab in (("L5 + MRI", GRAY, "Without PET"), ("L5 + MRI + PET", COL[t], "With PET")):
            g = c[c.model == mdl]
            ax.plot(g.predicted, g.observed, "-o", color=colr, lw=2, ms=6, mec=SURF, mew=1.2, label=lab, zorder=3)
        tu = tun[t]; v1 = tu[(tu.model == "L5 + MRI + PET") & tu.tuned_on.str.startswith("AUC")].cal_slope.iloc[0]
        v2 = tu[(tu.model == "L5 + MRI + PET") & tu.tuned_on.str.startswith("log")].cal_slope.iloc[0]
        ax.text(0.04, 0.96, f"Calibration slope, with-PET model\n  tuned on AUC (v1 rule):  {v1:.2f}\n  tuned on log-loss (v2):  {v2:.2f}",
                transform=ax.transAxes, va="top", fontsize=9, color=INK2)
        ax.set_xlim(0, top); ax.set_ylim(0, top); ax.set_aspect("equal", adjustable="box")
        ax.set_title(f"{NAME[t]} ladder", loc="left"); ax.set_xlabel("Predicted 24-month risk (octiles)")
        ax.grid(color=GRID, lw=0.8); ax.set_axisbelow(True); ax.tick_params(length=0)
    axes[0].set_ylabel("Observed progression rate"); axes[0].legend(loc="lower right", frameon=False)
    fig.tight_layout(); fig.savefig(FIG / "fig3_calibration.png", dpi=200, bbox_inches="tight"); plt.close(fig)

# 4. decision curve difference
def fig_decision():
    fig, ax = plt.subplots(figsize=(7.4, 4.4))
    ax.axvspan(0.10, 0.40, color=GRID, alpha=0.55, lw=0, zorder=0)
    for t in dcv:
        d = dcv[t]; ax.plot(d.threshold, d.NB_diff, "-", color=COL[t], lw=2, zorder=3)
        ax.plot(d.threshold, d.NB_diff, "o", color=COL[t], ms=4, zorder=3)
        ax.text(d.threshold.iloc[-1] + 0.006, d.NB_diff.iloc[-1], NAME[t], color=INK, va="center", fontsize=9.5)
    ax.axhline(0, color=INK2, lw=1, zorder=1)
    ax.set_xlim(0.05, 0.56); ax.set_xlabel("Risk threshold for acting  (shaded: 10–40% range reported)")
    ax.set_ylabel("Net benefit, with PET minus without"); ax.set_title("Decision-curve difference", loc="left")
    ax.grid(axis="y", color=GRID, lw=0.8); ax.set_axisbelow(True); ax.tick_params(length=0)
    for s in ("left", "bottom"): ax.spines[s].set_color(GRID)
    fig.tight_layout(); fig.savefig(FIG / "fig4_decision_curve.png", dpi=200, bbox_inches="tight"); plt.close(fig)

# 5. cohort flow
def fig_flow():
    a = pd.read_csv(RESULTS / "adni_build_attrition_pet_amy.csv"); f = pd.read_csv(RESULTS / "adni_build_attrition_pet_fdg.csv")
    g = lambda d, k: int(d[d.step.str.strip().str.startswith(k)].subjects.iloc[0])
    trunk = [("ADNI participants with a diagnosis", g(a, "ADNI participants")),
             ("Ever classified MCI", g(a, "with >=1 MCI")),
             ("Five cognitive measures within 1 year", g(a, "+ all 5 cognitive")),
             ("+ FreeSurfer MRI within 1 year", g(a, "+ FreeSurfer"))]
    fig, ax = plt.subplots(figsize=(10.5, 8.2)); ax.axis("off"); ax.set_xlim(0, 10.5); ax.set_ylim(-2.3, 8)
    def box(x, y, w, h, t, n, col=GRAY):
        ax.add_patch(plt.Rectangle((x, y), w, h, fc=SURF, ec=col, lw=1.6))
        ax.text(x + w / 2, y + h * 0.66, f"{n:,}", ha="center", va="center", fontsize=13, fontweight="bold", color=INK)
        ax.text(x + w / 2, y + h * 0.24, t, ha="center", va="center", fontsize=8.6, color=INK2)
    y = 7.0
    for i, (t, n) in enumerate(trunk):
        box(3.25, y - i * 1.22, 4.0, 0.95, t, n)
        if i: ax.plot([5.25, 5.25], [y - i * 1.22 + 0.95, y - (i - 1) * 1.22], color=GRAY, lw=1.4)
    ytop = y - 3 * 1.22 - 1.45
    spec = {"amy": (0.2, a, "Amyloid PET available", "+ amyloid PET (Centiloid"),
            "fdg": (7.3, f, "FDG PET available", "+ FDG PET only")}
    for t, (cx, d, lab, key) in spec.items():
        n_pet = g(d, key); n_a = g(d, "+ resolvable"); n_e = g(d, "of which converters")
        ax.plot([5.25, 5.25, cx + 1.5, cx + 1.5], [y - 3 * 1.22, y - 3 * 1.22 - 0.25, y - 3 * 1.22 - 0.25, ytop + 0.95], color=GRAY, lw=1.4)
        box(cx, ytop, 3.0, 0.95, lab, n_pet, COL[t])
        box(cx, ytop - 1.3, 3.0, 0.95, "24-month outcome known", n_a, COL[t])
        box(cx, ytop - 2.6, 3.0, 0.95, "Progressed to dementia", n_e, COL[t])
        ax.plot([cx + 1.5] * 2, [ytop, ytop - 0.35], color=COL[t], lw=1.4)
        ax.plot([cx + 1.5] * 2, [ytop - 1.3, ytop - 1.65], color=COL[t], lw=1.4)
    ax.text(5.25, -1.7, "Two separate samples, one per tracer (v2).  The both-tracer sample in v1 was 530 participants with 78 events.\n"
            "Participants whose 24-month outcome could not be resolved were excluded (amyloid 257, FDG 175).",
            ha="center", fontsize=8.6, color=INK2)
    fig.savefig(FIG / "fig5_cohort_flow.png", dpi=200, bbox_inches="tight"); plt.close(fig)

for fn in (fig_increment, fig_auc_ladder, fig_calibration, fig_decision, fig_flow):
    fn(); print("built", fn.__name__)
print("figures in", FIG)
