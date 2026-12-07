"""
pmv_v3.py - shared machinery for the v3 decision and cost analysis.

Implements design/ANALYSIS_PLAN.md section 5.3. Nothing here chooses a threshold, band or cost:
those are read from config/analysis.yaml and config/costs.yaml, which were fixed (and hashed in
design/PLAN_HASHES.txt) before any v3 model was fitted.

Conventions
-----------
* Net benefit (Vickers & Elkin 2006): NB = TP/n - FP/n * t/(1-t), in net true positives per person.
* Every delta is "strategy minus No PET" unless named otherwise; positive = better.
* Break-even intervals: resamples with no gain in net benefit count as "never breaks even" (+inf).
* Uncertainty: a paired bootstrap over subjects. One matrix of resampling weights is drawn per
  sample and shared by every strategy, threshold, band and comparator, so all differences are
  paired. Out-of-fold predictions are held fixed (refitting variability is not propagated).
"""
from pathlib import Path
import numpy as np
import pandas as pd
import yaml

ROOT = Path(__file__).resolve().parents[1]
CFG = yaml.safe_load((ROOT / "config" / "analysis.yaml").read_text())
COSTS = yaml.safe_load((ROOT / "config" / "costs.yaml").read_text())


def band_limits(t, rule):
    """Intermediate-risk band [t*lo, t*hi], capped to (0, 1)."""
    return t * rule[0], min(t * rule[1], 0.999)


def classify(p0, p1, t, rule):
    """Return a dict of strategy -> (high-risk indicator, scanned indicator), all length n.

    S0: comparator model, nobody scanned.
    S1: comparator + PET model, everyone scanned.
    S2: scanned only if the comparator-model risk lies in the band; the PET model is used for
        the scanned, the comparator model for everyone else.
    """
    lo, hi = band_limits(t, rule)
    scanned2 = (p0 >= lo) & (p0 <= hi)
    risk2 = np.where(scanned2, p1, p0)
    n = len(p0)
    return {"S0 No PET": (p0 >= t, np.zeros(n, bool)),
            "S1 Universal PET": (p1 >= t, np.ones(n, bool)),
            "S2 Targeted PET": (risk2 >= t, scanned2)}


def bootstrap_weights(n, B, seed):
    """B x n matrix of multinomial counts: row b says how often each subject appears in resample b."""
    rng = np.random.default_rng(seed)
    idx = rng.integers(0, n, size=(B, n))
    W = np.zeros((B, n), dtype=np.int32)
    for b in range(B):
        W[b] = np.bincount(idx[b], minlength=n)
    return W


def strategy_stats(y, pos, scanned, t, W=None):
    """Point estimates (W=None) or per-resample arrays of the decision quantities."""
    y = y.astype(float); pos = pos.astype(float); sc = scanned.astype(float)
    if W is None:
        n = len(y); tp = (y * pos).sum(); fp = ((1 - y) * pos).sum(); ev = y.sum(); s = sc.sum()
    else:
        n = W.sum(axis=1).astype(float)
        tp = W @ (y * pos); fp = W @ ((1 - y) * pos); ev = W @ y; s = W @ sc
    nb = tp / n - fp / n * t / (1 - t)
    return {"NB": nb, "TP_rate": tp / n, "FP_rate": fp / n, "sens": tp / np.maximum(ev, 1),
            "spec": 1 - fp / np.maximum(n - ev, 1), "scan_rate": s / n}


def pct(a, q):
    return float(np.percentile(a, q))


def decision_table(y, p0, p1, t, rule, W, cost, label):
    """One row per strategy: point estimates, deltas vs S0 with bootstrap intervals, cost quantities."""
    strat = classify(p0, p1, t, rule)
    pt = {k: strategy_stats(y, *v, t) for k, v in strat.items()}
    bs = {k: strategy_stats(y, *v, t, W) for k, v in strat.items()}
    rows = []
    for k in strat:
        d_nb = pt[k]["NB"] - pt["S0 No PET"]["NB"]
        d_nb_b = bs[k]["NB"] - bs["S0 No PET"]["NB"]
        cpp = cost * pt[k]["scan_rate"]                      # cost per person
        cpp_b = cost * bs[k]["scan_rate"]
        row = {**label, "threshold": t, "band_lo": band_limits(t, rule)[0], "band_hi": band_limits(t, rule)[1],
               "strategy": k, "NB": pt[k]["NB"], "sensitivity": pt[k]["sens"], "specificity": pt[k]["spec"],
               "scans_per_1000": 1000 * pt[k]["scan_rate"],
               "dNB_per_1000": 1000 * d_nb, "dNB_lo": 1000 * pct(d_nb_b, 2.5), "dNB_hi": 1000 * pct(d_nb_b, 97.5),
               "P_dNB_pos": float((d_nb_b > 0).mean()) if k != "S0 No PET" else np.nan,
               "dTP_per_1000": 1000 * (pt[k]["TP_rate"] - pt["S0 No PET"]["TP_rate"]),
               "dFP_per_1000": 1000 * (pt[k]["FP_rate"] - pt["S0 No PET"]["FP_rate"]),
               "cost_per_scan": cost, "cost_per_person": cpp}
        if k == "S0 No PET":
            row.update({"breakeven_V": np.nan, "breakeven_lo": np.nan, "breakeven_hi": np.nan, "breakeven_note": ""})
        elif d_nb <= 0:
            row.update({"breakeven_V": np.nan, "breakeven_lo": np.nan, "breakeven_hi": np.nan,
                        "breakeven_note": "no gain in net benefit; never breaks even"})
        else:
            v = cpp / d_nb
            if pct(d_nb_b, 2.5) > 0:
                # a resample with no gain never breaks even: its break-even value is +infinity, not a
                # negative or division-by-zero number
                vb = np.where(d_nb_b > 0, cpp_b / np.where(d_nb_b > 0, d_nb_b, 1.0), np.inf)
                row.update({"breakeven_V": v, "breakeven_lo": pct(vb, 2.5), "breakeven_hi": pct(vb, 97.5),
                            "breakeven_note": ""})
            else:
                row.update({"breakeven_V": v, "breakeven_lo": np.nan, "breakeven_hi": np.nan,
                            "breakeven_note": "not bounded: net-benefit interval includes zero"})
        rows.append(row)
    # targeted versus universal
    d12 = pt["S1 Universal PET"]["NB"] - pt["S2 Targeted PET"]["NB"]
    d12_b = bs["S1 Universal PET"]["NB"] - bs["S2 Targeted PET"]["NB"]
    dc = cost * (pt["S1 Universal PET"]["scan_rate"] - pt["S2 Targeted PET"]["scan_rate"])
    tvu = {**label, "threshold": t, "band_lo": band_limits(t, rule)[0], "band_hi": band_limits(t, rule)[1],
           "dNB_universal_minus_targeted_per_1000": 1000 * d12,
           "lo": 1000 * pct(d12_b, 2.5), "hi": 1000 * pct(d12_b, 97.5),
           "extra_scans_per_1000": 1000 * (pt["S1 Universal PET"]["scan_rate"] - pt["S2 Targeted PET"]["scan_rate"]),
           "extra_cost_per_person": dc,
           "breakeven_V_universal_over_targeted": dc / d12 if d12 > 0 else np.nan}
    return rows, tvu, {k: bs[k] for k in strat}


def acceptability(bs, cost, grid):
    """P(INMB(V) > 0) for S1 and S2 versus S0, across a grid of values V per net true positive."""
    out = []
    for k in ("S1 Universal PET", "S2 Targeted PET"):
        d_nb = bs[k]["NB"] - bs["S0 No PET"]["NB"]; c = cost * bs[k]["scan_rate"]
        for v in grid:
            out.append({"strategy": k, "value_per_net_TP": v, "P_INMB_pos": float(((v * d_nb - c) > 0).mean())})
    return pd.DataFrame(out)
