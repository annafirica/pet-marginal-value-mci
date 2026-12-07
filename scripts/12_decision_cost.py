"""
12_decision_cost.py - v3 key secondary B (design/ANALYSIS_PLAN.md 5.3-5.4).

No PET vs universal PET vs targeted PET, for each tracer x comparator, at every threshold and band
in config/analysis.yaml, with sourced costs from config/costs.yaml.

Inputs : derived/ladder_oof_{tracer}.npz  (research comparator, from 08_ladder.py)
         derived/clinic_oof_{tracer}.npz  (clinic comparator, from 11_clinic_comparator.py)
Outputs: results/decision_strategies.csv       every strategy x tracer x comparator x threshold x band
         results/decision_targeted_vs_universal.csv
         results/decision_acceptability.csv     acceptability curves, primary threshold and band
         results/decision_breakeven_costs.csv   break-even value under low/base/high and illustrative costs
         results/decision_disclosure_sensitivity.csv
"""
import sys
from pathlib import Path
import numpy as np, pandas as pd
sys.path.insert(0, str(Path(__file__).parent))
from pmv_common import RESULTS, DERIVED
from pmv_v3 import CFG, COSTS, decision_table, bootstrap_weights, acceptability

D = CFG["decision"]; T0 = D["primary_threshold"]
BANDS = {"primary": D["band_rule"], **D["band_sensitivity"]}
GRID = np.arange(0, D["value_grid_max"] + 1, 5000)

def preds(tracer):
    r = np.load(DERIVED / f"ladder_oof_{tracer}.npz"); c = np.load(DERIVED / f"clinic_oof_{tracer}.npz")
    assert (r["y"] == c["y"]).all()
    return r["y"].astype(int), {"research": (r["L5_+_MRI"], r["L5_+_MRI_+_PET"]),
                                "clinic": (c["clinic"], c["clinic_PET"])}

rows, tvu, acc, costs, disc = [], [], [], [], []
for ti, tracer in enumerate(("amy", "fdg")):
    y, P = preds(tracer)
    W = bootstrap_weights(len(y), CFG["bootstrap_B"], seed=400 + ti) # shared by everything below
    c_base = COSTS["per_scan"][tracer]["base"]
    for comp, (p0, p1) in P.items():
        lab = {"tracer": tracer, "comparator": comp, "n": len(y), "events": int(y.sum())}
        for t in D["thresholds"]:
            for bname, rule in BANDS.items():
                if t != T0 and bname != "primary":
                    continue # band sensitivity is run at the primary threshold only
                r, u, bs = decision_table(y, p0, p1, t, rule, W, c_base, {**lab, "band": bname})
                rows += r; tvu.append(u)
                if t == T0 and bname == "primary":
                    a = acceptability(bs, c_base, GRID); a["tracer"] = tracer; a["comparator"] = comp
                    acc.append(a)
                    # break-even under every cost scenario (V* is linear in cost; recomputed, not rescaled)
                    scen = {k: COSTS["per_scan"][tracer][k] for k in ("low", "base", "high")}
                    scen.update({f"illustrative x{m}": COSTS["per_scan"][tracer]["base"] * m
                                 for m in COSTS["illustrative_multipliers"]})
                    for sname, c in scen.items():
                        rr, _, _ = decision_table(y, p0, p1, t, rule, W, c, {**lab, "band": bname})
                        for x in rr[1:]:
                            costs.append({**lab, "cost_scenario": sname, "cost_per_scan": c,
                                          "strategy": x["strategy"], "breakeven_V": x["breakeven_V"],
                                          "breakeven_lo": x["breakeven_lo"], "breakeven_hi": x["breakeven_hi"],
                                          "note": x["breakeven_note"]})
        # amyloid only: exclude participants whose amyloid status was disclosed before their window closed
        if tracer == "amy":
            ds = pd.read_csv(DERIVED / "adni_analysis_dataset_pet_amy.csv")
            assert (ds.converted.to_numpy() == y).all()
            keep = ds.disclosed_in_window.to_numpy() == 0
            Wk = bootstrap_weights(int(keep.sum()), CFG["bootstrap_B"], seed=450)
            r, _, _ = decision_table(y[keep], p0[keep], p1[keep], T0, D["band_rule"], Wk, c_base,
                                     {**lab, "n": int(keep.sum()), "events": int(y[keep].sum()),
                                      "band": "primary", "excluded_disclosed": int((~keep).sum())})
            disc += r

S = pd.DataFrame(rows)
S.to_csv(RESULTS / "decision_strategies.csv", index=False)
pd.DataFrame(tvu).to_csv(RESULTS / "decision_targeted_vs_universal.csv", index=False)
pd.concat(acc).to_csv(RESULTS / "decision_acceptability.csv", index=False)
pd.DataFrame(costs).to_csv(RESULTS / "decision_breakeven_costs.csv", index=False)
pd.DataFrame(disc).to_csv(RESULTS / "decision_disclosure_sensitivity.csv", index=False)

pd.set_option("display.width", 220)
show = S[(S.threshold == T0) & (S.band == "primary")]
print(show[["tracer", "comparator", "strategy", "NB", "sensitivity", "specificity", "scans_per_1000",
            "dNB_per_1000", "dNB_lo", "dNB_hi", "P_dNB_pos", "breakeven_V", "breakeven_lo",
            "breakeven_hi", "breakeven_note"]].round(4).to_string(index=False))
print(pd.DataFrame(tvu).query("threshold == @T0 and band == 'primary'").round(3).to_string(index=False))
