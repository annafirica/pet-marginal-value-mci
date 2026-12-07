"""
05_secondary.py - the three secondary analyses from the v1 analysis plan (summarized in design/ANALYSIS_REGISTER.md).

  (a) Who needs the scan.   Four subgroups fixed in the v1 plan: APOE e4 carriage, amyloid burden near
      the positivity threshold, middle tertile of hippocampal volume, age tertiles.
  (b) Amyloid versus FDG.   A direct head-to-head, not two separate comparisons against B.
  (c) Scanner and site.     Does the increment survive adjustment for tracer, field strength,
      FreeSurfer version and study phase?

Subgroup AUCs are computed from the out-of-fold predictions of the models fitted on the FULL
sample, then sliced. The models are not refitted within subgroups: the question is whether one
model serves some patients better, not whether a subgroup-specific model could be built. Subgroup
event counts are printed beside every estimate because most of them are too small to be decisive.

Usage:  python3 05_secondary.py [tag]      (default: primary)
"""
import sys
import numpy as np, pandas as pd
sys.path.insert(0, str(__import__("pathlib").Path(__file__).parent))
from pmv_common import (RESULTS, DERIVED, SETS, run_cv, metrics, paired_bootstrap, delong_test,
                        N_REPEATS_RIDGE, verify_delong)
from sklearn.metrics import roc_auc_score

TAG = sys.argv[1] if len(sys.argv) > 1 else "primary"
df = pd.read_csv(DERIVED / f"adni_analysis_dataset_{TAG}.csv")
y = df["converted"].to_numpy(int)
print(f"n={len(df)}  converters={y.sum()} ({y.mean()*100:.1f}%)\n")

# out-of-fold predictions for the sets these analyses need
oof = {}
for name in ["B  + MRI", "C  + amyloid PET", "C' + FDG PET", "C\" + both tracers"]:
    _, oof[name] = run_cv(df[SETS[name]].to_numpy(float), y, "ridge", N_REPEATS_RIDGE)
    print(f"  {name:24s} AUC {roc_auc_score(y, oof[name]):.3f}")
verify_delong(y, oof["C  + amyloid PET"])

B, C, CF, CB = (oof["B  + MRI"], oof["C  + amyloid PET"],
                oof["C' + FDG PET"], oof["C\" + both tracers"])

# (a) who needs the scan
# The v1 plan fixed WHICH subgroups; it did not fix the cut points for the amyloid
# gray zone. Centiloid 20-40 is used here, the band conventionally treated as indeterminate.
# That choice was made at analysis time and is flagged in the deviations log.
cl, hip, age = df.CENTILOIDS.to_numpy(), df.hippo.to_numpy(), df.age.to_numpy()
apoe = df.APOE4.to_numpy()
h_t1, h_t2 = np.nanpercentile(hip, [33.33, 66.67])
a_t1, a_t2 = np.nanpercentile(age, [33.33, 66.67])

SUBGROUPS = [
    ("APOE e4 carrier", apoe >= 1),
    ("APOE e4 non-carrier", apoe == 0),
    ("amyloid near threshold (CL 20-40)", (cl >= 20) & (cl <= 40)),
    ("amyloid clearly low (CL<20)", cl < 20),
    ("amyloid clearly high (CL>40)", cl > 40),
    ("hippocampus middle tertile", (hip >= h_t1) & (hip < h_t2)),
    ("hippocampus outer tertiles", (hip < h_t1) | (hip >= h_t2)),
    ("age lowest tertile", age < a_t1),
    ("age middle tertile", (age >= a_t1) & (age < a_t2)),
    ("age highest tertile", age >= a_t2),
]

sub_rows = []
print("\n--- (a) who needs the scan: dAUC(C - B) within the four v1 subgroups ---")
for i, (label, mask) in enumerate(SUBGROUPS):
    # NaN in a subgroup variable yields False in the comparison, so such subjects are simply
    # absent from both complementary subgroups rather than silently assigned to one.
    idx = np.where(np.asarray(mask, dtype=bool))[0]
    ev = int(y[idx].sum()); n = len(idx)
    row = {"subgroup": label, "n": n, "events": ev}
    if ev >= 5 and (n - ev) >= 5:
        row["AUC_B"] = roc_auc_score(y[idx], B[idx])
        row["AUC_C"] = roc_auc_score(y[idx], C[idx])
        row.update(paired_bootstrap(y, B, C, seed=100 + i, idx=idx))
    else:
        row.update({"AUC_B": np.nan, "AUC_C": np.nan, "delta": np.nan,
                    "lo": np.nan, "hi": np.nan, "boot_p": np.nan, "B": 0})
    sub_rows.append(row)
    d = row.get("delta", np.nan)
    print(f"  {label:36s} n={n:4d} ev={ev:3d}  " +
          (f"dAUC {d:+.4f} [{row['lo']:+.4f}, {row['hi']:+.4f}]" if np.isfinite(d)
           else "too few events to estimate"))

# Difference of differences between complementary subgroups: does PET help one group MORE?
# This is the question "who needs the scan" actually asks, and it is weaker than either
# subgroup estimate alone.
def diff_of_diff(mask1, mask2, seed):
    i1, i2 = np.where(mask1)[0], np.where(mask2)[0]
    if min(y[i1].sum(), y[i2].sum()) < 5:
        return None
    rng = np.random.default_rng(seed); out = []
    for _ in range(2000):
        k1 = rng.choice(i1, len(i1), replace=True); k2 = rng.choice(i2, len(i2), replace=True)
        if y[k1].sum() < 2 or y[k2].sum() < 2 or y[k1].sum() > len(k1)-2 or y[k2].sum() > len(k2)-2:
            continue
        d1 = roc_auc_score(y[k1], C[k1]) - roc_auc_score(y[k1], B[k1])
        d2 = roc_auc_score(y[k2], C[k2]) - roc_auc_score(y[k2], B[k2])
        out.append(d1 - d2)
    o = np.array(out)
    return {"delta": float(o.mean()), "lo": float(np.percentile(o, 2.5)),
            "hi": float(np.percentile(o, 97.5)),
            "boot_p": float(min(1.0, 2 * min((o <= 0).mean(), (o >= 0).mean()))), "B": len(o)}

print("\n--- (a2) difference of differences between complementary subgroups ---")
dod_rows = []
for lab, m1, m2, sd in [
    ("carrier minus non-carrier", apoe >= 1, apoe == 0, 200),
    ("near-threshold minus clearly-classified", (cl >= 20) & (cl <= 40), (cl < 20) | (cl > 40), 201),
    ("hippocampus middle minus outer", (hip >= h_t1) & (hip < h_t2), (hip < h_t1) | (hip >= h_t2), 202)]:
    r = diff_of_diff(np.asarray(m1), np.asarray(m2), sd)
    if r:
        r["comparison"] = lab; dod_rows.append(r)
        print(f"  {lab:42s} {r['delta']:+.4f} [{r['lo']:+.4f}, {r['hi']:+.4f}]  p={r['boot_p']:.3f}")
    else:
        print(f"  {lab:42s} too few events")

# (b) amyloid versus FDG
print("\n--- (b) amyloid versus FDG, head to head ---")
hh = []
for lab, small, big, sd in [("FDG minus amyloid (both over B)", C, CF, 300),
                            ("both tracers over amyloid alone", C, CB, 301),
                            ("both tracers over FDG alone",     CF, CB, 302)]:
    r = paired_bootstrap(y, small, big, seed=sd); r.update(delong_test(y, small, big))
    r.update({"comparison": lab, "AUC_small": roc_auc_score(y, small), "AUC_big": roc_auc_score(y, big)})
    hh.append(r)
    print(f"  {lab:34s} {r['AUC_small']:.3f} -> {r['AUC_big']:.3f}  "
          f"dAUC {r['delta']:+.4f} [{r['lo']:+.4f}, {r['hi']:+.4f}]  p={r['boot_p']:.3f}")
# correlation between the two tracers' information
print(f"  Spearman(Centiloid, FDG SUVR) = {df[['CENTILOIDS','FDG_SUVR']].corr(method='spearman').iloc[0,1]:+.3f}")
print(f"  Spearman(risk from C, risk from C') = "
      f"{pd.Series(C).corr(pd.Series(CF), method='spearman'):+.3f}")

# =============================================================== (c) scanner and site
# Field strength and FreeSurfer version are already inside every MRI-bearing set. Here the
# question is whether the PET increment survives adding the things that differ between scanners
# and sites but are not clinical: tracer, phase, and the acquisition covariates themselves.
print("\n--- (c) scanner, tracer and site adjustment ---")
df["tracer_FBB"] = (df.TRACER == "FBB").astype(float)
ph = pd.get_dummies(df.PHASE, prefix="ph", drop_first=True).astype(float)
for c in ph.columns:
    df[c] = ph[c]
ADJ = {
    "B  + MRI": SETS["B  + MRI"],
    "C  + amyloid PET": SETS["C  + amyloid PET"],
    "B + acquisition covariates": SETS["B  + MRI"] + list(ph.columns),
    "C + tracer": SETS["C  + amyloid PET"] + ["tracer_FBB"],
    "C + tracer + phase": SETS["C  + amyloid PET"] + ["tracer_FBB"] + list(ph.columns),
}
adj_oof, adj_rows = {}, []
for name, cols in ADJ.items():
    if name in oof:
        adj_oof[name] = oof[name]
    else:
        _, adj_oof[name] = run_cv(df[cols].to_numpy(float), y, "ridge", N_REPEATS_RIDGE)
    adj_rows.append({"set": name, "n_features": len(cols), "AUC": roc_auc_score(y, adj_oof[name]),
                     **{k: v for k, v in metrics(y, adj_oof[name]).items() if k != "AUC"}})
    print(f"  {name:30s} AUC {adj_rows[-1]['AUC']:.3f}")
adj_contr = []
for lab, s, b, sd in [("C - B, unadjusted", "B  + MRI", "C  + amyloid PET", 400),
                      ("C+tracer - B+covars", "B + acquisition covariates", "C + tracer", 401),
                      ("C+tracer+phase - B+covars", "B + acquisition covariates", "C + tracer + phase", 402)]:
    r = paired_bootstrap(y, adj_oof[s], adj_oof[b], seed=sd)
    r.update({"comparison": lab, "AUC_small": roc_auc_score(y, adj_oof[s]),
              "AUC_big": roc_auc_score(y, adj_oof[b])})
    adj_contr.append(r)
    print(f"  {lab:30s} dAUC {r['delta']:+.4f} [{r['lo']:+.4f}, {r['hi']:+.4f}]  p={r['boot_p']:.3f}")

# write
pd.DataFrame(sub_rows).to_csv(RESULTS / f"secondary_subgroups_{TAG}.csv", index=False)
pd.DataFrame(dod_rows).to_csv(RESULTS / f"secondary_subgroup_interaction_{TAG}.csv", index=False)
pd.DataFrame(hh).to_csv(RESULTS / f"secondary_amyloid_vs_fdg_{TAG}.csv", index=False)
pd.DataFrame(adj_rows).to_csv(RESULTS / f"secondary_adjusted_performance_{TAG}.csv", index=False)
pd.DataFrame(adj_contr).to_csv(RESULTS / f"secondary_adjusted_contrasts_{TAG}.csv", index=False)
print(f"\nSaved 5 files to {RESULTS}")
