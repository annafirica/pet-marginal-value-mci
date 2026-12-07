"""
06_oasis3.py - external check in OASIS-3 with the ADNI model frozen.

The rule is that nothing is fitted on OASIS-3. Coefficients, the scaler and the regularization
strength are all estimated on the 530 ADNI subjects, written to disk, and then applied unchanged.

What does NOT transfer, and why the feature set shrinks
------------------------------------------------------
  ADAS-Cog 13   OASIS-3 uses the NACC UDS battery, which has no ADAS-Cog.
  FDG PET       OASIS-3 has amyloid (PIB, AV45) and tau (AV1451) PET. There is no FDG.
  field strength / FreeSurfer version   ADNI bookkeeping with no OASIS counterpart.
So the transported sets are T-A (cognition), T-B (+MRI) and T-C (+amyloid), and the ADNI numbers
they are compared against are re-derived on the SAME reduced feature set, not the paper's headline
numbers. Comparing a 15-variable ADNI model against an 11-variable OASIS model would confound
shrinkage with transport.

Definitional differences that no amount of care removes
------------------------------------------------------
  Outcome    ADNI uses the site clinician's diagnosis code. OASIS-3's equivalent field is mostly
             blank, so dementia here is CDR global >= 1 and MCI is CDR global == 0.5. These are
             not the same instrument, and the OASIS event rate reflects that.
  MRI        ADNI volumes come from FreeSurfer 7.x via the UCSF pipeline; OASIS-3 ships
             FreeSurfer 5.3. Absolute volumes are not interchangeable even after ICV scaling.
  Memory     ADNI LDELTOTAL and OASIS MEMUNITS are both Logical Memory IIA delayed recall, which
             is the closest true match in the whole set.
  Amyloid    Centiloid is designed to be tracer-independent, so this is the variable most likely
             to transport.
This is an exploratory check reported descriptively. It is not a validation.

Usage:  python3 06_oasis3.py
"""
import sys, json
from pathlib import Path
import numpy as np, pandas as pd
sys.path.insert(0, str(Path(__file__).parent))
from pmv_common import (RESULTS, DERIVED, OASIS, TRANSPORT, ridge, RIDGE_GRID, tuned, run_cv,
                        metrics, paired_bootstrap, N_REPEATS_RIDGE)
from sklearn.model_selection import GridSearchCV, StratifiedKFold
from sklearn.metrics import roc_auc_score

import os
WINDOW = int(os.environ.get("PMV_OASIS_WINDOW", 365)) # 730 = labeled wider-window variant
HORIZON, TOL = 730, 60
SUF = "" if WINDOW == 365 else f"_w{WINDOW}"
print(f"OASIS-3 predictor window: +/-{WINDOW} days")
S = OASIS / "OASIS3_data_files" / "scans"
def rd(rel):
    return pd.read_csv(S / rel, low_memory=False)

ATTR = []
def log(step, n, note=""):
    ATTR.append({"step": step, "subjects": int(n), "note": note})
    print(f"{n:6d}  {step}" + (f"   [{note}]" if note else ""))

def day(df):
    """Study day of each visit. days_to_visit where present, else parsed from the session label."""
    d = pd.to_numeric(df.get("days_to_visit"), errors="coerce")
    lab = df.filter(regex="session").iloc[:, 0].astype(str).str.extract(r"_d(\d+)$")[0]
    return d.fillna(pd.to_numeric(lab, errors="coerce"))

# 1. OASIS-3 predictor tables
b4 = rd("UDSb4-Form_B4__Global_Staging__CDR__Standard_and_Supplemental/resources/csv/files/OASIS3_UDSb4_cdr.csv")
b4["d"] = day(b4)
b4 = b4.dropna(subset=["d", "CDRTOT"])
log("OASIS-3 participants with a CDR visit", b4.OASISID.nunique(), f"{len(b4)} visits")

b7 = rd("UDSb7-Form_B7__Functional_Assessment___FAQ/resources/csv/files/OASIS3_UDSb7_faq_fas.csv")
FAQI = ["BILLS","TAXES","SHOPPING","GAMES","STOVE","MEALPREP","EVENTS","PAYATTN","REMDATES","TRAVEL"]
for c in FAQI: # 8 = not applicable, 9 = unknown -> missing, never scored 0
    b7[c] = pd.to_numeric(b7[c], errors="coerce")
    b7.loc[~b7[c].isin([0, 1, 2, 3]), c] = np.nan
b7["FAQTOTAL"] = b7[FAQI].sum(axis=1, min_count=10)
b7["d"] = day(b7)
b7 = b7.dropna(subset=["d", "FAQTOTAL"])[["OASISID", "d", "FAQTOTAL"]]

c1 = rd("pychometrics-Form_C1__Cognitive_Assessments/resources/csv/files/OASIS3_UDSc1_cognitive_assessments.csv")
c1["LDELTOTAL"] = pd.to_numeric(c1.MEMUNITS, errors="coerce")
c1.loc[(c1.LDELTOTAL < 0) | (c1.LDELTOTAL > 25), "LDELTOTAL"] = np.nan # scale is 0-25
c1["d"] = day(c1)
c1 = c1.dropna(subset=["d", "LDELTOTAL"])[["OASISID", "d", "LDELTOTAL"]]

fs = rd("FS-Freesurfer_output/resources/csv/files/OASIS3_Freesurfer_output.csv")
fs = fs[fs["FS QC Status"].astype(str).str.lower().str.startswith("passed")]
PAIR = {"hippo": ("Left-Hippocampus_volume", "Right-Hippocampus_volume"),
        "entor": ("lh_entorhinal_volume", "rh_entorhinal_volume"),
        "midtemp": ("lh_middletemporal_volume", "rh_middletemporal_volume"),
        "inftemp": ("lh_inferiortemporal_volume", "rh_inferiortemporal_volume")}
need = [c for p in PAIR.values() for c in p] + ["IntraCranialVol"]
for c in need:
    fs[c] = pd.to_numeric(fs[c], errors="coerce")
    fs.loc[fs[c] <= 0, c] = np.nan
fs = fs.dropna(subset=need)
for k, (l, r) in PAIR.items():
    fs[k] = (fs[l] + fs[r]) / fs.IntraCranialVol
fs["OASISID"] = fs.MR_session.astype(str).str.split("_").str[0]
fs["d"] = pd.to_numeric(fs.MR_session.astype(str).str.extract(r"_d(\d+)$")[0], errors="coerce")
MRI = fs.dropna(subset=["d"])[["OASISID", "d"] + list(PAIR)]

cen = rd("Centiloid-Amyloid_Centiloid_Values/resources/csv/files/OASIS3_amyloid_centiloid.csv")
cen["CENTILOIDS"] = pd.to_numeric(cen.Centiloid_fSUVR_TOT_CORTMEAN, errors="coerce")
cen["OASISID"] = cen.subject_id
cen["d"] = pd.to_numeric(cen.oasis_session_id.astype(str).str.extract(r"_d(\d+)$")[0], errors="coerce")
AMY = cen.dropna(subset=["d", "CENTILOIDS"])[["OASISID", "d", "CENTILOIDS", "tracer"]]

dm = rd("demo-demographics/resources/csv/files/OASIS3_demographics.csv")
dm["female"] = (pd.to_numeric(dm.GENDER, errors="coerce") == 2).astype(float)
dm["PTEDUCAT"] = pd.to_numeric(dm.EDUC, errors="coerce")
dm.loc[(dm.PTEDUCAT < 0) | (dm.PTEDUCAT > 30), "PTEDUCAT"] = np.nan
dm["age_entry"] = pd.to_numeric(dm.AgeatEntry, errors="coerce")
DEMO = dm[["OASISID", "female", "PTEDUCAT", "age_entry"]].dropna()

# 2. index visits and outcome
b4["MMSCORE"] = pd.to_numeric(b4.MMSE, errors="coerce")
b4["CDRSB"] = pd.to_numeric(b4.CDRSUM, errors="coerce")
cand = b4[(b4.CDRTOT == 0.5)][["OASISID", "d", "MMSCORE", "CDRSB"]].dropna().copy()
log("with an MCI-equivalent visit (CDR global = 0.5) and MMSE+CDR-SB", cand.OASISID.nunique(),
    f"{len(cand)} candidate visits")
cand = cand.reset_index(drop=True); cand["cid"] = np.arange(len(cand))

def attach(base, src, cols, tag):
    m = base[["cid", "OASISID", "d"]].merge(src, on="OASISID", suffixes=("", "_s"))
    m["delta"] = (m.d - m.d_s).abs()
    m = m[m.delta <= WINDOW].sort_values(["cid", "delta"]).drop_duplicates("cid")
    return base.merge(m[["cid"] + cols + ["d_s"]].rename(columns={"d_s": f"date_{tag}"}),
                      on="cid", how="left")

cand = attach(cand, b7, ["FAQTOTAL"], "faq")
cand = attach(cand, c1, ["LDELTOTAL"], "ldel")
cand = attach(cand, MRI, list(PAIR), "mri")
cand = attach(cand, AMY, ["CENTILOIDS", "tracer"], "amy")
cand = cand.merge(DEMO, on="OASISID", how="left")
cand["age"] = cand.age_entry + cand.d / 365.25

DATES = ["date_faq", "date_ldel", "date_mri", "date_amy"]
cand["t0"] = cand[DATES + ["d"]].max(axis=1)

hist = {k: v.sort_values("d")[["d", "CDRTOT"]] for k, v in b4.groupby("OASISID")}
def label(pid, t0):
    if pd.isna(t0):
        return "incomplete"
    g = hist[pid]
    if ((g.CDRTOT >= 1) & (g.d <= t0)).any():
        return "already_dementia"
    fut = g[g.d > t0]
    if ((fut.CDRTOT >= 1) & (fut.d <= t0 + HORIZON)).any():
        return "converter"
    if (fut.d >= t0 + HORIZON - TOL).any():
        return "non-converter"
    return "censored"
cand["label"] = [label(p, t) for p, t in zip(cand.OASISID, cand.t0)]

FEAT = ["age", "female", "PTEDUCAT", "MMSCORE", "CDRSB", "FAQTOTAL", "LDELTOTAL"] + list(PAIR) + ["CENTILOIDS"]
step = cand[cand[["age", "female", "PTEDUCAT"]].notna().all(axis=1)]
log("+ demographics", step.OASISID.nunique())
step = step[step[["FAQTOTAL", "LDELTOTAL"]].notna().all(axis=1)]
log(f"+ FAQ and Logical Memory II within +/-{WINDOW} d", step.OASISID.nunique())
step = step[step[list(PAIR)].notna().all(axis=1)]
log(f"+ FreeSurfer MRI (QC passed) within +/-{WINDOW} d", step.OASISID.nunique())
step = step[step.CENTILOIDS.notna()]
log(f"+ amyloid PET Centiloid within +/-{WINDOW} d", step.OASISID.nunique())
step = step[step.label != "already_dementia"]
log("- already at CDR >= 1 by the prediction origin", step.OASISID.nunique())
res = step[step.label.isin(["converter", "non-converter"])]
log("+ resolvable 24-month outcome  =  OASIS-3 CHECK SET", res.OASISID.nunique(),
    f"censored and excluded: {step[~step.OASISID.isin(res.OASISID)].OASISID.nunique()}")
oa = res.sort_values(["OASISID", "d"]).drop_duplicates("OASISID").copy()
oa["converted"] = (oa.label == "converter").astype(int)
log("   converters", int(oa.converted.sum()))
log("   non-converters", int((1 - oa.converted).sum()))

# 3. freeze the ADNI model
adni = pd.read_csv(DERIVED / "adni_analysis_dataset_primary.csv")
ya = adni.converted.to_numpy(int)
print(f"\nADNI training set: n={len(adni)}, converters={ya.sum()}")

frozen, coefs = {}, []
for name, cols in TRANSPORT.items():
    gs = GridSearchCV(ridge(), RIDGE_GRID, scoring="roc_auc", n_jobs=1,
                      cv=StratifiedKFold(5, shuffle=True, random_state=0))
    gs.fit(adni[cols].to_numpy(float), ya)
    frozen[name] = gs.best_estimator_
    sc, clf = gs.best_estimator_.named_steps["sc"], gs.best_estimator_.named_steps["clf"]
    for c, w, mu, sd in zip(cols, clf.coef_[0], sc.mean_, np.sqrt(sc.var_)):
        coefs.append({"set": name, "variable": c, "coef_standardised": float(w),
                      "adni_mean": float(mu), "adni_sd": float(sd),
                      "C": float(gs.best_params_["clf__C"])})
    coefs.append({"set": name, "variable": "(intercept)", "coef_standardised": float(clf.intercept_[0]),
                  "adni_mean": np.nan, "adni_sd": np.nan, "C": float(gs.best_params_["clf__C"])})
    print(f"  frozen {name:18s} C={gs.best_params_['clf__C']:<6g} "
          f"apparent ADNI AUC {roc_auc_score(ya, gs.best_estimator_.predict_proba(adni[cols].to_numpy(float))[:,1]):.3f}")
pd.DataFrame(coefs).to_csv(RESULTS / f"oasis3_frozen_coefficients{SUF}.csv", index=False)

# honest ADNI reference on the SAME reduced feature set, cross-validated
print("\nADNI, cross-validated, reduced (transportable) feature set:")
adni_ref, adni_oof = [], {}
for name, cols in TRANSPORT.items():
    _, p = run_cv(adni[cols].to_numpy(float), ya, "ridge", N_REPEATS_RIDGE)
    adni_oof[name] = p
    adni_ref.append({"cohort": "ADNI (cross-validated)", "set": name, "n": len(adni),
                     "events": int(ya.sum()), **metrics(ya, p)})
    print(f"  {name:18s} AUC {adni_ref[-1]['AUC']:.3f}  cal slope {adni_ref[-1]['cal_slope']:.2f}")
r_adni = paired_bootstrap(ya, adni_oof["T-B  + MRI"], adni_oof["T-C  + amyloid"], seed=10)
print(f"  dAUC(T-C - T-B) in ADNI: {r_adni['delta']:+.4f} [{r_adni['lo']:+.4f}, {r_adni['hi']:+.4f}]")

# 4. apply, no refitting
yo = oa.converted.to_numpy(int)
print(f"\nOASIS-3 check set: n={len(oa)}, converters={yo.sum()} ({yo.mean()*100:.1f}%)")
rows, oas_oof = list(adni_ref), {}
for name, cols in TRANSPORT.items():
    p = frozen[name].predict_proba(oa[cols].to_numpy(float))[:, 1]
    oas_oof[name] = p
    rows.append({"cohort": "OASIS-3 (frozen ADNI model)", "set": name, "n": len(oa),
                 "events": int(yo.sum()), **metrics(yo, p)})
    print(f"  {name:18s} AUC {rows[-1]['AUC']:.3f}  Brier {rows[-1]['Brier']:.3f}  "
          f"cal slope {rows[-1]['cal_slope']:.2f}  intercept {rows[-1]['cal_intercept']:+.2f}")
r_oas = paired_bootstrap(yo, oas_oof["T-B  + MRI"], oas_oof["T-C  + amyloid"], seed=11)
print(f"  dAUC(T-C - T-B) in OASIS-3: {r_oas['delta']:+.4f} "
      f"[{r_oas['lo']:+.4f}, {r_oas['hi']:+.4f}]  p={r_oas['boot_p']:.3f}")

# diagnostic: refit inside OASIS-3. Separates "the signal is absent" from "the model did not
# travel". Clearly labeled; it is NOT the external check.
print("\nDIAGNOSTIC ONLY - refitted inside OASIS-3 (not an external validation):")
refit_oof = {}
for name, cols in TRANSPORT.items():
    _, p = run_cv(oa[cols].to_numpy(float), yo, "ridge", N_REPEATS_RIDGE)
    refit_oof[name] = p
    rows.append({"cohort": "OASIS-3 (refitted, diagnostic)", "set": name, "n": len(oa),
                 "events": int(yo.sum()), **metrics(yo, p)})
    print(f"  {name:18s} AUC {rows[-1]['AUC']:.3f}")
r_refit = paired_bootstrap(yo, refit_oof["T-B  + MRI"], refit_oof["T-C  + amyloid"], seed=12)
print(f"  dAUC(T-C - T-B) refitted: {r_refit['delta']:+.4f} [{r_refit['lo']:+.4f}, {r_refit['hi']:+.4f}]")

# 5. write
pd.DataFrame(rows).to_csv(RESULTS / f"oasis3_performance{SUF}.csv", index=False)
pd.DataFrame([{"comparison": "ADNI cross-validated", **r_adni},
              {"comparison": "OASIS-3 frozen ADNI model", **r_oas},
              {"comparison": "OASIS-3 refitted (diagnostic)", **r_refit}]
             ).to_csv(RESULTS / f"oasis3_contrasts{SUF}.csv", index=False)
pd.DataFrame(ATTR).to_csv(RESULTS / f"oasis3_build_attrition{SUF}.csv", index=False)
keep = ["OASISID", "d", "t0", "label", "converted"] + FEAT + ["tracer"]
oa[keep].to_csv(DERIVED / f"oasis3_check_dataset{SUF}.csv", index=False)

# distribution shift, the thing most likely to explain a transport failure
shift = []
for v in FEAT:
    shift.append({"variable": v, "ADNI_mean": adni[v].mean(), "ADNI_sd": adni[v].std(),
                  "OASIS_mean": oa[v].mean(), "OASIS_sd": oa[v].std(),
                  "std_mean_diff": (oa[v].mean() - adni[v].mean()) /
                                   np.sqrt((adni[v].var() + oa[v].var()) / 2)})
sh = pd.DataFrame(shift)
sh.to_csv(RESULTS / f"oasis3_distribution_shift{SUF}.csv", index=False)
print("\nLargest standardized differences between cohorts:")
print(sh.reindex(sh.std_mean_diff.abs().sort_values(ascending=False).index)
        .head(6)[["variable", "ADNI_mean", "OASIS_mean", "std_mean_diff"]].round(3).to_string(index=False))
print(f"\nSaved 5 files to {RESULTS}")
