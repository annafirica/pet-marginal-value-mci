"""
03_build_dataset.py - build the ADNI analysis dataset.

Implements pre-registration v1.0 ("Pre-registration: Marginal Predictive Value of PET in MCI").
Every rule below is taken from that document; nothing here is chosen after seeing an outcome model.

Key design points
-----------------
* Index visit  : a visit with DXSUM.DIAGNOSIS == 2 (MCI). Codes 1=CN, 2=MCI, 3=Dementia, 10=TEAM
                 (TEAM phase excluded) - sourced from DATADIC, not assumed.
* Window       : every predictor must be measured within +/- WINDOW days of the index visit.
* Prediction   : t0 = max(index visit date, all predictor measurement dates). The outcome clock
  origin         starts at t0, so no predictor - and no eligibility determination - can post-date
                 the start of prediction.
* Outcome      : converter    = DIAGNOSIS==3 at a visit in (t0, t0+HORIZON]
                 non-converter= no such visit AND a diagnosis visit at >= t0+HORIZON-TOL
                 censored     = neither (excluded from the analysis set, counted in attrition)
* One row/subj : earliest candidate index visit that is complete and resolvable.
* Common sample: the analysis set requires cognition + MRI + amyloid PET + FDG PET, so sets
                 A/B/C/C'/C'' are all estimated in the same people and a difference between them
                 cannot be a difference in case mix. Set D (CSF+APOE) is a separate smaller sample.

Outputs (to results/)
  adni_analysis_dataset.csv   one row per subject
  adni_build_attrition.csv    subject counts at each construction step
"""
import os, sys, json, warnings
from pathlib import Path
import numpy as np
import pandas as pd

warnings.filterwarnings("ignore")

# paths
PROJECT = Path(os.environ.get("PMV_PROJECT", "/Users/annafirica/Documents/UTD/Projects/pet-marginal-value-mci"))
RAW = PROJECT / "data" / "adni_raw"
RESULTS = PROJECT / "results" # aggregate outputs - safe to commit
DERIVED = PROJECT / "derived" # subject-level data - gitignored, never committed
RESULTS.mkdir(parents=True, exist_ok=True)
DERIVED.mkdir(parents=True, exist_ok=True)
assert RAW.exists(), f"Data folder not found: {RAW}"
SUFFIX = "_28Sep2026"

# variants, selected by environment variable (primary = all defaults)
WINDOW = int(os.environ.get("PMV_WINDOW", 365)) # sensitivity 1: 180
HORIZON = 730 # 24 months
TOL = 60 # grace on the follow-up requirement
ANCHOR = os.environ.get("PMV_ANCHOR", "origin") # sensitivity 6: "index"
AMYQC = os.environ.get("PMV_AMYQC",  "strict") # sensitivity 3: "relaxed"
MRIQC = os.environ.get("PMV_MRIQC",  "default") # sensitivity 2: "pass"
EVENT = os.environ.get("PMV_EVENT",  "single") # sensitivity 4: "two"
INDEXR = os.environ.get("PMV_INDEX",  "resolvable")  # sensitivity 5: "first"
# PMV_PET selects which PET tracer(s) the common sample must contain: both (default, the v1 sample), amy (amyloid only), fdg (FDG only)
# Requiring both tracers cost 215 subjects in v1. A per-tracer common sample keeps every rung of
# a comparison on the SAME people while recovering the subjects who lack the other tracer.
PET = os.environ.get("PMV_PET", "both")
assert PET in ("both", "amy", "fdg"), "PMV_PET must be both, amy or fdg"
TAG = os.environ.get("PMV_TAG", "primary" if PET == "both" else f"pet_{PET}")
print(f"variant: window={WINDOW} anchor={ANCHOR} amyqc={AMYQC} mriqc={MRIQC} "
      f"event={EVENT} index={INDEXR} -> tag={TAG}")

def rd(name):
    return pd.read_csv(RAW / f"{name}{SUFFIX}.csv", low_memory=False)

def dt(s):
    return pd.to_datetime(s, errors="coerce")

def nonneg(df, cols):
    """ADNI codes missing as -4 (and sometimes -1). Every score/volume here is non-negative."""
    for c in cols:
        df[c] = pd.to_numeric(df[c], errors="coerce")
        df.loc[df[c] < 0, c] = np.nan
    return df

ATTR = []
def log(step, n, note=""):
    ATTR.append({"step": step, "subjects": int(n), "note": note})
    print(f"{n:6d}  {step}" + (f"   [{note}]" if note else ""))

# 1. Diagnosis backbone
dx = rd("DXSUM")[["RID", "PTID", "PHASE", "EXAMDATE", "DIAGNOSIS"]].copy()
dx = dx[dx.PHASE != "TEAM"]
dx["d"] = dt(dx.EXAMDATE)
dx = dx.dropna(subset=["d"])
dx = dx[dx.DIAGNOSIS.isin([1, 2, 3])]
log("ADNI participants with >=1 coded diagnosis visit", dx.RID.nunique())

cand = dx[dx.DIAGNOSIS == 2][["RID", "PTID", "PHASE", "d"]].copy()
log("with >=1 MCI visit (candidate index visits)", cand.RID.nunique(),
    f"{len(cand)} candidate visits")

# per-subject diagnosis history, for labeling
hist = {r: g[["d", "DIAGNOSIS"]].sort_values("d").reset_index(drop=True)
        for r, g in dx.groupby("RID")}

# 2. Predictor sources, each as (RID, date, values)
def cog(table, col, datecol="VISDATE"):
    d = rd(table)[["RID", datecol, col]].copy()
    d = nonneg(d, [col])
    d["d"] = dt(d[datecol])
    return d.dropna(subset=["d", col])[["RID", "d", col]]

COG = {
    "MMSCORE": cog("MMSE", "MMSCORE"),
    "CDRSB": cog("CDR", "CDRSB"),
    "ADAS13": cog("ADAS", "TOTAL13").rename(columns={"TOTAL13": "ADAS13"}),
    "FAQTOTAL": cog("FAQ", "FAQTOTAL"),
    "LDELTOTAL": cog("NEUROBAT", "LDELTOTAL"),
}

# MRI: UCSFFSX7 only (single FreeSurfer version, spans every ADNI phase)
ST = {"hippo": ["ST29SV", "ST88SV"], "entor": ["ST24CV", "ST83CV"],
      "midtemp": ["ST40CV", "ST99CV"], "inftemp": ["ST32CV", "ST91CV"]}
ICV = "ST10CV"
fs = rd("UCSFFSX7")
if MRIQC == "pass":
    fs = fs[fs.OVERALLQC == "Pass"] # QC-rated subset only
else:
    fs = fs[~fs.OVERALLQC.isin(["Fail", "Hippocampus Only"])]
need = [c for v in ST.values() for c in v] + [ICV]
fs = nonneg(fs, need).dropna(subset=need)
fs["d"] = dt(fs.EXAMDATE)
fs = fs.dropna(subset=["d"])
for k, (l, r_) in ST.items():
    fs[k] = (fs[l] + fs[r_]) / fs[ICV] # ICV-normalized bilateral volume
fs["FS_3T"] = (fs.FIELD_STRENGTH == "3T").astype(int)
fs["FS_V741"] = (fs.FSVER == "7.4.1").astype(int)
MRI = fs[["RID", "d", "IMAGEUID"] + list(ST) + ["FS_3T", "FS_V741"]].copy()

# Amyloid PET: Centiloid, QC pass
am = rd("UCBERKELEY_AMY_6MM")
ok = [2] if AMYQC == "strict" else [2, 1, -1]
am = am[am.qc_flag.isin(ok) & am.CENTILOIDS.notna()].copy()
am["d"] = dt(am.SCANDATE)
AMY = am.dropna(subset=["d"])[["RID", "d", "CENTILOIDS", "TRACER"]]

# FDG PET: MetaROI / Top50PonsVermis 
fg = rd("UCBERKELEYFDG_8mm_02_17_23")
fg = fg[fg.ROINAME.isin(["MetaROI", "Top50PonsVermis"])]
fg = fg.pivot_table(index=["RID", "EXAMDATE"], columns="ROINAME", values="MEAN").reset_index()
fg = fg.dropna(subset=["MetaROI", "Top50PonsVermis"])
fg = fg[fg.Top50PonsVermis > 0]
fg["FDG_SUVR"] = fg.MetaROI / fg.Top50PonsVermis
fg["d"] = dt(fg.EXAMDATE)
FDG = fg.dropna(subset=["d"])[["RID", "d", "FDG_SUVR"]]

# CSF (set D)
cs = rd("UPENNBIOMK_ROCHE_ELECSYS")
cs = nonneg(cs, ["ABETA42", "TAU", "PTAU"]).dropna(subset=["ABETA42", "TAU", "PTAU"])
cs["d"] = dt(cs.EXAMDATE)
CSF = cs.dropna(subset=["d"])[["RID", "d", "ABETA42", "TAU", "PTAU"]]

# Plasma p-tau217 (v3 exploratory). Fujirebio Lumipulse G1200, pg/mL. Not a predictor in any
# v1/v2 model and NOT part of t0: a plasma value is only used when it was drawn on or before t0.
pl = rd("UPENN_PLASMA_FUJIREBIO_QUANTERIX")[["RID", "EXAMDATE", "pT217_F", "Comment"]].copy()
pl = nonneg(pl, ["pT217_F"]).dropna(subset=["pT217_F"])
pl["d"] = dt(pl.EXAMDATE)
pl["plasma_batch3_flag"] = pl.Comment.fillna("").str.contains("Batch 3").astype(int)
PLASMA = pl.dropna(subset=["d"])[["RID", "d", "pT217_F", "plasma_batch3_flag"]]

# subject-level: demographics, APOE
pt = rd("PTDEMOG")[["RID", "PTGENDER", "PTDOB", "PTEDUCAT"]].copy()
pt["PTGENDER"] = pd.to_numeric(pt.PTGENDER, errors="coerce")
pt.loc[~pt.PTGENDER.isin([1, 2]), "PTGENDER"] = np.nan
pt = nonneg(pt, ["PTEDUCAT"])
pt["dob"] = dt(pt.PTDOB.astype(str).str.strip(), )
DEMO = (pt.sort_values("RID").groupby("RID")
          .agg(PTGENDER=("PTGENDER", "first"), PTEDUCAT=("PTEDUCAT", "first"), dob=("dob", "first")))
DEMO = DEMO.dropna(subset=["PTGENDER", "PTEDUCAT", "dob"]).reset_index()

ap = rd("APOERES")[["RID", "GENOTYPE"]].dropna()
ap["APOE4"] = ap.GENOTYPE.astype(str).str.count("4")
APOE = ap.groupby("RID").APOE4.first().reset_index()

# 3. Attach nearest measurement within the window to every candidate index visit
cand = cand.reset_index(drop=True)
cand["cid"] = np.arange(len(cand))

def attach(base, src, cols, tag, tiebreak=None):
    """Nearest src row to each candidate index visit, within +/- WINDOW days."""
    m = base[["cid", "RID", "d"]].merge(src, on="RID", suffixes=("", "_s"))
    m["delta"] = (m.d - m.d_s).dt.days.abs()
    m = m[m.delta <= WINDOW]
    order = ["cid", "delta"] + ([tiebreak] if tiebreak else [])
    m = m.sort_values(order).drop_duplicates("cid")
    keep = ["cid"] + cols + ["d_s"]
    out = m[keep].rename(columns={"d_s": f"date_{tag}"})
    return base.merge(out, on="cid", how="left")

for name, tbl in COG.items():
    cand = attach(cand, tbl, [name], f"cog_{name}")
cand = attach(cand, MRI, list(ST) + ["FS_3T", "FS_V741"], "mri", tiebreak="IMAGEUID")
cand = attach(cand, AMY, ["CENTILOIDS", "TRACER"], "amy")
cand = attach(cand, FDG, ["FDG_SUVR"], "fdg")
cand = attach(cand, CSF, ["ABETA42", "TAU", "PTAU"], "csf")
cand = attach(cand, PLASMA, ["pT217_F", "plasma_batch3_flag"], "plasma")
cand = cand.merge(DEMO, on="RID", how="left").merge(APOE, on="RID", how="left")

A_COG = list(COG)
DATE_A  = [f"date_cog_{c}" for c in A_COG]
DATE_BC = DATE_A + ["date_mri"] + {"both": ["date_amy", "date_fdg"], "amy": ["date_amy"], "fdg": ["date_fdg"]}[PET]

cand["age"] = (cand.d - cand.dob).dt.days / 365.25
cand["female"] = (cand.PTGENDER == 2).astype(float)

# 4. Prediction origin and outcome label
if ANCHOR == "index":
    # sensitivity 6, run deliberately: the biased design, clock at the index visit
    cand["t0"] = cand["d"].where(cand[DATE_BC].notna().all(axis=1))
else:
    cand["t0"] = cand[DATE_BC + ["d"]].max(axis=1)   # NaT if any component is missing
# NOTE: the index visit date "d" is included in the max. The MCI diagnosis at the index visit is
# itself an eligibility determination, so starting the clock before it would let the cohort
# definition look ahead. This makes t0 >= index date always, and is strictly more conservative
# than taking the max over measurement dates alone.

def label_row(rid, t0):
    if pd.isna(t0):
        return "incomplete"
    g = hist[rid]
    if ((g.DIAGNOSIS == 3) & (g.d <= t0)).any():
        return "already_dementia"
    fut = g[g.d > t0].reset_index(drop=True)
    inwin = fut[(fut.DIAGNOSIS == 3) & (fut.d <= t0 + pd.Timedelta(days=HORIZON))]
    if len(inwin):
        if EVENT == "single":
            return "converter"
        # sensitivity 4: require a second consecutive dementia visit to confirm
        i = int(inwin.index[0])
        if i + 1 < len(fut) and fut.DIAGNOSIS.iloc[i + 1] == 3:
            return "converter"
        return "censored"          # unconfirmed single dementia visit
    if (fut.d >= t0 + pd.Timedelta(days=HORIZON - TOL)).any():
        return "non-converter"
    return "censored"

cand["label"] = [label_row(r, t) for r, t in zip(cand.RID, cand.t0)]

# 5. Attrition and one-row-per-subject selection
have = lambda df, cols: df[cols].notna().all(axis=1)
step = cand[have(cand, ["age", "female", "PTEDUCAT"])]
log("+ demographics complete", step.RID.nunique())
step = step[have(step, A_COG)]
log(f"+ all 5 cognitive measures within +/-{WINDOW} d", step.RID.nunique())
step = step[have(step, list(ST))]
log(f"+ FreeSurfer 7 MRI within +/-{WINDOW} d", step.RID.nunique())
step_amy = step[have(step, ["CENTILOIDS"])]
log(f"+ amyloid PET (Centiloid, QC pass) within +/-{WINDOW} d", step_amy.RID.nunique())
step_fdg = step[have(step, ["FDG_SUVR"])]
log(f"  (alternative) + FDG PET within +/-{WINDOW} d", step_fdg.RID.nunique())
if PET == "both":
    full = step_amy[have(step_amy, ["FDG_SUVR"])]
    log("+ BOTH PET tracers = common sample for A/B/C/C'", full.RID.nunique())
elif PET == "amy":
    full = step_amy
    log("+ amyloid PET only = common sample for the amyloid ladder", full.RID.nunique())
else:
    full = step_fdg
    log("+ FDG PET only = common sample for the FDG ladder", full.RID.nunique())

full = full[full.label != "already_dementia"]
log("- already demented at the prediction origin", full.RID.nunique())

resolvable = full[full.label.isin(["converter", "non-converter"])]
cens_only  = full[~full.RID.isin(resolvable.RID)]
log("+ resolvable 24-month outcome  =  ANALYSIS SET", resolvable.RID.nunique(),
    f"censored and excluded: {cens_only.RID.nunique()}")

# earliest resolvable candidate per subject
if INDEXR == "first":
    # sensitivity 5: index = the earliest complete candidate, resolvable or not
    an = full.sort_values(["RID", "d"]).drop_duplicates("RID")
    an = an[an.label.isin(["converter", "non-converter"])].copy()
else:
    an = resolvable.sort_values(["RID", "d"]).drop_duplicates("RID").copy()
an["converted"] = (an.label == "converter").astype(int)
log("   of which converters", int(an.converted.sum()))
log("   of which non-converters", int((1 - an.converted).sum()))

# set D subsample
anD = an[have(an, ["ABETA42", "TAU", "PTAU", "APOE4"])]
log("Set D subsample (CSF + APOE present)", anD.RID.nunique(),
    f"converters: {int(anD.converted.sum())}")

# incorporation-bias flag: amyloid result disclosed before the outcome window closed
# ADNI began disclosing amyloid status to some participants in ADNI4. If a subject's result was
# disclosed before their 24-month window closed, a later clinical dementia diagnosis could have
# been influenced by the very biomarker under test. Pre-registered sensitivity analysis.
disc = rd("AMYDISC")[["RID", "VISDATE"]].copy()
disc["dd"] = dt(disc.VISDATE)
disc = disc.dropna(subset=["dd"]).groupby("RID").dd.min().reset_index().rename(columns={"dd": "disclose_date"})
an = an.merge(disc, on="RID", how="left")
an["disclosed_in_window"] = (
    an.disclose_date.notna() & (an.disclose_date <= an.t0 + pd.Timedelta(days=HORIZON))
).astype(int)
log("   of analysis set: amyloid disclosed before the window closed", int(an.disclosed_in_window.sum()),
    "excluded in the disclosure sensitivity analysis")

# 5b. Time-to-event cohort (v3 secondary analysis; see design/ANALYSIS_PLAN.md 5.5)
# Earliest complete, not-yet-demented candidate per subject, WITHOUT requiring a resolvable
# outcome. Time = days from t0 to the first dementia diagnosis, censored at the last diagnosis
# visit, administratively censored at HORIZON. Written to its own files; nothing above changes.
if ANCHOR == "origin" and EVENT == "single" and INDEXR == "resolvable" and WINDOW == 365:
    sv = full.sort_values(["RID", "d"]).drop_duplicates("RID").copy()
    def surv(rid, t0):
        g = hist[rid]; fut = g[g.d > t0]
        if fut.empty:
            return np.nan, np.nan
        dem = fut[fut.DIAGNOSIS == 3]
        if len(dem) and (dem.d.iloc[0] - t0).days <= HORIZON:
            return float((dem.d.iloc[0] - t0).days), 1
        last = (fut.d.max() - t0).days
        if len(dem): # dementia after the horizon: censor at horizon
            last = HORIZON
        return float(min(last, HORIZON)), 0
    tt = [surv(r, t) for r, t in zip(sv.RID, sv.t0)]
    sv["time_days"] = [a for a, _ in tt]; sv["event"] = [b for _, b in tt]
    s_att = [{"step": "earliest complete, not-yet-demented candidate per subject", "subjects": len(sv)}]
    sv = sv.dropna(subset=["time_days"])
    s_att.append({"step": "with >=1 diagnosis visit after t0", "subjects": len(sv)})
    s_att.append({"step": "events within 730 d", "subjects": int(sv.event.sum())})
    s_att.append({"step": "also in the binary analysis set", "subjects": int(sv.RID.isin(an.RID).sum())})
    sv["event"] = sv.event.astype(int)
    sv["site"] = sv.PTID.astype(str).str.split("_").str[0]
    scols = (["RID", "site", "PHASE", "t0", "time_days", "event", "age", "female", "PTEDUCAT"] + A_COG
             + list(ST) + ["FS_3T", "FS_V741", "CENTILOIDS", "FDG_SUVR"])
    sv[scols].to_csv(DERIVED / f"adni_survival_{TAG}.csv", index=False)
    pd.DataFrame(s_att).to_csv(RESULTS / f"adni_survival_attrition_{TAG}.csv", index=False)
    print("survival cohort:", s_att)

# censored comparison, for the selection check required by the plan
cens = cens_only.sort_values(["RID", "d"]).drop_duplicates("RID")

# 6. Write out
an["site"]  = an.PTID.astype(str).str.split("_").str[0]
an["in_D"]  = an.RID.isin(anD.RID).astype(int)
an["origin_minus_index_days"] = (an.t0 - an.d).dt.days
cols = (["RID", "PTID", "site", "PHASE", "d", "t0", "origin_minus_index_days",
         "label", "converted", "in_D",
         "age", "female", "PTEDUCAT"] + A_COG + list(ST) + ["FS_3T", "FS_V741",
        "CENTILOIDS", "TRACER", "FDG_SUVR", "ABETA42", "TAU", "PTAU", "APOE4",
        "disclosed_in_window", "pT217_F", "plasma_batch3_flag", "date_plasma"]
        + DATE_BC)
an[cols].rename(columns={"d": "index_date"}).to_csv(DERIVED / f"adni_analysis_dataset_{TAG}.csv", index=False)

cens_cols = ["RID", "age", "female", "PTEDUCAT", "MMSCORE", "CENTILOIDS"]
cens[cens_cols].to_csv(DERIVED / f"adni_censored_excluded_{TAG}.csv", index=False)

pd.DataFrame(ATTR).to_csv(RESULTS / f"adni_build_attrition_{TAG}.csv", index=False)

print("\n--- analysis set summary ---")
print(f"n = {len(an)},  converters = {int(an.converted.sum())} "
      f"({an.converted.mean()*100:.1f}%),  sites = {an.site.nunique()}")
print("phase:", an.PHASE.value_counts().to_dict())
print("tracer:", an.TRACER.value_counts().to_dict())
print("origin minus index (days):", an.origin_minus_index_days.describe()[["min","25%","50%","75%","max"]].round(0).to_dict())
print("\nSaved:", DERIVED / f"adni_analysis_dataset_{TAG}.csv")
