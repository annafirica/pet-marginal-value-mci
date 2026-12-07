"""
ADNI cohort attrition for: marginal predictive value of PET over MRI + cognition in MCI progression.
EXPLORATORY COUNTS ONLY - draft definitions; fix them in the pre-registration before modeling.

Definitions (draft)
- Diagnosis: DXSUM.DIAGNOSIS  1=CN, 2=MCI, 3=Dementia (10 = TEAM cohort code, ignored)
- Candidate index visit = any visit with DIAGNOSIS == 2 (MCI)
- Modalities must fall within +/- WINDOW days of the index visit date (EXAMDATE):
    Cognition (A): MMSE and CDR (VISDATE)
    MRI (B): UCSF FreeSurfer, any of 4 versions (FSX_11_02_15, FSX51, FSX6, FSX7), OVERALLQC == 'Pass'
             (sensitivity: OVERALLQC != 'Fail', which also admits not-yet-QC'd ADNI3/4 rows)
    Amyloid PET (C): UC Berkeley AMY_6MM, CENTILOIDS present (tracers FBP=AV45, FBB, NAV)
    FDG PET (C'): UC Berkeley FDG 8mm (MetaROI rows)
    CSF (D): UPENN Roche Elecsys with ABETA42 present   ;  APOE: APOERES genotype exists (subject level)
- Outcome horizon HORIZON=730 d: converter = dementia (DIAGNOSIS==3) at a later visit within horizon;
  non-converter = no dementia through a visit at >= index+HORIZON-TOL; censored otherwise (excluded).
- A subject is counted if ANY of their MCI visits satisfies all criteria; the earliest resolvable one is used.
"""
import warnings
import pandas as pd
warnings.filterwarnings("ignore")
import os
from pathlib import Path
# paths
PROJECT = Path(os.environ.get("PMV_PROJECT", "/Users/annafirica/Documents/UTD/Projects/pet-marginal-value-mci"))
D = PROJECT / "data" / "adni_raw"
RESULTS = PROJECT / "results"
RESULTS.mkdir(parents=True, exist_ok=True)
assert D.exists(), f"Data folder not found: {D}"
print("Reading from:", D); print("Writing to:  ", RESULTS)
HORIZON, TOL = 730, 60
def rd(f): return pd.read_csv(D / f"{f}_28Sep2026.csv", low_memory=False)
def dt(s): return pd.to_datetime(s, errors="coerce")

dx = rd("DXSUM")[["RID","EXAMDATE","DIAGNOSIS"]]; dx["d"]=dt(dx.EXAMDATE); dx=dx.dropna(subset=["d"])
dx = dx[dx.DIAGNOSIS.isin([1,2,3])]
def visit_dates(table):
    """(RID, visit date) for every dated visit in an ADNI assessment table."""
    x = rd(table)[["RID","VISDATE"]]; x["d"] = dt(x.VISDATE)
    return x.dropna(subset=["d"])[["RID","d"]]
mmse = visit_dates("MMSE")
cdr  = visit_dates("CDR")
def fs_all(non_fail):
    out=[]
    for f,dc in (("UCSFFSX_11_02_15","EXAMDATE"),("UCSFFSX51_11_08_19","EXAMDATE"),("UCSFFSX6","EXAMDATE"),("UCSFFSX7","EXAMDATE")):
        x = rd(f)[["RID",dc,"OVERALLQC"]]; x["d"]=dt(x[dc])
        x = x[(x.OVERALLQC!="Fail")] if non_fail else x[x.OVERALLQC=="Pass"]
        out.append(x.dropna(subset=["d"])[["RID","d"]])
    return pd.concat(out).drop_duplicates()
am = rd("UCBERKELEY_AMY_6MM"); am=am[am.CENTILOIDS.notna()]; am["d"]=dt(am.SCANDATE); am=am.dropna(subset=["d"])[["RID","d","TRACER"]]
fdg = rd("UCBERKELEYFDG_8mm_02_17_23")[["RID","EXAMDATE"]].drop_duplicates(); fdg["d"]=dt(fdg.EXAMDATE); fdg=fdg.dropna(subset=["d"])[["RID","d"]]
cs = rd("UPENNBIOMK_ROCHE_ELECSYS"); cs=cs[cs.ABETA42.notna()]; cs["d"]=dt(cs.EXAMDATE); cs=cs.dropna(subset=["d"])[["RID","d"]]
apoe = set(rd("APOERES").RID)

def near(idx, other, w):
    m = idx[["RID","d"]].reset_index().merge(other, on="RID", suffixes=("","_o"))
    ok = m[(m.d-m.d_o).abs() <= pd.Timedelta(days=w)]["index"].unique()
    return idx.index.isin(ok)

dxs = {r: g.sort_values("d") for r,g in dx.groupby("RID")}
def label(rid, d0):
    g = dxs[rid]; fut = g[g.d > d0]
    within = fut[fut.d <= d0+pd.Timedelta(days=HORIZON)]
    if (within.DIAGNOSIS==3).any(): return "converter"
    if (fut.d >= d0+pd.Timedelta(days=HORIZON-TOL)).any(): return "non-converter"
    return "censored"

def run(w, mri_nonfail=False):
    mri = fs_all(mri_nonfail)
    idx = dx[dx.DIAGNOSIS==2][["RID","d"]].copy()
    idx["cog"] = near(idx,mmse,w) & near(idx,cdr,w)
    idx["mri"] = near(idx,mri,w); idx["amy"]=near(idx,am,w); idx["fdg"]=near(idx,fdg,w); idx["csf"]=near(idx,cs,w)
    idx["apoe"] = idx.RID.isin(apoe)
    idx["lab"] = [label(r,d) for r,d in zip(idx.RID, idx.d)]
    defs = {
      "A: MCI + cognition (MMSE, CDR)": idx.cog,
      "B: A + FreeSurfer MRI": idx.cog&idx.mri,
      "C (amyloid): B + amyloid PET": idx.cog&idx.mri&idx.amy,
      "C' (FDG): B + FDG PET": idx.cog&idx.mri&idx.fdg,
      "C'' (both): B + amyloid + FDG": idx.cog&idx.mri&idx.amy&idx.fdg,
      "D: C (amyloid) + CSF (Elecsys) + APOE": idx.cog&idx.mri&idx.amy&idx.csf&idx.apoe,
    }
    rows=[("MCI subjects (any MCI visit)", idx.RID.nunique(), None,None,None)]
    for name,mask in defs.items():
        s = idx[mask]
        lab = s[s.lab!="censored"].sort_values(["RID","d"]).drop_duplicates("RID")
        cen = s[~s.RID.isin(lab.RID)].RID.nunique()
        rows.append((name, s.RID.nunique(), int((lab.lab=="converter").sum()), int((lab.lab=="non-converter").sum()), cen))
    t = pd.DataFrame(rows, columns=["cohort","subjects with modalities","converters","non-converters","censored (excluded)"]).set_index("cohort")
    # tracer split within cohort C
    s = idx[defs["C (amyloid): B + amyloid PET"]]; lab = s[s.lab!="censored"].sort_values(["RID","d"]).drop_duplicates("RID")
    m = lab.reset_index().merge(am, on="RID", suffixes=("","_a")); m = m[(m.d-m.d_a).abs()<=pd.Timedelta(days=w)]
    tr = m.groupby("TRACER").RID.nunique().to_dict()
    return t, tr

pd.set_option("display.width",220)
allt=[]
for w in (365,180,90):
    t,tr = run(w); print(f"\n=== window +/-{w} d (MRI QC Pass only) ===\n", t.to_string(), "\n  tracer split of resolvable cohort C (amyloid):", tr)
    t.columns=[f"{c} [{w}d]" for c in t.columns]; allt.append(t)
t,tr = run(365, mri_nonfail=True); print("\n=== SENSITIVITY: +/-365 d, MRI QC != Fail ===\n", t.to_string(), "\n  tracer:", tr)
t.columns=[f"{c} [365d, MRI not-Fail]" for c in t.columns]; allt.append(t)
pd.concat(allt,axis=1).to_csv(RESULTS / "adni_cohort_attrition.csv"); print("Saved:", RESULTS / "adni_cohort_attrition.csv")
