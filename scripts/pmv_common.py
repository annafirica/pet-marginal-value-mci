"""
pmv_common.py - shared machinery for the PET marginal-value analysis.

Everything that more than one script needs lives here: feature-set definitions, the nested
cross-validation loop, metrics, the paired bootstrap and DeLong's test. Keeping it in one place
means scripts 04-06 cannot silently diverge in how they cross-validate or how they resample.

Nothing in this file chooses an analysis. All choices are in the v1 analysis plan and in the
scripts that call these functions.
"""
import os, warnings
from pathlib import Path
import numpy as np
import pandas as pd
from sklearn.pipeline import Pipeline
from sklearn.preprocessing import StandardScaler
from sklearn.linear_model import LogisticRegression
from sklearn.ensemble import HistGradientBoostingClassifier
from sklearn.model_selection import StratifiedKFold, GridSearchCV
from sklearn.metrics import roc_auc_score, average_precision_score, brier_score_loss

warnings.filterwarnings("ignore")

PROJECT = Path(os.environ.get("PMV_PROJECT", "/Users/annafirica/Documents/UTD/Projects/pet-marginal-value-mci"))
RESULTS = PROJECT / "results" # aggregate outputs only - safe to commit
DERIVED = PROJECT / "derived" # subject-level data - gitignored, never committed
RAW  = PROJECT / "data" / "adni_raw"
OASIS = PROJECT / "data" / "oasis3_raw"
DERIVED.mkdir(parents=True, exist_ok=True)
RESULTS.mkdir(parents=True, exist_ok=True)

N_REPEATS_RIDGE = 20
N_REPEATS_BOOST = 5
N_BOOT = 2000

# feature sets
A  = ["age", "female", "PTEDUCAT", "MMSCORE", "CDRSB", "ADAS13", "FAQTOTAL", "LDELTOTAL"]
MR = ["hippo", "entor", "midtemp", "inftemp", "FS_3T", "FS_V741"]
SETS = {
    "A  cognition+demographics": A,
    "B  + MRI": A + MR,
    "C  + amyloid PET": A + MR + ["CENTILOIDS"],
    "C' + FDG PET": A + MR + ["FDG_SUVR"],
    "C\" + both tracers": A + MR + ["CENTILOIDS", "FDG_SUVR"],
}
SET_D  = A + MR + ["CENTILOIDS", "APOE4", "ABETA42", "TAU", "PTAU"]
A_LITE = ["age", "female", "PTEDUCAT", "MMSCORE", "ADAS13", "LDELTOTAL"]   # post-hoc, see 04
LITE = {"A-lite  cognition, no CDR-SB/FAQ": A_LITE,
        "B-lite  + MRI": A_LITE + MR,
        "C-lite  + amyloid PET": A_LITE + MR + ["CENTILOIDS"]}

# Variables that also exist in OASIS-3. ADAS13 and FDG have no OASIS counterpart; field strength
# and FreeSurfer version are ADNI bookkeeping. See 06_oasis3.py.
T_A = ["age", "female", "PTEDUCAT", "MMSCORE", "CDRSB", "FAQTOTAL", "LDELTOTAL"]
T_MR = ["hippo", "entor", "midtemp", "inftemp"]
TRANSPORT = {"T-A  cognition": T_A,
             "T-B  + MRI":     T_A + T_MR,
             "T-C  + amyloid": T_A + T_MR + ["CENTILOIDS"]}

RIDGE_GRID = {"clf__C": [0.001, 0.003, 0.01, 0.03, 0.1, 0.3, 1, 3, 10]}
BOOST_GRID = {"learning_rate": [0.03, 0.1], "max_leaf_nodes": [7, 15], "min_samples_leaf": [10, 20]}

def ridge():
    return Pipeline([("sc", StandardScaler()),
                     ("clf", LogisticRegression(penalty="l2", solver="lbfgs", max_iter=5000))])

def boost():
    return HistGradientBoostingClassifier(max_iter=200, early_stopping=True,
                                          validation_fraction=0.2, random_state=0)

def tuned(kind, seed, scoring="roc_auc"):
    """Inner-loop hyperparameter search. n_jobs=1 for ridge: the fits are tiny and process
    spawning costs more than it saves on a small machine.

    `scoring` defaults to AUC, which is what v1 used. AUC is invariant to the scale of the
    predicted probabilities, so selecting on it is indifferent to calibration and tends to choose
    heavy shrinkage. v2 passes "neg_log_loss" so the penalty is chosen for probability quality."""
    if kind == "ridge":
        return GridSearchCV(ridge(), RIDGE_GRID, scoring=scoring, n_jobs=1,
                            cv=StratifiedKFold(5, shuffle=True, random_state=seed))
    return GridSearchCV(boost(), BOOST_GRID, scoring=scoring, n_jobs=-1,
                        cv=StratifiedKFold(3, shuffle=True, random_state=seed))

def tuned_grouped(seed, scoring="neg_log_loss"):
    """Ridge with inner tuning folds GROUPED by subject. Used only by the refitting bootstraps, where a
    resample contains duplicated subjects: ungrouped inner folds would let copies of one person sit in
    both the inner training and validation folds and bias the penalty towards too little shrinkage.
    Call .fit(X, y, groups=g)."""
    from sklearn.model_selection import StratifiedGroupKFold
    return GridSearchCV(ridge(), RIDGE_GRID, scoring=scoring, n_jobs=1,
                        cv=StratifiedGroupKFold(5, shuffle=True, random_state=seed))

def run_cv(X, y, kind="ridge", n_repeats=N_REPEATS_RIDGE, scoring="roc_auc"):
    """Repeated stratified 5-fold CV with inner tuning inside every training fold.

    Folds depend only on y and the seed, so every feature set sees identical folds - which is what
    makes the paired comparison between sets legitimate.
    Returns (per-repeat AUCs, mean out-of-fold predicted probability per subject).
    """
    n = len(y)
    oof = np.zeros((n_repeats, n))
    for rep in range(n_repeats):
        for tr, te in StratifiedKFold(5, shuffle=True, random_state=rep).split(X, y):
            m = tuned(kind, rep, scoring)
            m.fit(X[tr], y[tr])
            oof[rep, te] = m.predict_proba(X[te])[:, 1]
    aucs = np.array([roc_auc_score(y, oof[r]) for r in range(n_repeats)])
    return aucs, oof.mean(axis=0)

# metrics
def calibration(y, p):
    """Slope and intercept of y regressed on the logit of p. Slope 1 / intercept 0 is perfect."""
    p = np.clip(p, 1e-6, 1 - 1e-6)
    lo = np.log(p / (1 - p)).reshape(-1, 1)
    f = LogisticRegression(penalty=None, solver="lbfgs", max_iter=1000).fit(lo, y)
    return float(f.coef_[0][0]), float(f.intercept_[0])

def metrics(y, p):
    sl, ic = calibration(y, p)
    return {"AUC": roc_auc_score(y, p), "AUPRC": average_precision_score(y, p),
            "Brier": brier_score_loss(y, p), "cal_slope": sl, "cal_intercept": ic}

def recalibrate(y, p):
    """Apply the fitted calibration curve back to p. Fitted on the same predictions it corrects,
    so the result is optimistic; used only to show a decision curve both ways."""
    sl, ic = calibration(y, p)
    lo = np.clip(p, 1e-6, 1 - 1e-6)
    return 1 / (1 + np.exp(-(ic + sl * np.log(lo / (1 - lo)))))

def net_benefit(y, p, thresholds):
    n = len(y); prev = y.mean(); out = []
    for t in thresholds:
        pos = p >= t
        tp = float(((y == 1) & pos).sum()); fp = float(((y == 0) & pos).sum())
        out.append({"threshold": t,
                    "net_benefit": tp / n - fp / n * (t / (1 - t)),
                    "treat_all": prev - (1 - prev) * (t / (1 - t)),
                    "treat_none": 0.0})
    return pd.DataFrame(out)

# inference
def paired_bootstrap(y, p_small, p_big, B=N_BOOT, seed=0, idx=None):
    """Resample SUBJECTS with replacement; recompute both AUCs on the same resample; difference.
    Pairing is what makes the interval narrower than two independent intervals would suggest.
    `idx` restricts the resample to a subgroup."""
    if idx is not None:
        y, p_small, p_big = y[idx], p_small[idx], p_big[idx]
    rng = np.random.default_rng(seed)
    n = len(y); diffs = []
    for _ in range(B):
        k = rng.integers(0, n, n)
        yy = y[k]
        if yy.sum() < 2 or yy.sum() > n - 2:
            continue
        diffs.append(roc_auc_score(yy, p_big[k]) - roc_auc_score(yy, p_small[k]))
    d = np.array(diffs)
    if len(d) == 0:
        return {"delta": np.nan, "lo": np.nan, "hi": np.nan, "boot_p": np.nan, "B": 0}
    return {"delta": float(d.mean()), "lo": float(np.percentile(d, 2.5)),
            "hi": float(np.percentile(d, 97.5)),
            "boot_p": float(min(1.0, 2 * min((d <= 0).mean(), (d >= 0).mean()))), "B": len(d)}

def _midrank(x):
    J = np.argsort(x); Z = x[J]; N = len(x); T = np.zeros(N); i = 0
    while i < N:
        j = i
        while j < N and Z[j] == Z[i]:
            j += 1
        T[i:j] = 0.5 * (i + j - 1) + 1
        i = j
    T2 = np.empty(N); T2[J] = T
    return T2

def delong(y, preds):
    """Sun & Xu fast DeLong. Returns (AUCs, covariance matrix of those AUCs)."""
    order = np.argsort(-y)
    y_s = y[order]; m = int(y_s.sum()); n = len(y) - m
    P = np.vstack([p[order] for p in preds]); k = P.shape[0]
    tx = np.empty((k, m)); ty = np.empty((k, n)); tz = np.empty((k, m + n))
    for r in range(k):
        tx[r] = _midrank(P[r, :m]); ty[r] = _midrank(P[r, m:]); tz[r] = _midrank(P[r])
    aucs = tz[:, :m].sum(axis=1) / m / n - (m + 1) / 2.0 / n
    cov = np.cov((tz[:, :m] - tx) / n) / m + np.cov(1 - (tz[:, m:] - ty) / m) / n
    return aucs, np.atleast_2d(cov)

def delong_test(y, p_small, p_big):
    from scipy.stats import norm
    aucs, cov = delong(y, [p_small, p_big])
    var = cov[0, 0] + cov[1, 1] - 2 * cov[0, 1]
    if var <= 0:
        return {"delong_z": np.nan, "delong_p": np.nan}
    z = (aucs[1] - aucs[0]) / np.sqrt(var)
    return {"delong_z": float(z), "delong_p": float(2 * norm.sf(abs(z)))}

def verify_delong(y, p):
    a, _ = delong(y, [p, p])
    assert abs(a[0] - roc_auc_score(y, p)) < 1e-8, "DeLong AUC disagrees with sklearn"
    return True


# version 2 additions
def log_loss_mean(y, p, eps=1e-6):
    p = np.clip(p, eps, 1 - eps)
    return float(-np.mean(y * np.log(p) + (1 - y) * np.log(1 - p)))

def paired_bootstrap_multi(y, p_small, p_big, B=N_BOOT, seed=0, idx=None):
    """One set of resamples, three metrics, so they are directly comparable.

    Sign convention: every reported delta is POSITIVE when the larger model is better.
    AUC: big - small.  Log-loss and Brier: small - big (they are losses).
    The point estimate is the full-sample difference; the interval is the 2.5-97.5 percentile of
    the bootstrap distribution. Predictions are treated as fixed, so the interval does not include
    refitting variability.
    """
    if idx is not None:
        y, p_small, p_big = y[idx], p_small[idx], p_big[idx]
    n = len(y)
    full = {"auc": roc_auc_score(y, p_big) - roc_auc_score(y, p_small),
            "logloss": log_loss_mean(y, p_small) - log_loss_mean(y, p_big),
            "brier": float(np.mean((p_small - y) ** 2) - np.mean((p_big - y) ** 2))}
    rng = np.random.default_rng(seed)
    d = {"auc": [], "logloss": [], "brier": []}
    for _ in range(B):
        k = rng.integers(0, n, n); yy = y[k]
        if yy.sum() < 2 or yy.sum() > n - 2:
            continue
        ps, pb = p_small[k], p_big[k]
        d["auc"].append(roc_auc_score(yy, pb) - roc_auc_score(yy, ps))
        d["logloss"].append(log_loss_mean(yy, ps) - log_loss_mean(yy, pb))
        d["brier"].append(float(np.mean((ps - yy) ** 2) - np.mean((pb - yy) ** 2)))
    out = {}
    for m, v in d.items():
        a = np.array(v)
        out[f"d_{m}"] = full[m]
        out[f"{m}_lo"] = float(np.percentile(a, 2.5))
        out[f"{m}_hi"] = float(np.percentile(a, 97.5))
        out[f"{m}_p"] = float(min(1.0, 2 * min((a <= 0).mean(), (a >= 0).mean())))
    out["B"] = len(d["auc"])
    return out

def lr_test(df, y, small_cols, big_cols):
    """In-sample likelihood-ratio test of the added columns. Unpenalised logistic regression on
    standardized predictors. Tests ASSOCIATION given the smaller model; it is not a prediction claim."""
    from scipy.stats import chi2
    def ll(cols):
        X = StandardScaler().fit_transform(df[cols].to_numpy(float))
        m = LogisticRegression(penalty=None, max_iter=20000).fit(X, y)
        p = np.clip(m.predict_proba(X)[:, 1], 1e-12, 1 - 1e-12)
        return float(np.sum(y * np.log(p) + (1 - y) * np.log(1 - p)))
    k = len(big_cols) - len(small_cols)
    stat = 2 * (ll(big_cols) - ll(small_cols))
    return {"lr_chi2": stat, "lr_df": k, "lr_p": float(chi2.sf(stat, k))}
