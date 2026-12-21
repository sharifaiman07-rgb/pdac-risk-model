"""Fit and evaluate M1 (clinical Cox), M2 (clinical+genomic Cox), M3 (elastic-net Cox)
on the TCGA PAAD cohort. Repeated 5-fold CV (100 repeats, seed 42).

Outputs (02_results/):
  cv_fold_metrics.csv      per-fold C-index and time-dependent AUC at 12/24/36 mo
  cv_summary.csv           mean +/- SD per model
  final_risk.csv           full-data linear predictor, median-split risk group, covariates
  model_coefficients.csv   final full-data coefficients for M1/M2/M3
"""
from pathlib import Path

import numpy as np
import pandas as pd
from lifelines.statistics import logrank_test
from scipy import stats
from sksurv.linear_model import CoxPHSurvivalAnalysis, CoxnetSurvivalAnalysis
from sksurv.metrics import concordance_index_censored, cumulative_dynamic_auc
from sksurv.util import Surv
from sklearn.model_selection import StratifiedKFold
from sklearn.preprocessing import StandardScaler

DATA = Path(__file__).resolve().parents[1] / "01_data"
OUT = Path(__file__).resolve().parents[1] / "02_results"
OUT.mkdir(exist_ok=True)

SEED = 42
N_REPEATS = 100
N_FOLDS = 5
TIMES = [12.0, 24.0, 36.0]

CLINICAL = ["age", "stage_III_IV", "grade"]
GENOMIC = ["MUTATION_COUNT", "FRACTION_GENOME_ALTERED",
           "TP53_mut", "KRAS_mut", "CDKN2A_mut", "SMAD4_mut", "CDKN2A_del", "SMAD4_del"]
FEATURES = {"M1": CLINICAL, "M2": CLINICAL + GENOMIC, "M3": CLINICAL + GENOMIC}

# ---- load cohort ----
df = pd.read_csv(DATA / "cohort.csv")
grade_map = {"G1": 1, "G2": 2, "G3": 3, "G4": 4}
df["grade"] = df["GRADE"].map(grade_map)

y = Surv.from_arrays(event=df["event"].astype(bool).values, time=df["OS_MONTHS"].values)
X = df[CLINICAL + GENOMIC].copy()
print(f"cohort: {len(df)} patients, {df['event'].sum()} events, {X.shape[1]} features")

# complete-case rows for the full feature set
mask_cc = X.notna().all(axis=1).values & df["OS_MONTHS"].notna().values
print(f"complete cases: {mask_cc.sum()}")
Xc, yc = X[mask_cc].reset_index(drop=True), y[mask_cc]
times_ev = yc["time"]

# stratify CV folds on event indicator
strat = yc["event"].astype(int)


def fit_predict(model_name, Xtr, ytr, Xte):
    """Fit model on train, return risk scores (linear predictor) on test."""
    cols = FEATURES[model_name]
    Xtr, Xte = Xtr[cols], Xte[cols]
    cont = [c for c in cols if Xtr[c].nunique() > 3]
    scaler = StandardScaler().fit(Xtr[cont])
    Xtr_s, Xte_s = Xtr.copy(), Xte.copy()
    Xtr_s[cont] = scaler.transform(Xtr[cont])
    Xte_s[cont] = scaler.transform(Xte[cont])

    if model_name == "M3":
        # inner 3-fold CV to pick alpha from the data-derived path
        alphas, l1_ratio = None, 0.5
        base = CoxnetSurvivalAnalysis(l1_ratio=l1_ratio, alphas=alphas)
        base.fit(Xtr_s.values, ytr)
        path = np.clip(base.alphas_, 1e-4, None)
        grid = np.unique(np.round(np.quantile(path, [0.1, 0.3, 0.5, 0.7, 0.9]), 6))
        best, best_c = grid[0], -np.inf
        inner = StratifiedKFold(n_splits=3, shuffle=True, random_state=SEED)
        for a in grid:
            cs = []
            for itr, ite in inner.split(Xtr_s, ytr["event"]):
                try:
                    m = CoxnetSurvivalAnalysis(l1_ratio=l1_ratio, alphas=[a]).fit(
                        Xtr_s.values[itr], ytr[itr])
                    lp = m.predict(Xtr_s.values[ite])
                    c = concordance_index_censored(ytr["event"][ite], ytr["time"][ite], lp)[0]
                    cs.append(c)
                except Exception:
                    continue
            if cs and np.mean(cs) > best_c:
                best_c, best = np.mean(cs), a
        model = CoxnetSurvivalAnalysis(l1_ratio=l1_ratio, alphas=[best]).fit(Xtr_s.values, ytr)
        return model.predict(Xte_s.values)

    model = CoxPHSurvivalAnalysis().fit(Xtr_s.values, ytr)
    return model.predict(Xte_s.values)


def time_auc(ytr, yte, risk, eval_times):
    """Cumulative dynamic AUC at eval_times using training-fold survival for weights."""
    out, errs = {}, []
    for t in eval_times:
        try:
            _, auc = cumulative_dynamic_auc(ytr, yte, risk, [t])
            out[t] = float(np.atleast_1d(auc)[0])
        except Exception as e:
            out[t] = np.nan
            if not hasattr(time_auc, "_tb"):
                time_auc._tb = True
                import traceback
                traceback.print_exc()
            errs.append(str(e))
    if errs and not hasattr(time_auc, "_reported"):
        time_auc._reported = True
        print("time_auc first error:", errs[0])
    return out


records = []
for rep in range(N_REPEATS):
    cv = StratifiedKFold(n_splits=N_FOLDS, shuffle=True, random_state=SEED + rep)
    for tr, te in cv.split(Xc, strat):
        ytr, yte = yc[tr], yc[te]
        for name in ["M1", "M2", "M3"]:
            try:
                risk = fit_predict(name, Xc.iloc[tr], ytr, Xc.iloc[te])
                c = concordance_index_censored(yte["event"], yte["time"], risk)[0]
                aucs = time_auc(ytr, yte, risk, TIMES)
                records.append(dict(rep=rep, fold=len(records) // 3, model=name,
                                    cindex=c, **{f"auc_{int(t)}m": aucs[t] for t in TIMES}))
            except Exception as e:
                records.append(dict(rep=rep, fold=len(records) // 3, model=name,
                                    cindex=np.nan, auc_12m=np.nan, auc_24m=np.nan,
                                    auc_36m=np.nan, error=str(e)))
    if (rep + 1) % 20 == 0:
        print(f"repeat {rep + 1}/{N_REPEATS} done")

cvf = pd.DataFrame(records)
cvf.to_csv(OUT / "cv_fold_metrics.csv", index=False)

summary = cvf.groupby("model")[["cindex", "auc_12m", "auc_24m", "auc_36m"]].agg(["mean", "std", "count"])
print("\n=== CV summary (mean +/- SD) ===")
print(summary.round(3).to_string())
summary.round(4).to_csv(OUT / "cv_summary.csv")

# paired comparisons on fold-level C-index (aligned by rep/fold)
wide = cvf.pivot_table(index=["rep"], columns="model", values="cindex")
for a, b in [("M2", "M1"), ("M3", "M2"), ("M3", "M1")]:
    ok = wide[[a, b]].dropna()
    w = stats.wilcoxon(ok[a], ok[b])
    print(f"Wilcoxon {a} vs {b}: median diff {np.median(ok[a] - ok[b]):+.3f}, p={w.pvalue:.2e}")

# ---- final models on all complete cases ----
coefs = {}
final_risk = pd.DataFrame({"patientId": df.loc[mask_cc, "patientId"].values})
for name in ["M1", "M2", "M3"]:
    cols = FEATURES[name]
    cont = [c for c in cols if Xc[c].nunique() > 3]
    scaler = StandardScaler().fit(Xc[cont])
    Xs = Xc.copy()
    Xs[cont] = scaler.transform(Xc[cont])
    if name == "M3":
        base = CoxnetSurvivalAnalysis(l1_ratio=0.5).fit(Xs[cols].values, yc)
        grid = np.unique(np.round(np.clip(base.alphas_, 1e-4, None), 6))
        best, best_c = grid[0], -np.inf
        inner = StratifiedKFold(n_splits=5, shuffle=True, random_state=SEED)
        for a in grid:
            cs = []
            for itr, ite in inner.split(Xs[cols], yc["event"]):
                try:
                    m = CoxnetSurvivalAnalysis(l1_ratio=0.5, alphas=[a]).fit(Xs[cols].values[itr], yc[itr])
                    cs.append(concordance_index_censored(yc["event"][ite], yc["time"][ite],
                                                         m.predict(Xs[cols].values[ite]))[0])
                except Exception:
                    continue
            if cs and np.mean(cs) > best_c:
                best_c, best = np.mean(cs), a
        model = CoxnetSurvivalAnalysis(l1_ratio=0.5, alphas=[best]).fit(Xs[cols].values, yc)
        print(f"M3 final alpha: {best:.6f}")
    else:
        model = CoxPHSurvivalAnalysis().fit(Xs[cols].values, yc)
    coefs[name] = pd.Series(np.ravel(model.coef_), index=cols, name=name)
    final_risk[f"lp_{name}"] = model.predict(Xs[cols].values)

coef_df = pd.concat(coefs, axis=1)
print("\n=== final coefficients ===")
print(coef_df.round(3).to_string())
coef_df.round(4).to_csv(OUT / "model_coefficients.csv")

# median-split risk groups from the best model (by CV C-index)
best_model = summary["cindex"]["mean"].idxmax()
lp = final_risk[f"lp_{best_model}"]
final_risk["risk_group"] = np.where(lp >= lp.median(), "high", "low")
final_risk["best_model"] = best_model
final_risk["OS_MONTHS"] = df.loc[mask_cc, "OS_MONTHS"].values
final_risk["event"] = df.loc[mask_cc, "event"].values
final_risk["TP53_mut"] = df.loc[mask_cc, "TP53_mut"].values
final_risk.to_csv(OUT / "final_risk.csv", index=False)

# log-rank for the median split
hi = final_risk["risk_group"] == "high"
lr = logrank_test(final_risk.loc[hi, "OS_MONTHS"], final_risk.loc[~hi, "OS_MONTHS"],
                  final_risk.loc[hi, "event"], final_risk.loc[~hi, "event"])
print(f"\nbest model by CV C-index: {best_model}")
print(f"median-split log-rank p = {lr.p_value:.2e}")

# TP53 stratification
tp = final_risk["TP53_mut"] == 1
lr2 = logrank_test(final_risk.loc[tp, "OS_MONTHS"], final_risk.loc[~tp, "OS_MONTHS"],
                   final_risk.loc[tp, "event"], final_risk.loc[~tp, "event"])
print(f"TP53-mutant vs WT log-rank p = {lr2.p_value:.2e}")
