"""Figures for the TCGA PAAD risk-model analysis. Outputs SVG + PNG to 03_figures/.

Fig 1: KM by median-split predicted risk group (final elastic-net model, in-sample)
Fig 2: KM by TP53 mutation status
Fig 3: Cross-validated discrimination: C-index (left) and time-dependent AUC (right)
Fig 4: Calibration at 24 months (quartiles of predicted 24-mo survival)
"""
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from lifelines import KaplanMeierFitter
from lifelines.statistics import logrank_test
from sksurv.linear_model import CoxnetSurvivalAnalysis
from sksurv.util import Surv
from sklearn.model_selection import StratifiedKFold
from sklearn.preprocessing import StandardScaler

matplotlib.rcParams["font.family"] = ["Liberation Sans", "Arimo", "DejaVu Sans"]
matplotlib.rcParams["svg.fonttype"] = "none"

ROOT = Path(__file__).resolve().parents[1]
DATA, RES, FIG = ROOT / "01_data", ROOT / "02_results", ROOT / "03_figures"
FIG.mkdir(exist_ok=True)

C_HI, C_LO = "#0279EE", "#FF9400"
PAL3 = ["#75A025", "#0279EE", "#FD9BED"]

# ---- data ----
risk = pd.read_csv(RES / "final_risk.csv")
cv = pd.read_csv(RES / "cv_fold_metrics.csv")


def km_plot(ax, df, group_col, labels, colors, title):
    kmf = KaplanMeierFitter()
    for g, lab, col in zip([*labels], labels, colors):
        m = df[group_col] == g
        kmf.fit(df.loc[m, "OS_MONTHS"], df.loc[m, "event"], label=f"{lab} (n={m.sum()})")
        kmf.plot_survival_function(ax=ax, color=col, ci_show=False, linewidth=1.8)
    lr = logrank_test(df.loc[df[group_col] == labels[0], "OS_MONTHS"],
                      df.loc[df[group_col] == labels[1], "OS_MONTHS"],
                      df.loc[df[group_col] == labels[0], "event"],
                      df.loc[df[group_col] == labels[1], "event"])
    ax.set_xlabel("Months from diagnosis")
    ax.set_ylabel("Overall survival probability")
    ax.set_title(title)
    ax.legend(frameon=False)
    return lr.p_value


# Fig 1: risk group KM
fig, ax = plt.subplots(figsize=(4.6, 4.0))
p1 = km_plot(ax, risk, "risk_group", ["low", "high"], [C_LO, C_HI], "")
fig.savefig(FIG / "fig1_km_risk_group.svg", bbox_inches="tight")
fig.savefig(FIG / "fig1_km_risk_group.png", bbox_inches="tight", dpi=300)
plt.close(fig)
print(f"fig1 done, log-rank p={p1:.2e}")

# Fig 2: TP53 KM
tp = risk.dropna(subset=["TP53_mut"]).copy()
tp["TP53_mut"] = tp["TP53_mut"].astype(int)
fig, ax = plt.subplots(figsize=(4.6, 4.0))
p2 = km_plot(ax, tp, "TP53_mut", [0, 1], [C_LO, C_HI], "")
fig.savefig(FIG / "fig2_km_tp53.svg", bbox_inches="tight")
fig.savefig(FIG / "fig2_km_tp53.png", bbox_inches="tight", dpi=300)
plt.close(fig)
print(f"fig2 done, log-rank p={p2:.2e}")

# Fig 3: CV discrimination
fig, axes = plt.subplots(1, 2, figsize=(8.6, 3.8))
models = ["M1", "M2", "M3"]
labels = ["M1 clinical", "M2 clinical+\ngenomic", "M3 elastic-net"]
ax = axes[0]
for i, (m, lab, col) in enumerate(zip(models, labels, PAL3)):
    vals = cv.loc[cv["model"] == m, "cindex"].dropna()
    ax.scatter(np.random.default_rng(1).normal(i, 0.06, len(vals)), vals, s=4,
               alpha=0.15, color=col, edgecolors="none")
    ax.hlines(vals.mean(), i - 0.25, i + 0.25, color="black", linewidth=1.6)
ax.set_xticks(range(3), labels)
ax.set_ylabel("Harrell's C-index (test folds)")

ax = axes[1]
width = 0.25
for i, (t, col) in enumerate(zip([12, 24, 36], PAL3)):
    means = [cv.loc[cv["model"] == m, f"auc_{t}m"].mean() for m in models]
    stds = [cv.loc[cv["model"] == m, f"auc_{t}m"].std() for m in models]
    ax.bar(np.arange(3) + (i - 1) * width, means, width, yerr=stds, color=col,
           label=f"{t} mo", capsize=2)
ax.set_xticks(range(3), labels)
ax.set_ylabel("Time-dependent AUC (mean ± SD)")

ax.legend(frameon=False, title="Horizon")
fig.tight_layout()
fig.savefig(FIG / "fig3_cv_discrimination.svg", bbox_inches="tight")
fig.savefig(FIG / "fig3_cv_discrimination.png", bbox_inches="tight", dpi=300)
plt.close(fig)
print("fig3 done")

# Fig 4: calibration at 24 months (final elastic-net model, in-sample)
df = pd.read_csv(DATA / "cohort.csv")
df["grade"] = df["GRADE"].map({"G1": 1, "G2": 2, "G3": 3, "G4": 4})
cols = ["age", "stage_III_IV", "grade", "MUTATION_COUNT", "FRACTION_GENOME_ALTERED",
        "TP53_mut", "KRAS_mut", "CDKN2A_mut", "SMAD4_mut", "CDKN2A_del", "SMAD4_del"]
cc = df[cols + ["OS_MONTHS", "event"]].dropna()
y = Surv.from_arrays(event=cc["event"].astype(bool).values, time=cc["OS_MONTHS"].values)
cont = ["age", "MUTATION_COUNT", "FRACTION_GENOME_ALTERED"]
sc = StandardScaler().fit(cc[cont])
Xs = cc[cols].copy()
Xs[cont] = sc.transform(cc[cont])
# refit final model with the alpha chosen in run_models.py
model = CoxnetSurvivalAnalysis(l1_ratio=0.5, alphas=[0.028140],
                               fit_baseline_model=True).fit(Xs.values, y)
sf = model.predict_survival_function(Xs.values, alpha=None)
p24 = np.array([s(24.0) for s in sf])

cc2 = cc.copy()
cc2["p24"] = p24
cc2["risk_group"] = risk["risk_group"].values if len(risk) == len(cc2) else np.nan
cc2["q"] = pd.qcut(cc2["p24"], 4, labels=["Q1", "Q2", "Q3", "Q4"])

fig, ax = plt.subplots(figsize=(4.4, 4.2))
kmf = KaplanMeierFitter()
preds, obs = [], []
for q in ["Q1", "Q2", "Q3", "Q4"]:
    g = cc2[cc2["q"] == q]
    kmf.fit(g["OS_MONTHS"], g["event"])
    preds.append(g["p24"].mean())
    obs.append(kmf.predict(24.0))
    ax.scatter(g["p24"].mean(), kmf.predict(24.0), s=60, color=PAL3[1], zorder=3)
lim = [0.0, 1.0]
ax.plot(lim, lim, linestyle="--", color="grey", linewidth=1)
ax.set_xlabel("Mean predicted 24-month survival")
ax.set_ylabel("Observed 24-month survival (KM)")

fig.tight_layout()
fig.savefig(FIG / "fig4_calibration_24mo.svg", bbox_inches="tight")
fig.savefig(FIG / "fig4_calibration_24mo.png", bbox_inches="tight", dpi=300)
plt.close(fig)
print("fig4 done")
print("calibration quartiles predicted vs observed:", np.round(preds, 3), np.round(obs, 3))
