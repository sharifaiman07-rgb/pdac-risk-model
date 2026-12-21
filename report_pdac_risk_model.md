[1] A clinical-plus-genomic overall-survival risk model for pancreatic ductal adenocarcinoma: internal validation on the TCGA PanCancer Atlas cohort

Prepared as an independent-research portfolio project (target: translational bioinformatics / clinical data science PhD projects). Analysis code: Python (pandas, scikit-survival, lifelines, scikit-learn). All figures and statistics below are generated from the raw cBioPortal API download by three scripts (`build_features.py`, `run_models.py`, `make_figures.py`); the API provenance log documents every endpoint, parameter and row count.

## 1. Background and objective

Pancreatic ductal adenocarcinoma (PDAC) has a <10% five-year survival rate, and molecularly informed prognostic models could support trial stratification and follow-up intensity decisions [2]. The objective of this project was to design, pre-specify, and internally validate a parsimonious overall-survival risk model combining standard clinical covariates with recurrent genomic alterations, using only public data, and to demonstrate an end-to-end reproducible workflow: API data acquisition → feature engineering → pre-registered model comparison with repeated cross-validation → risk-group stratification → attempted external validation.

## 2. Methods

### 2.1 Data acquisition

All data were downloaded programmatically from the cBioPortal v2 API on 2026-12-01 for the study `paad_tcga_pan_can_atlas_2018` (TCGA PAAD, PanCancer Atlas) [1, 2]. Retrieved artifacts: patient-level clinical data (6,852 attribute rows, 40 attributes), sample-level clinical data (3,462 rows, 19 attributes), all somatic mutations from the sequenced sample list (n = 179 samples; 20,703 mutation records), GISTIC discrete copy-number events from the CNA-profiled sample list (n = 183 samples; 46,027 records), and the ground-truth sample lists themselves (all = 184, sequenced = 179, CNA = 183). Entrez-to-gene mappings for driver genes were verified against the API gene service (TP53 = 7157, KRAS = 3845, CDKN2A = 1029, SMAD4 = 4089).

### 2.2 Cohort and features

The analysis cohort is one row per patient (n = 184). The primary endpoint is overall survival (OS_MONTHS; event = OS_STATUS starting "1:DECEASED"). Features:

- **Clinical**: age at diagnosis (continuous), AJCC pathologic stage grouped I/II vs III/IV (IIA/B = 151, I = 21, III = 5, IV = 5, unknown = 2), pathology grade G1–G4 (ordinal; GX set to missing).
- **Genomic burden**: sample-level MUTATION_COUNT and FRACTION_GENOME_ALTERED.
- **Driver alterations** (patient level, from the sequenced sample list): any somatic mutation in TP53, KRAS, CDKN2A, SMAD4; GISTIC deep deletion (value −2) of CDKN2A and SMAD4 from the CNA-profiled sample list.

Missingness was handled by complete-case analysis without imputation (n = 173 complete cases; missingness: mutation features 2.7%, stage 1.1%, burden features ≤2.7%, deletions 0.5%). A key data-integrity step: because discrete CNA responses return only altered rows and some sequenced samples have zero mutation records, "profiled" status was assigned from the actual cBioPortal sample lists rather than inferred from the presence of rows — naive inference would have misclassified 43 wild-type-by-sequencing patients as missing and most deletion events as missing.

### 2.3 Models and validation design (pre-specified)

- **M1 (clinical)**: Cox proportional hazards on age, stage III-IV, grade.
- **M2 (clinical + genomic)**: Cox on M1 features plus mutation count, fraction genome altered, and the six driver-alteration indicators.
- **M3 (elastic-net Cox)**: CoxnetSurvivalAnalysis (l1_ratio = 0.5) on M2 features; the penalty α was chosen per training split by inner 3-fold cross-validation over the data-derived regularization path.

Discrimination was estimated with repeated stratified 5-fold cross-validation (100 repeats, 500 test folds per model, fixed seeds): Harrell's C-index on each held-out fold, and time-dependent AUC (cumulative/dynamic, IPCW) at 12, 24 and 36 months; AUCs non-estimable in a fold (censoring survival function zero) were excluded and reported. Model pairs were compared with two-sided Wilcoxon signed-rank tests on fold-level C-indices. Calibration of M3 was assessed at 24 months by comparing mean predicted survival against Kaplan–Meier estimates within quartiles of predicted survival (in-sample). Risk groups were formed by median split of the full-data M3 linear predictor; the TP53 stratification (mutant vs wild type) was added as a portfolio-relevant secondary analysis. Continuous covariates were standardized within each training fold.

## 3. Results

### 3.1 Cohort

The cohort comprised 184 patients with 99 deaths (54%) and median follow-up 15.3 months. Among the 179 sequenced patients, TP53 was mutated in 107 (59.8%), KRAS in 117 (65.4%), CDKN2A in 35 (19.6%) and SMAD4 in 37 (20.7%); CDKN2A deep deletion was present in 52/183 (28.4%) and SMAD4 deep deletion in 23/183 (12.6%) — all consistent with the published TCGA PAAD landscape [2].

### 3.2 Model discrimination (repeated 5-fold CV, 500 test folds)

| Model | C-index (mean ± SD) | AUC 12 mo | AUC 24 mo | AUC 36 mo |
|---|---|---|---|---|
| M1 clinical | 0.578 ± 0.064 | 0.592 ± 0.109 | 0.621 ± 0.120 | 0.660 ± 0.173 |
| M2 clinical + genomic | 0.593 ± 0.065 | 0.641 ± 0.100 | 0.641 ± 0.127 | 0.692 ± 0.164 |
| M3 elastic-net | **0.598 ± 0.065** | 0.628 ± 0.102 | 0.652 ± 0.127 | 0.706 ± 0.160 |

Time-dependent AUCs were estimable in 488–494 of 500 folds. Adding genomic features significantly improved discrimination over clinical variables alone (M2 vs M1: median ΔC-index +0.018, Wilcoxon p = 6.3 × 10⁻¹²; M3 vs M1: +0.021, p = 7.7 × 10⁻¹⁶). The elastic-net's additional gain over M2 was small but consistent (+0.007, p = 1.5 × 10⁻⁵).

### 3.3 Coefficients (full-data fits)

In M2/M3, the strongest contributors were KRAS mutation status (M2 β = 0.71), SMAD4 deep deletion (0.41), CDKN2A deep deletion (0.28), older age (0.23) and higher grade (0.15), while a higher fraction of genome altered was associated with better survival (−0.33). Elastic-net regularization zeroed stage, mutation count, CDKN2A and SMAD4 mutation indicators, retaining age, grade, FGA, KRAS, TP53, and both deletions.

### 3.4 Risk-group stratification

Median-split risk groups from the final M3 model separated survival strongly (Kaplan–Meier, log-rank p = 1.7 × 10⁻⁶; Fig 1). The split is descriptive (assigned in-sample) and its p-value is not an out-of-sample estimate. TP53-mutant tumors had significantly worse OS than TP53 wild type (log-rank p = 0.040; Fig 2).

### 3.5 Calibration

At 24 months, predicted survival tracked observed survival across quartiles (predicted vs observed: Q1 0.21 vs 0.23, Q3 0.43 vs 0.50, Q4 0.57 vs 0.60), with over-optimistic predictions in Q2 (0.33 vs 0.22) (Fig 4). Calibration is in-sample and should be interpreted accordingly.

### 3.6 External validation — attempted, infeasible

The pre-specified external validation failed for data-availability reasons, documented in full in the deliverables: (i) the ICGC PACA-AU study on cBioPortal exposes no survival fields; (ii) GEO GSE21501/GSE79683 are expression-only resected cohorts without the mutation/CNA calls the score requires; (iii) the classic ICGC DCC API is retired. No independent-cohort discrimination or calibration estimate is therefore available.

## 4. Figures

- `fig1_km_risk_group.svg/.png` — Kaplan–Meier OS by median-split M3 risk group.
- `fig2_km_tp53.svg/.png` — Kaplan–Meier OS by TP53 mutation status.
- `fig3_cv_discrimination.svg/.png` — fold-level C-index distributions and time-dependent AUC by model.
- `fig4_calibration_24mo.svg/.png` — predicted vs observed 24-month survival by quartile.

## 5. Limitations

1. **Internal validation only.** All performance estimates come from cross-validation on a single 184-patient cohort; no external cohort validated the combined score (§3.6). C-index values (~0.58–0.60) are modest — realistic for PDAC OS with routine clinical-plus-driver features, but not clinically deployable.
2. **Median-split risk groups and calibration are in-sample**; they describe the fitted model, not generalizable performance.
3. **Stage imbalance**: only 10 of 172 staged patients are stage III/IV, so the stage coefficient is weakly identified (near-zero/negative in M1–M3) and the model should not be used for advanced-stage patients.
4. **Complete-case analysis** (173/184) with no imputation may bias estimates if missingness is informative.
5. **Driver-alteration features are aggregated** (any mutation type, gene-level); variant classification and pathway-level effects were not modeled.
6. **TCGA-only cohort** with associated demographic and treatment-pattern constraints; treatment data were not modeled.

## 6. Provenance and reproducibility

- `01_data/api_provenance_log.csv` — every API endpoint, parameter, retrieval date and row count.
- `01_data/` — raw API responses (clinical patient/sample, mutations, CNA, sample lists, study metadata).
- `scripts/build_features.py` → `scripts/run_models.py` → `scripts/make_figures.py` — deterministic pipeline (fixed seeds); rerunning the three scripts in order reproduces every number and figure.
- `02_results/` — per-fold CV metrics, CV summary, final coefficients, risk assignments, external-validation notes.

## References

1. cBioPortal: TCGA Pancreatic Adenocarcinoma (TCGA, PanCancer Atlas). [cited 2026 Dec 1]. Available from: https://www.cbioportal.org/study/summary?id=paad_tcga_pan_can_atlas_2018
2. Raphael BJ, Hruban RH, Aguirre AJ, Moffitt RA, Yeh JJ, Stewart C, et al. Integrated Genomic Characterization of Pancreatic Ductal Adenocarcinoma. Cancer Cell. 2017. doi:10.1016/j.ccell.2017.07.007.
