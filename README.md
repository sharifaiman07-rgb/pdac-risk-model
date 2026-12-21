[![DOI](https://zenodo.org/badge/1505648050.svg)](https://doi.org/10.5281/zenodo.25491054)
[1] # pdac-risk-model

A reproducible, pre-specified overall-survival risk model for pancreatic ductal adenocarcinoma (PDAC), built end-to-end from public data: clinical covariates plus recurrent genomic alterations, validated by repeated cross-validation on the TCGA PAAD PanCancer Atlas cohort (184 patients, 99 events).

Built as an independent research project in translational bioinformatics: API data acquisition → feature engineering with data-integrity checks → model comparison under a pre-registered design → risk-group stratification → a documented external-validation attempt.

## Key results

Repeated stratified 5-fold cross-validation, 100 repeats (500 test folds per model):

| Model | Features | C-index (mean ± SD) | AUC 24 mo |
|---|---|---|---|
| M1 | clinical (age, stage, grade) | 0.578 ± 0.064 | 0.621 ± 0.120 |
| M2 | clinical + genomic burden + 6 driver alterations | 0.593 ± 0.065 | 0.641 ± 0.127 |
| M3 | elastic-net Cox (α tuned in-fold) | **0.598 ± 0.065** | 0.652 ± 0.127 |

- Genomic features significantly improve discrimination over clinical variables alone (Wilcoxon on fold-level C-indices: M2 vs M1 p = 6.3 × 10⁻¹²).
- Median-split risk groups from M3 separate survival (log-rank p = 1.7 × 10⁻⁶, in-sample); TP53-mutant vs wild-type log-rank p = 0.040.
- Full methods, calibration, and limitations: [`report_pdac_risk_model.md`](report_pdac_risk_model.md).

## Repository structure

```
pdac-risk-model/
├── README.md
├── requirements.txt
├── .gitignore
├── scripts/
│   ├── fetch_data.py       # cBioPortal v2 API: clinical, mutations, GISTIC CNA, sample lists
│   ├── build_features.py   # one-row-per-patient cohort with QC checks and missingness table
│   ├── run_models.py       # M1/M2/M3, repeated 5-fold CV ×100, final fits, risk split
│   └── make_figures.py     # KM curves, CV discrimination, 24-month calibration (SVG + PNG)
├── 01_data/                # generated: raw API pulls + api_provenance_log.csv (committed)
├── 02_results/             # generated: per-fold metrics, CV summary, coefficients, risk assignments
├── 03_figures/             # generated: figures 1–4
└── report_pdac_risk_model.md  # preprint-style write-up (methods, results, limitations)
```

## Reproducing

```bash
python -m venv .venv && source .venv/bin/activate
pip install -r requirements.txt

python scripts/fetch_data.py      # ~2 min; downloads all raw data, writes provenance log
python scripts/build_features.py  # cohort QC, driver features, missingness table
python scripts/run_models.py      # repeated CV (~10 min), final models, risk groups
python scripts/make_figures.py    # figures 1–4 (SVG + PNG)
```

Fixed seeds (42) throughout; rerunning the four scripts in order reproduces every number and figure. **Independently reproduced end-to-end on Google Colab (2026-12-21)** from a clean runtime: byte-identical raw data (MD5-verified) and identical results — all 500 fold-level C-indices and all final coefficients matched to 4–6 decimal places.

## Data integrity highlights

- "Profiled" status for mutations and CNA is assigned from the actual cBioPortal sample lists (sequenced n = 179, CNA n = 183), not inferred from rows returned — discrete CNA responses contain only altered records, and naive inference would misclassify 43 wild-type-by-sequencing patients as missing and most deletion events as missing.
- Entrez-to-gene mappings for the driver genes are verified against the API gene service (TP53 = 7157, KRAS = 3845, CDKN2A = 1029, SMAD4 = 4089).
- Every API call (endpoint, parameters, status, retrieval date) is logged to `01_data/api_provenance_log.csv`.

## Data source and license

Data from the cBioPortal v2 API, study `paad_tcga_pan_can_atlas_2018` (TCGA PanCancer Atlas) [1]; primary publication: Integrated Genomic Characterization of Pancreatic Ductal Adenocarcinoma, Cancer Cell 2017 [2]. cBioPortal data are distributed under CC-BY-NC; this repository's code is released under the MIT License.

## Limitations

Internal validation only — the pre-specified external validation was infeasible (ICGC PACA-AU on cBioPortal exposes no survival fields; GEO GSE21501/GSE79683 are expression-only cohorts without the mutation/CNA calls the score requires; the classic ICGC DCC API is retired). C-indices of ~0.58–0.60 are modest; the median split and calibration are in-sample; stage III/IV is rare in this cohort (10/172 staged). See the full report for the complete limitations section.

## References

1. cBioPortal: TCGA Pancreatic Adenocarcinoma (TCGA, PanCancer Atlas). [cited 2026 Dec 1]. Available from: https://www.cbioportal.org/study/summary?id=paad_tcga_pan_can_atlas_2018
2. Raphael BJ, Hruban RH, Aguirre AJ, Moffitt RA, Yeh JJ, Stewart C, et al. Integrated Genomic Characterization of Pancreatic Ductal Adenocarcinoma. Cancer Cell. 2017. doi:10.1016/j.ccell.2017.07.007.
