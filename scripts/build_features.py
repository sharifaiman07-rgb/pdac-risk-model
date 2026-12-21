"""Build the analysis cohort: clinical + genomic features for TCGA PAAD.

Output: 01_data/cohort.csv (one row per patient, complete-case flag included).
"""
from pathlib import Path

import numpy as np
import pandas as pd

DATA = Path(__file__).resolve().parents[1] / "01_data"

cp = pd.read_csv(DATA / "clinical_patient_raw.csv")
cs = pd.read_csv(DATA / "clinical_sample_raw.csv")
muts = pd.read_csv(DATA / "mutations_raw.csv")
cna = pd.read_csv(DATA / "cna_raw.csv")


def pivot_clinical(df):
    p = df.pivot_table(index="patientId", columns="clinicalAttributeId", values="value",
                       aggfunc="first", dropna=False)
    return p.reset_index()


pat = pivot_clinical(cp)
smp = pivot_clinical(cs)

# sample-level attributes: map to patients (take first sequenced sample per patient)
smp = smp.dropna(subset=["patientId"]).groupby("patientId", as_index=False).first()

df = pat.merge(smp, on="patientId", how="left", suffixes=("", "_s"))
print("patients:", len(df))

# ---- outcome ----
df["OS_MONTHS"] = pd.to_numeric(df["OS_MONTHS"], errors="coerce")
df["event"] = df["OS_STATUS"].astype(str).str.startswith("1:DECEASED").astype(int)
df = df.dropna(subset=["OS_MONTHS", "OS_STATUS"])
print(f"with survival data: {len(df)} | events: {df['event'].sum()} "
      f"({df['event'].mean()*100:.0f}%) | median FU: {df['OS_MONTHS'].median():.1f} mo")

# ---- clinical features ----
df["age"] = pd.to_numeric(df["AGE"], errors="coerce")
# values look like 'STAGE IIB' -> roman part 'II' -> grouped I-II vs III-IV
df["stage_raw"] = df["AJCC_PATHOLOGIC_TUMOR_STAGE"].astype(str).str.extract(r"(?i)STAGE\s+([IVX]+)")[0]
stage_map = {"I": "I-II", "II": "I-II", "III": "III-IV", "IV": "III-IV"}
df["stage"] = df["stage_raw"].map(stage_map)
df["stage_III_IV"] = (df["stage"] == "III-IV").astype(float)
df.loc[df["stage"].isna(), "stage_III_IV"] = np.nan
print("\nStage distribution:")
print(df["stage_raw"].value_counts(dropna=False).to_string())

# ---- sample-level genomic burden ----
for c in ["MUTATION_COUNT", "FRACTION_GENOME_ALTERED"]:
    df[c] = pd.to_numeric(df[c], errors="coerce")

# ---- driver gene mutation status (patient level) ----
drivers = ["TP53", "KRAS", "CDKN2A", "SMAD4"]
muts["hugoGeneSymbol"] = muts["gene"].str.extract(r"'hugoGeneSymbol': '([A-Z0-9]+)'")
mut = muts[muts["hugoGeneSymbol"].isin(drivers)]
mut_any = mut.groupby(["patientId", "hugoGeneSymbol"]).size().unstack(fill_value=0)
# ground-truth profiled sets from cBioPortal sample lists (rows present != profiled:
# a sequenced sample with no mutations has no rows; discrete CNA returns only altered rows)
seq_samples = pd.read_csv(DATA / "sample_list_sequenced.csv")["sampleId"]
cna_samples = pd.read_csv(DATA / "sample_list_cna.csv")["sampleId"]
sequenced = set(seq_samples.str.rsplit("-", n=1).str[0])      # patientId = TCGA-XX-YYYY
cna_profiled = set(cna_samples.str.rsplit("-", n=1).str[0])
for g in drivers:
    df[f"{g}_mut"] = df["patientId"].map(mut_any.get(g, pd.Series(dtype=float)) > 0).astype(float)
    # sequenced but no mutation row for gene g (incl. no driver mutations at all) -> wild-type 0
    df.loc[df["patientId"].isin(sequenced) & df[f"{g}_mut"].isna(), f"{g}_mut"] = 0.0
    df.loc[~df["patientId"].isin(sequenced), f"{g}_mut"] = np.nan

# ---- CDKN2A / SMAD4 deep deletion from GISTIC CNA ----
# CNA table has no gene symbol; map via Entrez IDs (verified against cBioPortal /api/genes):
ENTREZ = {"TP53": 7157, "KRAS": 3845, "CDKN2A": 1029, "SMAD4": 4089}
cna["alteration"] = pd.to_numeric(cna["alteration"], errors="coerce")
for g, gid in ENTREZ.items():
    if g not in ("CDKN2A", "SMAD4"):
        continue
    sub = cna[(cna["entrezGeneId"] == gid) & (cna["alteration"] == -2)]  # GISTIC deep deletion
    df[f"{g}_del"] = df["patientId"].isin(sub["patientId"].unique()).astype(float)
    df.loc[~df["patientId"].isin(cna_profiled), f"{g}_del"] = np.nan

# ---- complete-case bookkeeping ----
core = ["OS_MONTHS", "event", "age", "stage_III_IV", "MUTATION_COUNT", "FRACTION_GENOME_ALTERED",
        "TP53_mut", "KRAS_mut", "CDKN2A_mut", "SMAD4_mut", "CDKN2A_del", "SMAD4_del"]
print("\nMissingness (%):")
print(df[core].isna().mean().round(3).to_string())

keep = ["patientId", "OS_MONTHS", "event", "age", "stage", "stage_III_IV", "GRADE",
        "MUTATION_COUNT", "FRACTION_GENOME_ALTERED",
        "TP53_mut", "KRAS_mut", "CDKN2A_mut", "SMAD4_mut", "CDKN2A_del", "SMAD4_del",
        "DSS_MONTHS", "DSS_STATUS"]
df[keep].to_csv(DATA / "cohort.csv", index=False)
print(f"\ncohort.csv saved: {len(df)} rows")

# TP53 summary
tp = df["TP53_mut"].value_counts(dropna=False)
print("\nTP53 status:\n", tp.to_string())
ev = df.groupby("TP53_mut")[["event"]].agg(["count", "mean"])
print("\nEvent rate by TP53:\n", ev.to_string())
