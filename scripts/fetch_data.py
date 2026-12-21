"""Fetch TCGA PAAD (PanCancer Atlas) clinical, mutation, and CNA data from the cBioPortal v2 API.

One self-contained script: study metadata, patient/sample clinical data, sample lists,
all somatic mutations (sequenced samples), and GISTIC discrete copy-number events.
Every query is appended to 01_data/api_provenance_log.csv (endpoint, params, status,
row count, elapsed time, retrieval date) for full provenance.

Note: this deployment's cBioPortal rejects `projection` inside POST bodies and ignores
the studyId filter on some GET list endpoints; the calls below follow the working form
(projection as a query parameter; POST fetch bodies carry only sampleListId).
"""
import time
from pathlib import Path

import pandas as pd
import requests

STUDY = "paad_tcga_pan_can_atlas_2018"
BASE = "https://www.cbioportal.org/api"
OUT = Path(__file__).resolve().parents[1] / "01_data"
OUT.mkdir(parents=True, exist_ok=True)

LOG = []


def record(endpoint, params, status, rows, t0):
    LOG.append({
        "endpoint": endpoint,
        "params": params or "",
        "status": status,
        "rows": rows,
        "elapsed_s": round(time.time() - t0, 2),
        "retrieved_at": time.strftime("%Y-%m-%d %H:%M:%S"),
    })


def get(endpoint, params=None, **kw):
    url = f"{BASE}{endpoint}"
    t0 = time.time()
    r = requests.get(url, params=params or {}, headers={"Accept": "application/json"},
                     timeout=180, **kw)
    record(r.url, params, r.status_code, "n/a", t0)
    r.raise_for_status()
    return r.json()


def post_fetch(path, payload, params, fname):
    """POST to a molecular-profile fetch endpoint; projection goes in the query string."""
    url = f"{BASE}{path}"
    t0 = time.time()
    r = requests.post(url, json=payload, params=params,
                      headers={"Accept": "application/json"}, timeout=300)
    record(url, f"body={payload}; params={params}", r.status_code, "n/a", t0)
    r.raise_for_status()
    data = r.json()
    pd.DataFrame(data).to_csv(OUT / fname, index=False)
    print(f"{fname}: {len(data)} rows")


def main():
    # ---- study metadata ----
    meta = get(f"/studies/{STUDY}")
    (OUT / "study_meta.json").write_text(pd.Series(meta).to_json())
    print(f"Study: {meta['name']} | samples: {meta['allSampleCount']}")

    # ---- clinical data (patient-level and sample-level) ----
    for dtype, fname in [("PATIENT", "clinical_patient_raw.csv"),
                         ("SAMPLE", "clinical_sample_raw.csv")]:
        rows = get(f"/studies/{STUDY}/clinical-data",
                   {"clinicalDataType": dtype, "projection": "DETAILED",
                    "pageSize": "100000", "pageNumber": "0"})
        df = pd.DataFrame(rows)
        df.to_csv(OUT / fname, index=False)
        print(f"{fname}: {len(df)} rows, {df['clinicalAttributeId'].nunique()} attributes")

    # ---- cohort samples and ground-truth profiled sample lists ----
    samples = get(f"/studies/{STUDY}/samples", {"pageSize": "100000", "pageNumber": "0"})
    pd.DataFrame(samples).to_csv(OUT / "samples.csv", index=False)
    print(f"samples.csv: {len(samples)} rows")
    for suffix in ["all", "sequenced", "cna"]:
        ids = get(f"/sample-lists/{STUDY}_{suffix}/sample-ids")
        pd.Series(ids, name="sampleId").to_csv(OUT / f"sample_list_{suffix}.csv", index=False)
        print(f"sample_list_{suffix}.csv: {len(ids)} samples")

    # ---- mutations (POST fetch; body carries only sampleListId) ----
    post_fetch(f"/molecular-profiles/{STUDY}_mutations/mutations/fetch",
               {"sampleListId": f"{STUDY}_sequenced"},
               {"projection": "DETAILED"}, "mutations_raw.csv")

    # ---- GISTIC discrete CNA (deep deletions = -2) ----
    post_fetch(f"/molecular-profiles/{STUDY}_gistic/discrete-copy-number/fetch",
               {"sampleListId": f"{STUDY}_cna"},
               {"projection": "SUMMARY"}, "cna_raw.csv")

    # ---- provenance log ----
    prov = pd.DataFrame(LOG)
    prov.insert(0, "retrieved", time.strftime("%Y-%m-%d"))
    prov.insert(1, "source", "cBioPortal v2 API https://www.cbioportal.org/api "
                             f"(study: {STUDY}; TCGA PanCancer Atlas; data use: CC-BY-NC)")
    prov.to_csv(OUT / "api_provenance_log.csv", index=False)
    print(f"Provenance log saved: {len(LOG)} queries -> {OUT / 'api_provenance_log.csv'}")


if __name__ == "__main__":
    main()
