import os
import requests
import pandas as pd

BASE_URL = "https://www.cbioportal.org" + "/api"
HEADERS = {"Accept": "application/json", "Content-Type": "application/json"}

STUDIES = {
    "nsclc_ctdx_msk_2022": "nsclc_ctdx_msk_2022_mutations",
    "nsclc_tracerx_2017": "nsclc_tracerx_2017_mutations"
}

def fetch_mutations_post(study_id: str, profile_id: str, data_dir: str = "data/raw"):
    study_dir = os.path.join(data_dir, study_id)
    samp_path = os.path.join(study_dir, "clinical_sample.csv")
    df_samp = pd.read_csv(samp_path)
    sample_ids = df_samp["sampleId"].dropna().unique().tolist()

    print(f"[*] Fetching mutations for {study_id} ({len(sample_ids)} samples)...")
    url = f"{BASE_URL}/molecular-profiles/{profile_id}/mutations/fetch?projection=DETAILED"
    
    # Fetch in chunks of 500 samples to prevent timeouts
    all_muts = []
    chunk_size = 500
    for i in range(0, len(sample_ids), chunk_size):
        chunk = sample_ids[i:i + chunk_size]
        resp = requests.post(url, headers=HEADERS, json={"sampleIds": chunk}, timeout=120)
        resp.raise_for_status()
        batch = resp.json()
        all_muts.extend(batch)
        print(f"    -> Batch {i//chunk_size + 1}: retrieved {len(batch)} variants")

    for r in all_muts:
        if isinstance(r.get("gene"), dict):
            r["hugoGeneSymbol"] = r["gene"].get("hugoGeneSymbol")

    df_mut = pd.DataFrame(all_muts)
    out_path = os.path.join(study_dir, "mutations.csv")
    df_mut.to_csv(out_path, index=False)
    print(f"[SUCCESS] Saved {len(df_mut)} variants to {out_path}")
    print(f"          Key columns: {[c for c in ['patientId','sampleId','hugoGeneSymbol','mutationType','proteinChange','tumorAltCount','tumorRefCount'] if c in df_mut.columns]}\n")

if __name__ == "__main__":
    for sid, pid in STUDIES.items():
        fetch_mutations_post(sid, pid)
