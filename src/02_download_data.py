import os
import requests
import pandas as pd

BASE_URL = "https://www.cbioportal.org" + "/api"
HEADERS = {"Accept": "application/json", "Content-Type": "application/json"}

def discover_ctdna_studies() -> list[dict]:
    url = f"{BASE_URL}/studies"
    print(f"[*] Querying cBioPortal live API: {url} ...")
    resp = requests.get(url, headers=HEADERS, timeout=30)
    resp.raise_for_status()
    all_studies = resp.json()

    keywords = ["ctdna", "cfdna", "liquid", "plasma", "ctdx", "guardant", "msk_access"]
    matched = []
    for s in all_studies:
        sid = s.get("studyId", "").lower()
        name = s.get("name", "").lower()
        desc = s.get("description", "").lower()
        if any(k in sid or k in name or k in desc for k in keywords):
            matched.append(s)

    print(f"[+] Found {len(matched)} liquid biopsy / ctDNA studies on cBioPortal:\n")
    for m in matched:
        print(f"    - {m['studyId']} | Samples: {m.get('allSampleCount')} | {m['name']}")
    return matched

def download_study_tables(study_id: str, out_dir: str = "data/raw"):
    study_dir = os.path.join(out_dir, study_id)
    os.makedirs(study_dir, exist_ok=True)
    print(f"\n==========================================")
    print(f"[*] Downloading study tables for: {study_id}")

    pat_url = f"{BASE_URL}/studies/{study_id}/clinical-data?clinicalDataType=PATIENT&projection=DETAILED"
    pat_resp = requests.get(pat_url, headers=HEADERS, timeout=60)
    if pat_resp.status_code == 200 and pat_resp.json():
        df_pat_long = pd.DataFrame(pat_resp.json())
        df_pat = df_pat_long.pivot(index="patientId", columns="clinicalAttributeId", values="value").reset_index()
        pat_path = os.path.join(study_dir, "clinical_patient.csv")
        df_pat.to_csv(pat_path, index=False)
        print(f"  -> Saved clinical_patient.csv: {df_pat.shape[0]} patients x {df_pat.shape[1]} columns")
        print(f"     Columns: {list(df_pat.columns[:12])}")
    else:
        print(f"  [!] Could not fetch patient clinical data (status {pat_resp.status_code})")

    samp_url = f"{BASE_URL}/studies/{study_id}/clinical-data?clinicalDataType=SAMPLE&projection=DETAILED"
    samp_resp = requests.get(samp_url, headers=HEADERS, timeout=60)
    if samp_resp.status_code == 200 and samp_resp.json():
        df_samp_long = pd.DataFrame(samp_resp.json())
        df_samp = df_samp_long.pivot(index=["patientId", "sampleId"], columns="clinicalAttributeId", values="value").reset_index()
        samp_path = os.path.join(study_dir, "clinical_sample.csv")
        df_samp.to_csv(samp_path, index=False)
        print(f"  -> Saved clinical_sample.csv:  {df_samp.shape[0]} samples x {df_samp.shape[1]} columns")
    else:
        print(f"  [!] Could not fetch sample clinical data (status {samp_resp.status_code})")

    prof_url = f"{BASE_URL}/studies/{study_id}/molecular-profiles"
    prof_resp = requests.get(prof_url, headers=HEADERS, timeout=30)
    if prof_resp.status_code == 200:
        profiles = prof_resp.json()
        mut_profiles = [p["molecularProfileId"] for p in profiles if p.get("molecularAlterationType") == "MUTATION_EXTENDED"]
        
        for mp_id in mut_profiles:
            print(f"  -> Fetching mutations from profile: {mp_id}...")
            sl_resp = requests.get(f"{BASE_URL}/studies/{study_id}/sample-lists", headers=HEADERS, timeout=30)
            sample_lists = sl_resp.json()
            all_sl = next((sl["sampleListId"] for sl in sample_lists if sl["category"] == "all_cases_in_study"), sample_lists[0]["sampleListId"])

            mut_url = f"{BASE_URL}/molecular-profiles/{mp_id}/mutations?sampleListId={all_sl}&projection=DETAILED"
            mut_resp = requests.get(mut_url, headers=HEADERS, timeout=120)
            if mut_resp.status_code == 200 and mut_resp.json():
                raw_muts = mut_resp.json()
                for r in raw_muts:
                    if isinstance(r.get("gene"), dict):
                        r["hugoGeneSymbol"] = r["gene"].get("hugoGeneSymbol")
                df_mut = pd.DataFrame(raw_muts)
                mut_path = os.path.join(study_dir, "mutations.csv")
                df_mut.to_csv(mut_path, index=False)
                print(f"  -> Saved mutations.csv:        {df_mut.shape[0]} variants | Columns: {list(df_mut.columns[:10])}")
            else:
                print(f"  [!] Mutation fetch status: {mut_resp.status_code}")
    print(f"==========================================\n")

if __name__ == "__main__":
    matched_studies = discover_ctdna_studies()
    target_ids = [s["studyId"] for s in matched_studies if "nsclc" in s["studyId"].lower() or "ctdna" in s["studyId"].lower()][:4]
    for tid in target_ids:
        download_study_tables(tid)
