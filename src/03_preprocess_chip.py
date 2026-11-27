import os
import numpy as np
import pandas as pd

# Canonical Clonal Hematopoiesis (CHIP) genes in plasma cfDNA (excluding TP53 which is a core NSCLC driver)
CHIP_GENES = {
    "DNMT3A", "TET2", "ASXL1", "PPM1D", "JAK2", "SF3B1",
    "SRSF2", "CBL", "GNAS", "GNB1", "BCOR", "BCORL1", "U2AF1", "ZRSR2"
}

NSCLC_DRIVERS = ["TP53", "KRAS", "EGFR", "STK11", "KEAP1", "PIK3CA", "MET", "ERBB2"]

def parse_os_status(val) -> float:
    if pd.isna(val):
        return np.nan
    s = str(val).strip().upper()
    if s.startswith("1") or "DECEASED" in s:
        return 1.0
    if s.startswith("0") or "LIVING" in s:
        return 0.0
    return np.nan

def preprocess_msk_cohort(raw_dir: str = "data/raw/nsclc_ctdx_msk_2022", out_dir: str = "data/processed"):
    os.makedirs(out_dir, exist_ok=True)
    print("[*] Loading MSK NSCLC ctDNA cohort...")
    df_pat = pd.read_csv(os.path.join(raw_dir, "clinical_patient.csv"))
    df_samp = pd.read_csv(os.path.join(raw_dir, "clinical_sample.csv"))
    df_mut = pd.read_csv(os.path.join(raw_dir, "mutations.csv"))

    # 1. Filter strictly to plasma ctDNA panels (exclude solid tissue MSK-IMPACT biopsies)
    plasma_panels = ["ctDx_lung_panel", "ACCESS129"]
    df_plasma = df_samp[df_samp["GENE_PANEL"].isin(plasma_panels)].copy()
    print(f"    -> Filtered samples from {len(df_samp)} total to {len(df_plasma)} plasma ctDNA samples.")

    # 2. Select baseline (earliest) plasma draw per patient to prevent immortal time bias
    df_plasma["AGE_AT_SEQ_REPORTED_YEARS"] = pd.to_numeric(df_plasma["AGE_AT_SEQ_REPORTED_YEARS"], errors="coerce")
    df_plasma = df_plasma.sort_values(["patientId", "AGE_AT_SEQ_REPORTED_YEARS", "sampleId"])
    df_baseline_samp = df_plasma.drop_duplicates(subset=["patientId"], keep="first").copy()
    print(f"    -> Selected {len(df_baseline_samp)} unique patients with a baseline plasma draw.")

    # 3. Filter mutations to baseline plasma samples and remove CHIP variants
    valid_samples = set(df_baseline_samp["sampleId"])
    mut_plasma = df_mut[df_mut["sampleId"].isin(valid_samples)].copy()
    total_raw_vars = len(mut_plasma)

    mut_clean = mut_plasma[~mut_plasma["hugoGeneSymbol"].isin(CHIP_GENES)].copy()
    chip_removed = total_raw_vars - len(mut_clean)
    print(f"    -> Removed {chip_removed} canonical CHIP mutations ({len(mut_clean)} somatic tumor variants retained).")

    # 4. Compute exact VAF from allele read counts
    alt = pd.to_numeric(mut_clean["tumorAltCount"], errors="coerce")
    ref = pd.to_numeric(mut_clean["tumorRefCount"], errors="coerce")
    mut_clean["VAF"] = np.where((alt + ref) > 0, alt / (alt + ref), np.nan)

    # 5. Aggregate patient-level ctDNA molecular features
    agg_records = []
    for sid, grp in mut_clean.groupby("sampleId"):
        vafs = grp["VAF"].dropna()
        max_vaf = float(vafs.max()) if len(vafs) > 0 else 0.0
        mean_vaf = float(vafs.mean()) if len(vafs) > 0 else 0.0
        mut_count = int(len(grp))
        clonal_count = int((vafs >= 0.5 * max_vaf).sum()) if max_vaf > 0 else 0
        clonal_ratio = float(clonal_count / mut_count) if mut_count > 0 else 0.0

        genes_present = set(grp["hugoGeneSymbol"].dropna())
        rec = {
            "sampleId": sid,
            "ctdna_detected": 1,
            "max_vaf": max_vaf,
            "mean_vaf": mean_vaf,
            "somatic_mut_count": mut_count,
            "clonal_mut_count": clonal_count,
            "clonal_ratio": clonal_ratio,
        }
        for g in NSCLC_DRIVERS:
            rec[f"mut_{g}"] = 1 if g in genes_present else 0
        agg_records.append(rec)

    df_ctdna_feats = pd.DataFrame(agg_records)

    # Merge onto all baseline plasma samples (ctDNA-negative patients get 0s)
    df_merged = df_baseline_samp.merge(df_ctdna_feats, on="sampleId", how="left")
    zero_cols = ["ctdna_detected", "max_vaf", "mean_vaf", "somatic_mut_count", "clonal_mut_count", "clonal_ratio"] + [f"mut_{g}" for g in NSCLC_DRIVERS]
    for col in zero_cols:
        df_merged[col] = df_merged[col].fillna(0)

    # Log10 transform skewed VAF features (+1e-4 pseudocount for ctDNA-negative cases)
    df_merged["log10_max_vaf"] = np.log10(df_merged["max_vaf"] + 1e-4)
    df_merged["log10_mean_vaf"] = np.log10(df_merged["mean_vaf"] + 1e-4)

    # 6. Merge with patient-level clinical survival data
    df_final = df_merged.merge(df_pat, on="patientId", how="inner")
    df_final["OS_MONTHS"] = pd.to_numeric(df_final["OS_MONTHS"], errors="coerce")
    df_final["OS_EVENT"] = df_final["OS_STATUS"].apply(parse_os_status)

    before_surv = len(df_final)
    df_final = df_final[(df_final["OS_MONTHS"] > 0) & (df_final["OS_EVENT"].notna())].copy()
    print(f"    -> Retained {len(df_final)}/{before_surv} patients with valid Overall Survival (OS_MONTHS > 0).")
    print(f"    -> Event rate: {df_final['OS_EVENT'].mean()*100:.1f}% deceased | ctDNA Shedding rate: {df_final['ctdna_detected'].mean()*100:.1f}%")

    # Print clinical feature completeness audit
    clin_cols = ["AGE_CURRENT", "SEX", "HISTOLOGY", "SMOKING_STATUS", "EXTRAPULMONARY", "PRIOR_TREATMENT", "METABOLIC_TUMOR_VOL"]
    print("\n--- Clinical Feature Non-Null Counts ---")
    for c in clin_cols:
        if c in df_final.columns:
            print(f"    {c}: {df_final[c].notna().sum()}/{len(df_final)} non-null | Sample values: {df_final[c].dropna().unique()[:4]}")

    out_path = os.path.join(out_dir, "msk_nsclc_baseline_ctdna.csv")
    df_final.to_csv(out_path, index=False)
    print(f"\n[SUCCESS] Saved analysis-ready cohort to {out_path}\n")

if __name__ == "__main__":
    preprocess_msk_cohort()
