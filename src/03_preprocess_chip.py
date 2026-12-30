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

def preprocess_msk_cohort(raw_dir: str = "data/raw/nsclc_ctdx_msk_2022", out_dir: str = "data/processed", mask_genes: bool = True):
    os.makedirs(out_dir, exist_ok=True)
    print("[*] Loading MSK NSCLC ctDNA cohort...")
    df_pat = pd.read_csv(os.path.join(raw_dir, "clinical_patient.csv"))
    df_samp = pd.read_csv(os.path.join(raw_dir, "clinical_sample.csv"))
    df_mut = pd.read_csv(os.path.join(raw_dir, "mutations.csv"))

    # 1. Filter strictly to plasma ctDNA panels (exclude solid tissue MSK-IMPACT biopsies)
    plasma_panels = ["ctDx_lung_panel", "ACCESS129"]
    df_plasma = df_samp[df_samp["GENE_PANEL"].isin(plasma_panels)].copy()
    print(f"    -> Filtered samples from {len(df_samp)} total to {len(df_plasma)} plasma ctDNA samples.")

    # 2. Select one record deterministically; age and ID do not verify draw chronology or eliminate time bias.
    df_plasma["AGE_AT_SEQ_REPORTED_YEARS"] = pd.to_numeric(df_plasma["AGE_AT_SEQ_REPORTED_YEARS"], errors="coerce")
    df_plasma = df_plasma.sort_values(["patientId", "AGE_AT_SEQ_REPORTED_YEARS", "sampleId"])
    df_baseline_samp = df_plasma.drop_duplicates(subset=["patientId"], keep="first").copy()
    print(f" -> Selected {len(df_baseline_samp)} records; draw timing is unverified.")

    # 3. Filter to selected records and apply a gene-list sensitivity mask, not CHIP identification.
    valid_samples = set(df_baseline_samp["sampleId"])
    mut_plasma = df_mut[df_mut["sampleId"].isin(valid_samples)].copy()
    total_raw_vars = len(mut_plasma)

    mut_clean = mut_plasma[~mut_plasma["hugoGeneSymbol"].isin(CHIP_GENES)].copy() if mask_genes else mut_plasma.copy()
    chip_removed = total_raw_vars - len(mut_clean)
    print(f" -> Excluded {chip_removed} calls in listed genes; {len(mut_clean)} retained. Gene mask is not CHIP adjudication.")

    # 4. Compute exact VAF from allele read counts
    alt = pd.to_numeric(mut_clean["tumorAltCount"], errors="coerce")
    ref = pd.to_numeric(mut_clean["tumorRefCount"], errors="coerce")
    mut_clean["VAF"] = (alt / (alt + ref)).where(np.isfinite(alt) & np.isfinite(ref) & np.isfinite(alt + ref) & (alt >= 0) & (ref >= 0) & (alt % 1 == 0) & (ref % 1 == 0) & (alt + ref > 0))

    # 5. Aggregate patient-level ctDNA molecular features
    agg_records = []
    for sid, grp in mut_clean.groupby("sampleId"):
        vafs = grp["VAF"].dropna()
        max_vaf = float(vafs.max()) if len(vafs) == len(grp) else np.nan
        mean_vaf = float(vafs.mean()) if len(vafs) == len(grp) else np.nan
        mut_count = int(len(grp))
        clonal_count = int((vafs >= 0.5 * max_vaf).sum()) if np.isfinite(max_vaf) and max_vaf > 0 else np.nan
        vaf_halfmax_fraction = float(clonal_count / mut_count) if np.isfinite(clonal_count) else np.nan

        genes_present = set(grp["hugoGeneSymbol"].dropna())
        rec = {
            "sampleId": sid,
            "reported_retained_call": 1,
            "max_vaf": max_vaf,
            "mean_vaf": mean_vaf,
            "retained_call_count": mut_count,
            "vaf_halfmax_count": clonal_count,
            "vaf_halfmax_fraction": vaf_halfmax_fraction,
        }
        for g in NSCLC_DRIVERS:
            rec[f"mut_{g}"] = 1 if g in genes_present else np.nan
        agg_records.append(rec)

    df_ctdna_feats = pd.DataFrame(agg_records, columns=["sampleId", "reported_retained_call", "max_vaf", "mean_vaf", "retained_call_count", "vaf_halfmax_count", "vaf_halfmax_fraction"] + [f"mut_{g}" for g in NSCLC_DRIVERS])

    # Merge selected plasma records; no claim of a verified baseline draw.
    df_merged = df_baseline_samp.merge(df_ctdna_feats, on="sampleId", how="left")
    # Missing calls and invalid VAF remain unknown, not assay-negative.

    # Log transform observed VAF with a pseudocount; unknown values stay missing.
    df_merged["log10_max_vaf"] = np.log10(pd.to_numeric(df_merged["max_vaf"], errors="coerce") + 1e-4)
    df_merged["log10_mean_vaf"] = np.log10(pd.to_numeric(df_merged["mean_vaf"], errors="coerce") + 1e-4)

    # 6. Merge with patient-level clinical survival data
    df_final = df_merged.merge(df_pat, on="patientId", how="inner")
    df_final["OS_MONTHS"] = pd.to_numeric(df_final["OS_MONTHS"], errors="coerce")
    df_final["OS_EVENT"] = df_final["OS_STATUS"].apply(parse_os_status)

    before_surv = len(df_final)
    df_final = df_final[(df_final["OS_MONTHS"] > 0) & (df_final["OS_EVENT"].notna())].copy()
    print(f"    -> Retained {len(df_final)}/{before_surv} patients with valid Overall Survival (OS_MONTHS > 0).")
    print(f" -> Records with retained calls: {df_final['reported_retained_call'].notna().sum()} / {len(df_final)}; others unknown")

    # Print clinical feature completeness audit
    clin_cols = ["AGE_CURRENT", "SEX", "HISTOLOGY", "SMOKING_STATUS", "EXTRAPULMONARY", "PRIOR_TREATMENT", "METABOLIC_TUMOR_VOL"]
    print("\n--- Clinical Feature Non-Null Counts ---")
    for c in clin_cols:
        if c in df_final.columns:
            print(f"    {c}: {df_final[c].notna().sum()}/{len(df_final)} non-null | Sample values: {df_final[c].dropna().unique()[:4]}")

    out_path = os.path.join(out_dir, "msk_nsclc_ctdna_audit.csv" if mask_genes else "msk_nsclc_ctdna_audit_unmasked.csv")
    df_final.to_csv(out_path, index=False)
    print(f"Saved audit cohort (not analysis-ready): {out_path}")

if __name__ == "__main__":
    preprocess_msk_cohort()
    preprocess_msk_cohort(mask_genes=False)
