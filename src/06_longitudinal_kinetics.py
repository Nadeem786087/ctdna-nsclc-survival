import os
import re
import warnings
import numpy as np
import pandas as pd
import matplotlib.pyplot as plt
from lifelines import KaplanMeierFitter, CoxPHFitter
from lifelines.statistics import multivariate_logrank_test, logrank_test

warnings.filterwarnings("ignore")

CHIP_GENES = {
    "DNMT3A", "TET2", "ASXL1", "PPM1D", "JAK2", "SF3B1",
    "SRSF2", "CBL", "GNAS", "GNB1", "BCOR", "BCORL1", "U2AF1", "ZRSR2"
}

def parse_os_status(val) -> float:
    if pd.isna(val):
        return np.nan
    s = str(val).strip().upper()
    if s.startswith("1") or "DECEASED" in s:
        return 1.0
    if s.startswith("0") or "LIVING" in s:
        return 0.0
    return np.nan

def extract_draw_order(sample_id: str) -> int:
    # Legacy ID-suffix heuristic only; it does not establish collection chronology.
    m = re.search(r"-(\d+)[A-Za-z]?$", str(sample_id))
    return int(m.group(1)) if m else 999

def run_longitudinal_kinetics():
    raise RuntimeError("Verified draw times and an appropriate time-aware survival design are required.")
    os.makedirs("results/figures", exist_ok=True)
    os.makedirs("results/tables", exist_ok=True)

    raw_dir = "data/raw/nsclc_ctdx_msk_2022"
    df_pat = pd.read_csv(os.path.join(raw_dir, "clinical_patient.csv"))
    df_samp = pd.read_csv(os.path.join(raw_dir, "clinical_sample.csv"))
    df_mut = pd.read_csv(os.path.join(raw_dir, "mutations.csv"))

    # Use consistent ctDx_lung_panel across draws to avoid cross-platform batch artifacts
    df_plasma = df_samp[df_samp["GENE_PANEL"] == "ctDx_lung_panel"].copy()
    df_plasma["draw_order"] = df_plasma["sampleId"].apply(extract_draw_order)

    draw_counts = df_plasma.groupby("patientId")["sampleId"].nunique()
    serial_patients = set(draw_counts[draw_counts >= 2].index)

    df_serial = df_plasma[df_plasma["patientId"].isin(serial_patients)].copy()
    df_serial = df_serial.sort_values(["patientId", "draw_order", "sampleId"])

    # Compute CHIP-filtered maxVAF per plasma sample
    mut_clean = df_mut[(df_mut["sampleId"].isin(df_serial["sampleId"])) & (~df_mut["hugoGeneSymbol"].isin(CHIP_GENES))].copy()
    alt = pd.to_numeric(mut_clean["tumorAltCount"], errors="coerce")
    ref = pd.to_numeric(mut_clean["tumorRefCount"], errors="coerce")
    mut_clean["VAF"] = np.where((alt + ref) > 0, alt / (alt + ref), np.nan)

    sample_vaf = mut_clean.groupby("sampleId")["VAF"].max().reset_index().rename(columns={"VAF": "max_vaf"})
    df_serial = df_serial.merge(sample_vaf, on="sampleId", how="left")
    df_serial["max_vaf"] = df_serial["max_vaf"].fillna(0.0)

    first_draws = df_serial.groupby("patientId").nth(0).reset_index()
    second_draws = df_serial.groupby("patientId").nth(1).reset_index()

    paired = first_draws[["patientId", "sampleId", "draw_order", "max_vaf"]].merge(
        second_draws[["patientId", "sampleId", "draw_order", "max_vaf"]],
        on="patientId",
        suffixes=("_t1", "_t2")
    )

    def classify_trajectory(row):
        v1, v2 = row["max_vaf_t1"], row["max_vaf_t2"]
        if v1 == 0.0 and v2 == 0.0:
            return "1. Persistent ctDNA-Negative (Non-Shedder)"
        elif v1 > 0.0 and (v2 == 0.0 or v2 <= 0.5 * v1):
            return "2. Molecular Responder (Cleared or >=50% VAF Drop)"
        else:
            return "3. Persistent / Rising ctDNA (Non-Responder)"

    paired["trajectory"] = paired.apply(classify_trajectory, axis=1)

    df_pat["OS_MONTHS"] = pd.to_numeric(df_pat["OS_MONTHS"], errors="coerce")
    df_pat["OS_EVENT"] = df_pat["OS_STATUS"].apply(parse_os_status)
    long_df = paired.merge(df_pat[["patientId", "OS_MONTHS", "OS_EVENT", "HISTOLOGY", "SEX"]], on="patientId", how="inner")
    long_df = long_df[(long_df["OS_MONTHS"] > 0) & (long_df["OS_EVENT"].notna())].copy()

    print(f"[*] Same-Assay Longitudinal ctDNA Cohort (ctDx_lung_panel): N = {len(long_df)} patients")
    print(long_df["trajectory"].value_counts().sort_index().to_string())

    long_df.to_csv("results/tables/longitudinal_ctdna_kinetics.csv", index=False)

    # Multivariate Log-Rank Test across all 3 trajectories
    mlr = multivariate_logrank_test(long_df["OS_MONTHS"], long_df["trajectory"], long_df["OS_EVENT"])

    # Pairwise Log-Rank: Molecular Responders vs Persistent/Rising ctDNA
    g_resp = long_df[long_df["trajectory"].str.startswith("2.")]
    g_pers = long_df[long_df["trajectory"].str.startswith("3.")]
    lr_pair = logrank_test(g_resp["OS_MONTHS"], g_pers["OS_MONTHS"], g_resp["OS_EVENT"], g_pers["OS_EVENT"])

    plt.figure(figsize=(9, 6))
    ax = plt.gca()
    colors = {
        "1. Persistent ctDNA-Negative (Non-Shedder)": "#1f77b4",
        "2. Molecular Responder (Cleared or >=50% VAF Drop)": "#2ca02c",
        "3. Persistent / Rising ctDNA (Non-Responder)": "#d62728"
    }

    for label in sorted(long_df["trajectory"].unique()):
        sub = long_df[long_df["trajectory"] == label]
        kmf = KaplanMeierFitter()
        kmf.fit(sub["OS_MONTHS"], sub["OS_EVENT"], label=f"{label} (n={len(sub)}, Med OS={kmf.median_survival_time_:.1f}m)" if False else f"{label} (n={len(sub)})")
        med = kmf.median_survival_time_
        kmf.plot_survival_function(ax=ax, ci_show=False, color=colors[label], lw=2.3)
        print(f"    -> {label}: n={len(sub)} | Median OS = {med:.1f} months")

    plt.title(
        f"Overall Survival by Serial Plasma ctDNA Kinetics (N = {len(long_df)})\n"
        f"Overall Log-Rank p = {mlr.p_value:.2e} | Responder vs. Persistent p = {lr_pair.p_value:.2e}",
        fontsize=11
    )
    plt.xlabel("Overall Survival (Months)")
    plt.ylabel("Survival Probability")
    plt.grid(alpha=0.3)
    plt.tight_layout()
    plt.savefig("results/figures/fig5_longitudinal_ctdna_clearance.png", dpi=300)
    plt.close()

    print(f"\n[SUCCESS] Saved fig5_longitudinal_ctdna_clearance.png to results/figures/\n")

if __name__ == "__main__":
    run_longitudinal_kinetics()
