import os
import warnings
import numpy as np
import pandas as pd
import matplotlib.pyplot as plt
from sklearn.impute import SimpleImputer
from sklearn.preprocessing import StandardScaler, OneHotEncoder
from sklearn.compose import ColumnTransformer
from sklearn.pipeline import Pipeline
from sksurv.linear_model import CoxPHSurvivalAnalysis
from sksurv.metrics import concordance_index_censored
from sksurv.util import Surv
from lifelines import KaplanMeierFitter, CoxPHFitter
from lifelines.statistics import logrank_test
import shap

warnings.filterwarnings("ignore")

CHIP_GENES = {
    "DNMT3A", "TET2", "ASXL1", "PPM1D", "JAK2", "SF3B1",
    "SRSF2", "CBL", "GNAS", "GNB1", "BCOR", "BCORL1", "U2AF1", "ZRSR2"
}
NSCLC_DRIVERS = ["TP53", "KRAS", "EGFR", "STK11", "KEAP1", "PIK3CA", "MET", "ERBB2"]

def build_preprocessor(num_cols: list[str], cat_cols: list[str]):
    transformers = []
    if num_cols:
        transformers.append(("num", Pipeline([
            ("imputer", SimpleImputer(strategy="median")),
            ("scaler", StandardScaler())
        ]), num_cols))
    if cat_cols:
        transformers.append(("cat", Pipeline([
            ("imputer", SimpleImputer(strategy="most_frequent")),
            ("ohe", OneHotEncoder(drop="first", handle_unknown="ignore", sparse_output=False))
        ]), cat_cols))
    return ColumnTransformer(transformers)

def compute_net_benefit(y_true_binary: np.ndarray, pred_risk_prob: np.ndarray, thresholds: np.ndarray) -> np.ndarray:
    """Standard Vickers & Elkin Decision Curve Analysis (DCA) net benefit calculation."""
    n = len(y_true_binary)
    net_benefits = []
    for pt in thresholds:
        treat_mask = pred_risk_prob >= pt
        tp = np.sum((treat_mask) & (y_true_binary == 1))
        fp = np.sum((treat_mask) & (y_true_binary == 0))
        nb = (tp / n) - (fp / n) * (pt / (1.0 - pt))
        net_benefits.append(nb)
    return np.array(net_benefits)

def run_shap_dca_and_external_val():
    raise RuntimeError("Legacy DCA and cross-endpoint validation need redesign.")
    os.makedirs("results/figures", exist_ok=True)
    os.makedirs("results/tables", exist_ok=True)

    # 1. Load MSK Primary Cohort
    df = pd.read_csv("data/processed/msk_nsclc_baseline_ctdna.csv")
    df["AGE"] = pd.to_numeric(df["AGE_AT_SEQ_REPORTED_YEARS"], errors="coerce").fillna(
        pd.to_numeric(df["AGE_CURRENT"], errors="coerce")
    )
    df["SEX"] = df["SEX"].fillna("Unknown").astype(str)
    df["HISTOLOGY"] = df["HISTOLOGY"].fillna("Other").astype(str)
    df["SMOKING_BINARY"] = df["SMOKING_STATUS"].map({True: 1.0, False: 0.0, "True": 1.0, "False": 0.0})
    df["PRIOR_TX_BINARY"] = df["PRIOR_TREATMENT"].map({True: 1.0, False: 0.0, "True": 1.0, "False": 0.0})

    clin_num = ["AGE", "SMOKING_BINARY", "PRIOR_TX_BINARY"]
    clin_cat = ["SEX", "HISTOLOGY"]
    # Remove redundant log10_mean_vaf to eliminate collinearity with log10_max_vaf
    ctdna_num = [
        "ctdna_detected", "log10_max_vaf", "somatic_mut_count", "clonal_ratio",
        "mut_TP53", "mut_KRAS", "mut_EGFR", "mut_STK11",
        "mut_KEAP1", "mut_PIK3CA", "mut_MET", "mut_ERBB2"
    ]

    y_msk = Surv.from_arrays(event=df["OS_EVENT"].astype(bool), time=df["OS_MONTHS"].astype(float))

    prep_clin = build_preprocessor(clin_num, clin_cat)
    X_clin = prep_clin.fit_transform(df)

    prep_full = build_preprocessor(clin_num + ctdna_num, clin_cat)
    X_full = prep_full.fit_transform(df)
    feat_names = [n.replace("num__", "").replace("cat__", "") for n in prep_full.get_feature_names_out()]

    cox_clin = CoxPHSurvivalAnalysis(alpha=1.0).fit(X_clin, y_msk)
    cox_full = CoxPHSurvivalAnalysis(alpha=1.0).fit(X_full, y_msk)

    # 2. Fixed SHAP Summary Plot (passing (coef_, intercept) tuple directly)
    explainer = shap.LinearExplainer((cox_full.coef_, 0.0), X_full, feature_names=feat_names)
    shap_values = explainer(X_full)
    plt.figure(figsize=(9, 6))
    shap.summary_plot(shap_values, X_full, feature_names=feat_names, show=False, max_display=14)
    plt.title("SHAP Feature Attribution for NSCLC Mortality Risk (Clinical + ctDNA)", fontsize=11)
    plt.tight_layout()
    plt.savefig("results/figures/fig2_shap_summary.png", dpi=300)
    plt.close()
    print("[+] Saved fig2_shap_summary.png")

    # 3. Forest Plot of Multivariable Cox Hazard Ratios
    df_cox = pd.DataFrame(X_full, columns=feat_names)
    df_cox["OS_MONTHS"] = df["OS_MONTHS"].values
    df_cox["OS_EVENT"] = df["OS_EVENT"].values
    cph = CoxPHFitter(penalizer=0.1).fit(df_cox, duration_col="OS_MONTHS", event_col="OS_EVENT")

    plt.figure(figsize=(8, 6))
    cph.plot(hazard_ratios=True)
    plt.axvline(1.0, color="black", linestyle="--", lw=1)
    plt.title("Multivariable Cox Hazard Ratios (95% CI) — MSK NSCLC ctDNA Cohort", fontsize=11)
    plt.xlabel("Hazard Ratio (HR > 1 indicates higher mortality risk)")
    plt.tight_layout()
    plt.savefig("results/figures/fig3_cox_forest_plot.png", dpi=300)
    plt.close()
    print("[+] Saved fig3_cox_forest_plot.png")

    # 4. Decision Curve Analysis (DCA) at 12-Month Mortality Landmark
    horizon = 12.0
    # Exclude patients censored before 12 months for clean binary landmark DCA
    valid_12m = (df["OS_MONTHS"] >= horizon) | ((df["OS_MONTHS"] < horizon) & (df["OS_EVENT"] == 1))
    df_12m = df[valid_12m].copy()
    y_12m_event = ((df_12m["OS_MONTHS"] < horizon) & (df_12m["OS_EVENT"] == 1)).astype(int).values

    surv_clin_12m = np.array([fn(horizon) for fn in cox_clin.predict_survival_function(X_clin[valid_12m])])
    surv_full_12m = np.array([fn(horizon) for fn in cox_full.predict_survival_function(X_full[valid_12m])])
    prob_death_clin = 1.0 - surv_clin_12m
    prob_death_full = 1.0 - surv_full_12m

    thresholds = np.linspace(0.10, 0.70, 61)
    nb_full = compute_net_benefit(y_12m_event, prob_death_full, thresholds)
    nb_clin = compute_net_benefit(y_12m_event, prob_death_clin, thresholds)
    prevalence = y_12m_event.mean()
    nb_all = prevalence - (1.0 - prevalence) * (thresholds / (1.0 - thresholds))

    plt.figure(figsize=(8, 6))
    plt.plot(thresholds, nb_full, label="Integrated Clinical + ctDNA Model", color="#d62728", lw=2.5)
    plt.plot(thresholds, nb_clin, label="Clinical Baseline Alone", color="#1f77b4", lw=2.0, linestyle="--")
    plt.plot(thresholds, nb_all, label="Treat All Strategy", color="gray", lw=1.2, linestyle=":")
    plt.axhline(0, color="black", lw=1.2, label="Treat None Strategy")
    plt.ylim(-0.05, prevalence + 0.05)
    plt.xlim(0.10, 0.70)
    plt.xlabel("Threshold Probability for 12-Month Mortality")
    plt.ylabel("Clinical Net Benefit")
    plt.title("Decision Curve Analysis (DCA) at 12-Month Survival Horizon", fontsize=12)
    plt.legend(loc="upper right")
    plt.grid(alpha=0.3)
    plt.tight_layout()
    plt.savefig("results/figures/fig4_decision_curve_analysis.png", dpi=300)
    plt.close()
    print("[+] Saved fig4_decision_curve_analysis.png")

    # 5. External Validation on TRACERx 2017 cfDNA Cohort
    print("\n[*] Running External Validation on TRACERx 2017 NSCLC cfDNA Cohort...")
    t_pat = pd.read_csv("data/raw/nsclc_tracerx_2017/clinical_patient.csv")
    t_samp = pd.read_csv("data/raw/nsclc_tracerx_2017/clinical_sample.csv")
    t_mut = pd.read_csv("data/raw/nsclc_tracerx_2017/mutations.csv")

    t_cfdna = t_samp[(t_samp["SAMPLE_CLASS"] == "cfDNA") & (t_samp["SAMPLE_COLLECTION_TIMEPOINT"] == "Pre-treatment")].copy()
    t_cfdna = t_cfdna.drop_duplicates(subset=["patientId"], keep="first")

    t_mut_clean = t_mut[(t_mut["sampleId"].isin(t_cfdna["sampleId"])) & (~t_mut["hugoGeneSymbol"].isin(CHIP_GENES))].copy()
    alt = pd.to_numeric(t_mut_clean["tumorAltCount"], errors="coerce")
    ref = pd.to_numeric(t_mut_clean["tumorRefCount"], errors="coerce")
    t_mut_clean["VAF"] = np.where((alt + ref) > 0, alt / (alt + ref), np.nan)

    t_records = []
    for sid, grp in t_mut_clean.groupby("sampleId"):
        vafs = grp["VAF"].dropna()
        max_vaf = float(vafs.max()) if len(vafs) > 0 else 0.0
        mut_count = int(len(grp))
        clonal_count = int((vafs >= 0.5 * max_vaf).sum()) if max_vaf > 0 else 0
        genes_present = set(grp["hugoGeneSymbol"].dropna())
        rec = {
            "sampleId": sid,
            "ctdna_detected": 1,
            "max_vaf": max_vaf,
            "somatic_mut_count": mut_count,
            "clonal_ratio": float(clonal_count / mut_count) if mut_count > 0 else 0.0
        }
        for g in NSCLC_DRIVERS:
            rec[f"mut_{g}"] = 1 if g in genes_present else 0
        t_records.append(rec)

    df_t_feats = pd.DataFrame(t_records)
    df_t = t_cfdna.merge(df_t_feats, on="sampleId", how="left").merge(t_pat, on="patientId", how="inner")
    for col in ["ctdna_detected", "max_vaf", "somatic_mut_count", "clonal_ratio"] + [f"mut_{g}" for g in NSCLC_DRIVERS]:
        df_t[col] = df_t[col].fillna(0)
    df_t["log10_max_vaf"] = np.log10(df_t["max_vaf"] + 1e-4)

    df_t["RFS_MONTHS"] = pd.to_numeric(df_t["RFS_MONTHS"], errors="coerce")
    df_t["RFS_EVENT"] = df_t["RFS_STATUS"].astype(str).apply(lambda s: 1.0 if s.startswith("1") or "RECUR" in s.upper() else 0.0)
    df_t = df_t[df_t["RFS_MONTHS"] > 0].copy()

    # Evaluate zero-shot ctDNA risk score trained on MSK against TRACERx Recurrence-Free Survival
    prep_ctdna = build_preprocessor(ctdna_num, [])
    X_msk_ctdna = prep_ctdna.fit_transform(df)
    X_trx_ctdna = prep_ctdna.transform(df_t)

    cox_ctdna_only = CoxPHSurvivalAnalysis(alpha=1.0).fit(X_msk_ctdna, y_msk)
    trx_risk = cox_ctdna_only.predict(X_trx_ctdna)
    ext_c_idx = concordance_index_censored(df_t["RFS_EVENT"].astype(bool), df_t["RFS_MONTHS"], trx_risk)

    print(f"[SUCCESS] External Validation on TRACERx Pre-Treatment cfDNA (n={len(df_t)} patients):")
    print(f"          Zero-Shot External C-Index (RFS): {ext_c_idx[0]:.4f}")
    print("====================================================================\n")

if __name__ == "__main__":
    run_shap_dca_and_external_val()
