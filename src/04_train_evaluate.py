import os
import warnings
import numpy as np
import pandas as pd
import matplotlib.pyplot as plt
from sklearn.model_selection import StratifiedKFold
from sklearn.impute import SimpleImputer
from sklearn.preprocessing import StandardScaler, OneHotEncoder
from sklearn.compose import ColumnTransformer
from sklearn.pipeline import Pipeline
from sksurv.linear_model import CoxPHSurvivalAnalysis
from sksurv.ensemble import RandomSurvivalForest, GradientBoostingSurvivalAnalysis
from sksurv.metrics import concordance_index_censored, cumulative_dynamic_auc, integrated_brier_score
from sksurv.util import Surv
from lifelines import KaplanMeierFitter, CoxPHFitter
from lifelines.statistics import logrank_test
import shap

warnings.filterwarnings("ignore")

def load_and_prepare(path: str = "data/processed/msk_nsclc_baseline_ctdna.csv"):
    df = pd.read_csv(path)

    df["AGE"] = pd.to_numeric(df["AGE_AT_SEQ_REPORTED_YEARS"], errors="coerce").fillna(
        pd.to_numeric(df["AGE_CURRENT"], errors="coerce")
    )
    df["SEX"] = df["SEX"].fillna("Unknown").astype(str)
    df["HISTOLOGY"] = df["HISTOLOGY"].fillna("Other").astype(str)
    df["SMOKING_BINARY"] = df["SMOKING_STATUS"].map({True: 1.0, False: 0.0, "True": 1.0, "False": 0.0})
    df["PRIOR_TX_BINARY"] = df["PRIOR_TREATMENT"].map({True: 1.0, False: 0.0, "True": 1.0, "False": 0.0})

    clin_num = ["AGE", "SMOKING_BINARY", "PRIOR_TX_BINARY"]
    clin_cat = ["SEX", "HISTOLOGY"]
    ctdna_num = [
        "ctdna_detected", "log10_max_vaf", "log10_mean_vaf",
        "somatic_mut_count", "clonal_mut_count", "clonal_ratio",
        "mut_TP53", "mut_KRAS", "mut_EGFR", "mut_STK11",
        "mut_KEAP1", "mut_PIK3CA", "mut_MET", "mut_ERBB2"
    ]

    y = Surv.from_arrays(event=df["OS_EVENT"].astype(bool), time=df["OS_MONTHS"].astype(float))
    return df, y, clin_num, clin_cat, ctdna_num

def build_preprocessor(num_cols: list[str], cat_cols: list[str]):
    transformers = []
    if num_cols:
        num_pipe = Pipeline([
            ("imputer", SimpleImputer(strategy="median")),
            ("scaler", StandardScaler())
        ])
        transformers.append(("num", num_pipe, num_cols))
    if cat_cols:
        cat_pipe = Pipeline([
            ("imputer", SimpleImputer(strategy="most_frequent")),
            ("ohe", OneHotEncoder(drop="first", handle_unknown="ignore", sparse_output=False))
        ])
        transformers.append(("cat", cat_pipe, cat_cols))
    return ColumnTransformer(transformers)

def apply_admin_censoring(y_train, y_test):
    """Administratively censor y_test at the last censored time in y_train so IPCW weights never divide by zero."""
    censored_times = y_train[~y_train["event"]]["time"]
    max_ipcw_time = float(censored_times.max()) - 1e-3 if len(censored_times) > 0 else float(y_train["time"].max()) - 1e-3
    
    y_test_admin = y_test.copy()
    beyond_mask = y_test_admin["time"] > max_ipcw_time
    y_test_admin["event"][beyond_mask] = False
    y_test_admin["time"][beyond_mask] = max_ipcw_time
    return y_test_admin, max_ipcw_time

def evaluate_nested_models():
    os.makedirs("results/tables", exist_ok=True)
    os.makedirs("results/figures", exist_ok=True)

    df, y, clin_num, clin_cat, ctdna_num = load_and_prepare()
    print(f"[*] Loaded {len(df)} patients | Median OS: {df['OS_MONTHS'].median():.1f} months")

    feature_tiers = {
        "Tier 1: Clinical Baseline Only": (clin_num, clin_cat),
        "Tier 2: ctDNA Liquid Biopsy Only": (ctdna_num, []),
        "Tier 3: Integrated Clinical + ctDNA": (clin_num + ctdna_num, clin_cat)
    }

    models = {
        "CoxPH (L2 Ridge)": lambda: CoxPHSurvivalAnalysis(alpha=1.0),
        "Random Survival Forest": lambda: RandomSurvivalForest(
            n_estimators=200, min_samples_leaf=15, max_features="sqrt", random_state=42, n_jobs=-1
        ),
        "Gradient Boosted Survival": lambda: GradientBoostingSurvivalAnalysis(
            n_estimators=100, learning_rate=0.05, max_depth=3, random_state=42
        )
    }

    skf = StratifiedKFold(n_splits=5, shuffle=True, random_state=42)
    results_rows = []
    oof_risk_tier3 = np.zeros(len(df))

    for tier_name, (num_cols, cat_cols) in feature_tiers.items():
        for model_name, model_fn in models.items():
            fold_cindices = []
            fold_aucs = []
            fold_ibs = []

            for fold_idx, (train_idx, test_idx) in enumerate(skf.split(df, df["OS_EVENT"])):
                X_train_raw, X_test_raw = df.iloc[train_idx], df.iloc[test_idx]
                y_train, y_test = y[train_idx], y[test_idx]

                prep = build_preprocessor(num_cols, cat_cols)
                X_train = prep.fit_transform(X_train_raw)
                X_test = prep.transform(X_test_raw)

                clf = model_fn()
                clf.fit(X_train, y_train)
                risk_scores = clf.predict(X_test)

                if tier_name == "Tier 3: Integrated Clinical + ctDNA" and model_name == "CoxPH (L2 Ridge)":
                    oof_risk_tier3[test_idx] = risk_scores

                # Uncensored Harrell's C-index on full test fold
                c_idx = concordance_index_censored(y_test["event"], y_test["time"], risk_scores)[0]
                fold_cindices.append(c_idx)

                # IPCW-safe time-dependent AUC & Integrated Brier Score
                y_test_admin, max_ipcw_t = apply_admin_censoring(y_train, y_test)
                min_t = max(float(y_train["time"].min()), float(y_test_admin["time"].min())) + 0.1
                eval_times = np.array([t for t in [3.0, 6.0, 12.0, 18.0] if min_t < t < max_ipcw_t])

                _, mean_auc = cumulative_dynamic_auc(y_train, y_test_admin, risk_scores, eval_times)
                fold_aucs.append(mean_auc)

                surv_funcs = clf.predict_survival_function(X_test)
                brier_times = np.linspace(min_t, min(24.0, max_ipcw_t - 0.05), 15)
                preds_prob = np.asarray([[fn(t) for t in brier_times] for fn in surv_funcs])
                ibs = integrated_brier_score(y_train, y_test_admin, preds_prob, brier_times)
                fold_ibs.append(ibs)

            results_rows.append({
                "Feature_Tier": tier_name,
                "Model": model_name,
                "Mean_C_Index": round(float(np.mean(fold_cindices)), 4),
                "Std_C_Index": round(float(np.std(fold_cindices)), 4),
                "Mean_tdAUC": round(float(np.mean(fold_aucs)), 4),
                "Integrated_Brier": round(float(np.mean(fold_ibs)), 4)
            })

    df_res = pd.DataFrame(results_rows)
    df_res.to_csv("results/tables/nested_cv_benchmarks.csv", index=False)
    print("\n================ 5-FOLD CROSS-VALIDATION BENCHMARKS ================")
    print(df_res.to_string(index=False))
    print("====================================================================\n")

    # 1. Multivariable Cox Hazard Ratios
    prep_full = build_preprocessor(clin_num + ctdna_num, clin_cat)
    X_full = prep_full.fit_transform(df)
    feat_names = [n.replace("num__", "").replace("cat__", "") for n in prep_full.get_feature_names_out()]
    df_cox = pd.DataFrame(X_full, columns=feat_names)
    df_cox["OS_MONTHS"] = df["OS_MONTHS"].values
    df_cox["OS_EVENT"] = df["OS_EVENT"].values

    cph = CoxPHFitter(penalizer=0.1)
    cph.fit(df_cox, duration_col="OS_MONTHS", event_col="OS_EVENT")
    cox_summary = cph.summary[["exp(coef)", "exp(coef) lower 95%", "exp(coef) upper 95%", "p"]].sort_values("p")
    cox_summary.to_csv("results/tables/multivariable_cox_hazard_ratios.csv")
    print("--- Top Prognostic Factors (Multivariable Cox Hazard Ratios) ---")
    print(cox_summary.head(12).to_string())
    print("----------------------------------------------------------------\n")

    # 2. Kaplan-Meier Survival Plot (Out-of-Fold High vs Low Risk Stratification)
    df["OOF_Risk_Score"] = oof_risk_tier3
    median_risk = df["OOF_Risk_Score"].median()
    high_risk = df[df["OOF_Risk_Score"] >= median_risk]
    low_risk = df[df["OOF_Risk_Score"] < median_risk]
    lr = logrank_test(high_risk["OS_MONTHS"], low_risk["OS_MONTHS"], high_risk["OS_EVENT"], low_risk["OS_EVENT"])

    plt.figure(figsize=(8, 6))
    kmf = KaplanMeierFitter()
    kmf.fit(low_risk["OS_MONTHS"], low_risk["OS_EVENT"], label=f"Low Molecular-Clinical Risk (n={len(low_risk)})")
    ax = kmf.plot_survival_function(ci_show=True, color="#1f77b4", lw=2)
    kmf.fit(high_risk["OS_MONTHS"], high_risk["OS_EVENT"], label=f"High Molecular-Clinical Risk (n={len(high_risk)})")
    kmf.plot_survival_function(ax=ax, ci_show=True, color="#d62728", lw=2)
    plt.title(f"NSCLC Overall Survival by Integrated Clinical + ctDNA Risk\nOut-of-Fold Log-Rank p = {lr.p_value:.2e}", fontsize=12)
    plt.xlabel("Overall Survival (Months)")
    plt.ylabel("Survival Probability")
    plt.grid(alpha=0.3)
    plt.tight_layout()
    plt.savefig("results/figures/fig1_kaplan_meier_stratification.png", dpi=300)
    plt.close()

    # 3. SHAP Explainability Plot on Tier 3 Model
    cox_explain = CoxPHSurvivalAnalysis(alpha=1.0).fit(X_full, y)
    explainer = shap.LinearExplainer(cox_explain, X_full, feature_names=feat_names)
    shap_values = explainer(X_full)
    plt.figure(figsize=(9, 6))
    shap.summary_plot(shap_values, X_full, feature_names=feat_names, show=False, max_display=14)
    plt.title("SHAP Feature Impact on NSCLC Mortality Risk (Clinical + ctDNA)", fontsize=11)
    plt.tight_layout()
    plt.savefig("results/figures/fig2_shap_summary.png", dpi=300)
    plt.close()

    print(f"[SUCCESS] Saved Kaplan-Meier plot (Log-Rank p = {lr.p_value:.2e}) & SHAP summary to results/figures/")

if __name__ == "__main__":
    evaluate_nested_models()
