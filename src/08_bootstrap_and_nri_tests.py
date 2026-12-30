import os
import warnings
import numpy as np
import pandas as pd
from sklearn.model_selection import StratifiedKFold
from sklearn.impute import SimpleImputer
from sklearn.preprocessing import StandardScaler, OneHotEncoder
from sklearn.compose import ColumnTransformer
from sklearn.pipeline import Pipeline
from sksurv.linear_model import CoxPHSurvivalAnalysis
from sksurv.metrics import concordance_index_censored
from sksurv.util import Surv

warnings.filterwarnings("ignore")

def build_preprocessor(num_cols: list[str], cat_cols: list[str]):
    transformers = []
    if num_cols:
        transformers.append(("num", Pipeline([("imp", SimpleImputer(strategy="median")), ("sc", StandardScaler())]), num_cols))
    if cat_cols:
        transformers.append(("cat", Pipeline([("imp", SimpleImputer(strategy="most_frequent")), ("ohe", OneHotEncoder(drop="first", handle_unknown="ignore", sparse_output=False))]), cat_cols))
    return ColumnTransformer(transformers)

def run_formal_statistical_tests():
    raise RuntimeError("Legacy bootstrap and NRI require a redesigned survival analysis.")
    os.makedirs("results/tables", exist_ok=True)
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
    ctdna_num = [
        "ctdna_detected", "log10_max_vaf", "somatic_mut_count", "clonal_ratio",
        "mut_TP53", "mut_KRAS", "mut_EGFR", "mut_STK11",
        "mut_KEAP1", "mut_PIK3CA", "mut_MET", "mut_ERBB2"
    ]

    y = Surv.from_arrays(event=df["OS_EVENT"].astype(bool), time=df["OS_MONTHS"].astype(float))
    skf = StratifiedKFold(n_splits=5, shuffle=True, random_state=42)

    oof_clin = np.zeros(len(df))
    oof_ctdna = np.zeros(len(df))
    oof_comb = np.zeros(len(df))
    prob12_clin = np.zeros(len(df))
    prob12_comb = np.zeros(len(df))

    for train_idx, test_idx in skf.split(df, df["OS_EVENT"]):
        df_tr, df_te = df.iloc[train_idx], df.iloc[test_idx]
        y_tr = y[train_idx]

        p1 = build_preprocessor(clin_num, clin_cat)
        m1 = CoxPHSurvivalAnalysis(alpha=1.0).fit(p1.fit_transform(df_tr), y_tr)
        X1_te = p1.transform(df_te)
        oof_clin[test_idx] = m1.predict(X1_te)
        prob12_clin[test_idx] = [1.0 - fn(12.0) for fn in m1.predict_survival_function(X1_te)]

        p2 = build_preprocessor(ctdna_num, [])
        m2 = CoxPHSurvivalAnalysis(alpha=1.0).fit(p2.fit_transform(df_tr), y_tr)
        oof_ctdna[test_idx] = m2.predict(p2.transform(df_te))

        p3 = build_preprocessor(clin_num + ctdna_num, clin_cat)
        m3 = CoxPHSurvivalAnalysis(alpha=1.0).fit(p3.fit_transform(df_tr), y_tr)
        X3_te = p3.transform(df_te)
        oof_comb[test_idx] = m3.predict(X3_te)
        prob12_comb[test_idx] = [1.0 - fn(12.0) for fn in m3.predict_survival_function(X3_te)]

    rng = np.random.default_rng(42)
    n = len(df)
    c1_boot, c2_boot, c3_boot, delta_boot = [], [], [], []
    events = df["OS_EVENT"].astype(bool).values
    times = df["OS_MONTHS"].values

    for _ in range(1000):
        idx = rng.integers(0, n, size=n)
        c1 = concordance_index_censored(events[idx], times[idx], oof_clin[idx])[0]
        c2 = concordance_index_censored(events[idx], times[idx], oof_ctdna[idx])[0]
        c3 = concordance_index_censored(events[idx], times[idx], oof_comb[idx])[0]
        c1_boot.append(c1)
        c2_boot.append(c2)
        c3_boot.append(c3)
        delta_boot.append(c3 - c1)

    p_val_delta = float(np.mean(np.array(delta_boot) <= 0.0))
    p_val_str = "< 0.001" if p_val_delta == 0.0 else f"{p_val_delta:.4f}"

    valid_12 = (times >= 12.0) | ((times < 12.0) & events)
    ev12 = ((times[valid_12] < 12.0) & events[valid_12]).astype(int)
    diff_prob = prob12_comb[valid_12] - prob12_clin[valid_12]

    cases = diff_prob[ev12 == 1]
    controls = diff_prob[ev12 == 0]
    nri_events = float(np.mean(cases > 0) - np.mean(cases < 0))
    nri_nonevents = float(np.mean(controls < 0) - np.mean(controls > 0))
    total_cnri = nri_events + nri_nonevents

    stats_df = pd.DataFrame([
        {"Metric": "Tier 1 Clinical OOF C-Index (95% CI)", "Value": f"{np.mean(c1_boot):.4f} ({np.percentile(c1_boot, 2.5):.4f} - {np.percentile(c1_boot, 97.5):.4f})"},
        {"Metric": "Tier 2 ctDNA-Only OOF C-Index (95% CI)", "Value": f"{np.mean(c2_boot):.4f} ({np.percentile(c2_boot, 2.5):.4f} - {np.percentile(c2_boot, 97.5):.4f})"},
        {"Metric": "Tier 3 Integrated OOF C-Index (95% CI)", "Value": f"{np.mean(c3_boot):.4f} ({np.percentile(c3_boot, 2.5):.4f} - {np.percentile(c3_boot, 97.5):.4f})"},
        {"Metric": "Delta C-Index (Tier 3 - Tier 1)", "Value": f"+{np.mean(delta_boot):.4f} (+{np.percentile(delta_boot, 2.5):.4f} to +{np.percentile(delta_boot, 97.5):.4f})"},
        {"Metric": "Paired Bootstrap Hypothesis Test p-value", "Value": p_val_str},
        {"Metric": "12-Month Continuous NRI (Total)", "Value": f"{total_cnri*100:.2f}% (Events: {nri_events*100:+.2f}%, Non-Events: {nri_nonevents*100:+.2f}%)"}
    ])
    stats_df.to_csv("results/tables/formal_hypothesis_tests.csv", index=False)
    print("\n================ FORMAL HYPOTHESIS & RECLASSIFICATION PROOF ================")
    print(stats_df.to_string(index=False))
    print("============================================================================\n")

if __name__ == "__main__":
    run_formal_statistical_tests()

