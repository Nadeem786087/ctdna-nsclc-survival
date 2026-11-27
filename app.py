import streamlit as st
import numpy as np
import pandas as pd
import matplotlib.pyplot as plt
from sklearn.impute import SimpleImputer
from sklearn.preprocessing import StandardScaler, OneHotEncoder
from sklearn.compose import ColumnTransformer
from sklearn.pipeline import Pipeline
from sksurv.linear_model import CoxPHSurvivalAnalysis
from sksurv.util import Surv

st.set_page_config(page_title="NSCLC ctDNA Survival Calculator", layout="wide")
st.title("Precision Oncology Clinical + ctDNA Survival Risk Calculator (mNSCLC)")
st.markdown("Integrates **baseline clinical covariates** with **CHIP-filtered plasma ctDNA metrics** trained on the MSK mNSCLC cohort ($N = 1,119$).")

@st.cache_resource
def train_reference_model():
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

    prep = ColumnTransformer([
        ("num", Pipeline([("imp", SimpleImputer(strategy="median")), ("sc", StandardScaler())]), clin_num + ctdna_num),
        ("cat", Pipeline([("imp", SimpleImputer(strategy="most_frequent")), ("ohe", OneHotEncoder(drop="first", handle_unknown="ignore", sparse_output=False))]), clin_cat)
    ])
    X = prep.fit_transform(df)
    y = Surv.from_arrays(event=df["OS_EVENT"].astype(bool), time=df["OS_MONTHS"].astype(float))
    model = CoxPHSurvivalAnalysis(alpha=1.0).fit(X, y)
    median_risk = float(np.median(model.predict(X)))
    return prep, model, median_risk

prep, model, cohort_median_risk = train_reference_model()

st.sidebar.header("Patient Clinical Profile")
age = st.sidebar.slider("Age at Sequencing (Years)", 25, 90, 64)
sex = st.sidebar.selectbox("Sex", ["Female", "Male"])
histology = st.sidebar.selectbox("Histology", ["Adenocarcinoma", "Squamous Cell Carcinoma", "Other"])
smoking = st.sidebar.checkbox("History of Smoking", value=True)
prior_tx = st.sidebar.checkbox("Prior Systemic Treatment", value=False)

st.sidebar.header("Plasma ctDNA Profile (CHIP-Filtered)")
ctdna_pos = st.sidebar.checkbox("Detectable Somatic ctDNA", value=True)
max_vaf = st.sidebar.number_input("Maximum Variant Allele Frequency (maxVAF)", 0.0, 1.0, 0.045 if ctdna_pos else 0.0, step=0.005, format="%.4f")
mut_count = st.sidebar.number_input("Somatic Mutation Count", 0, 30, 2 if ctdna_pos else 0)
clonal_ratio = st.sidebar.slider("Clonal Variant Ratio (VAF >= 0.5 x maxVAF)", 0.0, 1.0, 0.5 if ctdna_pos else 0.0)

st.sidebar.subheader("Driver Mutations Detected")
cols_d = st.sidebar.columns(2)
mut_tp53 = cols_d[0].checkbox("TP53")
mut_kras = cols_d[1].checkbox("KRAS")
mut_egfr = cols_d[0].checkbox("EGFR")
mut_stk11 = cols_d[1].checkbox("STK11")
mut_keap1 = cols_d[0].checkbox("KEAP1")
mut_pik3ca = cols_d[1].checkbox("PIK3CA")
mut_met = cols_d[0].checkbox("MET")
mut_erbb2 = cols_d[1].checkbox("ERBB2")

patient_df = pd.DataFrame([{
    "AGE": float(age),
    "SMOKING_BINARY": 1.0 if smoking else 0.0,
    "PRIOR_TX_BINARY": 1.0 if prior_tx else 0.0,
    "SEX": sex,
    "HISTOLOGY": histology,
    "ctdna_detected": 1 if (ctdna_pos and max_vaf > 0) else 0,
    "log10_max_vaf": np.log10((max_vaf if ctdna_pos else 0.0) + 1e-4),
    "somatic_mut_count": mut_count if ctdna_pos else 0,
    "clonal_ratio": clonal_ratio if ctdna_pos else 0.0,
    "mut_TP53": int(mut_tp53),
    "mut_KRAS": int(mut_kras),
    "mut_EGFR": int(mut_egfr),
    "mut_STK11": int(mut_stk11),
    "mut_KEAP1": int(mut_keap1),
    "mut_PIK3CA": int(mut_pik3ca),
    "mut_MET": int(mut_met),
    "mut_ERBB2": int(mut_erbb2),
}])

X_pat = prep.transform(patient_df)
risk_score = float(model.predict(X_pat)[0])
surv_fn = model.predict_survival_function(X_pat)[0]
risk_tier = "HIGH RISK" if risk_score >= cohort_median_risk else "LOW RISK"

c1, c2, c3, c4 = st.columns(4)
c1.metric("Predicted Risk Group", risk_tier)
c2.metric("6-Month Survival", f"{surv_fn(6.0)*100:.1f}%")
c3.metric("12-Month Survival", f"{surv_fn(12.0)*100:.1f}%")
c4.metric("24-Month Survival", f"{surv_fn(24.0)*100:.1f}%")

times = np.linspace(0.5, 36.0, 100)
fig, ax = plt.subplots(figsize=(8, 4))
ax.plot(times, [surv_fn(t) for t in times], color="#d62728" if risk_tier == "HIGH RISK" else "#1f77b4", lw=2.5)
ax.set_xlabel("Months From Baseline Plasma Sequencing")
ax.set_ylabel("Predicted Overall Survival Probability")
ax.set_title("Individualized Overall Survival Trajectory")
ax.set_ylim(0, 1.05)
ax.grid(alpha=0.3)
st.pyplot(fig)
