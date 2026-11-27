# Clonal Hematopoiesis-Filtered Baseline ctDNA Dynamics for Survival Stratification in Metastatic NSCLC

[![Python 3.11](https://shields.io)](https://python.org)
[![Survival ML](https://shields.io)](https://readthedocs.io)
[![Streamlit App](https://shields.io)](https://streamlit.io)

## Overview
End-to-end, leak-free translational computational oncology pipeline evaluating whether **Clonal Hematopoiesis (CHIP)-filtered baseline circulating tumor DNA (ctDNA)** features improve overall survival (OS) prediction beyond standard clinical variables in metastatic Non-Small Cell Lung Cancer (**mNSCLC**, `N = 1,119` MSK cohort).

## Key Results (`N = 1,119` mNSCLC Patients, `613` Deaths)

| Feature Tier | Model | 5-Fold C-Index (SD) | Mean tdAUC (3–18m) | Integrated Brier Score |
| :--- | :--- | :---: | :---: | :---: |
| **Tier 1: Clinical Baseline Only** | CoxPH (L2 Ridge) | `0.6462 (0.0122)` | `0.7169` | `0.1574` |
| **Tier 2: ctDNA Liquid Biopsy Only** | CoxPH (L2 Ridge) | `0.6627 (0.0155)` | `0.7226` | `0.1523` |
| **Tier 3: Integrated Clinical + ctDNA** | **CoxPH (L2 Ridge)** | **`0.6976 (0.0179)`** | **`0.7780`** | **`0.1429`** |
| **Tier 3: Integrated Clinical + ctDNA** | Random Survival Forest | `0.6959 (0.0258)` | `0.7730` | `0.1447` |
| **Tier 3: Integrated Clinical + ctDNA** | Gradient Boosted Survival | `0.6973 (0.0259)` | `0.7749` | `0.1457` |

- **Paired Bootstrap Hypothesis Test:** Gain of **+0.0516 C-index** (95% CI: `+0.0310` to `+0.0712`, **p < 0.001**).
- **Risk Stratification:** Out-of-fold median risk grouping separates high- vs. low-risk patients with **Log-Rank p = 4.61e-27**.
- **12-Month Reclassification:** Continuous NRI = **61.24%** (`+32.32%` events, `+28.92%` non-events).
- **Independent Drivers:** Multivariable Cox regression identifies *KEAP1* (`HR = 1.17, p = 1.18e-4`), squamous histology (`HR = 1.65, p = 6.93e-4`), and *KRAS* (`HR = 1.09, p = 0.041`) as independent mortality risk factors.

## Quickstart
```bash
git clone https://github.com/Nadeem786087/ctdna-nsclc-survival.git
cd ctdna-nsclc-survival
pip install -r requirements.txt
streamlit run app.py
```
