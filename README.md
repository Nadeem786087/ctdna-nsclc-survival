# Incremental Prognostic Value of Baseline Plasma ctDNA Features Over Clinical Variables for Overall Survival in Advanced NSCLC

> **Research Use Only — Not a medical device and not for clinical decision-making.**  
> Retrospective cross-validated analysis of the public cBioPortal `nsclc_ctdx_msk_2022` cohort (**N = 1,102** QC-passed baseline plasma samples; **606 deaths**; Kaplan–Meier median OS **27.6 months**). Survival time (`OS_MONTHS`) is measured from **diagnosis** without left truncation.

## Live Interactive Risk Explorer
**Launch Cloud Calculator:** [https://streamlit.app](https://streamlit.app)

## Key Results (N = 1,102 QC-Passed Cohort)

| Feature Set | 5-Fold C-Index (SD) | Uno IPCW C (36 mo) | Mean tdAUC (6–24 mo) | IBS | Scaled Brier vs. KM Null |
| :--- | :---: | :---: | :---: | :---: | :---: |
| **Tier 1: Clinical Baseline (5 features)** | `0.6520 (0.0329)` | `0.6350` | `0.7260` | `0.1860` | `10.5%` |
| **Tier 2: ctDNA Only (7 features)** | `0.6636 (0.0106)` | `0.6509` | `0.7233` | `0.1824` | `12.2%` |
| **Tier 3: Integrated Clinical + ctDNA** | **`0.7027 (0.0169)`** | **`0.6858`** | **`0.7858`** | **`0.1700`** | **`18.2%`** |

- **10x5 Repeated CV Paired Gain:** **+0.0513 C-index** (`SD 0.0023`, range `0.0478–0.0557`).
- **Patient-Level Bootstrap Gain (1,000 resamples):** **+0.0510** (`95% CI: +0.0324 to +0.0705`, empirical `p = 1/1001`).
- **12-Month KM-Weighted Continuous NRI:** **65.0%** (`95% CI: 52.1% to 79.3%`; events `+39.7%`, non-events `+25.3%`).
- **Treatment-Naive Subgroup (n = 711):** Out-of-fold C-index improves by **+0.0930** (`0.5727` -> `0.6657`).
- **Geographic Hold-Out (Train MSK n=977, Test Sydney n=125):** Integrated C-index `0.6830` vs. Clinical `0.6582` (`Delta C = +0.025`, `95% CI: -0.024 to +0.074`).
- **Unpenalized Multivariable Cox HRs:** ctDNA detected `HR = 2.57` (`p < 0.001`), log10 maxVAF `HR = 1.23` (`p = 0.009`), *KEAP1* `HR = 1.94` (`p = 0.001`), *EGFR* `HR = 0.72` (`p = 0.014`), squamous histology `HR = 1.75` (`p < 0.001`).

## Visual Summary

| Out-of-Fold Survival Stratification (Figure 1) | Out-of-Fold Decision Curve & Calibration (Figure 2) |
| :---: | :---: |
| ![Figure 1](results/figures/fig1_kaplan_meier_stratification.png) | ![Figure 2](results/figures/fig4_dca_and_calibration.png) |

## Quickstart
```bash
git clone https://github.com/Nadeem786087/ctdna-nsclc-survival.git
cd ctdna-nsclc-survival
pip install -r requirements.txt
streamlit run app.py
```

**Author:** Muhammad Nadeem (Bioinformatics Graduate, GCUF) | **License:** MIT (see `LICENSE`)

