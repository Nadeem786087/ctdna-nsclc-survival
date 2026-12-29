# Incremental Prognostic Value of Plasma ctDNA Features Over Clinical Variables for Overall Survival in Advanced NSCLC

**Can circulating tumour DNA (ctDNA) provide prognostic information beyond routinely available clinical variables in advanced non-small cell lung cancer (NSCLC)?**

This project evaluates the incremental prognostic value of plasma ctDNA features when added to a clinical survival model. Using a retrospective analysis of a public cBioPortal cohort, it compares clinical-only, ctDNA-only, and integrated clinical–ctDNA models for overall survival.

The analysis focuses on model discrimination, time-dependent prediction performance, calibration, risk stratification, decision-curve analysis, and the consistency of incremental performance across validation settings.

> **Research use only.** This project is an exploratory retrospective research analysis. It is not a medical device, has not been established for prospective clinical use, and must not be used to make individual patient-management or treatment decisions.

---

## Reproducibility check

The [independent Cox check](results/RESULTS_SUMMARY.md) reproduces discrimination from the processed data. See [main results](check.txt) and [age sensitivity](no_age.txt). Sampling chronology is unresolved. The processed age-at-sequencing field has no numeric values. Verify actual draw dates against the survival time origin before interpreting any sample as baseline.

## Live application

Explore the interactive research application:

**[Launch the NSCLC ctDNA Survival Risk Explorer](https://ctdna-nsclc-survival.streamlit.app/)**

The Streamlit application provides an interactive interface for exploring illustrative clinical and ctDNA feature profiles and examining model-derived survival-risk estimates.

The application is intended for research and educational exploration only. Its outputs are not individualised clinical predictions and should not be interpreted as treatment recommendations.

---

## Study overview

| Component | Description |
|---|---|
| Disease | Advanced non-small cell lung cancer (NSCLC) |
| Biomarker domain | Baseline plasma circulating tumour DNA (ctDNA) |
| Data source | Public cBioPortal `nsclc_ctdx_msk_2022` cohort |
| Analysis population | 1,102 QC-passed plasma samples |
| Observed deaths | 606 |
| Survival endpoint | Overall survival (OS) |
| Survival-time variable | `OS_MONTHS` |
| Reported Kaplan–Meier median OS | 27.6 months |
| Primary modelling framework | Cox proportional hazards survival modelling |
| Integrated model | Clinical variables + ctDNA features |

**Time-origin clarification:** Overall survival is measured from diagnosis using the cohort's `OS_MONTHS` field. It is not measured from the date of plasma collection, and the analysis does not use left truncation.

---

## Model comparison

Three feature sets were evaluated to assess the incremental contribution of ctDNA information.

| Model | Feature set | 5-fold C-index (SD) | Uno IPCW C (36 months) | Mean tdAUC (6–24 months) | IBS | Scaled Brier vs. KM null |
|---|---|---:|---:|---:|---:|---:|
| **Tier 1** | Clinical baseline (5 features) | 0.6520 (0.0329) | 0.6350 | 0.7260 | 0.1860 | 10.5% |
| **Tier 2** | ctDNA only (7 features) | 0.6636 (0.0106) | 0.6509 | 0.7233 | 0.1824 | 12.2% |
| **Tier 3** | Integrated clinical + ctDNA | **0.7027 (0.0169)** | **0.6858** | **0.7858** | **0.1700** | **18.2%** |

The integrated model achieved the strongest reported performance across the displayed metrics in this analysis. These results describe retrospective model performance and do not establish clinical utility or prospective generalisability.

---

## Key findings

### Incremental discrimination

- **Repeated cross-validation:** The integrated model showed a paired C-index gain of **+0.0513** over the clinical baseline across 10 × 5 repeated cross-validation (SD 0.0023; range 0.0478–0.0557).
- **Patient-level bootstrap:** The estimated C-index gain was **+0.0510** across 1,000 resamples (95% CI: +0.0324 to +0.0705; empirical p = 1/1001).
- **Treatment-naive subgroup:** In the subgroup of 711 patients, the out-of-fold C-index increased by **+0.0930**, from 0.5727 to 0.6657.

### Reclassification

At 12 months, the reported Kaplan–Meier-weighted continuous net reclassification improvement (NRI) was:

- **Overall continuous NRI:** 65.0% (95% CI: 52.1% to 79.3%).
- **Events component:** +39.7%.
- **Non-events component:** +25.3%.

### Geographic hold-out evaluation

A geographic hold-out analysis trained on the MSK cohort (n = 977) and evaluated on the Sydney cohort (n = 125) produced:

| Model | C-index |
|---|---:|
| Clinical baseline | 0.6582 |
| Integrated clinical + ctDNA | 0.6830 |
| Difference | +0.025 |

The reported difference was **+0.025** (95% CI: −0.024 to +0.074). Because this interval includes zero, the result should be interpreted as an encouraging but statistically uncertain estimate of performance improvement in this hold-out cohort—not conclusive evidence of geographic generalisability.

### Multivariable Cox associations

The reported unpenalized multivariable Cox model identified the following associations:

| Variable | Hazard ratio | p-value |
|---|---:|---:|
| ctDNA detected | 2.57 | <0.001 |
| log10 maxVAF | 1.23 | 0.009 |
| *KEAP1* | 1.94 | 0.001 |
| *EGFR* | 0.72 | 0.014 |
| Squamous histology | 1.75 | <0.001 |

These are observational model associations, not causal effects. Hazard ratios should be interpreted in the context of the cohort, model specification, and covariate coding.

---

## Visual results

The repository includes figures illustrating out-of-fold survival stratification and model evaluation.

### Figure 1 — Out-of-fold survival stratification

![Out-of-fold survival stratification](results/figures/fig1_kaplan_meier_stratification.png)

### Figure 2 — Decision-curve analysis and calibration

![Decision-curve analysis and calibration](results/figures/fig4_dca_and_calibration.png)

---

## Interactive application

The deployed Streamlit application provides an interactive research interface for exploring model inputs and outputs.

**[Open the live NSCLC ctDNA Survival Risk Explorer](https://ctdna-nsclc-survival.streamlit.app/)**

The application is designed to support exploration of:

- Clinical baseline characteristics.
- Baseline ctDNA detection and variant-related features.
- Illustrative input profiles.
- Model-derived risk estimates and survival curves.
- Explanatory context for interpreting the model output.

**Important:** The interactive application is a research demonstration. It should not be used to estimate an individual patient's prognosis or guide clinical decisions.

---

## Methods and reproducibility

The analysis compares three modelling strategies:

1. **Clinical baseline:** Five clinical features.
2. **ctDNA-only:** Seven ctDNA features.
3. **Integrated model:** Clinical and ctDNA features combined.

The interactive application uses a ridge-penalised Cox survival model (`alpha = 1.0`) and the QC-passed cohort defined by `SUCCESSFUL_CTDX_LUNG == TRUE`.

The application code documents the model inputs, preprocessing, and survival-time definition. The performance statistics displayed in the application are reported manuscript values; they are not recomputed by the application at runtime.

For detailed implementation, analysis scripts, supporting materials, and the reporting checklist, see the repository folders and files.

---

## Run locally

### 1. Clone the repository

```bash
git clone https://github.com/Nadeem786087/ctdna-nsclc-survival.git
cd ctdna-nsclc-survival
```

### 2. Install dependencies

```bash
pip install -r requirements.txt
```

### 3. Launch the Streamlit application

```bash
streamlit run app.py
```

The application will be available at the local address displayed in your terminal.

---

## Repository structure

```text
ctdna-nsclc-survival/
├── data/
│   └── processed/
├── literature/
├── manuscript/
├── results/
│   └── figures/
├── src/
├── app.py
├── requirements.txt
├── TRIPOD_AI_Checklist.md
├── LICENSE
└── README.md
```

---

## Limitations and interpretation

This project should be interpreted within the limits of its retrospective design and available cohort data.

- The analysis uses a public observational cohort and does not establish causality.
- Internal cross-validation does not replace prospective validation.
- The geographic hold-out estimate has a confidence interval that includes zero.
- Performance estimates depend on cohort composition, feature definitions, preprocessing, and modelling choices.
- The reported survival endpoint is measured from diagnosis, not plasma collection.
- The Streamlit application is an exploratory interface, not a clinically validated prognostic instrument.
- Further independent validation, calibration assessment, and prospective evaluation would be required before any clinical application could be considered.

---

## Author

**Muhammad Nadeem**
Bioinformatics Graduate, Government College University Faisalabad (GCUF), Pakistan

- **GitHub:** [Nadeem786087](https://github.com/Nadeem786087)
- **Project repository:** [ctdna-nsclc-survival](https://github.com/Nadeem786087/ctdna-nsclc-survival)
- **Live application:** [NSCLC ctDNA Survival Risk Explorer](https://ctdna-nsclc-survival.streamlit.app/)

## License

This project is released under the MIT License. See [`LICENSE`](LICENSE) for details.
