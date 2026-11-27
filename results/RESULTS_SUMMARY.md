# Study Results Summary: Integrated Clinical and Liquid Biopsy (ctDNA) Prognostic Modeling in NSCLC

## 1. Cohort Overview
- **Primary Discovery Cohort:** Memorial Sloan Kettering (`nsclc_ctdx_msk_2022`), filtered strictly to baseline plasma ctDNA sequencing (`ctDx_lung_panel` and `ACCESS129`), yielding **N = 1119 unique patients** with **618 mortality events (54.8%)** and a **median Overall Survival (OS) of 16.6 months**.
- **ctDNA Shedding & Clonal Filtering:** Canonical Clonal Hematopoiesis (CHIP) mutations (*DNMT3A, TET2, ASXL1*, etc.) were removed prior to feature aggregation. Baseline ctDNA shedding was detected in **61.1% (684/1,119)** of patients.

## 2. Nested 5-Fold Cross-Validation Benchmarks
| Feature_Tier                        | Model                     |   Mean_C_Index |   Std_C_Index |   Mean_tdAUC |   Integrated_Brier |
|:------------------------------------|:--------------------------|---------------:|--------------:|-------------:|-------------------:|
| Tier 1: Clinical Baseline Only      | CoxPH (L2 Ridge)          |         0.6462 |        0.0122 |       0.7169 |             0.1574 |
| Tier 1: Clinical Baseline Only      | Random Survival Forest    |         0.648  |        0.0111 |       0.7202 |             0.1568 |
| Tier 1: Clinical Baseline Only      | Gradient Boosted Survival |         0.6455 |        0.0121 |       0.7116 |             0.1584 |
| Tier 2: ctDNA Liquid Biopsy Only    | CoxPH (L2 Ridge)          |         0.6627 |        0.0155 |       0.7226 |             0.1523 |
| Tier 2: ctDNA Liquid Biopsy Only    | Random Survival Forest    |         0.664  |        0.0253 |       0.7267 |             0.1528 |
| Tier 2: ctDNA Liquid Biopsy Only    | Gradient Boosted Survival |         0.6612 |        0.0252 |       0.7167 |             0.1536 |
| Tier 3: Integrated Clinical + ctDNA | CoxPH (L2 Ridge)          |         0.6976 |        0.0179 |       0.778  |             0.1429 |
| Tier 3: Integrated Clinical + ctDNA | Random Survival Forest    |         0.6959 |        0.0258 |       0.773  |             0.1447 |
| Tier 3: Integrated Clinical + ctDNA | Gradient Boosted Survival |         0.6973 |        0.0259 |       0.7749 |             0.1457 |

### Key Performance Findings
- Adding CHIP-filtered plasma ctDNA features to baseline clinical covariates improved 5-fold cross-validated **Harrell's C-index from 0.6462 to 0.6976 (+0.0514)** and **mean time-dependent AUC from 0.7169 to 0.7780 (+0.0611)**, while reducing the **Integrated Brier Score from 0.1574 to 0.1429**.
- Out-of-fold median risk stratification separated patients into distinct high-risk and low-risk survival groups (**Log-Rank p = 5.47e-28**).

## 3. Multivariable Cox Proportional Hazards (Top Predictors)
| covariate                         |   exp(coef) |   exp(coef) lower 95% |   exp(coef) upper 95% |           p |
|:----------------------------------|------------:|----------------------:|----------------------:|------------:|
| PRIOR_TX_BINARY                   |    0.788865 |              0.73084  |              0.851496 | 1.17147e-09 |
| mut_KEAP1                         |    1.16778  |              1.07914  |              1.26369  | 0.000117527 |
| HISTOLOGY_Squamous Cell Carcinoma |    1.64505  |              1.23391  |              2.19317  | 0.000692592 |
| HISTOLOGY_Other                   |    1.40178  |              1.07301  |              1.8313   | 0.0132603   |
| SEX_Male                          |    1.17292  |              1.00818  |              1.36459  | 0.0388779   |
| mut_KRAS                          |    1.08986  |              1.00346  |              1.1837   | 0.0411625   |
| mut_EGFR                          |    0.915124 |              0.835751 |              1.00203  | 0.0553572   |
| log10_mean_vaf                    |    1.15048  |              0.990333 |              1.33653  | 0.0668102   |
| mut_TP53                          |    1.0831   |              0.982877 |              1.19355  | 0.107103    |
| somatic_mut_count                 |    0.906128 |              0.797694 |              1.0293   | 0.129559    |

## 4. Subgroup Sensitivity Analysis
| Clinical_Subgroup              |   N_Patients |   Deaths_Events |   Median_OS_Months |   C_Index |
|:-------------------------------|-------------:|----------------:|-------------------:|----------:|
| Overall Cohort                 |         1119 |             613 |               16.6 |    0.71   |
| Histology: Adenocarcinoma      |          954 |             507 |               18   |    0.7003 |
| Histology: Squamous Cell       |           72 |              49 |               10.3 |    0.6526 |
| Treatment: Naive (No Prior Tx) |          711 |             377 |               10.2 |    0.677  |
| Treatment: Previously Treated  |          391 |             229 |               27.9 |    0.6453 |
| ctDNA-Positive Shedders Only   |          684 |             434 |               12.6 |    0.6952 |

## 5. Generated Publication Figures (`results/figures/`)
1. `fig1_kaplan_meier_stratification.png`: Out-of-fold Kaplan-Meier overall survival curves comparing high- vs. low-risk molecular-clinical strata.
2. `fig2_shap_summary.png`: Global SHAP feature attribution beeswarm plot illustrating mortality risk drivers.
3. `fig3_cox_forest_plot.png`: Multivariable Cox hazard ratios with 95% confidence intervals.
4. `fig4_decision_curve_analysis.png`: 12-month Decision Curve Analysis demonstrating superior clinical net benefit over clinical staging alone.
