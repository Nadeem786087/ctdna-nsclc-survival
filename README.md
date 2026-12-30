# Plasma ctDNA and overall survival in advanced lung cancer

**Research question.** Among people with advanced non-small cell lung cancer, how much does adding plasma features change the ranking of survival outcomes when follow-up starts at different times?

The distinction matters. A patient who joins a cohort six months after diagnosis has already survived those six months. A diagnosis-based model should only include that person in the risk set once they enter observation.

## December 2026 reanalysis

I compared ridge Cox models using clinical variables alone and with seven plasma features. Follow-up uses days since diagnosis of stage IV or recurrent disease. The delayed-entry analysis uses the public cohort-entry event. Blood collection dates have not been independently established. These are retrospective sensitivity analyses, with no individual treatment or screening use.

| Analysis | Patients | Five-fold C, clinical → combined | Sydney C, clinical → combined |
|---|---:|---:|---:|
| Historical model ignoring entry, including age | 1,102 | 0.652 → 0.703 | 0.658 → 0.683 |
| Delayed entry, excluding negative entry dates | 927 | 0.553 → 0.643 | 0.479 → 0.571 |
| Delayed entry, single plasma record only | 701 | 0.560 → 0.646 | 0.480 → 0.579 |
| Delayed entry, setting negative entry dates to zero | 932 | 0.558 → 0.642 | 0.473 → 0.568 |
| Time since entry, positive entry dates only | 843 | 0.538 → 0.654 | 0.446 → 0.611 |

**Interpretation.** In the 927-person analysis, training on 831 MSK patients and evaluating 96 Sydney patients gave a C-index difference of +0.092. Its paired 95% percentile interval was +0.028 to +0.156 across 2,000 resamples of Sydney patients, conditioning on the fitted models. Absolute combined discrimination in Sydney remained modest at 0.571. Only 2 of the 96 patients were censored. The differences across rows reflect changes in population, age adjustment, eligible pairs and time origin. They cannot isolate the effect of delayed entry. The same public resource informed the earlier analyses, so independent replication is still needed.

## Cohort and methods

- The processed table contains 1,119 patients. Assay QC retained 1,102 patients with 606 deaths. Median entry was 32 days at MSK versus 139 days in Sydney. All 170 records whose exit rounded to their entry day were censored. They had no positive observation interval and were excluded. Five Sydney records with entry before diagnosis were handled in two ways.
- Exit uses recorded death days where available. Censored exit uses OS_MONTHS multiplied by 30.44 and rounded to days. The risk interval is open at entry and closed at exit. C-index pairs require both patients under observation at the earlier death and strictly different exit times. This is an unweighted, risk-set-restricted measure and can depend on the censoring and entry distributions.
- Of 1,102 patients, 283 had multiple eligible plasma records across the two queried panels. The single-record sensitivity run reduces ambiguity about ordering but cannot establish collection time. It retains 605 MSK and 96 Sydney patients.
- Age was unavailable for 247/977 MSK and 125/125 Sydney patients. The updated models omit it. Clinical predictors include smoking, prior treatment, sex and histology. Plasma predictors include detection, log maximum variant allele fraction when detected and indicators for TP53, KRAS, EGFR, STK11 and KEAP1.
- Scaling, imputation and categorical encoding are fitted on training patients. The ridge penalty is fixed at one. The five folds are stratified by event. The site evaluation is a separate split of overlapping data. The analysis uses cohort entry as a proxy for observation start. Predictor availability by entry and the consequences of informative censoring remain unresolved.

## Reproduce

In a fresh Python 3.12 environment run the following from the repository root.

```sh
python -m pip install -r requirements-entry.txt
python test_entry.py
python entry_analysis.py
```

[Entry analysis](entry_analysis.py) joins the existing processed CSV with public cBioPortal events and writes [aggregate results](entry_results.json). The script checks patient linkage, endpoint agreement and interval consistency. [Earlier benchmark](#how-much-does-plasma-ctdna-add-to-a-clinical-survival-model) documents the historical comparison. Older figures, application estimates and manuscript drafts use earlier methods. Do not cite them as delayed-entry results.

## Sources

[Jee et al., Nature Medicine (2022)](https://doi.org/10.1038/s41591-022-02047-z) • [cBioPortal cohort](https://www.cbioportal.org/study/summary?id=nsclc_ctdx_msk_2022) • [Clinical events](https://www.cbioportal.org/api/studies/nsclc_ctdx_msk_2022/clinical-events). This secondary analysis uses a different question and model specification from the original paper. See [licence](LICENSE) for repository code. Respect the original data terms.

Muhammad Nadeem • Analysis code and documentation revised with AI assistance.


# TRIPOD+AI checklist mapped to `main.tex`

**Study type:** development of a prognostic model with internal validation (repeated 5-fold cross-validation) and a limited geographic evaluation (train MSK, test Sydney). Items marked D or D;E apply; E-only items apply to the hold-out.
**Checklist version:** the 27-item / 52-sub-item TRIPOD+AI expanded checklist (Collins et al., *BMJ* 2024;385:e078378; version dated 7 February 2024). Item numbering and topics follow that document; the notes are my own paraphrases.
**Assessment basis:** the compiled draft `manuscript_draft.pdf` (sections cited as §N, tables and figures as numbered in that PDF). "Where" refers to `main.tex` unless noted.

## Summary

| Status | Items |
|---|---|
| Reported | 13 |
| Partially reported | 21 |
| Not reported | 12 |
| Not applicable | 6 |
| **Total** | **52** |

This is an honest self-assessment, not a claim of full compliance: the manuscript is **not yet fully TRIPOD+AI-compliant**. The largest gaps are sample-size justification (10), dates (5b), fairness (14), participant flow and development-versus-evaluation comparison (20a-20c), open-science declarations (18a-18d, 19), and implementation items (27a-27b). The TRIPOD+AI for Abstracts checklist (13 items) was not assessed.

**Section key:** §1 Introduction; §2.1 Data source and cohort; §2.2 Outcome and time origin; §2.3 Features; §2.4 Models and internal validation; §2.5 Reclassification, calibration and clinical utility; §2.6 Interpretation model and geographic hold-out; §2.7 Reproducibility and reporting; §3.1 Cohort; §3.2 Discrimination and overall accuracy; §3.3 Reclassification, calibration and net benefit; §3.4 Subgroups; §3.5 Multivariable hazard ratios; §3.6 Geographic hold-out; §4 Discussion; §4.1 Limitations; §4.2 Conclusion. Tables 1-6: cohort, CV performance, incremental value, subgroups, hazard ratios, hold-out. Figures 1-5: Kaplan-Meier, decision curve and calibration, no-prior-treatment Kaplan-Meier, forest plot, ridge coefficients.

## Checklist

| Item | Topic | D/E | Status | Where in `main.tex` | Notes / what is missing |
|---|---|---|---|---|---|
| 1 | Title | D;E | Partially reported | Title | Says 'incremental prognostic value ... cross-validated analysis'; does not say a prognostic model was developed. |
| 2 | Abstract | D;E | Partially reported | Abstract | Structured abstract present; the 13-item TRIPOD+AI for Abstracts checklist was not completed and calibration is not summarized in the abstract. |
| 3a | Healthcare context, rationale, existing models | D;E | Partially reported | §1 | Context and rationale given; no existing prognostic models are cited or compared. |
| 3b | Target population, intended purpose and users | D;E | Partially reported | §1, §4.2 | Population stated (advanced NSCLC); intended use is 'research only' but users and care-pathway role are not described. |
| 3c | Known health inequalities | D;E | Not reported | - | Not discussed. |
| 4 | Objectives (development / validation) | D;E | Reported | §1 (last paragraph) | States cross-validated development and geographic evaluation; wording could say 'development and internal/geographic evaluation' explicitly. |
| 5a | Data sources, rationale, representativeness | D;E | Reported | §2.1, §4.1 | Public cohort; rationale and representativeness limits discussed. |
| 5b | Dates of data collection and follow-up | D;E | Not reported | - | Accrual dates and end of follow-up are not stated (take from the source study). |
| 6a | Setting, number and location of centres | D;E | Reported | §2.1 | MSK and a community practice in Sydney. |
| 6b | Eligibility criteria | D;E | Reported | §2.1 | Stage IV/recurrent NSCLC; QC exclusions listed. |
| 6c | Treatments received and handling | D;E | Partially reported | §2.3, Table 1, §4.1 item 3 | Prior treatment is a predictor; treatment after sampling is not modeled (stated), and its distribution is not reported. |
| 7 | Data pre-processing and quality checks (incl. across groups) | D;E | Partially reported | §2.1, §2.3 | Cleaning, CH-gene filter and QC described; consistency across sociodemographic groups not addressed. |
| 8a | Outcome definition and time horizon | D;E | Reported | §2.2, §2.4-2.5 | OS from OS_MONTHS/OS_STATUS; horizons 6-24 months for metrics, 36 months for Uno C. |
| 8b | Qualifications of subjective outcome assessors | D;E | Not applicable | - | Death is not subjectively assessed. |
| 8c | Blinding of outcome assessment | D;E | Not applicable | - | Not relevant for all-cause death. |
| 9a | Choice of initial predictors and pre-selection | D | Partially reported | §2.3 | Final features described; the earlier 12-14 feature sets and the data-driven reduction to 7 (after seeing collinearity in the full data) are not reported. |
| 9b | Predictor definitions, how and when measured | D;E | Reported | §2.3 | Definitions given; timing is 'baseline plasma sample' (selected by sample-identifier order). |
| 9c | Qualifications of subjective predictor assessors | D;E | Not applicable | - | Predictors are assay- or record-derived. |
| 10 | Sample size justification | D;E | Not reported | - | No justification given. All available data used; 606 events for 13 model parameters (about 47 events per parameter). |
| 11 | Missing data handling | D;E | Partially reported | §2.1, §2.3, §2.4, Table 1 footnote | Age (372 missing) and exclusions described; imputation within training folds only. Per-predictor missing counts for all variables are not tabulated. |
| 12a | How data were used and partitioned; leakage | D | Reported | §2.4, §2.6 | 5-fold CV (10 repeats) plus MSK-train/Sydney-test; preprocessing fit in training folds; one sample per patient. |
| 12b | Predictor handling (scaling, transformation) | D | Reported | §2.3, §2.4 | Standardization, one-hot, spike-at-zero log VAF. |
| 12c | Model type, rationale, building steps, tuning, internal validation | D | Partially reported | §2.4 | Model and CV described; no tuning was done (alpha fixed at 1.0) but this is not stated explicitly and rationale is brief. |
| 12d | Heterogeneity across clusters (hospitals, countries) | D;E | Partially reported | §2.6, Table 6, §4.1 item 5 | Site handled only through the hold-out; clustering by site was not modeled in CV. |
| 12e | Performance measures and plots, time points, model comparison | D;E | Reported | §2.4-2.5, Table 2-3, Fig 1-2 | Discrimination, calibration, Brier, NRI, decision curve; censoring handled. |
| 12f | Model updating | E | Not applicable | - | No recalibration or updating was performed. |
| 12g | How predictions were calculated for evaluation | E | Reported | §2.6, Declarations | Model trained on MSK and applied to Sydney; code available. |
| 13 | Class imbalance methods | D;E | Not applicable | - | None used. |
| 14 | Fairness approaches | D;E | Not reported | - | Race and ethnicity fields were not analyzed; only histology subgroups reported. |
| 15 | Model output and classification thresholds | D | Partially reported | §3.2, Fig 1 | Output is linear predictor / survival probability; high/low risk uses the cohort median (descriptive), with no care-pathway rationale. |
| 16 | Differences between development and evaluation data | D;E | Partially reported | §2.6, §4.1 item 5 | Same assay, age missing in Sydney noted; distributions and eligibility/outcome differences not tabulated. |
| 17 | Ethics approval / waiver | D;E | Partially reported | Declarations | States secondary analysis of de-identified public data; no IRB or waiver statement. |
| 18a | Funding and role of funders | D;E | Not reported | Declarations | Placeholder: to be completed by the authors. |
| 18b | Conflicts of interest | D;E | Not reported | Declarations | Placeholder: to be completed by the authors. |
| 18c | Protocol availability | D;E | Not reported | - | Not stated; no protocol was prepared. |
| 18d | Registration | D;E | Not reported | - | Not stated; study was not registered. |
| 18e | Data availability | D;E | Partially reported | Declarations, README | Public cBioPortal study id given; availability of the processed CSV and a data dictionary not stated in main.tex. |
| 18f | Code availability and software versions | D;E | Partially reported | Declarations, §2.7, README | Repository URL given; package versions are in the README, not in main.tex. |
| 19 | Patient and public involvement | D;E | Not reported | - | Not stated; there was none. |
| 20a | Participant flow, outcomes, follow-up | D;E | Partially reported | §2.1, §3.1 | N, exclusions and deaths given; no flow diagram, no starting count, no median follow-up. |
| 20b | Participant characteristics and missing data | D;E | Partially reported | §3.1, Table 1 | Overall characteristics shown; not by site, no key dates, post-baseline treatment, or per-predictor missingness. |
| 20c | Distribution of predictors in evaluation vs development data | E | Not reported | - | Sydney vs MSK predictor and outcome distributions are not compared. |
| 21 | Participants and events in each analysis | D;E | Partially reported | §3.1, §3.6, Table 4, Table 6 | Overall and Sydney (125; 99 deaths) given; MSK training n and events and fold sizes are not stated. |
| 22 | Full model specification for predictions | D | Partially reported | Fig 5, Declarations | Coefficients plotted, not tabulated in main.tex; the full specification (coefficients, scaling, baseline survival) is in the README and app code. |
| 23a | Performance with confidence intervals, subgroups, plots | D;E | Partially reported | §3.2-3.6, Tables 2-4, 6, Fig 1-2 | CIs for delta C, NRI, Sydney C and calibration groups; no CIs for per-model C, Uno C, Brier or subgroup C. |
| 23b | Heterogeneity in performance across clusters | D;E | Partially reported | §3.6, Table 6 | Single hold-out only (Sydney, n = 125). |
| 24 | Model updating results | E | Not applicable | - | No updating performed. |
| 25 | Interpretation including fairness, in context | D;E | Reported | §4 | Interpreted against the source study; fairness not discussed (see item 14). |
| 26 | Limitations | D;E | Reported | §4.1 | Eight limitations with likely biases. |
| 27a | Handling of poor-quality or unavailable inputs at implementation | D | Not reported | - | Not in main.tex; the app imputes unknown age with the cohort median (README). |
| 27b | User interaction and expertise needed | D | Not reported | - | Not in main.tex; the app is research-only (README). |
| 27c | Next steps for applicability and generalizability | D;E | Reported | §4.2 | Calls for external/prospective validation with draw-date survival and entry times. |

## Closing the gaps in `main.tex` (suggested wording; edit before use)

- **5b (dates):** add the accrual start/end and end of follow-up from the source study's Methods (not reproduced here because I did not re-verify the dates).
- **10 (sample size):** "No formal sample-size calculation was performed; all available data were used. The integrated model has 13 parameters and 606 events (about 47 events per parameter)."
- **12c:** "The ridge penalty (alpha = 1.0) was fixed in advance; no hyperparameters were tuned."
- **9a:** report the initial 12-14 candidate ctDNA features and state that the reduction to 7 was made after inspecting collinearity in the full cohort.
- **17:** "This secondary analysis used de-identified public data; no additional ethics approval or consent was required [confirm with your institution]."
- **18c, 18d, 19:** "No protocol was prepared, the study was not registered, and there was no patient or public involvement."
- **18a, 18b:** authors to complete.
- **14, 3c:** add a sentence that race and ethnicity were not analyzed and that fairness could not be assessed.
- **20a, 20b, 20c, 21:** add a flow diagram (source cohort to 1,119 to 1,102), median follow-up (reverse Kaplan-Meier), MSK vs Sydney characteristics, and per-analysis N and events.
- **23a:** add bootstrap CIs for per-model C-index, Uno C, and subgroup C-indices.
- **2:** complete the TRIPOD+AI for Abstracts checklist and add a calibration summary to the abstract.
- **22, 18e, 18f, 27a, 27b:** point to the README (model specification, software versions, processed-data file, missing-input handling, intended users).


# How much does plasma ctDNA add to a clinical survival model?

Use Python 3.12 and install `python -m pip install -r requirements-checks.txt`. Run `python check_cox.py` beside the data directory. The script independently fits ridge Cox models using a Breslow objective in SciPy. It checks unique patients, event coding and times, estimates preprocessing within training folds, and evaluates the same patients under all three models. Input SHA-256 for data/processed/msk_nsclc_baseline_ctdna.csv is 5d17b8be5ed239a71194cfbe3aa91cb88a8863aafd9d1f9574c4a9478eafd3b6.

| Predictors | Mean five-fold C | Sydney C |
|---|---:|---:|
| Clinical | 0.6520 | 0.6582 |
| Plasma only | 0.6636 | 0.6093 |
| Combined | 0.7027 | 0.6830 |

Of 1,119 records, 1,102 passed the assay filter, with 606 events. For the site comparison the models were fitted on 977 MSK records. Resampling the 125 Sydney patients in pairs across models gave a 95% percentile interval of −0.026 to +0.072 for the difference in C (2,000 draws, seed 42). This interval conditions on the fitted models. More data from independent sites are needed to estimate transportability.

Scope covers discrimination from the processed table. The check does not recreate sample selection, establish when survival follow-up began, or verify clinical utility. The full cohort CV and the site evaluation overlap. The Sydney analysis is a separate design within the same resource.

## Age sensitivity
Run `python check_cox.py data/processed/msk_nsclc_baseline_ctdna.csv --without-age`. The original clinical specification uses AGE_CURRENT, missing after numeric conversion for 372 of 1,102 patients. Excluding it left a mean C-index difference of 0.0496 in five-fold evaluation, compared with 0.0507 originally. The Sydney values were unchanged to five decimal places. This check cannot establish that age or other variables were recorded before follow-up.

The processed table contains 613 events before QC and 606 after QC. The earlier summary reported 618 and is retained in Git history only.


## Project file guide

- `src/` contains acquisition, preprocessing, modeling and validation scripts. `data/` holds source and processed data; `results/` holds figures, tables and recorded outputs.
- `app.py` is a research-only Streamlit explorer, not a clinical decision tool.
- `check_cox.py` independently checks ridge Cox discrimination. The two `results/cox_*.txt` files record its check outputs.
- `entry_analysis.py` assesses cohort-entry sensitivity; `entry_results.json` records its output. Cohort entry is not a verified plasma draw date.
- `test_entry.py` is a synthetic sanity check for delayed-entry risk sets, not a validation of specimen timing.
- `src/01_fetch_literature.py` is a literature-discovery aid; `literature/` holds its materials.
- `manuscript/` contains a draft and supporting generation files, retained as research documentation rather than a publication plan.
