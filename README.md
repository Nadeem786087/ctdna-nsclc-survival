# Plasma ctDNA and overall survival in advanced lung cancer

## Scientific safeguards (work in progress)

Running `python src/03_preprocess_chip.py` writes `msk_nsclc_ctdna_audit.csv` (gene-list masked) and `msk_nsclc_ctdna_audit_unmasked.csv` for sensitivity comparison, not analysis-ready cohorts. Missing or invalid counts and absent calls remain unknown. The gene mask is not matched-blood CHIP adjudication; draw timing is unverified.

The legacy longitudinal and assay-validation entry points are disabled pending verified timing, appropriate survival design and independent validation. Existing results and the app use the historical processed cohort and have not been recomputed under these safeguards. Legacy DCA/cross-endpoint and bootstrap/NRI entry points are also disabled pending redesign.

Remaining work: obtain collection dates, assay callability and matched-blood evidence; define the time origin and population; refit and independently validate models; reassess censoring, calibration, decision curves and uncertainty. Cohort entry is not a blood-draw date.

**Research question.** Among people with advanced non-small cell lung cancer, how much does adding plasma features change the ranking of survival outcomes when follow-up starts at different times?

The distinction matters. A patient who joins a cohort six months after diagnosis has already survived those six months. A diagnosis-based model should only include that person in the risk set once they enter observation.

## December 2026 reanalysis

I compared ridge Cox models using clinical variables alone and with seven plasma features. Follow-up uses days since diagnosis of stage IV or recurrent disease. The delayed-entry analysis uses the public cohort-entry event. Blood collection dates have not been independently established. These are retrospective sensitivity analyses, with no individual treatment or screening use.

| Analysis                                            | Patients | Five-fold C, clinical → combined | Sydney C, clinical → combined |
| --------------------------------------------------- | -------: | --------------------------------: | -----------------------------: |
| Historical model ignoring entry, including age      |    1,102 |                    0.652 → 0.703 |                 0.658 → 0.683 |
| Delayed entry, excluding negative entry dates       |      927 |                    0.553 → 0.643 |                 0.479 → 0.571 |
| Delayed entry, single plasma record only            |      701 |                    0.560 → 0.646 |                 0.480 → 0.579 |
| Delayed entry, setting negative entry dates to zero |      932 |                    0.558 → 0.642 |                 0.473 → 0.568 |
| Time since entry, positive entry dates only         |      843 |                    0.538 → 0.654 |                 0.446 → 0.611 |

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

[Entry analysis](entry_analysis.py) joins the existing processed CSV with public cBioPortal events and writes [aggregate results](entry_results.json). The script checks patient linkage, endpoint agreement and interval consistency. [Earlier benchmark](results/RESULTS_SUMMARY.md) documents the historical comparison. Older figures, application estimates and manuscript drafts use earlier methods. Do not cite them as delayed-entry results.

## Data availability investigation (2026-12-30)

**Timing.** Jee et al. used the first ctDx Lung test and left-truncated survival at cohort entry. Public cBioPortal timeline events include cohort entry, which this repository uses for a sensitivity analysis; they have not been verified as specimen draw times. A specimen-ID-to-draw-time mapping is still needed before selecting an earliest draw or asserting baseline status.

**Callability.** cBioPortal exposes a Successful ctDx Lung patient flag and sample gene-panel labels; the paper excluded 24 failed tests from its ctDNA prognostic analysis. Success and panel membership do not establish locus-level callability, so an absent call remains unknown without sample-level coverage and QC evidence.

**Matched blood.** The study describes ctDx Lung as plasma-only and benchmarked germline filters against time-matched WBC-filtered MSK-IMPACT or MSK-ACCESS in 555 ctDx samples. This subset benchmark does not establish matched-blood CHIP adjudication for every project variant. The gene-only mask is a sensitivity, not a CHIP call.

**Next evidence needed.** Obtain linked specimen draw times relative to diagnosis and treatment, per-sample target coverage and QC, and matched WBC variant-level evidence where available. The paper states that raw MSK-IMPACT/MSK-ACCESS data are protected; MSK researchers with appropriate IRB permission may request them from the Center for Molecular Oncology. Availability of other metadata requires confirmation with the study team. No new patient-level evidence was obtained here.

## Sources

[Jee et al., Nature Medicine (2022)](https://doi.org/10.1038/s41591-022-02047-z) • [cBioPortal cohort](https://www.cbioportal.org/study/summary?id=nsclc_ctdx_msk_2022) • [Clinical events](https://www.cbioportal.org/api/studies/nsclc_ctdx_msk_2022/clinical-events). This secondary analysis uses a different question and model specification from the original paper. See [licence](LICENSE) for repository code. Respect the original data terms.

Muhammad Nadeem • Analysis code and documentation revised with AI assistance.
