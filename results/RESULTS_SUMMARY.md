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
