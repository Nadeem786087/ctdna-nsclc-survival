import os
import warnings
import numpy as np
import pandas as pd
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from sklearn.model_selection import StratifiedKFold
from sklearn.impute import SimpleImputer
from sklearn.preprocessing import StandardScaler, OneHotEncoder
from sklearn.compose import ColumnTransformer
from sklearn.pipeline import Pipeline
from sksurv.linear_model import CoxPHSurvivalAnalysis
from sksurv.metrics import (concordance_index_censored, concordance_index_ipcw,
                            cumulative_dynamic_auc, integrated_brier_score)
from sksurv.util import Surv
from lifelines import KaplanMeierFitter, CoxPHFitter
from lifelines.statistics import logrank_test
from lifelines.plotting import add_at_risk_counts

warnings.filterwarnings("ignore")
plt.rcParams.update({"font.family": "sans-serif", "font.sans-serif": ["Arial", "DejaVu Sans"],
                     "axes.spines.top": False, "axes.spines.right": False})

CLIN_NUM = ["AGE", "SMOKING_BINARY", "PRIOR_TX_BINARY"]
CLIN_CAT = ["SEX", "HISTOLOGY"]
CTDNA_COLS = ["ctdna_detected", "log10_max_vaf_pos", "mut_TP53", "mut_KRAS", "mut_EGFR", "mut_STK11", "mut_KEAP1"]
TIME_LABEL = "Overall survival time (months; origin as defined by cBioPortal OS_MONTHS)"

PRETTY_LABELS = {
    "AGE": "Age (per SD)", "AGE_MISSING": "Age Missing Indicator", "SMOKING_BINARY": "History of Smoking",
    "PRIOR_TX_BINARY": "Prior Systemic Therapy", "SEX_Male": "Male Sex (vs. Female)", "SEX_Unknown": "Unknown Sex",
    "HISTOLOGY_Squamous Cell Carcinoma": "Squamous Histology (vs. Adeno)", "HISTOLOGY_Other": "Other NSCLC Histology",
    "ctdna_detected": "ctDNA Shedding Detected", "log10_max_vaf_pos": "log10(maxVAF) in Shedders",
    "mut_TP53": "TP53 Mutation", "mut_KRAS": "KRAS Mutation", "mut_EGFR": "EGFR Mutation",
    "mut_STK11": "STK11 Mutation", "mut_KEAP1": "KEAP1 Mutation",
}


def load_clean_cohort() -> pd.DataFrame:
    df = pd.read_csv("data/processed/msk_nsclc_baseline_ctdna.csv")
    df = df[df["SUCCESSFUL_CTDX_LUNG"].astype(str).str.upper() == "TRUE"].reset_index(drop=True)
    df["AGE"] = pd.to_numeric(df["AGE_CURRENT"], errors="coerce")
    df["AGE_MISSING"] = df["AGE"].isna().astype(float)
    df["SEX"] = df["SEX"].fillna("Unknown").astype(str)
    df["HISTOLOGY"] = df["HISTOLOGY"].fillna("Other").astype(str)
    df["SMOKING_BINARY"] = df["SMOKING_STATUS"].map({True: 1.0, False: 0.0, "True": 1.0, "False": 0.0})
    df["PRIOR_TX_BINARY"] = df["PRIOR_TREATMENT"].map({True: 1.0, False: 0.0, "True": 1.0, "False": 0.0})
    df["log10_max_vaf_pos"] = np.where(df["ctdna_detected"] == 1, np.log10(df["max_vaf"].clip(lower=1e-4)), 0.0)
    return df


def build_preprocessor(num_cols, cat_cols):
    transformers = [("num", Pipeline([("imp", SimpleImputer(strategy="median")), ("sc", StandardScaler())]), num_cols)]
    if cat_cols:
        transformers.append(("cat", Pipeline([
            ("imp", SimpleImputer(strategy="most_frequent")),
            ("ohe", OneHotEncoder(drop="first", handle_unknown="ignore", sparse_output=False))]), cat_cols))
    return ColumnTransformer(transformers)


def admin_censor(y_train, y_test):
    """Censor test follow-up at the last training-set censoring time so IPCW weights stay finite (train info only)."""
    cens = y_train[~y_train["event"]]["time"]
    cap = float(cens.max() if len(cens) else y_train["time"].max()) - 1e-3
    y2 = y_test.copy()
    m = y2["time"] > cap
    y2["event"][m] = False
    y2["time"][m] = cap
    return y2, cap


def run_oof_cv(df, num_cols, cat_cols, seed=42, full_metrics=True):
    y = Surv.from_arrays(event=df["OS_EVENT"].astype(bool), time=df["OS_MONTHS"].astype(float))
    ev, tm = df["OS_EVENT"].astype(bool).values, df["OS_MONTHS"].values
    strat = df["OS_EVENT"].astype(int) * 2 + df["PRIOR_TX_BINARY"].fillna(0).astype(int)
    oof_risk, oof_p12, oof_p24 = np.zeros(len(df)), np.zeros(len(df)), np.zeros(len(df))
    fold_c, fold_auc, fold_ibs, fold_null_ibs = [], [], [], []
    eval_times = np.array([6.0, 12.0, 18.0, 24.0])

    for tr, te in StratifiedKFold(n_splits=5, shuffle=True, random_state=seed).split(df, strat):
        prep = build_preprocessor(num_cols, cat_cols)
        X_tr, X_te = prep.fit_transform(df.iloc[tr]), prep.transform(df.iloc[te])
        y_tr, y_te = y[tr], y[te]
        model = CoxPHSurvivalAnalysis(alpha=1.0).fit(X_tr, y_tr)
        risk_te = model.predict(X_te)
        oof_risk[te] = risk_te
        surv_fns = model.predict_survival_function(X_te)
        oof_p12[te] = [1.0 - fn(12.0) for fn in surv_fns]
        oof_p24[te] = [1.0 - fn(24.0) for fn in surv_fns]
        fold_c.append(concordance_index_censored(ev[te], tm[te], risk_te)[0])      # [0]: function returns a tuple
        if not full_metrics:
            continue
        y_te_adm, cap = admin_censor(y_tr, y_te)
        lo_t = max(float(y_tr["time"].min()), float(y_te_adm["time"].min())) + 0.1
        valid_t = eval_times[(eval_times > lo_t) & (eval_times < cap)]
        _, mean_auc = cumulative_dynamic_auc(y_tr, y_te_adm, risk_te, valid_t)
        fold_auc.append(mean_auc)
        preds = np.asarray([[fn(t) for t in valid_t] for fn in surv_fns])
        fold_ibs.append(integrated_brier_score(y_tr, y_te_adm, preds, valid_t))
        km_null = KaplanMeierFitter().fit(tm[tr], ev[tr])
        null_surv = np.tile([float(km_null.predict(t)) for t in valid_t], (len(te), 1))
        fold_null_ibs.append(integrated_brier_score(y_tr, y_te_adm, null_surv, valid_t))

    out = {"risk": oof_risk, "p12": oof_p12, "p24": oof_p24,
           "c_mean": float(np.mean(fold_c)), "c_sd": float(np.std(fold_c))}
    if full_metrics:
        out.update({"auc_mean": float(np.mean(fold_auc)), "ibs_mean": float(np.mean(fold_ibs)),
                    "null_ibs_mean": float(np.mean(fold_null_ibs))})
    return out


def km_nri(p_new, p_old, tm, ev, t=12.0):
    up, dn = p_new > p_old, p_new < p_old
    ev_prob = lambda m: 1.0 - float(KaplanMeierFitter().fit(tm[m], ev[m]).predict(t))
    pe = ev_prob(np.ones(len(tm), dtype=bool))
    eu, ed = ev_prob(up), ev_prob(dn)
    e_part = (eu * up.mean() - ed * dn.mean()) / pe
    ne_part = ((1.0 - ed) * dn.mean() - (1.0 - eu) * up.mean()) / (1.0 - pe)
    return float(e_part + ne_part), float(e_part), float(ne_part)


def km_net_benefit(p_death, thresholds, tm, ev, t=12.0):
    nb = []
    for pt in thresholds:
        m = p_death >= pt
        if m.sum() < 10:
            nb.append(np.nan)
            continue
        e = 1.0 - float(KaplanMeierFitter().fit(tm[m], ev[m]).predict(t))
        w = m.mean()
        nb.append(e * w - (1.0 - e) * w * (pt / (1.0 - pt)))
    return np.array(nb)


def calibration_deciles(p_death, tm, ev, t=12.0, bins=8):
    d = pd.DataFrame({"p": p_death, "tm": tm, "ev": ev})
    d["bin"] = pd.qcut(d["p"], q=bins, duplicates="drop")
    pm, ov, olo, ohi = [], [], [], []
    for _, g in d.groupby("bin", observed=False):
        pm.append(float(g["p"].mean()))
        km = KaplanMeierFitter().fit(g["tm"], g["ev"])
        ci = km.confidence_interval_survival_function_
        i = np.abs(ci.index.values - t).argmin()
        ov.append(1.0 - float(km.predict(t)))
        olo.append(1.0 - float(ci.iloc[i, 1]))
        ohi.append(1.0 - float(ci.iloc[i, 0]))
    slope, intercept = np.polyfit(pm, ov, 1)
    return np.array(pm), np.array(ov), np.array(olo), np.array(ohi), float(slope), float(intercept)


def run_all():
    for d in ("results/figures", "results/tables", "results/supplementary"):
        os.makedirs(d, exist_ok=True)
    df = load_clean_cohort()
    ev, tm = df["OS_EVENT"].astype(bool).values, df["OS_MONTHS"].values
    y = Surv.from_arrays(event=ev, time=tm)
    km_overall = KaplanMeierFitter().fit(tm, ev)
    print(f"[*] QC-passed cohort: N = {len(df)} | deaths = {int(ev.sum())} | KM median OS = {float(km_overall.median_survival_time_):.1f} mo")

    res_clin = run_oof_cv(df, CLIN_NUM, CLIN_CAT)
    res_ctdna = run_oof_cv(df, CTDNA_COLS, [])
    res_comb = run_oof_cv(df, CLIN_NUM + CTDNA_COLS, CLIN_CAT)
    deltas = [run_oof_cv(df, CLIN_NUM + CTDNA_COLS, CLIN_CAT, seed=s, full_metrics=False)["c_mean"]
              - run_oof_cv(df, CLIN_NUM, CLIN_CAT, seed=s, full_metrics=False)["c_mean"] for s in range(10)]

    uno = lambda r: float(concordance_index_ipcw(y, y, r, tau=36.0)[0])           # [0]: returns a tuple
    rng = np.random.default_rng(42)
    boot_delta, boot_nri = [], []
    for _ in range(1000):
        i = rng.integers(0, len(df), len(df))
        boot_delta.append(concordance_index_censored(ev[i], tm[i], res_comb["risk"][i])[0]
                          - concordance_index_censored(ev[i], tm[i], res_clin["risk"][i])[0])
        boot_nri.append(km_nri(res_comb["p12"][i], res_clin["p12"][i], tm[i], ev[i])[0])   # total NRI only
    nri_tot, nri_ev, nri_ne = km_nri(res_comb["p12"], res_clin["p12"], tm, ev)

    def row(name, r, risk):
        return {"Feature_Set": name, "5Fold_C_Index": f"{r['c_mean']:.4f} ({r['c_sd']:.4f})",
                "Uno_IPCW_C_36m": round(uno(risk), 4), "Mean_tdAUC": round(r["auc_mean"], 4),
                "IBS": round(r["ibs_mean"], 4),
                "Scaled_Brier_vs_Null": f"{(1 - r['ibs_mean'] / r['null_ibs_mean']) * 100:.1f}%"}
    bench = pd.DataFrame([row("Tier 1: Clinical Baseline", res_clin, res_clin["risk"]),
                          row("Tier 2: ctDNA Only (7-feature)", res_ctdna, res_ctdna["risk"]),
                          row("Tier 3: Integrated Clinical + ctDNA", res_comb, res_comb["risk"])])
    bench.to_csv("results/tables/canonical_cv_benchmarks.csv", index=False)

    hyp = pd.DataFrame([
        {"Metric": "10x5 repeated-CV delta C-index", "Estimate": f"+{np.mean(deltas):.4f} (SD {np.std(deltas):.4f}, range {min(deltas):.4f}-{max(deltas):.4f})"},
        {"Metric": "Patient-level bootstrap delta C-index (95% CI)", "Estimate": f"+{np.mean(boot_delta):.4f} ({np.percentile(boot_delta, 2.5):+.4f} to {np.percentile(boot_delta, 97.5):+.4f})"},
        {"Metric": "Bootstrap empirical p floor", "Estimate": f"{(np.sum(np.array(boot_delta) <= 0) + 1) / 1001:.4f} (resolution 1/1001)"},
        {"Metric": "12-month KM-weighted continuous NRI (95% CI)", "Estimate": f"{nri_tot * 100:.1f}% ({np.percentile(boot_nri, 2.5) * 100:.1f}% to {np.percentile(boot_nri, 97.5) * 100:.1f}%) | events {nri_ev * 100:+.1f}%, non-events {nri_ne * 100:+.1f}%"},
    ])
    hyp.to_csv("results/tables/canonical_hypothesis_tests.csv", index=False)

    df["oof_risk_clin"], df["oof_risk_comb"] = res_clin["risk"], res_comb["risk"]
    subs = [("Overall QC-passed cohort", df),
            ("No prior treatment", df[df["PRIOR_TX_BINARY"] == 0.0]),
            ("Prior systemic treatment", df[df["PRIOR_TX_BINARY"] == 1.0]),
            ("Adenocarcinoma", df[df["HISTOLOGY"] == "Adenocarcinoma"]),
            ("Squamous cell carcinoma", df[df["HISTOLOGY"] == "Squamous Cell Carcinoma"]),
            ("ctDNA-positive only", df[df["ctdna_detected"] == 1])]
    rows = []
    for label, s in subs:
        se, st = s["OS_EVENT"].astype(bool).values, s["OS_MONTHS"].values
        c_cl = concordance_index_censored(se, st, s["oof_risk_clin"].values)[0]
        c_cb = concordance_index_censored(se, st, s["oof_risk_comb"].values)[0]
        rows.append({"Subgroup": label, "N": len(s), "Deaths": int(se.sum()),
                     "KM_Median_OS_Months": round(float(KaplanMeierFitter().fit(st, se).median_survival_time_), 1),
                     "OOF_Clinical_C": round(float(c_cl), 4), "OOF_Integrated_C": round(float(c_cb), 4),
                     "OOF_Delta_C": f"{c_cb - c_cl:+.4f}"})
    sub_df = pd.DataFrame(rows)
    sub_df.to_csv("results/tables/canonical_oof_subgroups.csv", index=False)

    d_raw = df.assign(AGE_PER_10Y=df["AGE"].fillna(df["AGE"].median()) / 10.0,
                      SMOKING=df["SMOKING_BINARY"].fillna(0.0), PRIOR_TX=df["PRIOR_TX_BINARY"].fillna(0.0),
                      MALE=(df["SEX"] == "Male").astype(float),
                      SQUAMOUS=(df["HISTOLOGY"] == "Squamous Cell Carcinoma").astype(float),
                      HIST_OTHER=(df["HISTOLOGY"] == "Other").astype(float))
    raw_cols = ["AGE_PER_10Y", "SMOKING", "PRIOR_TX", "MALE", "SQUAMOUS", "HIST_OTHER"] + CTDNA_COLS
    cph_raw = CoxPHFitter().fit(d_raw[raw_cols + ["OS_MONTHS", "OS_EVENT"]], "OS_MONTHS", "OS_EVENT")
    hr_table = cph_raw.summary[["exp(coef)", "exp(coef) lower 95%", "exp(coef) upper 95%", "p"]].round(4)
    hr_table.to_csv("results/tables/canonical_unpenalized_hrs.csv")


    # ---- Geographic hold-out: train on MSK, test on Sydney (same ctDx Lung assay, different institution)
    tr, te = df[df["SITE"] == "MSK"], df[df["SITE"] == "Sydney"]
    y_tr = Surv.from_arrays(event=tr["OS_EVENT"].astype(bool), time=tr["OS_MONTHS"].astype(float))
    te_ev, te_tm = te["OS_EVENT"].astype(bool).values, te["OS_MONTHS"].values
    ho_rows = []
    for label, num, cat in (("Clinical baseline", CLIN_NUM, CLIN_CAT), ("ctDNA only", CTDNA_COLS, []),
                            ("Integrated clinical + ctDNA", CLIN_NUM + CTDNA_COLS, CLIN_CAT)):
        pp = build_preprocessor(num, cat)
        mdl = CoxPHSurvivalAnalysis(alpha=1.0).fit(pp.fit_transform(tr), y_tr)
        rk = mdl.predict(pp.transform(te))
        rg = np.random.default_rng(0); bs = []
        for _ in range(1000):
            i = rg.integers(0, len(te), len(te))
            bs.append(concordance_index_censored(te_ev[i], te_tm[i], rk[i])[0])
        ho_rows.append({"Model": label, "Train": f"MSK (n={len(tr)})", "Test": f"Sydney (n={len(te)}, {int(te_ev.sum())} deaths)",
                        "C_Index": round(float(concordance_index_censored(te_ev, te_tm, rk)[0]), 4),
                        "CI_95": f"{np.percentile(bs, 2.5):.3f}-{np.percentile(bs, 97.5):.3f}"})
    ho_df = pd.DataFrame(ho_rows)
    ho_df.to_csv("results/tables/canonical_site_holdout.csv", index=False)

    # ---- Fig 1
    cut = np.median(df["oof_risk_comb"])
    hi, lo = df[df["oof_risk_comb"] >= cut], df[df["oof_risk_comb"] < cut]
    lr = logrank_test(hi["OS_MONTHS"], lo["OS_MONTHS"], hi["OS_EVENT"], lo["OS_EVENT"])
    cs = CoxPHFitter().fit(pd.DataFrame({"t": df["OS_MONTHS"], "e": df["OS_EVENT"],
                                         "hi": (df["oof_risk_comb"] >= cut).astype(int)}), "t", "e")
    hr, hl, hh = (float(cs.summary.loc["hi", c]) for c in ("exp(coef)", "exp(coef) lower 95%", "exp(coef) upper 95%"))
    fig, ax = plt.subplots(figsize=(8.5, 6.8))
    mlo = KaplanMeierFitter().fit(lo["OS_MONTHS"], lo["OS_EVENT"], label=f"Low risk (n={len(lo)})")
    mhi = KaplanMeierFitter().fit(hi["OS_MONTHS"], hi["OS_EVENT"], label=f"High risk (n={len(hi)})")
    mlo.plot_survival_function(ax=ax, color="#1f77b4", linestyle="-", lw=2.3)
    mhi.plot_survival_function(ax=ax, color="#d62728", linestyle="--", lw=2.3)
    ax.set_xlim(0, 60); ax.set_ylim(0, 1.03)
    ax.set_xlabel(TIME_LABEL, fontsize=10); ax.set_ylabel("Overall survival probability", fontsize=10.5)
    ptxt = "p < 1e-16" if lr.p_value < 1e-16 else f"p = {lr.p_value:.1e}"
    ax.set_title(f"Out-of-fold stratification (N = {len(df)})\nHR {hr:.2f} (95% CI {hl:.2f}-{hh:.2f}); log-rank {ptxt}", fontsize=11.5)
    ax.grid(alpha=0.25)
    add_at_risk_counts(mlo, mhi, ax=ax, rows_to_show=["At risk"])
    plt.tight_layout(); plt.savefig("results/figures/fig1_kaplan_meier_stratification.png", dpi=300); plt.close(fig)

    # ---- Fig 2
    prep_full = build_preprocessor(CLIN_NUM + CTDNA_COLS, CLIN_CAT)
    X_full = prep_full.fit_transform(df)
    cox_full = CoxPHSurvivalAnalysis(alpha=1.0).fit(X_full, y)
    names = [PRETTY_LABELS.get(n.split("__", 1)[-1], n) for n in prep_full.get_feature_names_out()]
    coefs = cox_full.coef_; order = np.argsort(np.abs(coefs))
    fig, ax = plt.subplots(figsize=(8.5, 5.8))
    ax.barh([names[i] for i in order], coefs[order], color=["#d62728" if c > 0 else "#1f77b4" for c in coefs[order]], height=0.68)
    ax.axvline(0, color="black", lw=1.0)
    ax.set_xlabel("Ridge-Cox coefficient per SD (log-hazard; >0 = higher mortality risk)", fontsize=10)
    ax.set_title("Feature contributions, integrated clinical + ctDNA model", fontsize=11.5, pad=12)
    ax.grid(axis="x", alpha=0.25)
    plt.tight_layout(); plt.savefig("results/figures/fig2_feature_attribution.png", dpi=300); plt.close(fig)

    # ---- Fig 3
    fig, ax = plt.subplots(figsize=(8.5, 6.0))
    cph_raw.plot(hazard_ratios=True, ax=ax)
    ax.axvline(1.0, color="black", linestyle="--", lw=1.0)
    ax.set_xlabel("Unpenalized hazard ratio (95% CI); binary = present vs absent", fontsize=10)
    ax.set_title("Multivariable Cox hazard ratios (unpenalized, raw-coded)", fontsize=11.5, pad=12)
    ax.grid(axis="x", alpha=0.25)
    plt.tight_layout(); plt.savefig("results/figures/fig3_cox_forest_plot.png", dpi=300); plt.close(fig)

    # ---- Fig 4
    fig, (a1, a2) = plt.subplots(1, 2, figsize=(13, 5.5))
    th = np.linspace(0.10, 0.65, 56)
    prev12 = 1.0 - float(km_overall.predict(12.0))
    a1.plot(th, km_net_benefit(res_comb["p12"], th, tm, ev), color="#d62728", lw=2.4, label="Integrated clinical + ctDNA (OOF)")
    a1.plot(th, km_net_benefit(res_clin["p12"], th, tm, ev), color="#1f77b4", ls="--", lw=2.0, label="Clinical baseline (OOF)")
    a1.plot(th, prev12 - (1 - prev12) * th / (1 - th), color="gray", ls=":", lw=1.3, label="Treat all")
    a1.axhline(0, color="black", lw=1.1, label="Treat none")
    a1.set_xlim(0.10, 0.65); a1.set_ylim(-0.04, prev12 + 0.04)
    a1.set_xlabel("12-month mortality threshold probability"); a1.set_ylabel("Net benefit (KM-adjusted)")
    a1.set_title("A. Out-of-fold decision curve (12 months)", fontsize=11); a1.legend(loc="upper right", fontsize=8.8); a1.grid(alpha=0.25)
    a2.plot([0, 1], [0, 1], color="black", ls="--", lw=1.1, label="Ideal")
    for p, tt, fmt, col in ((res_comb["p12"], 12.0, "o-", "#1f77b4"), (res_comb["p24"], 24.0, "s-", "#d62728")):
        pm, ov, olo, ohi, sl, ic = calibration_deciles(p, tm, ev, tt)
        a2.errorbar(pm, ov, yerr=[np.clip(ov - olo, 0, 1), np.clip(ohi - ov, 0, 1)], fmt=fmt, color=col, lw=2.0, capsize=3,
                    label=f"{int(tt)}-month OOF (slope {sl:.2f}, intercept {ic:+.2f})")
    a2.set_xlim(0, 0.95); a2.set_ylim(0, 0.95)
    a2.set_xlabel("Predicted mortality (out-of-fold)"); a2.set_ylabel("Observed mortality (Kaplan-Meier)")
    a2.set_title("B. Out-of-fold calibration", fontsize=11); a2.legend(loc="upper left", fontsize=8.8); a2.grid(alpha=0.25)
    plt.tight_layout(); plt.savefig("results/figures/fig4_dca_and_calibration.png", dpi=300); plt.close(fig)

    # ---- Fig S1 (no-prior-treatment subgroup; reduces, does not eliminate, time-origin bias)
    tn = df[df["PRIOR_TX_BINARY"] == 0.0]
    c2 = np.median(tn["oof_risk_comb"])
    h2, l2 = tn[tn["oof_risk_comb"] >= c2], tn[tn["oof_risk_comb"] < c2]
    lr2 = logrank_test(h2["OS_MONTHS"], l2["OS_MONTHS"], h2["OS_EVENT"], l2["OS_EVENT"])
    fig, ax = plt.subplots(figsize=(8.0, 6.0))
    k1 = KaplanMeierFitter().fit(l2["OS_MONTHS"], l2["OS_EVENT"], label=f"Low risk (n={len(l2)})")
    k2 = KaplanMeierFitter().fit(h2["OS_MONTHS"], h2["OS_EVENT"], label=f"High risk (n={len(h2)})")
    k1.plot_survival_function(ax=ax, color="#1f77b4", lw=2.2); k2.plot_survival_function(ax=ax, color="#d62728", ls="--", lw=2.2)
    ax.set_xlim(0, 60)
    ax.set_title(f"Supplementary: no-prior-treatment subgroup, OOF stratification (n = {len(tn)})\nlog-rank p = {lr2.p_value:.1e}", fontsize=11)
    ax.set_xlabel(TIME_LABEL, fontsize=10); ax.set_ylabel("Overall survival probability"); ax.grid(alpha=0.25)
    add_at_risk_counts(k1, k2, ax=ax, rows_to_show=["At risk"])
    plt.tight_layout(); plt.savefig("results/supplementary/figS1_no_prior_tx_km.png", dpi=300); plt.close(fig)

    print("\n=== TABLE 1: CV BENCHMARKS ===\n" + bench.to_string(index=False))
    print("\n=== TABLE 2: HYPOTHESIS / RECLASSIFICATION ===\n" + hyp.to_string(index=False))
    print("\n=== TABLE 3: OOF SUBGROUPS ===\n" + sub_df.to_string(index=False))
    print("\n=== TABLE 5: MSK->SYDNEY HOLD-OUT ===\n" + ho_df.to_string(index=False))
    print("\n=== TABLE 4: UNPENALIZED HRs ===\n" + hr_table.to_string())
    print("\n[SUCCESS] tables and figures written")


if __name__ == "__main__":
    run_all()
