import json, re, pandas as pd
X = json.load(open("extras.json"))
bench = pd.read_csv("tables/canonical_cv_benchmarks.csv"); hyp = pd.read_csv("tables/canonical_hypothesis_tests.csv")
sub = pd.read_csv("tables/canonical_oof_subgroups.csv"); sub["OOF_Delta_C"] = sub["OOF_Delta_C"].astype(float).map(lambda v: f"{v:+.4f}"); sub["OOF_Clinical_C"] = sub["OOF_Clinical_C"].map(lambda v: f"{v:.4f}"); sub["OOF_Integrated_C"] = sub["OOF_Integrated_C"].map(lambda v: f"{v:.4f}"); hrs = pd.read_csv("tables/canonical_unpenalized_hrs.csv"); ho = pd.read_csv("tables/canonical_site_holdout.csv")

def esc(s):
    s = str(s)
    for a, b in (("\\", r"\textbackslash{}"), ("&", r"\&"), ("%", r"\%"), ("_", r"\_"), ("#", r"\#")):
        s = s.replace(a, b)
    return s
def table(df, colspec, caption, label, note=None, small=True):
    hdr = " & ".join(esc(c).replace("_", " ") for c in df.columns) + r" \\"
    body = "\n".join(" & ".join(esc(v) for v in row) + r" \\" for row in df.astype(str).values)
    note_tex = (r"\par\vspace{2pt}{\footnotesize " + note + "}") if note else ""
    return (r"\begin{table}[t]\centering" + ("\\small" if small else "") + "\n" + r"\caption{" + caption + "}\\label{" + label + "}\n"
            + r"\resizebox{\textwidth}{!}{\begin{tabular}{" + colspec + "}\n\\toprule\n" + hdr + "\n\\midrule\n" + body + "\n\\bottomrule\n\\end{tabular}}" + note_tex + "\n\\end{table}\n")
f1 = lambda v: f"{v:.1f}"; f3 = lambda v: f"{v:.3f}"
c = lambda s: float(str(s).split()[0])

# --- Table 1: cohort
t1 = pd.DataFrame([
 ["Patients, n (MSK / Sydney)", f"{X['N']:,} ({X['n_msk']} / {X['n_syd']})"],
 ["Deaths, n (\\%)", f"{X['deaths']} ({100*X['deaths']/X['N']:.1f}\\%)"],
 ["Kaplan--Meier median OS, months", f1(X['km_med'])],
 ["Age, median years (observed in n)", f"{X['age_med']:.0f} ({X['age_obs_n']})"],
 ["Male sex, \\%", f1(X['male_pct'])],
 ["Adenocarcinoma, \\% (squamous, n)", f"{X['adeno_pct']:.1f} ({X['squam_n']})"],
 ["Current/former smoker, \\%", f1(X['smoke_pct'])],
 ["Prior systemic treatment, n (\\%)", f"{X['prior_n']} ({X['prior_pct']:.1f}\\%)"],
 ["ctDNA detected, n (\\%)", f"{X['det_n']} ({X['det_pct']:.1f}\\%)"],
 ["Median maxVAF among shedders", f"{100*X['maxvaf_med_pos']:.1f}\\%"],
 ["TP53 / KRAS / EGFR, \\%", f"{X['tp53_pct']:.1f} / {X['kras_pct']:.1f} / {X['egfr_pct']:.1f}"],
 ["KEAP1 / STK11, \\%", f"{X['keap1_pct']:.1f} / {X['stk11_pct']:.1f}"],
], columns=["Characteristic", "Value"])
def raw_table(df, colspec, caption, label, note=None):
    hdr = " & ".join(df.columns) + r" \\"; body = "\n".join(" & ".join(map(str, r)) + r" \\" for r in df.values)
    nt = (r"\par\vspace{2pt}{\footnotesize " + note + "}") if note else ""
    return (r"\begin{table}[t]\centering\small" + "\n\\caption{" + caption + "}\\label{" + label + "}\n\\begin{tabular}{" + colspec + "}\n\\toprule\n" + hdr + "\n\\midrule\n" + body + "\n\\bottomrule\n\\end{tabular}" + nt + "\n\\end{table}\n")
T1 = raw_table(t1, "lr", "Characteristics of the analysis cohort after quality control.", "tab:cohort",
   "OS: overall survival; maxVAF: maximum variant allele frequency among retained somatic variants. Age is \\texttt{AGE\\_CURRENT} and is missing for " + str(X['age_miss_n']) + " patients (including all Sydney patients).")

# --- Table 2: CV benchmarks
b = bench.copy(); b["Uno_IPCW_C_36m"] = b["Uno_IPCW_C_36m"].map(lambda v: f"{v:.4f}"); b["Mean_tdAUC"] = b["Mean_tdAUC"].map(lambda v: f"{v:.4f}"); b["IBS"] = b["IBS"].map(lambda v: f"{v:.4f}"); b.columns = ["Feature set", "5-fold C-index (SD)", "Uno C (36 mo)", "Mean tdAUC", "IBS", "Scaled Brier vs null"]
T2 = table(b, "lccccc", "Out-of-fold performance of clinical, ctDNA-only and integrated Cox models (5-fold CV, seed 42).", "tab:cv",
   "Harrell C-index is the mean across folds; Uno's IPCW C-index is computed on pooled out-of-fold risk scores ($\\tau=36$ months). tdAUC and integrated Brier score (IBS) are evaluated at 6, 12, 18 and 24 months with training-fold censoring weights. Scaled Brier $=1-\\mathrm{IBS}_{model}/\\mathrm{IBS}_{KM\\,null}$.")
# --- Table 3: hypothesis
h = hyp.copy(); h.columns = ["Metric", "Estimate"]
T3 = table(h, "lp{0.62\\textwidth}", "Incremental value of ctDNA features over the clinical baseline.", "tab:tests",
   "Bootstrap: 1,000 patient-level resamples of pooled out-of-fold predictions. NRI: continuous net reclassification improvement at 12 months using Kaplan--Meier event probabilities within upward and downward reclassified groups \\citep{pencina2011}, retaining patients censored before 12 months.")
# --- Table 4: subgroups
s = sub.copy(); s.columns = ["Subgroup", "N", "Deaths", "KM median OS (mo)", "OOF C clinical", "OOF C integrated", "Delta C"]
s["Subgroup"] = s["Subgroup"].replace({"No prior treatment": "No prior systemic treatment"})
T4 = table(s.assign(Subgroup=s["Subgroup"]), "lcccccc", "Out-of-fold discrimination by subgroup.", "tab:sub",
   "C-indices are computed within each subgroup from the pooled out-of-fold predictions of the models in Table~\\ref{tab:cv}. Median OS differs markedly by prior treatment (see Limitations on time origin).")
# --- Table 5: hazard ratios
names = {"AGE_PER_10Y": "Age (per 10 years)", "SMOKING": "Smoking history", "PRIOR_TX": "Prior systemic treatment", "MALE": "Male sex", "SQUAMOUS": "Squamous histology (vs adenocarcinoma)",
         "HIST_OTHER": "Other histology (vs adenocarcinoma)", "ctdna_detected": "ctDNA detected", "log10_max_vaf_pos": "log10 maxVAF (per unit, shedders only)",
         "mut_TP53": "TP53 variant", "mut_KRAS": "KRAS variant", "mut_EGFR": "EGFR variant", "mut_STK11": "STK11 variant", "mut_KEAP1": "KEAP1 variant"}
hr = hrs.copy(); hr["Covariate"] = hr["covariate"].map(names)
hr["HR (95% CI)"] = [f"{a:.2f} ({l:.2f}--{u:.2f})" for a, l, u in zip(hr["exp(coef)"], hr["exp(coef) lower 95%"], hr["exp(coef) upper 95%"])]
hr["P"] = ["<0.001" if p < 0.001 else f"{p:.3f}" for p in hr["p"]]
T5 = table(hr[["Covariate", "HR (95% CI)", "P"]], "lcc", "Unpenalized multivariable Cox model (raw coding; binary variables are present versus absent).", "tab:hr",
   "No left truncation was applied (entry times are not in the public data); the prior-treatment hazard ratio below 1 should therefore be read as a selection artifact, not a protective effect. P-values are not adjusted for multiplicity.")
# --- Table 6: hold-out
o = ho.copy(); o.columns = ["Model", "Train", "Test", "C-index", "95% CI"]
T6 = table(o, "lllcc", "Geographic hold-out: models trained on MSK patients and evaluated on Sydney patients.", "tab:holdout",
   f"Paired difference in C-index (integrated minus clinical) in Sydney: {X['syd_delta']:+.3f} (95\\% bootstrap CI {X['syd_lo']:+.3f} to {X['syd_hi']:+.3f}). Age is missing for all Sydney patients and is median-imputed from the MSK training set, so the clinical comparator is handicapped in this analysis.")

R = lambda k, d=3: f"{X[k]:.{d}f}"
tmpl = open("main.tex.in").read()
vals = {
 "N": f"{X['N']:,}".replace(",", "{,}"), "NMSK": str(X['n_msk']), "NSYD": str(X['n_syd']), "DEATHS": str(X['deaths']), "KMMED": f1(X['km_med']), "DETN": str(X['det_n']), "DETPCT": f1(X['det_pct']),
 "AGEMISS": str(X['age_miss_n']), "MAXOS": f"{X['max_os']:.0f}", "STAGE4": str(X['stage4_n']), "STAGENA": str(X['stage_na']),
 "C1": f"{c(bench.iloc[0,1]):.3f}", "C2": f"{c(bench.iloc[1,1]):.3f}", "C3": f"{c(bench.iloc[2,1]):.3f}",
 "UNO1": f"{float(bench.iloc[0,2]):.3f}", "UNO3": f"{float(bench.iloc[2,2]):.3f}", "SB1": bench.iloc[0,5].replace("%", "\\%"), "SB3": bench.iloc[2,5].replace("%", "\\%"),
 "REPCV": esc(hyp.iloc[0,1]), "BOOT": esc(hyp.iloc[1,1]), "NRI": esc(hyp.iloc[3,1]),
 "SLOPE12": f"{X['slope12']:.2f}", "SLOPE24": f"{X['slope24']:.2f}",
 "NBI2": f"{X['nb_int'][0]:.3f}", "NBC2": f"{X['nb_clin'][0]:.3f}", "NBI3": f"{X['nb_int'][1]:.3f}", "NBC3": f"{X['nb_clin'][1]:.3f}", "NBI4": f"{X['nb_int'][2]:.3f}", "NBC4": f"{X['nb_clin'][2]:.3f}",
 "SYDD": f"{X['syd_delta']:+.3f}", "SYDLO": f"{X['syd_lo']:+.3f}", "SYDHI": f"{X['syd_hi']:+.3f}", "SYDDEATHS": str(X['syd_deaths']),
 "HRDET": hr.loc[hr.covariate=="ctdna_detected","HR (95% CI)"].iloc[0], "HRVAF": hr.loc[hr.covariate=="log10_max_vaf_pos","HR (95% CI)"].iloc[0],
 "HRKEAP1": hr.loc[hr.covariate=="mut_KEAP1","HR (95% CI)"].iloc[0], "HREGFR": hr.loc[hr.covariate=="mut_EGFR","HR (95% CI)"].iloc[0], "HRPRIOR": hr.loc[hr.covariate=="PRIOR_TX","HR (95% CI)"].iloc[0],
 "HRAGE": hr.loc[hr.covariate=="AGE_PER_10Y","HR (95% CI)"].iloc[0],
 "SUBTN": f"{sub.iloc[1,6]}", "SUBPR": f"{sub.iloc[2,6]}",
 "T1": T1, "T2": T2, "T3": T3, "T4": T4, "T5": T5, "T6": T6,
}
for k, v in vals.items(): tmpl = tmpl.replace(f"@@{k}@@", str(v))
left = re.findall(r"@@[A-Z0-9]+@@", tmpl); assert not left, left
open("main.tex", "w").write(tmpl); print("main.tex written", len(tmpl))
