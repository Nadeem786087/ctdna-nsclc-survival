import importlib.util, warnings, json, numpy as np, pandas as pd
warnings.filterwarnings("ignore")
spec = importlib.util.spec_from_file_location("m", "run_canonical_pipeline_v2.py"); m = importlib.util.module_from_spec(spec); spec.loader.exec_module(m)
from sksurv.linear_model import CoxPHSurvivalAnalysis
from sksurv.metrics import concordance_index_censored
from sksurv.util import Surv
from lifelines import KaplanMeierFitter
df = m.load_clean_cohort()
ev, tm = df.OS_EVENT.astype(bool).values, df.OS_MONTHS.values
out = {}
out["N"]=len(df); out["deaths"]=int(ev.sum()); out["km_med"]=float(KaplanMeierFitter().fit(tm,ev).median_survival_time_)
out["n_msk"]=int((df.SITE=="MSK").sum()); out["n_syd"]=int((df.SITE=="Sydney").sum())
out["det_n"]=int(df.ctdna_detected.sum()); out["det_pct"]=100*df.ctdna_detected.mean()
out["prior_n"]=int(df.PRIOR_TX_BINARY.sum()); out["prior_pct"]=100*df.PRIOR_TX_BINARY.mean()
out["age_obs_n"]=int(df.AGE.notna().sum()); out["age_miss_n"]=int(df.AGE.isna().sum()); out["age_med"]=float(df.AGE.median())
out["male_pct"]=100*(df.SEX=="Male").mean(); out["adeno_pct"]=100*(df.HISTOLOGY=="Adenocarcinoma").mean(); out["squam_n"]=int((df.HISTOLOGY=="Squamous Cell Carcinoma").sum())
out["smoke_pct"]=100*df.SMOKING_BINARY.mean(); out["smoke_na"]=int(df.SMOKING_BINARY.isna().sum())
out["stage4_n"]=int((df.STAGE_AT_DRAW.astype(str).str.contains("4|IV",case=False)).sum()); out["stage_na"]=int(df.STAGE_AT_DRAW.isna().sum())
out["tp53_pct"]=100*df.mut_TP53.mean(); out["kras_pct"]=100*df.mut_KRAS.mean(); out["egfr_pct"]=100*df.mut_EGFR.mean(); out["keap1_pct"]=100*df.mut_KEAP1.mean(); out["stk11_pct"]=100*df.mut_STK11.mean()
out["max_os"]=float(tm.max())
out["maxvaf_med_pos"]=float(df[df.ctdna_detected==1].max_vaf.median())
# calibration slopes (OOF, seed 42, final model)
res = m.run_oof_cv(df, m.CLIN_NUM+m.CTDNA_COLS, m.CLIN_CAT, seed=42, full_metrics=False)
resc = m.run_oof_cv(df, m.CLIN_NUM, m.CLIN_CAT, seed=42, full_metrics=False)
for t,k in ((12.0,"p12"),(24.0,"p24")):
    _,_,_,_,sl,ic = m.calibration_deciles(res[k], tm, ev, t); out[f"slope{int(t)}"]=sl; out[f"int{int(t)}"]=ic
# DCA numbers
th = np.array([0.2,0.3,0.4])
out["nb_int"]=[float(x) for x in m.km_net_benefit(res["p12"], th, tm, ev)]
out["nb_clin"]=[float(x) for x in m.km_net_benefit(resc["p12"], th, tm, ev)]
# Sydney hold-out: paired bootstrap of delta C
tr, te = df[df.SITE=="MSK"], df[df.SITE=="Sydney"]
y_tr = Surv.from_arrays(tr.OS_EVENT.astype(bool), tr.OS_MONTHS.astype(float))
def risk(num,cat):
    p = m.build_preprocessor(num,cat); mdl = CoxPHSurvivalAnalysis(alpha=1.0).fit(p.fit_transform(tr), y_tr); return mdl.predict(p.transform(te))
r1 = risk(m.CLIN_NUM, m.CLIN_CAT); r3 = risk(m.CLIN_NUM+m.CTDNA_COLS, m.CLIN_CAT)
e2, t2 = te.OS_EVENT.astype(bool).values, te.OS_MONTHS.values
rg = np.random.default_rng(1); d=[]
for _ in range(2000):
    i = rg.integers(0,len(te),len(te)); d.append(concordance_index_censored(e2[i],t2[i],r3[i])[0]-concordance_index_censored(e2[i],t2[i],r1[i])[0])
out["syd_delta"]=float(concordance_index_censored(e2,t2,r3)[0]-concordance_index_censored(e2,t2,r1)[0]); out["syd_lo"],out["syd_hi"]=[float(x) for x in np.percentile(d,[2.5,97.5])]
out["syd_deaths"]=int(e2.sum())
json.dump(out, open("extras.json","w"), indent=1); print(json.dumps(out, indent=1))
