"""Independent check of discrimination only. Run from repository root."""
import sys
import numpy as np
import pandas as pd
from scipy.optimize import minimize
from sklearn.model_selection import StratifiedKFold
from sklearn.preprocessing import StandardScaler, OneHotEncoder
from sklearn.impute import SimpleImputer

d = pd.read_csv(sys.argv[1] if len(sys.argv)>1 else "data/processed/msk_nsclc_baseline_ctdna.csv")
print("Before QC",len(d), "events", d.OS_EVENT.sum())
d = d[d.SUCCESSFUL_CTDX_LUNG.astype(str).str.upper()=="TRUE"].reset_index(drop=True)
assert d.patientId.is_unique and (d.OS_MONTHS>0).all() and d.OS_EVENT.isin([0,1]).all()
print("After QC",len(d), "events", d.OS_EVENT.sum(), d.SITE.value_counts().to_dict())
d["age"]=pd.to_numeric(d.AGE_CURRENT,errors="coerce")
d["vaf"]=np.where(d.ctdna_detected==1,np.log10(d.max_vaf.clip(lower=1e-4)),0.)
for c in ["SMOKING_STATUS","PRIOR_TREATMENT"]:
    d[c]=d[c].astype(str).map({"True":1.,"False":0.})
d["SEX"]=d.SEX.fillna("Unknown")
d["HISTOLOGY"]=d.HISTOLOGY.fillna("Other")
clinical=["age","SMOKING_STATUS","PRIOR_TREATMENT"]
print("Missing age", d.age.isna().sum())
if "--without-age" in sys.argv:
    clinical.remove("age")
    print("Sensitivity run excluding age")
plasma=["ctdna_detected","vaf","mut_TP53","mut_KRAS","mut_EGFR","mut_STK11","mut_KEAP1"]
t=d.OS_MONTHS.to_numpy()
e=d.OS_EVENT.to_numpy(dtype=bool)

def predict(train,test,cols):
    imp=SimpleImputer(strategy="median").fit(d.loc[train,cols])
    x=imp.transform(d[cols])
    x=StandardScaler().fit(x[train]).transform(x)
    if "SMOKING_STATUS" in cols:
        cats=d[["SEX","HISTOLOGY"]]
        enc=OneHotEncoder(drop="first",handle_unknown="ignore",sparse_output=False).fit(cats.iloc[train])
        x=np.column_stack((x,enc.transform(cats)))
    # Breslow partial log likelihood with unit ridge penalty.
    ids=train[np.argsort(-t[train])]
    z=x[ids]
    failures=np.flatnonzero(e[ids])
    ends=np.searchsorted(-t[ids],-t[ids][failures],side="right")-1
    def objective(b):
        u=z@b
        w=np.exp(u-u.max())
        denom=w.cumsum()[ends]
        means=(z*w[:,None]).cumsum(axis=0)[ends]/denom[:,None]
        return (np.log(denom)+u.max()-u[failures]).sum()+0.5*(b@b), (means-z[failures]).sum(axis=0)+b
    fit=minimize(objective,np.zeros(x.shape[1]),jac=True,method="BFGS",options={"gtol":1e-6})
    if np.max(np.abs(fit.jac))>1e-4: raise RuntimeError(fit.message)
    return x[test]@fit.x

def concordance(ids,risk):
    time,event=t[ids],e[ids]
    a,b=np.where(event[:,None]&((time[:,None]<time)|((time[:,None]==time)&~event)))
    delta=risk[a]-risk[b]
    return ((delta>1e-8).sum()+.5*(np.abs(delta)<=1e-8).sum())/len(a)

splits=list(StratifiedKFold(5,shuffle=True,random_state=42).split(d,2*e+d.PRIOR_TREATMENT.fillna(0)))
train,test=[np.flatnonzero(d.SITE==s) for s in ["MSK","Sydney"]]
scores=[]
for label,cols in zip(["Clinical","ctDNA","Combined"],[clinical,plasma,clinical+plasma]):
    cv=[concordance(j,predict(i,j,cols)) for i,j in splits]
    risk=predict(train,test,cols)
    scores.append(risk)
    print(label,"mean CV %.5f | Sydney %.5f"%(np.mean(cv),concordance(test,risk)))
rng=np.random.default_rng(42)
diff=[]
for _ in range(2000):
    idx=rng.integers(len(test),size=len(test))
    diff.append(concordance(test[idx],scores[2][idx])-concordance(test[idx],scores[0][idx]))
print("Sydney paired percentile interval, fixed fitted models",np.percentile(diff,[2.5,97.5]))
