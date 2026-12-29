"""Left-truncated Cox sensitivity analysis using public cohort entry, not assumed blood draw dates."""
import json,hashlib,urllib.request
from pathlib import Path
import numpy as np
import pandas as pd
from scipy.optimize import minimize
from sklearn.model_selection import StratifiedKFold
from sklearn.preprocessing import StandardScaler, OneHotEncoder
from sklearn.impute import SimpleImputer


def inputs(csv,events):
    d=pd.read_csv(csv)
    d=d[d.SUCCESSFUL_CTDX_LUNG.astype(str).str.upper()=='TRUE'].copy()
    assert d.patientId.is_unique and d.OS_EVENT.isin([0,1]).all() and (d.OS_MONTHS>0).all()
    timeline=pd.DataFrame([(i['patientId'],i['startNumberOfDaysSinceDiagnosis'],a['value'])
        for i in events if i['eventType']=='STATUS' for a in i['attributes'] if a['key']=='STATUS'],
        columns=['patientId','day','status']).pivot(index='patientId',columns='status',values='day')
    d=d.join(timeline,on='patientId')
    assert d['Cohort Entry'].notna().all() and (d.DECEASED.notna()==d.OS_EVENT.astype(bool)).all()
    # Recorded death days are more precise than converting reported months.
    d['stop']=d.DECEASED.fillna((d.OS_MONTHS*30.44).round())
    d['start']=d['Cohort Entry']
    assert ((d.DECEASED-d.OS_MONTHS*30.44).abs().dropna()<3).all()
    assert (d.stop>=d.start).all()
    d["age"]=pd.to_numeric(d.AGE_CURRENT,errors="coerce")
    d["vaf"]=np.where(d.ctdna_detected==1,np.log10(d.max_vaf.clip(lower=1e-4)),0.)
    for c in ["SMOKING_STATUS","PRIOR_TREATMENT"]:
        d[c]=d[c].astype(str).map({"True":1.,"False":0.})
    d["SEX"]=d.SEX.fillna("Unknown")
    d["HISTOLOGY"]=d.HISTOLOGY.fillna("Other")
    return d
clinical=['SMOKING_STATUS','PRIOR_TREATMENT']
plasma=['ctdna_detected','vaf','mut_TP53','mut_KRAS','mut_EGFR','mut_STK11','mut_KEAP1']

def fit_cox(x,start,stop,event):
    # Risk interval (entry, exit]. Tied deaths use Breslow denominators.
    fail=np.flatnonzero(event)
    risk=((start[None,:]<stop[fail,None]) & (stop[None,:]>=stop[fail,None])).astype(float)
    assert np.all(risk[np.arange(len(fail)),fail])
    def objective(b):
        u=x@b
        w=np.exp(u-u.max())
        denom=risk@w
        return (np.log(denom)+u.max()-u[fail]).sum()+.5*(b@b),x.T@(w*(risk.T@(1/denom))-event.astype(float))+b
    opt=minimize(objective,np.zeros(x.shape[1]),jac=True,method="BFGS",options={"gtol":1e-6})
    if abs(opt.jac).max()>1e-4:raise RuntimeError(opt.message)
    return opt.x

def pairs(start,stop,event):
    return event[:,None] & (start[None,:]<stop[:,None]) & (stop[:,None]<stop[None,:])

def evaluate(df):
    d=df.reset_index(drop=True)
    t=d.stop.to_numpy()
    a=d.start.to_numpy()
    e=d.OS_EVENT.to_numpy(bool)
    cv=list(StratifiedKFold(5,shuffle=True,random_state=42).split(d,e))
    tr,te=[np.flatnonzero(d.SITE==s) for s in ['MSK','Sydney']]
    assert len(tr)+len(te)==len(d)
    def score(i,j,cols):
        prep=SimpleImputer(strategy='median').fit(d.loc[i,cols])
        x=prep.transform(d[cols])
        x=StandardScaler().fit(x[i]).transform(x)
        cats=d[['SEX','HISTOLOGY']]
        enc=OneHotEncoder(drop='first',handle_unknown='ignore',sparse_output=False).fit(cats.iloc[i])
        x=np.column_stack((x,enc.transform(cats)))
        r=x[j]@fit_cox(x[i],a[i],t[i],e[i])
        delta=r[:,None]-r
        mask=pairs(a[j],t[j],e[j])
        return ((delta>1e-8)+.5*(abs(delta)<=1e-8))*mask,mask
    result=dict(n=len(d),events=int(e.sum()),MSK=len(tr),Sydney=len(te),Sydney_events=int(e[te].sum()))
    values=[]
    for name,cols in [('clinical',clinical),('combined',clinical+plasma)]:
        cv_c=[m.sum()/w.sum() for m,w in (score(i,j,cols) for i,j in cv)]
        m,w=score(tr,te,cols)
        values.append(m)
        result[name]=dict(cv=float(np.mean(cv_c)),Sydney=float(m.sum()/w.sum()))
    weights=np.random.default_rng(42).multinomial(len(te),np.ones(len(te))/len(te),size=2000).astype(float)
    def total(m):return ((weights@m)*weights).sum(axis=1)
    result['Sydney_pairs']=int(w.sum())
    result['Sydney_delta']=float((values[1]-values[0]).sum()/w.sum())
    result['paired95']=np.percentile(total(values[1]-values[0])/total(w),[2.5,97.5]).tolist()
    return result

def run(csv,events,samples):
    d=inputs(csv,events)
    summary=dict(before_interval_filter=len(d),negative_entry=int((d.start<0).sum()),
        zero_followup=int((d.start==d.stop).sum()),missing_age=d.age.isna().groupby(d.SITE).sum().to_dict(),
        median_entry_days=d.groupby('SITE').start.median().to_dict(),
        processed_sha256=hashlib.sha256(Path(csv).read_bytes()).hexdigest())
    assert (d.loc[d.start==d.stop,'OS_EVENT']==0).all()
    usable=d[d.stop>d.start].copy()
    summary['exclude_negative']=evaluate(usable[usable.start>=0])
    sample_table=pd.DataFrame(samples)
    plasma_rows=sample_table[(sample_table.clinicalAttributeId=='GENE_PANEL') & sample_table.value.isin(['ctDx_lung_panel','ACCESS129'])]
    assert set(zip(d.patientId,d.sampleId)).issubset(set(zip(plasma_rows.patientId,plasma_rows.sampleId)))
    count=plasma_rows.groupby('patientId').sampleId.nunique()
    summary['multiple_plasma_records']=int((d.patientId.map(count)>1).sum())
    summary['single_record']=evaluate(usable[(usable.start>=0)&(usable.patientId.map(count)==1)])
    usable['start']=usable.start.clip(lower=0)
    # Alternative clock starts at cohort entry. This is not a verified specimen collection time.
    elapsed=usable[usable.start>0].copy()
    elapsed['stop']=elapsed.stop-elapsed.start
    elapsed['start']=0.
    summary['positive_entry_elapsed_clock']=evaluate(elapsed)
    summary['clip_negative']=evaluate(usable[usable.stop>usable.start])
    print(json.dumps(summary,indent=2))
    Path('entry_results.json').write_text(json.dumps(summary,indent=2))
if __name__=='__main__':
    events=json.load(urllib.request.urlopen('https://www.cbioportal.org/api/studies/nsclc_ctdx_msk_2022/clinical-events',timeout=90))
    samples=json.load(urllib.request.urlopen('https://www.cbioportal.org/api/studies/nsclc_ctdx_msk_2022/clinical-data?clinicalDataType=SAMPLE&projection=SUMMARY',timeout=90))
    run('data/processed/msk_nsclc_baseline_ctdna.csv',events,samples)
