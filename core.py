"""Reanalysis with participant as the independent unit. Run from package root."""
from pathlib import Path
import json, itertools, warnings, sys
from functools import lru_cache
import numpy as np
import pandas as pd
from scipy import stats
from sklearn.decomposition import PCA
import statsmodels.api as sm
import gseapy as gp

ROOT=Path(__file__).resolve().parents[1]
I=ROOT/'inputs';O=ROOT/'results';O.mkdir(exist_ok=True)
SEED=20261206
GENES=['PDIA6','TPST2','EPB41L3','NR3C2','AP3D1','KIAA1715']
SYMBOL={g:('LNPK' if g=='KIAA1715' else g) for g in GENES}
FOCAL=['HYPOXIA','CHOLESTEROL_HOMEOSTASIS','ADIPOGENESIS','XENOBIOTIC_METABOLISM','FATTY_ACID_METABOLISM','OXIDATIVE_PHOSPHORYLATION','GLYCOLYSIS','HEME_METABOLISM','BILE_ACID_METABOLISM']
M=pd.read_csv(I/'sample_metadata_and_fractions.tsv',sep='\t').fillna({'sex':'','site':'','state':''})
CELLS=list(pd.read_csv(I/'ref_uploaded.txt',sep='\t',nrows=0).columns[1:])
def save(name,rows):
    x=pd.DataFrame(rows);x.to_csv(O/(name+'.tsv'),sep='\t',index=False,float_format='%.11g');return x
def bh(x,keys,p='P',name='q'):
    def fn(s):
        out=stats.false_discovery_control(s.fillna(1).to_numpy(),method='bh');out[s.isna()]=np.nan;return pd.Series(out,index=s.index)
    x[name]=x.groupby(keys,dropna=False)[p].transform(fn);return x
def aggregate(z,cols):
    """Equal weight per state within person, and per observation within state."""
    return z.groupby(['patient','state'])[cols].mean().groupby('patient').mean()
@lru_cache(maxsize=32)
def get_data(cohort,qc=False,variant='primary'):
    v=M[M.cohort==cohort].copy()
    if qc and variant!='uploaded_UC':v=v[v.QC_pass]
    if variant=='involved':v=v[(v.group=='HC')|(v.site!='uninvolved')]
    if variant=='uploaded_UC' and cohort!='GSE98895':
        u=pd.read_csv(I/'immune_UC_uploaded.csv',index_col=0);u.index=u.index.str.extract(r'(GSM\d+)$',expand=False)
        v=v[v.gsm.isin(u.index)].copy();v[CELLS]=u.loc[v.gsm,CELLS].to_numpy()
    expr=pd.read_csv(I/f'{cohort}_genes.tsv.gz',sep='\t',index_col=0)
    assert set(v.gsm)<=set(expr.columns)
    z=expr[v.gsm].T.copy();z['patient']=v.patient.to_numpy();z['state']=v.state.to_numpy()
    x=aggregate(z,list(expr.index))
    d=v.groupby('patient')[['age','sex','group']].first().reindex(x.index)
    d['case']=(d.group!='HC').astype(float)
    st=v[['patient','state']].drop_duplicates();st['active']=(st.state=='active').astype(float)
    d['active_fraction']=st.groupby('patient').active.mean().reindex(d.index)
    d['female']=(d.sex=='female').astype(float)
    if qc or variant=='uploaded_UC':
        f=aggregate(v,CELLS).reindex(x.index)
        d=d.join(f)
        for kind,mat in [('sqrt',np.sqrt(f)),('clr1e4',np.log(f+1e-4).sub(np.log(f+1e-4).mean(axis=1),axis=0)),('clr1e3',np.log(f+1e-3).sub(np.log(f+1e-3).mean(axis=1),axis=0))]:
            pc=PCA(n_components=3,svd_solver='full').fit(mat)
            val=pc.transform(mat)
            for j in range(3):d[f'{kind}_PC{j+1}']=val[:,j]
            pcfile=O/f'PC_{cohort}_{variant}_{kind}.tsv'
            if not pcfile.exists():save(f'PC_{cohort}_{variant}_{kind}',[dict(component=j+1,explained_variance_ratio=pc.explained_variance_ratio_[j]) for j in range(3)])
    return v,x,d
def clinical(cohort):return ['age','female'] if cohort=='GSE38713' else (['age'] if cohort=='GSE98895' else [])
def covs(cohort,model,cases=False):
    a=[] if cases else ['case']
    if 'clinical' in model or model.startswith('full'):
        a+=clinical(cohort)
        # Disease activity is defined among UC cases. It is assessed within cases,
        # rather than assigning an artificial activity value to healthy controls.
        if cases and cohort!='GSE98895':a+=['active_fraction']
    if model in ['composition','full']:a+=['sqrt_PC1','sqrt_PC2']
    if model=='full_PC1':a+=['sqrt_PC1']
    if model=='full_PC3':a+=['sqrt_PC1','sqrt_PC2','sqrt_PC3']
    if model=='full_CLR1e4':a+=['clr1e4_PC1','clr1e4_PC2']
    if model=='full_CLR1e3':a+=['clr1e3_PC1','clr1e3_PC2']
    return a
def fit(y,d,predictors,target,zscale=False):
    y=pd.Series(np.asarray(y),index=d.index,dtype=float)
    a=d[predictors].astype(float).copy()
    if zscale:
        y=(y-y.mean())/y.std(ddof=1)
        a[target]=(a[target]-a[target].mean())/a[target].std(ddof=1)
    a=sm.add_constant(a,has_constant='add')
    # Remove zero-variance nuisance variables (e.g., active fraction in paired-only cases).
    a=a.loc[:,(a.std()>1e-12)|(a.columns=='const')]
    if target not in a or np.linalg.matrix_rank(a)<a.shape[1] or len(a)-a.shape[1]<4:
        return dict(n=len(a),beta=np.nan,CI_low=np.nan,CI_high=np.nan,P=np.nan,df=len(a)-a.shape[1],covariates=','.join(a.columns))
    with warnings.catch_warnings():
        warnings.simplefilter('ignore')
        f=sm.OLS(y,a).fit(cov_type='HC3',use_t=True)
    ci=f.conf_int().loc[target]
    return dict(n=int(f.nobs),beta=f.params[target],CI_low=ci.iloc[0],CI_high=ci.iloc[1],P=f.pvalues[target],df=f.df_resid,covariates=','.join(a.columns))
def corr(a,b):
    if np.std(a)<1e-12 or np.std(b)<1e-12:return dict(r=np.nan,CI_low=np.nan,CI_high=np.nan,P=np.nan,n=len(a))
    r=stats.pearsonr(a,b);ci=r.confidence_interval()
    return dict(r=r.statistic,CI_low=ci.low,CI_high=ci.high,P=r.pvalue,n=len(a))
def meddiff(a,b,seed):
    rng=np.random.default_rng(seed)
    boot=np.median(rng.choice(a,(5000,len(a)),replace=True),axis=1)-np.median(rng.choice(b,(5000,len(b)),replace=True),axis=1)
    p=stats.mannwhitneyu(a,b,alternative='two-sided',method='asymptotic',use_continuity=True).pvalue
    return dict(case_median=np.median(a),control_median=np.median(b),difference=np.median(a)-np.median(b),CI_low=np.quantile(boot,.025),CI_high=np.quantile(boot,.975),P=p,n_case=len(a),n_control=len(b))
def read_gmt(f):
    out={}
    for row in f.read_text().splitlines():
        k,_,*v=row.split('\t');assert k not in out;out[k]=list(dict.fromkeys(v))
    return out
def pad_score_tests(tab):
    """Reserve all planned 50 terms (300 gene-term tests) in the BH denominator."""
    terms=list(read_gmt(I/'Hallmark_archived.gmt'));new=[]
    tab=tab.copy();tab['estimable']=tab.P.notna()
    for key,v in tab.groupby(['cohort','gene','subset','model']):
        missing=set(terms)-set(v.term)
        for term in missing:
            row=v.iloc[0].to_dict();row['term']=term;row['focal']=term.removeprefix('HALLMARK_') in FOCAL;row['estimable']=False
            for col in ['r','beta','CI_low','CI_high','P','q_9','q_50','q_300']:row[col]=np.nan
            new.append(row)
    if new:tab=pd.concat([tab,pd.DataFrame(new)],ignore_index=True)
    return tab
