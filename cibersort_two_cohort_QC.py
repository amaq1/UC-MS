"""Independent libsvm reproduction of the supplied v1.03 coefficient algorithm.
The historical R permutation seed is unavailable; fresh QC is separately labelled.
"""
from core import *
from sklearn.svm import NuSVR
import time

def core(X,y):
    candidates=[]
    for nu in [.25,.5,.75]:
        model=NuSVR(nu=nu,kernel='linear',C=1.,tol=.001,shrinking=True).fit(X,y)
        w=(model.dual_coef_@model.support_vectors_).ravel();w=np.maximum(w,0);w=w/w.sum()
        k=X@w;candidates.append((np.sqrt(np.mean((k-y)**2)),np.corrcoef(k,y)[0,1],w,nu))
    return min(candidates,key=lambda t:t[0])
def main():
    ref=pd.read_csv(I/'ref_uploaded.txt',sep='\t',index_col=0)
    mix=pd.read_csv(I/'merge_retained_two_cohorts.tsv.gz',sep='\t',index_col=0)
    raw=pd.read_csv(I/'CIBERSORT_retained_supplied.tsv',sep='\t',index_col=0)
    assert mix.index.is_unique and mix.columns.is_unique and set(mix.columns)==set(raw.index)
    genes=sorted(set(ref.index)&set(mix.index));X=ref.loc[genes].to_numpy();X=(X-X.mean())/X.std(ddof=1)
    anti_log=mix.to_numpy().max()<50
    y0=(2**mix if anti_log else mix).loc[genes]
    rows=[];weights=[]
    for j,sid in enumerate(y0.columns):
        y=y0[sid].to_numpy();y=(y-y.mean())/y.std(ddof=1);rmse,r,w,nu=core(X,y)
        rows.append(dict(sample=sid,cohort=pd.Series([sid]).str.extract('(GSE[0-9]+)',expand=False).iloc[0],selected_nu=nu,reproduced_correlation=r,reproduced_RMSE=rmse,maximum_fraction_difference=np.abs(w-raw.loc[sid,ref.columns].to_numpy()).max(),correlation_difference=r-raw.loc[sid,'Correlation'],RMSE_difference=rmse-raw.loc[sid,'RMSE']))
        weights.append(dict(sample=sid,**dict(zip(ref.columns,w))))
        if j%50==0:print('Verified samples',j,flush=True)
    save('CIBERSORT_coefficient_reproduction',rows);save('CIBERSORT_reproduced_fractions',weights)
    audit=dict(genes=len(mix),samples=mix.shape[1],minimum_value=float(mix.to_numpy().min()),maximum_value=float(mix.to_numpy().max()),anti_log_branch_triggered=anti_log,reference_genes=len(ref),matched_reference_genes=len(genes),QN=False)
    save('CIBERSORT_input_audit',[audit])
    target=[s for s in y0.columns if any(c in s for c in ['GSE38713','GSE98895'])]
    pool=y0[target].to_numpy().ravel(order='F');rng=np.random.default_rng(SEED);null=[]
    for j in range(1000):
        y=rng.choice(pool,len(genes),replace=False);y=(y-y.mean())/y.std(ddof=1);null.append(core(X,y)[1])
        if j%100==0:print('Target-only null draws',j,flush=True)
    null=np.array(null);save('CIBERSORT_target_only_null',[dict(draw=j+1,correlation=r) for j,r in enumerate(null)])
    corr=pd.DataFrame(rows).set_index('sample').reproduced_correlation;qc=[]
    for sid in target:
        # Smoothed exceedance P avoids the historical nearest-rank P=0 convention.
        p=(1+np.sum(null>=corr[sid]))/(len(null)+1)
        qc.append(dict(sample=sid,gsm=sid.split('_')[-1],original_P=raw.loc[sid,'P-value'],new_target_only_P=p,original_pass=raw.loc[sid,'P-value']<.05,new_target_only_pass=p<.05))
    q=save('CIBERSORT_target_only_QC',qc)
    print('Max fraction difference',pd.DataFrame(rows).maximum_fraction_difference.max(),flush=True)
    print('Primary / target-only QC',int(q.original_pass.sum()),int(q.new_target_only_pass.sum()),'discordant',int((q.original_pass!=q.new_target_only_pass).sum()),flush=True)
if __name__=='__main__':main()
