"""Check participant isolation, gene universes, full FDR families and retained results."""
from core import *
from scipy.special import digamma
def main():
    checks=[]
    def ok(name,cond,detail=''):
        assert cond,(name,detail);checks.append(dict(check=name,passed=True,detail=str(detail)))
    ok('Only requested cohorts in sample metadata',set(M.cohort)=={'GSE38713','GSE98895'})
    ok('83 specimens / 76 independent participants',len(M)==83 and M.patient.nunique()==76)
    ok('Supplied QC: 82 specimens / 75 participants',M.QC_pass.sum()==82 and M[M.QC_pass].patient.nunique()==75)
    ok('Reference fraction simplex',np.isfinite(M[CELLS]).all().all() and (M[CELLS]>=0).all().all() and np.allclose(M[CELLS].sum(axis=1),1,atol=1e-12))
    ok('All retained subjects have age',M.age.notna().all())
    x=pd.read_csv(I/'merge_retained_two_cohorts.tsv.gz',sep='\t',index_col=0)
    ok('Expression subset has exactly 83 matching specimens',x.shape==(10935,83) and set(x.columns.str.extract(r'(GSM\d+)$',expand=False))==set(M.gsm))
    for f in O.glob('rank_*.rnk'):
        r=pd.read_csv(f,sep='\t',header=None)
        ok('Rank excludes PDIA6 and is unique: '+f.stem,'PDIA6' not in set(r[0]) and r[0].is_unique and r[1].notna().all() and r[1].is_monotonic_decreasing)
    g=pd.read_csv(O/'GSEA_all.tsv',sep='\t');mx=0
    for key,v in g.groupby(['source','cohort','model','collection']):
        p=v.P.to_numpy();q=stats.false_discovery_control(p,method='bh');mx=max(mx,float(np.max(np.abs(q-v.BH_q))))
        assert v.term.is_unique
    ok('Every GSEA BH denominator is a complete unique family',mx<1e-8,mx)
    for name,keys,size in [('Hallmark_all',['source','cohort','subset','model'],300),('Hallmark_sensitivity',['source','cohort','variant','subset','model'],50)]:
        a=pd.read_csv(O/(name+'.tsv'),sep='\t');ok(name+' planned family sizes',a.groupby(keys).size().eq(size).all())
    # External comparison to the earlier supplied-matrix run: deleting another cohort
    # must not change a retained per-cohort analysis.
    old=ROOT.parent/'CIBERSORT_GSVA_GSEA_revision/results/uploaded_matrix_GSEA.tsv'
    if old.exists():
        a=pd.read_csv(old,sep='\t');a=a[a.cohort.isin(['GSE38713','GSE98895'])&a.model.eq('uploaded_matrix_full')]
        b=g[g.source.eq('supplied_matrix')&g.model.eq('full')]
        j=a.merge(b,on=['cohort','collection','term'],suffixes=('_old','_new'));ok('Retained full-model results match prior input and settings',len(j)>9000 and np.max(np.abs(j.NES_old-j.NES_new))<1e-7,float(np.max(np.abs(j.NES_old-j.NES_new))))
    # Independent hand-built design for the MS PDIA6 case/control effect.
    v,_,d=get_data('GSE98895',qc=True);x=pd.read_csv(I/'GSE98895_genes.tsv.gz',sep='\t',index_col=0)
    zz=x[v.gsm].T.copy();zz['patient']=v.patient.to_numpy();zz['state']=v.state.to_numpy();y=aggregate(zz,['PDIA6']).PDIA6.reindex(d.index)
    a=sm.add_constant(d[['case','age','sqrt_PC1','sqrt_PC2']]);f=sm.OLS(y,a).fit(cov_type='HC3',use_t=True);tab=pd.read_csv(O/'six_gene_expression.tsv',sep='\t');r=tab.query("source=='independent_GEO' and cohort=='GSE98895' and gene=='PDIA6' and model=='full'").iloc[0]
    ok('MS estimate independently recomputed from patient data',abs(f.params['case']-r.beta)<1e-9 and abs(f.pvalues['case']-r.P)<1e-9)
    save('validation',checks);print('PASS',len(checks),'checks')
if __name__=='__main__':main()
