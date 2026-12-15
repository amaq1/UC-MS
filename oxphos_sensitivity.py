"""Focused sensitivity after the two-cohort primary analysis has completed."""
from reanalyse import *

def rebuild(v,d):
    f=aggregate(v,CELLS).reindex(d.index);d=d.drop(columns=CELLS,errors='ignore').join(f)
    for kind,z in [('sqrt',np.sqrt(f)),('clr1e4',np.log(f+1e-4).sub(np.log(f+1e-4).mean(axis=1),axis=0)),('clr1e3',np.log(f+1e-3).sub(np.log(f+1e-3).mean(axis=1),axis=0))]:
        val=PCA(n_components=3,svd_solver='full').fit_transform(z)
        for j in range(3):d[f'{kind}_PC{j+1}']=val[:,j]
    return d

def main():
    primary=primary_matrix();hall=read_gmt(I/'Hallmark_archived.gmt');kegg=read_gmt(I/'KEGG_uploaded.gmt')
    rows=[];grows=[];ddesign=[]
    fresh=pd.read_csv(O/'CIBERSORT_target_only_QC.tsv',sep='\t')
    for co in COHORTS:
        vv,_,_=get_data(co,qc=False)
        for source in ['supplied_matrix','independent_GEO']:
            xx=primary[vv.gsm] if source=='supplied_matrix' else pd.read_csv(I/f'{co}_genes.tsv.gz',sep='\t',index_col=0)[vv.gsm]
            ss,_=score_samples(xx)
            for variant in ['primary','involved','no_filter','uploaded_UC','fresh_null_QC']:
                if co!='GSE38713' and variant in ['involved','uploaded_UC']:continue
                if variant=='fresh_null_QC':
                    keep=set(fresh.loc[fresh.new_target_only_pass,'gsm']);v=vv[vv.gsm.isin(keep)].copy()
                    _,_,dd=get_data(co,qc=False);d=rebuild(v,dd.loc[dd.index.isin(v.patient)].copy())
                else:
                    v,_,d=get_data(co,qc=variant!='no_filter',variant=variant if variant!='no_filter' else 'primary')
                    if variant=='no_filter':d=rebuild(v,d)
                x=group_expression(xx,v).reindex(d.index);a=d.copy();a['gene']=x.PDIA6
                z=ss.loc[v.gsm].copy();z['patient']=v.patient.to_numpy();z['state']=v.state.to_numpy();scores=aggregate(z,list(ss.columns)).reindex(d.index)
                for subset in ['all','cases']:
                    ids=a.index if subset=='all' else a.index[a.case.eq(1)]
                    for term in scores:
                        rows.append(dict(source=source,cohort=co,variant=variant,subset=subset,model='full',term=term,**fit(scores.loc[ids,term],a.loc[ids],['gene']+covs(co,'full',cases=subset=='cases'),'gene',zscale=True)))
                # Extra KEGG families are limited to the UC within-case sensitivities.
                if co=='GSE38713' and variant in ['involved','no_filter','fresh_null_QC']:
                    ids=a.index[a.case.eq(1)];ar=a.loc[ids];y=x.loc[ids].drop(columns='PDIA6');pred=['gene']+covs(co,'full',cases=True)
                    emit(co,source,'full_'+variant,y,ar,pred,kegg,grows,ddesign)
            if co=='GSE38713':
                v,_,d=get_data(co,qc=True);x=group_expression(xx,v).reindex(d.index);ids=d.index[d.case.eq(1)];a=d.loc[ids].copy();a['gene']=x.loc[ids,'PDIA6'];a,extra=extended_covariates(a)
                for model,keep in [('extended_clinical',a.index),('extended_no_steroid',a.index[a.treatment!='Systemic steroids'])]:
                    emit(co,source,model,x.loc[keep].drop(columns='PDIA6'),a.loc[keep],['gene']+covs(co,'full',cases=True)+extra,kegg,grows,ddesign)
            else:
                v,_,d=get_data(co,qc=True);x=group_expression(xx,v).reindex(d.index);lo=max(d.loc[d.case.eq(1),'age'].min(),d.loc[d.case.eq(0),'age'].min());hi=min(d.loc[d.case.eq(1),'age'].max(),d.loc[d.case.eq(0),'age'].max());ids=d.index[d.age.between(lo,hi)];a=d.loc[ids].copy();a['gene']=x.loc[ids,'PDIA6'];s=ss.loc[v.gsm].copy();s['patient']=v.patient.to_numpy();s['state']=v.state.to_numpy();scores=aggregate(s,list(ss.columns)).reindex(d.index)
                for term in scores:
                    rows.append(dict(source=source,cohort=co,variant='age_overlap_25_42',subset='all',model='full',term=term,**fit(scores.loc[ids,term],a,['gene']+covs(co,'full'),'gene',zscale=True)))
                q=fit(a.gene,a,covs(co,'full'),'case');save('MS_age_overlap_expression_'+source,[dict(source=source,min_age=lo,max_age=hi,n_cases=int(a.case.sum()),n_controls=int((1-a.case).sum()),**q)])
    out=pd.DataFrame(rows);padded=[]
    for (source,variant),v in out.groupby(['source','variant']):
        v=v.assign(gene='PDIA6');padded.append(pad_score_tests(v))
    out=bh(pd.concat(padded,ignore_index=True),['source','cohort','variant','subset','model'],name='q_50')
    save('Hallmark_sensitivity',out);save('OXPHOS_score_sensitivity',out[out.term==OX_HALL])
    g=pd.read_csv(O/'GSEA_all.tsv',sep='\t');new=bh(pd.concat(grows,ignore_index=True),['source','cohort','model','collection'],name='BH_q');save('GSEA_all',pd.concat([g,new],ignore_index=True));d=pd.read_csv(O/'GSEA_design.tsv',sep='\t');save('GSEA_design',pd.concat([d,pd.DataFrame(ddesign)],ignore_index=True))
    finish()

def emit(co,source,model,y,a,pred,sets,rows,design):
    print('OXPHOS sensitivity',co,source,model,flush=True);rank=gene_ranking(y,a,pred);rank.to_csv(O/f'rank_{co}_{source}_{model}.rnk',sep='\t',header=False)
    eligible={t:g for t,g in sets.items() if 15<=len(set(g)&set(rank.index))<=500}
    z=gp.prerank(rnk=rank,gene_sets=eligible,min_size=15,max_size=500,weight=1,method='multilevel',sample_size=101,permutation_num=1000,eps=1e-10,threads=1,seed=SEED,outdir=None,no_plot=True,ascending=None)
    o=z.res2d.rename(columns={'Term':'term','NOM p-val':'P','FDR q-val':'software_reported_q'})
    for c in ['ES','NES','P','software_reported_q']:o[c]=pd.to_numeric(o[c])
    for k,v in dict(cohort=co,source=source,model=model,collection='KEGG',n_patients=len(a),ranked_genes=len(rank)).items():o[k]=v
    rows.append(o);design.append(dict(cohort=co,source=source,model=model,collection='KEGG',n_patients=len(a),ranked_genes=len(rank),tested=len(o),covariates=','.join(pred)))

if __name__=='__main__':main()
