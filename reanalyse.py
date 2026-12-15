"""Two retained cohorts only; PDIA6/OXPHOS is the focal comparison.
Run from this package: python scripts/reanalyse.py
"""
from core import *
import hashlib,importlib.metadata,platform

COHORTS=['GSE38713','GSE98895']
OX_KEGG='KEGG_OXIDATIVE_PHOSPHORYLATION'
OX_HALL='HALLMARK_OXIDATIVE_PHOSPHORYLATION'
assert set(M.cohort)==set(COHORTS) and len(M)==83

def primary_matrix():
    x=pd.read_csv(I/'merge_retained_two_cohorts.tsv.gz',sep='\t',index_col=0).rename(index={'KIAA1715':'LNPK'}).groupby(level=0).mean()
    x.columns=x.columns.str.extract(r'(GSM\d+)$',expand=False)
    assert set(x.columns)==set(M.gsm)
    return x

def group_expression(x,v):
    z=x[v.gsm].T.copy();z['patient']=v.patient.to_numpy();z['state']=v.state.to_numpy()
    return aggregate(z,list(x.index))

def gene_ranking(y,d,predictors,target='gene'):
    a=sm.add_constant(d[predictors].astype(float),has_constant='add')
    a=a.loc[:,(a.std()>1e-12)|(a.columns=='const')]
    assert np.linalg.matrix_rank(a)==a.shape[1]
    mat=a.to_numpy();Y=y.to_numpy();bread=np.linalg.inv(mat.T@mat);coef=bread@mat.T@Y;e=Y-mat@coef
    h=np.sum(mat*(mat@bread),axis=1);j=a.columns.get_loc(target);adj=(mat@bread[:,j])/(1-h)
    se=np.sqrt(np.sum((adj[:,None]*e)**2,axis=0))
    return pd.Series(coef[j]/se,index=y.columns).replace([np.inf,-np.inf],np.nan).dropna().sort_values(ascending=False,kind='stable')

def extended_covariates(d):
    c=pd.read_csv(I/'GSE38713_clinical_annotations.tsv',sep='\t').groupby('patient').first().reindex(d.index)
    a=d.copy();a['duration']=pd.to_numeric(c['evolution time (years)'],errors='coerce')
    a['pancolitis']=(c['disease extension']=='Pancolitis').astype(float)
    a['AZA_or_steroid']=c.treatment.isin(['Azathioprine','Systemic steroids']).astype(float)
    a['treatment']=c.treatment
    return a,['duration','pancolitis','AZA_or_steroid']

def score_samples(x):
    hall=read_gmt(I/'Hallmark_archived.gmt');drop=list(SYMBOL.values());xx=x.drop(index=drop,errors='ignore')
    sets={t:[g for g in gs if g not in drop] for t,gs in hall.items()}
    z=gp.ssgsea(data=xx,gene_sets=sets,min_size=15,max_size=500,weight=.25,sample_norm_method='rank',correl_norm_type='rank',permutation_num=0,threads=1,seed=SEED,outdir=None,no_plot=True)
    scores=z.res2d.pivot(index='Name',columns='Term',values='ES').astype(float)
    coverage=[dict(term=t,original_size=len(gs),matched_size=len(set(sets[t])&set(xx.index)),removed_signature=','.join(sorted(set(gs)&set(drop)))) for t,gs in hall.items()]
    return scores,coverage

def statistics():
    primary=primary_matrix();cellrows=[];clinical_cells=[];exprrows=[];cellcorr=[];scorerows=[];cover=[];activity=[];matched=[]
    for co in COHORTS:
        v,_,d=get_data(co,qc=True);d=d.copy();save('participants_'+co,d.reset_index())
        for variant in ['primary','no_filter','involved','uploaded_UC']:
            if variant=='involved' and co!='GSE38713':continue
            if variant=='uploaded_UC' and co!='GSE38713':continue
            vv,_,dd=get_data(co,qc=variant!='no_filter',variant=variant)
            if variant=='no_filter':dd=dd.join(aggregate(vv,CELLS))
            for j,cell in enumerate(CELLS):
                case=dd.case.eq(1);cellrows.append(dict(cohort=co,variant=variant,cell=cell,**meddiff(dd.loc[case,cell].to_numpy()*100,dd.loc[~case,cell].to_numpy()*100,SEED+j)))
        for cell in CELLS:clinical_cells.append(dict(cohort=co,cell=cell,**fit(d[cell]*100,d,['case']+clinical(co),'case')))
        for source in ['supplied_matrix','independent_GEO']:
            print('Statistics',co,source,flush=True)
            xx=primary[v.gsm] if source=='supplied_matrix' else pd.read_csv(I/f'{co}_genes.tsv.gz',sep='\t',index_col=0)[v.gsm]
            x=group_expression(xx,v).reindex(d.index)
            # Specimen-level ES is invariant to removing other specimens; average by patient.
            sc,cov=score_samples(xx);cover.extend(dict(cohort=co,source=source,**r) for r in cov)
            sc.to_csv(O/f'sample_ssGSEA_{co}_{source}.tsv',sep='\t')
            z=sc.loc[v.gsm].copy();z['patient']=v.patient.to_numpy();z['state']=v.state.to_numpy();scores=aggregate(z,list(sc.columns)).reindex(d.index)
            out=scores.copy();out.insert(0,'PDIA6',x.PDIA6);out.insert(0,'case',d.case);out.to_csv(O/f'patient_ssGSEA_{co}_{source}.tsv',sep='\t')
            for gene in GENES:
                a=d.copy();a['gene']=x[SYMBOL[gene]]
                for model in ['unadjusted','composition','clinical','full','full_PC1','full_PC3','full_CLR1e4','full_CLR1e3']:
                    exprrows.append(dict(source=source,cohort=co,gene=gene,model=model,**fit(a.gene,a,covs(co,model),'case')))
                for cell in CELLS:
                    cellcorr.append(dict(source=source,cohort=co,gene=gene,cell=cell,**corr(a.gene,a[cell])))
                for subset in ['all','cases']:
                    ids=a.index if subset=='all' else a.index[a.case.eq(1)]
                    for term in scores:
                        scorerows.append(dict(source=source,cohort=co,gene=gene,subset=subset,model='Pearson',term=term,**corr(a.loc[ids,'gene'],scores.loc[ids,term])))
                    for model in ['unadjusted','composition','clinical','full','full_PC1','full_PC3','full_CLR1e4','full_CLR1e3']:
                        pred=['gene']+covs(co,model,cases=subset=='cases')
                        for term in scores:
                            scorerows.append(dict(source=source,cohort=co,gene=gene,subset=subset,model=('disease_adjusted' if subset=='all' else 'unadjusted_HC3') if model=='unadjusted' else model,term=term,**fit(scores.loc[ids,term],a.loc[ids],pred,'gene',zscale=True)))
                    if co=='GSE38713' and subset=='cases':
                        dd,extra=extended_covariates(a.loc[ids]);pred=['gene']+covs(co,'full',cases=True)+extra
                        for model,keep in [('extended_clinical',ids),('extended_no_steroid',dd.index[dd.treatment!='Systemic steroids'])]:
                            for term in scores:scorerows.append(dict(source=source,cohort=co,gene=gene,subset='cases',model=model,term=term,**fit(scores.loc[keep,term],dd.loc[keep],pred,'gene',zscale=True)))
            if co=='GSE38713':
                vv=v[(v.group=='UC')&(v.site!='uninvolved')].copy()
                for gene in GENES:vv[gene]=vv.gsm.map(xx.loc[SYMBOL[gene]])
                vv['OXPHOS_ssGSEA']=vv.gsm.map(sc[OX_HALL]);vv['PDIA6']=vv.gsm.map(xx.loc['PDIA6'])
                z=vv.groupby(['patient','state'])[CELLS+GENES+['OXPHOS_ssGSEA']].mean();ac=z.xs('active',level='state');ina=z.xs('inactive',level='state')
                for j,feature in enumerate(CELLS+GENES+['OXPHOS_ssGSEA']):
                    k=100 if feature in CELLS else 1
                    activity.append(dict(cohort=co,source=source,feature=feature,family='22_cells' if feature in CELLS else '6_genes' if feature in GENES else 'OXPHOS_score',**meddiff(ac[feature].to_numpy()*k,ina[feature].to_numpy()*k,SEED+j)))
    save('cell_fractions',bh(pd.DataFrame(cellrows),['cohort','variant']))
    save('cell_clinical_adjusted',bh(pd.DataFrame(clinical_cells),['cohort']))
    e=bh(pd.DataFrame(exprrows),['source','cohort','model'],name='q_6');save('six_gene_expression',e)
    c=bh(pd.DataFrame(cellcorr),['source','cohort','gene'],name='q_22');c=bh(c,['source','cohort'],name='q_132');save('gene_cell_correlations',c)
    s=pd.DataFrame(scorerows);s['focal']=s.term.str.removeprefix('HALLMARK_').isin(FOCAL)
    # Each source/model has the planned 50 terms; pad unmeasurable MS GEO sets.
    padded=[]
    for source,vv in s.groupby('source'):
        aa=pad_score_tests(vv);padded.append(aa)
    s=pd.concat(padded,ignore_index=True)
    s=bh(s,['source','cohort','gene','subset','model'],name='q_50');s=bh(s,['source','cohort','subset','model'],name='q_300')
    s['q_9']=np.nan;f=s[s.focal].copy();f=bh(f,['source','cohort','gene','subset','model'],name='q_9');s.loc[f.index,'q_9']=f.q_9
    save('Hallmark_all',s);save('OXPHOS_ssGSEA',s[(s.gene=='PDIA6')&(s.term==OX_HALL)])
    save('Hallmark_coverage',cover);save('UC_activity',bh(pd.DataFrame(activity),['cohort','source','family']))

def gsea():
    primary=primary_matrix();collections={'KEGG':read_gmt(I/'KEGG_uploaded.gmt'),'Hallmark':read_gmt(I/'Hallmark_archived.gmt'),'GO':read_gmt(I/'GO_uploaded.gmt')}
    allrows=[];design=[];coverage=[];splits=[];curves={}
    for co in COHORTS:
        v,_,d=get_data(co,qc=True)
        for source in ['supplied_matrix','independent_GEO']:
            xx=primary[v.gsm] if source=='supplied_matrix' else pd.read_csv(I/f'{co}_genes.tsv.gz',sep='\t',index_col=0)[v.gsm]
            x=group_expression(xx,v).reindex(d.index);ids=d.index[d.case.eq(1)];a=d.loc[ids].copy();a['gene']=x.loc[ids,'PDIA6'];y=x.loc[ids].drop(columns='PDIA6')
            for model in ['median_high_low','unadjusted','clinical','composition','full','full_PC1','full_PC3','full_CLR1e4','full_CLR1e3']:
                if model=='median_high_low':
                    high=a.gene>=a.gene.median();rank=(y.loc[high].mean()-y.loc[~high].mean()).sort_values(ascending=False,kind='stable');nh=int(high.sum());nl=int((~high).sum());cv='none'
                    splits.extend(dict(cohort=co,source=source,patient=i,PDIA6=a.loc[i,'gene'],cutoff=a.gene.median(),stratum='high' if high.loc[i] else 'low') for i in a.index)
                else:
                    pred=['gene']+covs(co,model,cases=True);rank=gene_ranking(y,a,pred);nh=nl=np.nan;cv=','.join(pred)
                rank.to_csv(O/f'rank_{co}_{source}_{model}.rnk',sep='\t',header=False)
                for collection,gs in collections.items():
                    if collection=='GO' and (model!='full' or source!='supplied_matrix'):continue
                    if collection=='Hallmark' and model not in ['median_high_low','full']:continue
                    print('GSEA',co,source,model,collection,flush=True)
                    eligible={t:g for t,g in gs.items() if 15<=len(set(g)&set(rank.index))<=500}
                    if model=='full':coverage.extend(dict(cohort=co,source=source,collection=collection,term=t,original_size=len(g),matched_size=len(set(g)&set(rank.index)),eligible=t in eligible) for t,g in gs.items())
                    z=gp.prerank(rnk=rank,gene_sets=eligible,min_size=15,max_size=500,weight=1,method='multilevel',sample_size=101,permutation_num=1000,eps=1e-10,threads=1,seed=SEED,outdir=None,no_plot=True,ascending=None)
                    out=z.res2d.rename(columns={'Term':'term','NOM p-val':'P','FDR q-val':'software_reported_q'}).copy()
                    for c in ['ES','NES','P','software_reported_q']:out[c]=pd.to_numeric(out[c])
                    out['cohort']=co;out['source']=source;out['model']=model;out['collection']=collection;out['n_patients']=len(a);out['n_high']=nh;out['n_low']=nl;out['ranked_genes']=len(rank)
                    allrows.append(out);design.append(dict(cohort=co,source=source,model=model,collection=collection,n_patients=len(a),n_high=nh,n_low=nl,ranked_genes=len(rank),tested=len(out),covariates=cv))
                    if source=='supplied_matrix' and model in ['median_high_low','full'] and collection=='KEGG':
                        hit=rank.index.isin(gs[OX_KEGG]);weight=np.abs(rank.to_numpy());run=np.cumsum(np.where(hit,weight/weight[hit].sum(),-1/(len(rank)-hit.sum())))
                        es=run[np.argmax(np.abs(run))];reported=out.loc[out.term==OX_KEGG].iloc[0];assert abs(es-reported.ES)<1e-7
                        curves[co+'_'+model]=dict(running=run.tolist(),hit_indices=np.flatnonzero(hit).tolist(),ranked_genes=len(rank),ES=float(reported.ES),NES=float(reported.NES),P=float(reported.P))
                    # Checkpoint all completed full families.
                    g=bh(pd.concat(allrows,ignore_index=True),['source','cohort','model','collection'],name='BH_q');save('GSEA_all',g);save('GSEA_design',design)
                    save('OXPHOS_GSEA',g[g.term.isin([OX_KEGG,OX_HALL,'GOBP_OXIDATIVE_PHOSPHORYLATION'])])
    save('GSEA_coverage',coverage);save('median_split_patients',splits)
    (O/'OXPHOS_running_curves.json').write_text(json.dumps(curves))

def modules():
    ng=pd.read_csv(I/'archived_network_genes.tsv',sep='\t');expr={};dct={};norm={}
    for co in COHORTS:
        _,x,d=get_data(co,qc=False);expr[co]=x;dct[co]=d
    common=sorted(set(expr[COHORTS[0]].columns)&set(expr[COHORTS[1]].columns))
    for co,x in expr.items():norm[co]=(x[common]-x[common].mean())/x[common].std(ddof=1)
    pooled=pd.concat([norm[c] for c in COHORTS]);rows=[];members=[]
    for (power,module),v in ng.groupby(['power','module']):
        if module.endswith('M00'):continue
        genes=sorted(set(v.gene)&set(common));values=pooled[genes].to_numpy();pca=PCA(n_components=1,svd_solver='full').fit(values);loading=pca.components_[0]
        if np.corrcoef(values@loading,values.mean(axis=1))[0,1]<0:loading=-loading
        members.extend(dict(power=power,module=module,gene=g,loading=w) for g,w in zip(genes,loading))
        for co in COHORTS:
            eig=pd.Series((norm[co][genes].to_numpy()-pca.mean_)@loading,index=norm[co].index)
            rows.append(dict(power=power,module=module,cohort=co,model='unadjusted',genes=len(genes),**corr(eig,dct[co].case)))
            _,_,d=get_data(co,qc=True);e=(eig.loc[d.index]-eig.loc[d.index].mean())/eig.loc[d.index].std(ddof=1)
            rows.append(dict(power=power,module=module,cohort=co,model='full',genes=len(genes),**fit(e,d,covs(co,'full'),'case')))
    out=bh(pd.DataFrame(rows),['power','cohort','model'],name='BH_q');save('module_associations',out);save('module_gene_loadings',members)
    rules=[];jaccard=[];unions={};members=pd.DataFrame(members)
    for power,z in out[out.model=='unadjusted'].groupby('power'):
        rr=z.pivot(index='module',columns='cohort',values='r');pp=z.pivot(index='module',columns='cohort',values='P');qq=z.pivot(index='module',columns='cohort',values='BH_q')
        flags={'positive_both_nominal':(pp<.05).all(axis=1)&(rr>0).all(axis=1),'positive_both_BH':(qq<.05).all(axis=1)&(rr>0).all(axis=1),'same_direction_nominal':(pp<.05).all(axis=1)&((rr>0).all(axis=1)|(rr<0).all(axis=1)),'either_direction_nominal':(pp<.05).all(axis=1)}
        for rule,keep in flags.items():
            ms=list(keep.index[keep]);gs=set(members.loc[(members.power==power)&members.module.isin(ms),'gene']);unions[(power,rule)]=gs
            rules.append(dict(power=power,rule=rule,modules=len(ms),genes=len(gs),module_names=','.join(ms),original_six_in_modules=','.join(g for g in GENES if SYMBOL[g] in gs)))
    for rule in flags:
        a=unions[(4,rule)];b=unions[(5,rule)];jaccard.append(dict(rule=rule,intersection=len(a&b),union=len(a|b),Jaccard=len(a&b)/len(a|b)))
    save('module_selection',rules);save('module_selection_overlap',jaccard)

def finish():
    g=pd.read_csv(O/'GSEA_all.tsv',sep='\t');g['BY_q']=g.groupby(['source','cohort','model','collection']).BH_q.transform(lambda z:np.minimum(1,z*np.sum(1/np.arange(1,len(z)+1))));g['at_precision_floor']=g.P.le(1e-10);save('GSEA_all',g)
    save('OXPHOS_GSEA',g[g.term.isin([OX_KEGG,OX_HALL,'GOBP_OXIDATIVE_PHOSPHORYLATION'])])
    summary=g.groupby(['source','cohort','model','collection']).agg(tested=('term','size'),BH_significant=('BH_q',lambda z:int(sum(z<.05))),BY_significant=('BY_q',lambda z:int(sum(z<.05)))).reset_index();save('GSEA_summary',summary)
    k=g[(g.term==OX_KEGG)&g.model.isin(['median_high_low','full'])];save('OXPHOS_main_comparison',k)
    print(k[['source','cohort','model','NES','P','BH_q']].to_string(index=False))
    pkg=['numpy','pandas','scipy','scikit-learn','statsmodels','gseapy','matplotlib','python-docx','pypdf']
    (ROOT/'requirements.txt').write_text('\n'.join(p+'=='+importlib.metadata.version(p) for p in pkg)+'\n')
    (ROOT/'provenance/python_runtime.txt').write_text(sys.version+'\n'+platform.platform()+'\n')
    save('input_manifest',[dict(file=f.relative_to(ROOT).as_posix(),bytes=f.stat().st_size,SHA256=hashlib.sha256(f.read_bytes()).hexdigest()) for f in sorted(I.iterdir()) if f.is_file()])
    rows=[]
    for f in sorted(O.glob('*.tsv')):
        if f.name.startswith('PC_'):continue
        d=pd.read_csv(f,sep='\t');d.to_csv(ROOT/'tables_CSV'/(f.stem+'.csv'),index=False,encoding='utf-8-sig',float_format='%.11g');rows.append(dict(file=f.name,rows=len(d),columns=len(d.columns)))
    pd.DataFrame(rows).to_csv(ROOT/'table_index.csv',index=False)

if __name__=='__main__':
    mode=sys.argv[1] if len(sys.argv)>1 else 'all'
    if mode in ['statistics','all']:statistics()
    if mode in ['gsea','all']:gsea()
    if mode in ['modules','all']:modules()
    if mode in ['finish','all']:finish()
