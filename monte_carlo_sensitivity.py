"""Numerical sensitivity for MS KEGG OXPHOS near the BH decision threshold."""
from reanalyse import *
def main():
    rank=pd.read_csv(O/'rank_GSE98895_supplied_matrix_median_high_low.rnk',sep='\t',header=None,index_col=0).iloc[:,0]
    sets=read_gmt(I/'KEGG_uploaded.gmt');sets={t:g for t,g in sets.items() if 15<=len(set(g)&set(rank.index))<=500};rows=[];full=[]
    for n,seed in [(101,SEED+i) for i in range(10)]+[(1001,SEED)]:
        z=gp.prerank(rnk=rank,gene_sets=sets,min_size=15,max_size=500,weight=1,method='multilevel',sample_size=n,permutation_num=1000,eps=1e-10,threads=1,seed=seed,outdir=None,no_plot=True,ascending=None)
        a=z.res2d.rename(columns={'Term':'term','NOM p-val':'P','FDR q-val':'software_reported_q'}).copy()
        for c in ['P','ES','NES','software_reported_q']:a[c]=pd.to_numeric(a[c])
        a['BH_q']=stats.false_discovery_control(a.P.to_numpy(),method='bh');a['sample_size']=n;a['seed']=seed;full.append(a);q=a[a.term==OX_KEGG].iloc[0].to_dict();rows.append(q);print(n,seed,q['NES'],q['P'],q['BH_q'],flush=True)
    save('MS_KEGG_OXPHOS_numerical_sensitivity',rows);save('MS_KEGG_numerical_families',pd.concat(full,ignore_index=True))
if __name__=='__main__':main()
