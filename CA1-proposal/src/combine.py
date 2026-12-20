from pathlib import Path
import pandas as pd,numpy as np
from scipy.stats import spearmanr
O=Path('outputs')
def p(f):return pd.read_csv(O/(f+'.tsv'),sep='\t')
def save(df,n):df.to_csv(O/(n+'.tsv'),sep='\t',na_rep='NA',float_format='%.10g',index=False)
z=p("norm_24").set_index("gene_id");v=np.log2(z.iloc[:,1:]+1).values
a=p("Allen_all_1122").set_index("gene_identifier")
d=p('all_frozen_and_paired').set_index('gene_id').join(p("limma_check").set_index('gene_id')[['logFC','adj.P.Val']].rename(columns={'logFC':'limma_DID','adj.P.Val':'limma_q'}))
b=pd.DataFrame(dict(WT_diff=(v[:,12:18]-v[:,:6]).mean(1),KO_diff=(v[:,18:]-v[:,6:12]).mean(1)),index=z.index)
d=d.join(b).join(a)
d['spatial_mean']=d[['WT1_S_minus_D','WT2_S_minus_D']].mean(1)
d['MERFISH']=np.where(d.index.isin(a.index),'assayed','not assayed by stable ID')
d['support_shared']=(d.full_padj<.05)&(d.shared_padj<.05)&(d.full_log2FoldChange*d.shared_log2FoldChange>0)
d['support_limma']=(d.full_padj<.05)&(d.limma_q<.05)&(d.full_log2FoldChange*d.limma_DID>0)
d['both_checks']=d.support_shared & d.support_limma
print(d[['support_shared','support_limma','both_checks']].sum())
save(d.reset_index(),'results')
save(d[d.full_padj<.05].sort_values('full_padj').reset_index(),'247_interactions')
save(d[d.gene.isin(['Grid2','Ptn','St18','Satb2','Lrmp','Ndst4','Trib2','Peg10','Sox5','Calb1','Col11a1'])].reset_index(),'candidate_effects')
df=d[d.paired_estimate & d.spatial_mean.notna()];assert len(df)==494
save(df.reset_index(),'WT_cross_atlas')
res=[]
for cut in [0,1,5,10]:
 t=df[(df.WT1_pct>=cut)&(df.WT2_pct>=cut)]
 res.append([cut,len(t),sum(t.spatial_mean*t.WT_diff>0),sum(t.spatial_mean==0)]+[spearmanr(t[k],t.WT_diff).statistic for k in ['spatial_mean','WT1_S_minus_D','WT2_S_minus_D']])
save(pd.DataFrame(res,columns=['min_percent_each_donor','genes','agree','zero_spatial','rho','rho1','rho2']),'WT_sensitivity')
print(df[['WT_diff','spatial_mean']].agg(['min','max']));print(df.sort_values('spatial_mean').gene.iloc[[0,1,2,-3,-2,-1]])
x=p('Allen_dorsal_cells');rows=[]
for (donor,band),g in x.groupby(['donor','band']):
 for name in ['Satb2','St18','Calb1','Ndst4','Col11a1','Sox5']:
  rows.append([donor,band,name,len(g),(g[name]>0).sum(),100*(g[name]>0).mean(),g[name].mean(),g[name+'_log'].mean()])
save(pd.DataFrame(rows,columns=['donor','band','gene','cells','detected','pct','mean_counts','mean_log1p_per1000']),'donor_markers')

