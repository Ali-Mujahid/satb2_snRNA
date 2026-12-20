from pathlib import Path
import numpy as np,pandas as pd,hashlib,json,itertools
from scipy.stats import spearmanr,ttest_ind
out=Path('outputs')
def tab(df,n):df.to_csv(out/(n+'.tsv'),sep='\t',index=False,na_rep='NA',float_format='%.10g')
def rd(n):return pd.read_csv(out/(n+'.tsv'),sep='\t')
pr=json.load(open('../satb2_snRNA_github/analysis/ca1_layer_volcano_20261127/PROVENANCE.json'))
both=[]
for nam,label in [('superficial','S'),('deep','D')]:
 desc=pr['fits'][nam]
 path=Path(desc['source_path'])
 assert hashlib.sha256(path.read_bytes()).hexdigest()==desc['source_sha256']
 x=pd.read_csv(path,sep='\t').rename(columns={'source_gene_symbol':'gene_symbol'}).set_index('gene_id')
 assert x.index.is_unique and desc['DEGs']==sum(x.padj<.05)
 both.append(x[['gene_symbol','log2FoldChange','padj','lfcSE']].add_prefix(label+'_'))
d=pd.concat(both,axis=1)
d['gene']=d.S_gene_symbol.fillna(d.D_gene_symbol);d=d.drop(columns=['S_gene_symbol','D_gene_symbol'])
d['paired_estimate']=np.isfinite(d.S_log2FoldChange)&np.isfinite(d.D_log2FoldChange)
d['eligible_both']=d.S_padj.notna()&d.D_padj.notna()
d['call']=np.select([(d.S_padj<.05)&(d.D_padj<.05),d.S_padj<.05,d.D_padj<.05],['Both','Superficial only','Deep only'],'Neither')
d['shared_sign']=np.where(d.call=='Both',np.where(d.S_log2FoldChange*d.D_log2FoldChange>0,'same','opposite'),'')
print(d.call.value_counts(),d.paired_estimate.sum(),d.eligible_both.sum(),d[d.paired_estimate].call.value_counts(),d[d.shared_sign=='opposite'].gene)
print('frozen Spearman',spearmanr(d.loc[d.paired_estimate,'D_log2FoldChange'],d.loc[d.paired_estimate,'S_log2FoldChange']))
for nm in ['full','shared']:
 z=rd('interaction_'+nm).set_index('gene_id').drop(columns=['gene_symbol'])
 d=d.join(z.add_prefix(nm+'_'))
k=(d.full_padj<.05);j=(d.shared_padj<.05)
print('shared',sum(k&j),sum((d.full_log2FoldChange*d.shared_log2FoldChange>0)&k&j),sum(k&(d.full_log2FoldChange*d.shared_log2FoldChange>0)))
print(pd.crosstab(d.call,k))
print(d[k].sort_values('full_padj').head(12)[['gene','full_log2FoldChange','full_padj','shared_padj']])
n=rd('norm_24').set_index('gene_id');r=rd('counts_24').set_index('gene_id');ds=rd('design_full')
m=ds.iloc[:12]['sample'].values
A=np.log2(n.iloc[:,1:].values+1);delta=A[:,12:]-A[:,:12]
v=delta[:,6:].mean(1)-delta[:,:6].mean(1)
loo=np.stack([np.delete(delta[:,6:],i,axis=1).mean(1)-delta[:,:6].mean(1) if i<6 else delta[:,6:].mean(1)-np.delete(delta[:,:6],i-6,axis=1).mean(1) for i in range(12)])
g=pd.DataFrame(dict(DID_log_norm=v,LOO_min=loo.min(0),LOO_max=loo.max(0),LOO_sign_agree=(np.sign(loo)==np.sign(v)).sum(0)),index=n.index)
d=d.join(g)
print('LOO full hits', (d[k].LOO_sign_agree==12).sum())
select=['Grid2','St18','Ptn','Satb2','Lrmp','Ndst4','Trib2','Peg10','Calb1','Col11a1','Sox5']
d.index.name='gene_id'
tab(d.reset_index(),'all_frozen_and_paired');tab(d[k].sort_values('full_padj').reset_index(),'247_interactions')
tab(d[d.gene.isin(select)].reset_index(),'candidate_effects')
rows=[]
for i in r.index[r.gene_symbol.isin(select)]:
 for h,q in ds.iterrows():
  col=q.layer[0]+'_'+q['sample']
  rows.append(dict(gene_id=i,gene=r.loc[i,'gene_symbol'],mouse=q['sample'],genotype=q.condition,layer=q.layer,nuclei=q.n_nuclei,UMI=r.loc[i,col],library_UMI=q.total_UMIs,size_factor=q.size_factor,normalised=r.loc[i,col]/q.size_factor,log2_plus1=np.log2(1+r.loc[i,col]/q.size_factor),partition=q.sequencing_partition,shared_partition=q.shared_partition))
tab(pd.DataFrame(rows),'per_mouse')
print(d[d.gene.isin(select)][['gene','S_log2FoldChange','D_log2FoldChange','LOO_min','LOO_max']].round(3))

