from pathlib import Path
import numpy as np,pandas as pd
O=Path('outputs');B=Path('../SATB2_CA1_IN_EXPANDED_20261102/pseudobulk')
def r(p):return pd.read_csv(p,sep='\t')
def out(tab,name):tab.to_csv(O/(name+'.tsv'),sep='\t',na_rep='NA',index=False,float_format='%.10g')
c=r(O/'counts_24.tsv').set_index('gene_id')
d=r(O/'design_full.tsv')
pick=['Grid2','St18','Ptn','Ndst4','Satb2','Calb1','Col11a1','Sox5','Lrmp','Trib2','Peg10']
c=c[c.gene_symbol.isin(pick)]
assert c.gene_symbol.nunique()==len(c)==len(pick)
pieces=[];calls=[]
for ly,ks in [('Deep',['C1','C5']),('Superficial',['C2','C3'])]:
 md=d[d.layer==ly]
 yy=[]
 for k in ks:
  a=B/('audit/CA1_'+k)
  mx=r(a/'ALL12_POPULATION_COVERAGE.tsv')
  z=r(B/('counts/CA1_'+k+'.tsv.gz')).set_index('gene_id')
  assert np.array_equal(md['sample'].values,mx['sample'].values)
  assert (z.iloc[:,1:].sum().values==mx.total_UMIs).all()
  y=z.loc[c.index,mx['sample']].to_numpy(); yy.append(y)
  ex=r(a/'ALL_RESULTS_STABLE_ID_AUDIT.tsv').set_index('gene_id')
  fit=ex.reindex(c.index)[['log2FoldChange','lfcSE','padj']].assign(gene=c.gene_symbol,layer=ly,cluster=k)
  fit['lower']=fit.log2FoldChange-1.959963985*fit.lfcSE;fit['upper']=fit.log2FoldChange+1.959963985*fit.lfcSE
  calls.append(fit.reset_index())
  for i,key in enumerate(c.index):
   s=mx.copy();s['cluster']=k;s['gene_id']=key;s['gene']=c.loc[key,'gene_symbol'];s['layer']=ly;s['counts']=y[i];s['CPM']=s.counts*1e6/s.total_UMIs
   s['fraction_UMI']=s.total_UMIs/md.total_UMIs.to_numpy();s['fraction_nuclei']=s.n_nuclei/md.n_nuclei.to_numpy()
   s['fixed_fraction']=s.fraction_UMI.mean()
   pieces.append(s)
 assert np.array_equal(sum(yy),c[[ly[0]+'_'+i for i in md['sample']]].values)
t=pd.concat(pieces);f=pd.concat(calls)
t['weighted_CPM']=t.CPM*t.fixed_fraction;t['pooled_CPM']=t.CPM*t.fraction_UMI
out(t,'component_mice');out(f,'component_fits')
h=t.groupby(['sample','gene','layer','condition','sequencing_partition'],as_index=False)[['weighted_CPM','pooled_CPM']].sum()
out(h,'reweighted_mice')
ss=[]
for g in pick:
 for method in ['weighted_CPM','pooled_CPM']:
  a=h[h.gene==g].pivot(index=['condition','sample'],columns='layer',values=method)
  b=np.log2(a+1);delta=b.Superficial-b.Deep
  changes=b.loc['cKO'].mean()-b.loc['WT'].mean()
  ss.append([g,method,changes.Superficial,changes.Deep,changes.Superficial-changes.Deep,delta.loc['WT'].mean(),delta.loc['cKO'].mean(),sum(delta.loc['WT']>0),sum(delta.loc['cKO']>0)])
v=pd.DataFrame(ss,columns=['gene','method','S_log_response','D_log_response','difference','WT_S_minus_D','KO_S_minus_D','WT_S_higher_n','KO_S_higher_n'])
out(v,'composition_check')
print(v.head(8).to_string(index=False))
print(t[t.gene=='Grid2'].groupby(['cluster','condition'])[['fraction_UMI','fraction_nuclei']].mean())

