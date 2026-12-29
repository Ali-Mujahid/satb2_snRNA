from shared import *
import pyBigWig
from statsmodels.stats.multitest import multipletests
import statsmodels.api as sm
w=pd.read_pickle('gene.pkl')
a=w[w.usable].sort_values(['chrom','tss']).copy()
a['anchor']=a.tss+(a.strand=='-').astype(int)
tracks=[]
for z in bws[:4]:
 b=pyBigWig.open(str(z));x=np.array([b.values(ch,y-2000,y+2000,numpy=True).reshape(80,50).mean(axis=1) for ch,y in zip(a.chrom,a.anchor)])
 x[a.strand=='-']=x[a.strand=='-',::-1];tracks.append(x);b.close()
y=np.stack([np.mean(tracks[:3],axis=0),tracks[3]],axis=1)
assert np.allclose(y.mean(2),a[['promoter_CA1','promoter_CA1_IgG']],atol=1e-4)
rows=[]
for grp in labels+list(a.label.unique()):
 sel=(a.set==grp) if grp in labels else a.label==grp
 for j,tr in enumerate(['H3K27ac','IgG']):
  for i,t in enumerate(np.arange(-1975,2000,50)):
   zz=y[sel,j,i]
   rows.append([grp,tr,t,len(zz),np.mean(zz),np.median(zz)])
tab(pd.DataFrame(rows,columns=['group','track','distance_bp','genes','mean','median']),'promoter_profiles.tsv')
res=[]
for k in ['d50_CA1','promoter_CA1']:
 for l in labels[:3]:
  z=w[w.set.isin([l,'Neither'])&w.ref_class.isin(['above5','below5'])].dropna(subset=[k]).copy()
  X=pd.DataFrame({'group':(z.set==l).astype(float),'high':(z.ref_class=='above5').astype(float),'ex':np.log2(1+z.ref_TPM),'length':z.log_length})
  if k=='d50_CA1':X['n']=np.log2(z.assigned+1);X['dist']=np.log2(1+g.loc[z.index,'d50_distance'])
  X['interaction']=X.group*X.high
  X=sm.add_constant(X)
  # Allow nuisance covariates to have separate slopes in low and high strata.
  for c in ['ex','length','n','dist']:
   if c in X:X[c+'_high']=X[c]*X.high
  mod=sm.OLS(np.log2(z[k]+1),X).fit(cov_type='cluster',cov_kwds={'groups':z.chrom+'_'+(z.tss//1000000).astype(str)},use_t=True)
  res.append([k,l,mod.params.interaction,*mod.conf_int().loc['interaction'],mod.pvalues.interaction])
d=pd.DataFrame(res,columns=['metric','group','above_minus_below','CI_low','CI_high','p']);d['BH_q']=multipletests(d.p,method='fdr_bh')[1]
print(d.round(5).to_string(index=False))
tab(d,'expression_interactions.tsv')


segments={'upstream':slice(0,35),'core':slice(35,45),'downstream':slice(45,80)}
rows=[]
for nm,sl in segments.items():
 a[nm]=y[:,0,sl].mean(axis=1)
 for l in labels[:3]:
  z=a[a.set.isin([l,'Neither'])]
  v=z.set==l;X=sm.add_constant(z[['log_length','log_abundance']].assign(group=v.astype(float)))
  mod=sm.OLS(np.log2(z[nm]+1),X).fit(cov_type='cluster',cov_kwds={'groups':z.chrom+'_'+(z.tss//1000000).astype(str)},use_t=True)
  rows.append([l,nm,z.loc[v,nm].mean(),z.loc[~v,nm].mean(),z.loc[v,nm].median(),z.loc[~v,nm].median(),mod.params.group,*mod.conf_int().loc['group'],mod.pvalues.group])
dis=pd.DataFrame(rows,columns=['set','region','mean_DEG','mean_NonDE','median_DEG','median_NonDE','beta','lower','upper','p'])
dis['BH_q']=multipletests(dis.p,method='fdr_bh')[1]
tab(dis,'promoter_segments.tsv');print(dis.round(5).to_string(index=False))
tab(a[['symbol','set','direction','chrom','anchor','strand','upstream','core','downstream']],'per_gene_promoter_segments.tsv.gz',True)
