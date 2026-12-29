from shared import *
from scipy.stats import fisher_exact,mannwhitneyu
import statsmodels.api as sm
from statsmodels.stats.multitest import multipletests
from statsmodels.stats.proportion import proportion_confint
w=pd.read_pickle('gene.pkl')
e=pd.read_pickle('elements.pkl')
w['log_support']=np.log2(1+w.H3_support)
w['log_n']=np.log2(1+w.assigned)
w['log_dist']=np.log2(1+g.d50_distance)
w['region']=w.chrom+'_'+(w.tss//1e6).astype(int).astype(str)
w['nonde_ref']=w.ref_class
adj=read(DT/'adjusted_comparisons.tsv')
direction=read(DT/'direction.tsv')
assert not any(adj.metric.str.contains('DG'))
tab(adj,'reference_models.tsv');tab(direction,'direction_models.tsv')
def adjP(d):
 d['BH_q']=multipletests(d.p,method='fdr_bh')[1]
 return d
def mdl(z,y,test,covs,logit):
 X=sm.add_constant(z[covs].assign(test=test.astype(float)))
 model=sm.GLM(y,X,family=sm.families.Binomial()) if logit else sm.OLS(y,X)
 fit=model.fit(cov_type='cluster',cov_kwds={'groups':z.region},use_t=True)
 beta=fit.params['test'];lo,hi=fit.conf_int().loc['test']
 if logit:beta,lo,hi=np.exp([beta,lo,hi])
 return dict(estimate=beta,lower=lo,upper=hi,p=fit.pvalues['test'])
comps=[('all_DEG','Neither')]+[(a,'Neither') for a in labels[:3]]+[('Superficial_only','Deep_only')]+[(a+'_'+d,'Neither') for a in labels[:3] for d in ['up','down']]+[(a+'_down',a+'_up') for a in labels[:3]]+[('nonDE_above5','nonDE_below5')]
def testset(v,s):
 if s=='all_DEG':return v.set!='Neither'
 return v.set==s if s in labels else v.label==s
out=[]
for k in ['H3_AB','H3_AB_nativeCore','H3_B','H3_A']:
 z=w[w.H3_support>0]
 for a,b in comps:
  t=z[testset(z,a)|testset(z,b)]
  test=testset(t,a);y=(t[k]>0).astype(float)
  n1=test.sum();n2=len(t)-n1;i=int(y[test].sum());j=int(y[~test].sum())
  fr=fisher_exact([[i,n1-i],[j,n2-j]])
  res=mdl(t,y,test,['log_length','log_abundance','log_support','log_dist'],True)
  out.append(dict(metric=k,A=a,B=b,genes_A=n1,hits_A=i,genes_B=n2,hits_B=j,raw_OR=fr.statistic,Fisher_p=fr.pvalue,**res))
odds=pd.concat([adjP(x.copy()) for _,x in pd.DataFrame(out).groupby('metric',sort=False)])
odds['Fisher_q']=odds.groupby('metric').Fisher_p.transform(lambda x:multipletests(x,method='fdr_bh')[1])
tab(odds,'SATB2_odds.tsv')
print(odds.iloc[:5].round(4).to_string(index=False))
# RNA strata and continuous coverage
rr=[]
for var in ['ref_class','WT_proxy_class']:
 for k in ['d50_CA1','promoter_CA1','d50_CA1_IgG']:
  t=w[(w.set=='Neither')&w[var].isin(['above5','below5'])].dropna(subset=[k])
  test=t[var]=='above5'
  y=t[k];ctrl=['log_length']+(['log_n','log_dist'] if k.startswith('d50') else [])
  rr.append(dict(classification=var,metric=k,n_above=test.sum(),n_below=(~test).sum(),median_above=y[test].median(),median_below=y[~test].median(),rank_p=mannwhitneyu(y[test],y[~test]).pvalue,**mdl(t,np.log2(1+y),test,ctrl,False)))
rr=adjP(pd.DataFrame(rr));tab(rr,'expression_tests.tsv');print(rr.round(4).to_string(index=False))
# Test DEG group vs low and high reference-expression subsets separately
rr=[]
for k in ['d50_CA1','promoter_CA1']:
 for a in labels[:3]:
  for s in ['above5','below5']:
   t=w[(w.ref_class==s)&w.set.isin([a,'Neither'])].dropna(subset=[k])
   test=t.set==a
   v=t.copy();v['expr']=np.log2(v.ref_TPM+1)
   ctr=['log_length','expr']+(['log_n','log_dist'] if k.startswith('d50') else [])
   rr.append(dict(group=a,expression=s,metric=k,DEG_n=test.sum(),nonDE_n=(~test).sum(),**mdl(v,np.log2(v[k]+1),test,ctr,False)))
rr=adjP(pd.DataFrame(rr));tab(rr,'expression_stratified_tests.tsv')
summ=[]
for grp in labels+list(w.label.unique())+['all_DEG','proxy_above5','proxy_below5']:
 s=w[testset(w,grp)] if not grp.startswith('proxy_') else w[(w.set=='Neither')&(w.WT_proxy_class==grp[6:])]
 for k in ['d50_CA1','d50_CA1_IgG','promoter_CA1','promoter_CA1_IgG','ref_TPM','WT_TPM_proxy','WT_UPM']:
  v=s[k].dropna()
  if len(v):summ.append(dict(group=grp,measurement=k,n=len(v),mean=v.mean(),median=v.median(),p05=v.quantile(.05),q25=v.quantile(.25),q75=v.quantile(.75),p95=v.quantile(.95)))
tab(pd.DataFrame(summ),'coverage_summary.tsv')
q=read(DT/'sensitivity.tsv')
q=q[q.metric.isin(['d50_CA1','nearest_CA1','d25_CA1','d100_CA1','d50_logratio','d50_CA1_1','d50_CA1_2','d50_CA1_3','promoter_CA1','promoter_logratio'])]
q=q.rename(columns={'BH_q':'archived_family_q'})
tab(q,'reference_sensitivity.tsv')
tab(read(DT/'distal_sensitivity.tsv'),'local_control_tests.tsv')
# One weighting unit per gene for each profile
M=np.load('masked.npy')
v=e.set_index('element').loc[Path('order.txt').read_text().splitlines()]
a=M[:,:,35:45].mean(axis=-1)
assert np.allclose(a[:,2],v.WT_SATB2_native,atol=.00005)
centers=np.arange(-1975,2000,50)
t=pd.DataFrame(M.reshape(len(M),-1),index=v.gene_id).groupby(level=0).mean()
mat=t.values.reshape(len(t),3,80)
assert np.allclose(mat[:,0,35:45].mean(axis=1),w.loc[t.index,'d50_CA1'],atol=.0001)
np.save('matrix_genes.npy',mat);t.index.to_series().to_csv('matrix_ids.txt',index=False,header=False)
ww=w.loc[t.index]
pars=['H3K27ac','IgG','WT_SATB2']
pro=[]
for group in labels+list(ww.label.unique())+['proxy_above5','proxy_below5']:
 sel=testset(ww,group) if not group.startswith('proxy_') else (ww.set=='Neither')&(ww.WT_proxy_class==group[6:])
 for j,tr in enumerate(pars):
  s=mat[sel.values,j,:]
  for b,c in enumerate(centers):
   vv=s[:,b];vv=vv[np.isfinite(vv)]
   pro.append([group,tr,c,len(vv),vv.mean(),np.median(vv),vv.std(ddof=1)/np.sqrt(len(vv)) if len(vv)>1 else np.nan])
tab(pd.DataFrame(pro,columns=['group','track','distance_bp','genes','mean','median','SE']),'profiles.tsv')
print('OK')
