from pathlib import Path
import os,itertools
import pandas as pd,numpy as np,statsmodels.api as sm
from scipy import stats
from statsmodels.stats.multitest import multipletests
os.chdir(Path(__file__).resolve().parent)
T=Path('results/tables')
u=pd.read_pickle('u.pkl')
G=['Superficial_only','Deep_only','Shared','Neither']
metrics=['d50_CA1','promoter_CA1','body_CA1']
def export(rows,name,addq=True):
 d=pd.DataFrame(rows)
 if addq:
  d['BH_q']=multipletests(d.p,method='fdr_bh')[1]
 d.to_csv(T/(name+'.tsv'),sep='\t',na_rep='NA',index=False,float_format='%.8g')
 return d
def model(z,term,y,controls,rank=False):
 ds=z[controls].copy()
 ds['test']=term
 if rank:
  ds=ds.rank(pct=True);y=y.rank(pct=True)
 ds=sm.add_constant(ds.astype(float))
 blocks=z.chrom+'_'+(z.tss//1000000).astype(int).astype(str)
 fit=sm.OLS(y,ds).fit(cov_type='cluster',cov_kwds={'groups':blocks},use_t=True)
 lo,hi=fit.conf_int().loc['test']
 if rank:
  mm=ds.drop(columns='test')
  coef=stats.pearsonr(sm.OLS(ds.test,mm).fit().resid,sm.OLS(y,mm).fit().resid).statistic
 else:coef=fit.params['test']
 return coef,lo,hi,fit.pvalues['test']
for r in [25,50,100]:
 u[f'log_n{r}']=np.log2(1+u['n'+str(r)])
 u[f'log_dist{r}']=np.log2(1+u[f'd{r}_distance'])
u['log_nearest']=np.log2(u.nearest_distance+1)
def covs(k):
 cov=['log_abundance','log_length']
 if k.startswith('d') and k[1].isdigit():
  r=k.split('_')[0][1:];cov+=['log_n'+r,'log_dist'+r]
 if k.startswith('nearest'):cov+=['log_n50','log_nearest']
 return cov
sums=[];raw=[];adj=[];other=[];corr=[];qcs=[];presence=[];specific=[];di=[]
for key in metrics+['d25_CA1','d100_CA1','nearest_CA1','d50_DG','d50_CA1_IgG','promoter_DG','promoter_CA1_IgG','d50_logratio','promoter_logratio','d50_rank_delta','promoter_rank_delta','body_rank_delta','n50','d50_CA1_1','d50_CA1_2','d50_CA1_3']:
 for typ in ['main','direction']:
  for group,v in u.groupby(['set'] if typ=='main' else ['set','direction']):
   a=v[key].dropna()
   if a.empty:continue
   sums.append(dict(metric=key,group=group[0],direction='all' if typ=='main' else group[1],eligible=len(v),measured=len(a),mean=a.mean(),sd=a.std(),q25=a.quantile(.25),median=a.median(),q75=a.quantile(.75)))
for k in metrics+['d25_CA1','d100_CA1','nearest_CA1','d50_DG','d50_CA1_IgG','promoter_DG','promoter_CA1_IgG','d50_logratio','promoter_logratio','d50_rank_delta','promoter_rank_delta','body_rank_delta','d50_CA1_1','d50_CA1_2','d50_CA1_3']:
 cuts=['all']
 if k in metrics:cuts+=['testable_strict','paired','up_v_down','stable_control']
 for cut in cuts:
  v=u.dropna(subset=[k]+covs(k)).copy()
  if cut=='testable_strict':v=v[v.both_testable&((v.set!='Neither')|(v.in_supplied_nonDE_S&v.in_supplied_nonDE_D))]
  if cut=='stable_control':v=v[(v.set!='Neither')|((v.S_log2FC.abs()<.2)&(v.D_log2FC.abs()<.2))]
  v=v.copy();v['label']=v.set
  if cut=='paired':
   v=v.dropna(subset=['paired_padj']);v['label']=np.where(v.paired_padj<.05,'interaction','other')
  if cut=='up_v_down':v['label']=v.set+'_'+v.direction
  pairs={'paired':[('interaction','other')],'up_v_down':[(j+'_up',j+'_down') for j in G[:3]]}.get(cut,list(itertools.combinations(G,2)))
  for g,h in pairs:
   z=v[v.label.isin([g,h])];a=z[z.label==g][k];b=z[z.label==h][k]
   mw=stats.mannwhitneyu(a,b,alternative='two-sided',method='asymptotic')
   rec=dict(metric=k,scope=cut,A=g,B=h,n_A=len(a),n_B=len(b),median_A=a.median(),median_B=b.median(),rank_biserial=2*mw.statistic/(len(a)*len(b))-1,MW_p=mw.pvalue)
   if cut=='all' and k in metrics:raw.append({**rec,'p':mw.pvalue})
   scale='rank points' if 'rank_delta' in k else 'log2 ratio' if 'logratio' in k else 'log2(1+RPKM)'
   y=z[k] if 'RPKM' not in scale else np.log2(1+z[k])
   beta,lo,hi,p=model(z,z.label==g,y,covs(k))
   rec.update(adjustment=','.join(covs(k)),units=scale,beta=beta,CI_low=lo,CI_high=hi,p=p)
   if cut=='all' and k in metrics:adj.append(rec)
   elif cut=='paired' or 'rank_delta' in k:specific.append(rec)
   elif cut=='up_v_down':di.append(rec)
   else:other.append(rec)
for g,h in itertools.combinations(G,2):
 a=u[u.set==g].n50.gt(0);b=u[u.set==h].n50.gt(0)
 f=stats.fisher_exact([[a.sum(),(~a).sum()],[b.sum(),(~b).sum()]])
 presence.append(dict(A=g,B=h,hits_A=a.sum(),total_A=len(a),hits_B=b.sum(),total_B=len(b),odds_ratio=f.statistic,p=f.pvalue))
for k in metrics:
 for scope in ['all','DEGs']:
  for layer,response,signif in [('Superficial','S_log2FC','S_padj'),('Deep','D_log2FC','D_padj'),('SminusD','paired_SminusD','paired_padj')]:
   v=u.dropna(subset=[k,response]+covs(k))
   if scope=='DEGs':v=v[v[signif]<.05]
   for signed in ['signed','absolute']:
    y=v[response] if signed=='signed' else v[response].abs()
    ss=stats.spearmanr(v[k],y)
    partial,_,_,p=model(v,v[k],y,covs(k),rank=True)
    corr.append(dict(metric=k,scope=scope,layer=layer,response=signed,n=len(v),rho=ss.statistic,Spearman_p=ss.pvalue,partial_rho=partial,adjustment=','.join(covs(k)),p=p))
for tag in ['d50','promoter','body']:
 keys=['CA1_1','CA1_2','CA1_3','DG_1','DG_2','DG_3','DG_4','CA1_IgG','DG_IgG','CA1','DG']
 for g,h in itertools.combinations(keys,2):
  a=u[[tag+'_'+g,tag+'_'+h]].dropna()
  qcs.append(dict(metric=tag,sample1=g,sample2=h,n=len(a),rho=a.corr(method='spearman').iloc[0,1]))
export(qcs,'track_QC',False);export(sums,'summary',False)
d=export(adj,'adjusted_comparisons')
export(raw,'unadjusted_comparisons');export(specific,'specificity')
export(di,'direction');export(other,'sensitivity');export(presence,'distal_presence')
c=export(corr,'correlations')
c['Spearman_BH_q']=multipletests(c.Spearman_p,method='fdr_bh')[1]
c.to_csv(T/'correlations.tsv',sep='\t',na_rep='NA',index=False,float_format='%.8g')
print(d[['metric','A','B','median_A','median_B','beta','CI_low','CI_high','BH_q']].round(4).to_string(index=False))
