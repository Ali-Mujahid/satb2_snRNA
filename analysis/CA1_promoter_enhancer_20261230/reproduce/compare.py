from regions import *
import statsmodels.api as sm
from statsmodels.stats.multitest import multipletests
from scipy.stats import fisher_exact
a=read(T/'promoters.tsv.gz')
p=a.drop(columns=['symbol','set','direction','chrom','strand']).set_index('gene_id').add_prefix('P_')
w=gene.set_index('gene_id').join(p).reset_index()
w=w.rename(columns={'H3_AB':'E_dual_windows','H3_support':'E_H3_windows','assigned':'E_assigned','supported_elements_both':'E_elements','H3_A':'E_A_windows','H3_B':'E_B_windows'})
w['DEG']=w.set!='Neither'
w['promoter']=w.P_dual.eq(True)
w['enhancer']=w.E_dual_windows>0
w['EH3']=w.E_H3_windows>0
w['PH3']=w.P_supported.eq(True)
w['both_H3']=w.EH3&w.PH3
w['both']=w.enhancer&w.promoter
w['neighbourhood']=np.select([~w.usable,w.both,w.promoter,w.enhancer],['Excluded','Both','Promoter_only','Enhancer_only'],'No_joint_hit')
w['distal_status']=np.select([~w.usable,w.enhancer,w.EH3,w.E_assigned>0],['Excluded','Joint_hit','Supported_no_joint_hit','Below_H3_filter'],'Unassigned')
w['promoter_status']=np.select([~w.usable,w.promoter,w.PH3],['Excluded','Joint_hit','Supported_no_joint_hit'],'Below_H3_filter')
w['block']=w.chrom+'_'+(w.tss//1000000).astype(str)
w['log_sites']=np.log2(1+w.E_H3_windows)
w['distance']=w.gene_id.map(elem.groupby('gene_id').distance.mean())
w['log_dist']=np.log2(1+w.distance)
w['log_ac']=np.log2(1+w.P_H3)
w['log_igg']=np.log2(1+w.P_IgG)
w['log_distal_ac']=np.log2(1+w.d50_CA1)
w['log_distal_igg']=np.log2(1+w.d50_CA1_IgG)
w['order']=w.set.map({'Superficial_only':0,'Deep_only':1,'Shared':2,'Neither':3})*10+w.direction.map({'up':0,'down':1,'opposite':2,'nonDE':3})
w=w.sort_values(['order','symbol','gene_id'])
assert w.loc[~w.usable,'P_dual'].isna().all()
core=['gene_id','symbol','set','direction','neighbourhood','promoter_status','distal_status','S_log2FC','S_padj','D_log2FC','D_padj','paired_padj','chrom','strand','tss','P_start','P_end','P_H3','P_IgG','P_pools_above_IgG','P_A_support','P_B_support','P_A_bp','P_B_bp','P_AB_bp','P_dual','P_local_dual','P_WT_SATB2','E_assigned','E_H3_windows','E_A_windows','E_B_windows','E_dual_windows','E_elements','d50_CA1','d50_CA1_IgG']
for col in ['P_start','P_end','P_A_bp','P_B_bp','P_AB_bp','P_pools_above_IgG']:w[col]=w[col].astype('Int64')
tab(w[core],'All_genes.tsv.gz')
tab(w.loc[w.DEG,core],'All_DEGs.tsv')
for cat in ['Promoter_only','Enhancer_only','Both','No_joint_hit','Excluded']:
 tab(w.loc[w.DEG&(w.neighbourhood==cat),core],cat+'.tsv')
for lab,mask in [('DEG_promoter',w.promoter),('Both_promoter',w.both),('Eligible_promoters',w.usable)]:
 bed=w.loc[mask & (w.DEG if lab!='Eligible_promoters' else True),['chrom','P_start','P_end','gene_id','strand']].copy().sort_values(['chrom','P_start'])
 bed.insert(4,'score',0);bed.to_csv(B/(lab+'.bed'),sep='\t',header=False,index=False)
eh=elem[elem.H3_AB & (elem.set!='Neither')].copy()
eh.insert(0,'neighbourhood',eh.gene_id.map(w.set_index('gene_id').neighbourhood))
tab(eh,'All_DEG_enhancers_with_support.tsv')
for label,et in [('Both_distal',eh[eh.neighbourhood=='Both']),('Enhancer_only_distal',eh[eh.neighbourhood=='Enhancer_only'])]:
 bed=et[['chrom','start','end','element','strand']].copy().sort_values(['chrom','start']);bed.insert(4,'score',0)
 bed.to_csv(B/(label+'.bed'),sep='\t',header=False,index=False)
def groups(x):
 for lab in ['Superficial_only','Deep_only','Shared','Layer_only_pooled','All_DEGs','Non_DE']:
  sel=x.DEG if lab=='All_DEGs' else (~x.DEG if lab=='Non_DE' else (x.set.isin(['Superficial_only','Deep_only']) if lab=='Layer_only_pooled' else x.set.eq(lab)))
  t=x[sel]
  for d in ['up','down','opposite','all']:
   v=t[t.direction==d] if d!='all' else t
   if len(v):yield lab,d,v
def summarise(df,mode):
 rows=[]
 for lab,d,u in groups(df):
  t=u[u.usable].copy()
  if mode=='assigned':t=t[t.E_assigned>0]
  if mode=='both_H3':t=t[t.both_H3]
  P=t.promoter;E=t.enhancer;po=P&~E
  k=dict(RNA_set=lab,direction=d,input_genes=len(u),included=len(t),P_only=po.sum(),E_only=(E&~P).sum(),both=(P&E).sum(),
     either=(P|E).sum(),no_joint_hit=(~P&~E).sum(),P_total=P.sum(),E_total=E.sum(),P_H3=t.PH3.sum(),E_H3=t.EH3.sum(),both_H3=t.both_H3.sum(),
     P_only_no_element=(po&t.E_assigned.eq(0)).sum(),P_only_below_H3=(po&t.E_assigned.gt(0)&~t.EH3).sum(),P_only_assessable=(po&t.EH3).sum(),
     E_only_below_promoter_H3=(~P&E&~t.PH3).sum(),E_only_assessable=(~P&E&t.PH3).sum(),
     P_A=t.P_A_support.sum(),P_B=t.P_B_support.sum(),P_A_and_B_anywhere=t.P_same_region.sum(),P_AB_before_H3=t.P_AB_bp.gt(0).sum(),P_AB_local500=t.P_local_dual.sum(),P_AB_50bp=t.P_long_dual.sum(),P_AB_strong=t.P_strong_dual.sum(),
     E_A=t.E_A_windows.gt(0).sum(),E_B=t.E_B_windows.gt(0).sum(),both_local_P=(t.P_local_dual.eq(True)&E).sum(),both_strict=(t.P_strong_dual.eq(True)&t.strict_AB.gt(0)).sum(),
     both_native_dELS=(P&t.H3_AB_nativeCore.gt(0)).sum(),both_50bp=(t.P_long_dual.eq(True)&t.H3_AB_50bp.gt(0)).sum())
  assert k['P_only']+k['E_only']+k['both']+k['no_joint_hit']==len(t)
  for col in ['P_only','E_only','both','P_total','E_total','either','no_joint_hit']:
   k['percent_'+col]=k[col]*100/len(t) if len(t) else np.nan
  rows.append({j:(int(v) if isinstance(v,(bool,np.bool_)) else v) for j,v in k.items()})
 return pd.DataFrame(rows)
for m in ['eligible','assigned','both_H3']:
 z=summarise(w,m);tab(z,'Counts_'+m+'.tsv')
 if m=='eligible':print(z.iloc[:,0:11].to_string(index=False))
# Logistic models, using separate reference groups for each promoter, distal, and dual-site question.
rows=[]
for outcome,sel,covs in [
 ('promoter',w.PH3,[]),('enhancer',w.EH3,['log_sites','log_dist']),('both',w.both_H3,['log_sites','log_dist'])]:
 x=w[sel & w.usable].copy()
 tests=[('DEGs_vs_nonDE',x,x.DEG)]
 for layer in ['Superficial_only','Deep_only','Shared']:
  q=x[x.set.eq(layer)|~x.DEG]
  tests.append((layer+'_vs_nonDE',q,q.DEG))
 for layer in ['All_DEGs','Superficial_only','Deep_only','Shared']:
  q=x[(x.DEG if layer=='All_DEGs' else x.set.eq(layer)) & x.direction.isin(['up','down'])]
  tests.append((layer+'_down_vs_up',q,q.direction.eq('down')))
 for lab,z,test in tests:
  y=z[outcome].astype(int)
  n1=int(test.sum());n0=len(z)-n1;h1=int(y[test].sum());h0=int(y[~test].sum())
  f=fisher_exact([[h1,n1-h1],[h0,n0-h0]])
  for mode in ['primary','ac_adjusted']:
   cols=['log_length','log_abundance']+covs
   if mode=='ac_adjusted':
    if outcome!='enhancer':cols+=['log_ac','log_igg']
    if outcome!='promoter':cols+=['log_distal_ac','log_distal_igg']
   res=[np.nan]*4
   if min(h1,h0,n1-h1,n0-h0)>=5 and h1+h0>=5*(len(cols)+1):
    X=sm.add_constant(z[cols].assign(test=test.astype(float)))
    assert np.isfinite(X).all().all()
    fit=sm.GLM(y,X,family=sm.families.Binomial()).fit(cov_type='cluster',cov_kwds={'groups':z.block},use_t=True)
    assert fit.converged
    res=[*np.exp([fit.params.test,*fit.conf_int().loc['test']]),fit.pvalues.test]
   rows.append([outcome,lab,mode,n1,h1,n0,h0,f.statistic,f.pvalue,','.join(cols),*res])
d=pd.DataFrame(rows,columns=['metric','contrast','model','n1','hits1','n0','hits0','Fisher_OR','Fisher_p','covariates','OR','low','high','p'])
for mode in ['primary','ac_adjusted']:
 sel=d.model==mode
 d.loc[sel,'q']=multipletests(d.loc[sel,'p'].fillna(1),method='fdr_bh')[1]
 d.loc[sel,'Fisher_q']=multipletests(d.loc[sel,'Fisher_p'],method='fdr_bh')[1]
d.loc[d.p.isna(),'q']=np.nan
tab(d,'Association_tests.tsv')
print(d[d.contrast.eq('DEGs_vs_nonDE')][['metric','model','OR','low','high','p','q']].to_string(index=False))
print('Both',len(eh[eh.neighbourhood=='Both']),'windows.')
