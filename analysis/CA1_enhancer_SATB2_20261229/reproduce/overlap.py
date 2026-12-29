from shared import *
import pyBigWig
from scipy.stats import fisher_exact
from statsmodels.stats.multitest import multipletests
from collections import defaultdict
black=read(bl,header=None,usecols=[0,1,2],names=['chrom','start','end'])
chroms=['chr'+str(c) for c in list(range(1,20))+['X','Y']]
def hits(x,y):
 flags=pd.Series(False,index=x.index)
 for ch,z in x.groupby('chrom'):
  b=y[y.chrom==ch]
  flags.loc[z.index]=np.searchsorted(np.sort(b.start),z.end,side='left')>np.searchsorted(np.sort(b.end),z.start,side='right')
 return flags
hashes=['f328b8f9742e266f84f8729feed8249fc967e605e121ec67b0c7aa5bd8bc631e','ebb0e340a7d3886600e53be285ce1bfbaebca638381a14200c70e7ffd2fbec01','1a34be56f5f3f964a2227820d0d8146490156ca652226b68ba719e2fb3d8a119']
assert [sha(f) for f in Peaks+[SAT]]==hashes
bw=pyBigWig.open(str(SAT));c=pyBigWig.open(str(bws[0]))
assert all(bw.chroms(ch)==c.chroms(ch) for ch in chroms)
e['WT_SATB2_native']=[bw.stats(ch,s,t,exact=True)[0] for ch,s,t in e[['chrom','start','end']].itertuples(index=False,name=None)]
bw.close();c.close()
def load(p):
 x=read(p,header=None,usecols=[0,1,2],names=['chrom','start','end'])
 return x[x.chrom.isin(chroms)&~hits(x,black)].copy()
A,C=[load(p) for p in Peaks]
print('intervals',len(A),len(C),hits(A,C).sum(),hits(C,A).sum())
assert len(A)==33519 and len(C)==23500
def merge(x):
 out=[]
 for c,s,r in x.sort_values(['chrom','start']).itertuples(index=False,name=None):
  if len(out) and out[-1][0]==c and s<=out[-1][2]:out[-1][2]=max(out[-1][2],r)
  else:out.append([c,s,r])
 return pd.DataFrame(out,columns=['chrom','start','end'])
def intersection(x,y):
 out=[]
 for ch,xx in x.groupby('chrom'):
  yy=y[y.chrom==ch]
  a=xx[['start','end']].values;b=yy[['start','end']].values;i=0;j=0
  while i<len(a) and j<len(b):
   s=max(a[i,0],b[j,0]);t=min(a[i,1],b[j,1])
   if s<t:out.append([ch,s,t])
   if a[i,1]<b[j,1]:i+=1
   else:j+=1
 return pd.DataFrame(out,columns=['chrom','start','end'])
M=merge(A);N=merge(C);AB=intersection(M,N)
assert hits(AB,A).all() and hits(AB,C).all()
def bp(x,y):
 z=pd.Series(0,index=x.index)
 for ch,a in x.groupby('chrom'):
  y1=y[y.chrom==ch];l=y1.start.values;r=y1.end.values
  def cumulative(v):
   i=np.searchsorted(r,v,side='right')
   if not len(l):return np.zeros(len(v),int)
   return np.r_[0,np.cumsum(r-l)][i]+np.where(i==len(l),0,np.maximum(0,v-l[np.minimum(len(l)-1,i)]))
  z.loc[a.index]=cumulative(a.end.values)-cumulative(a.start.values)
 assert ((z>0)==hits(x,y)).all()
 return z
for nm,b in zip(['A','B','AB'],[M,N,AB]):
 e[nm+'_bp']=bp(e,b)
 e[nm+'_core_bp']=bp(e.assign(start=e.left,end=e.right),b)
assert (e.AB_bp<=e[['A_bp','B_bp']].min(axis=1)).all()
e['pools_above_IgG']=e[['CA1_1','CA1_2','CA1_3']].gt(e.CA1_IgG,axis=0).sum(axis=1)
e['H3_support']=(e.pools_above_IgG>=2)&(e.CA1>e.CA1_IgG)
e['H3_strict']=e.H3_support&((1+e.CA1)>=(2*(1+e.CA1_IgG)))
e['raw_A']=e.A_bp>0;e['raw_B']=e.B_bp>0;e['raw_AB']=e.AB_bp>0
e['H3_A']=e.H3_support&e.raw_A;e['H3_B']=e.H3_support&e.raw_B;e['H3_either']=e.H3_A|e.H3_B
e['H3_AB']=e.H3_support&e.raw_AB
e['H3_AB_nativeCore']=e.H3_support&(e.AB_core_bp>0)
e['H3_AB_50bp']=e.H3_support&(e.AB_bp>=50)
e['strict_AB']=e.H3_strict&e.raw_AB
e['H3_AB_25kb']=e.H3_AB&(e.distance<=25000)
e['AB_same_window']=e.H3_A&e.H3_B
print('window counts',e[['raw_AB','H3_support','H3_AB','H3_AB_nativeCore','strict_AB']].sum())
q=pd.read_pickle('rna.pkl')
w=g[['symbol','set','direction','chrom','start','end','strand','tss','usable','S_log2FC','S_padj','D_log2FC','D_padj','paired_SminusD','paired_padj','d50_CA1','d50_CA1_IgG','promoter_CA1','promoter_CA1_IgG','log_length','log_abundance']].join(q[['ref_TPM','ref_class','WT_UPM','WT_TPM_proxy','WT_proxy_class']])
gr=e.groupby('gene_id')
w['assigned']=gr.size().reindex(w.index,fill_value=0)
cols=['raw_A','raw_B','raw_AB','H3_support','H3_A','H3_B','H3_either','H3_AB','H3_AB_nativeCore','H3_AB_50bp','strict_AB','H3_AB_25kb','AB_same_window']
for k in cols:w[k]=gr[k].sum().reindex(w.index,fill_value=0).astype(int)
w['A_B_separate_allowed']=((w.H3_A>0)&(w.H3_B>0)).astype(int)
w['supported_elements_both']=e[e.H3_AB].groupby('gene_id').element.agg(','.join)
w['label']=w['set']+'_'+w.direction
w.loc[w.set=='Neither','label']='nonDE_'+w.ref_class
subnames=[]
for lab in labels[:3]:
 for d in ['up','down']:subnames.append(lab+'_'+d)
subnames+=['Shared_opposite','nonDE_above5','nonDE_below5','nonDE_unknown']
ss=[]
for group in labels+subnames+['all_DEG','unique_DEG']:
 if group=='all_DEG':x=w[w.set!='Neither']
 elif group=='unique_DEG':x=w[w.set.isin(labels[:2])]
 elif group in labels:x=w[w.set==group]
 else:x=w[w.label==group]
 y=dict(group=group,genes=len(x),eligible=int(x.usable.sum()),assigned=int(x.assigned.gt(0).sum()))
 for t in cols+['A_B_separate_allowed']:y[t]=int((x[t]>0).sum())
 y['H3_AB_elements']=x.H3_AB.sum()
 y['pct_all']=100*y['H3_AB']/len(x) if len(x) else np.nan
 y['pct_supported']=100*y['H3_AB']/y['H3_support'] if y['H3_support'] else np.nan
 ss.append(y)
s=pd.DataFrame(ss)
print(s[['group','genes','assigned','raw_AB','H3_support','H3_A','H3_B','H3_AB','H3_AB_elements','H3_AB_nativeCore','strict_AB']].to_string(index=False))
tab(s,'overlap_counts.tsv')
tab(w,'gene_overlap.tsv',True);tab(w[(w.H3_AB>0)&(w.set!='Neither')],'DEGs_both_peaks_at_H3K27ac.tsv',True)
tab(e,'candidate_windows.tsv.gz');tab(e[e.H3_AB],'both_supported_elements.tsv.gz')
w.to_pickle('gene.pkl');e.to_pickle('elements.pkl')
print('top both',w[(w.H3_AB>0)&(w.set!='Neither')].sort_values('H3_AB',ascending=False).symbol.tolist()[:22])
for gr1,v in e[e.H3_AB].groupby('set'):
 a=v[['chrom','start','end','element','strand']].sort_values(['chrom','start']).copy();a.insert(4,'score',0);a.to_csv(B/(gr1+'_dual_supported.bed'),sep='\t',header=False,index=False)
