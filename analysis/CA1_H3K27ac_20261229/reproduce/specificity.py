"""Sensitivity to promoter signal, IgG and nearby genomic background."""
from pathlib import Path
import numpy as np,pandas as pd,os,statsmodels.api as sm,pyBigWig,gzip
from scipy.stats import wilcoxon
from statsmodels.stats.multitest import multipletests
os.chdir(Path(__file__).resolve().parent)
T=Path('results/tables')
u=pd.read_pickle('u.pkl')
e=pd.read_pickle('elements.pkl').set_index('element')
e=e[e.distance<=50000].copy()
def overlap(x,y):
 out=pd.Series(False,index=x.index)
 for ch,v in x.groupby('chrom'):
  b=y[y.chrom==ch]
  out.loc[v.index]=(np.searchsorted(np.sort(b.end),v.start,side='right')<np.searchsorted(np.sort(b.start),v.end,side='left'))
 return out
def source(name):
 p=Path('inputs')/name
 return p if p.exists() else Path(os.environ.get("LISTS",Path.home()/"Downloads"))/name
ts=[]
for ln in gzip.open(source('mm10.knownGene.gtf.gz'),'rt'):
 if '\ttranscript\t' in ln:
  c,_,_,s,h,_,st=ln.split('\t')[:7]
  t=int(s)-1 if st=='+' else int(h)-1
  ts.append([c,t-2000,t+2000])
mask=pd.concat([pd.DataFrame(ts,columns=['chrom','start','end'])]+[pd.read_csv(f,sep='\t',names=['chrom','start','end'],header=None,usecols=[0,1,2]) for f in [source('mm10-blacklist.v2.bed.gz'),'inputs/mm10-cCREs.bed']])
for d in [-1500,1500]:
 e=e[~overlap(e.assign(start=e.start+d,end=e.end+d),mask)]
e=e.sort_values(['chrom','start'])
print('symmetric masked controls',len(e))
p=pd.read_pickle('distal.pkl')
z=e[['gene_id','symbol','set','chrom','start','end']].copy()
z['center']=p.CA1
for k,f in enumerate(sorted(Path('inputs').glob('GSM876551[123]_*.bw'))):
 b=pyBigWig.open(str(f))
 z['bg'+str(k)]=[(b.stats(c,l-1500,r-1500,type='mean',exact=True)[0]+b.stats(c,l+1500,r+1500,type='mean',exact=True)[0])/2 for c,l,r in e[['chrom','start','end']].itertuples(index=False,name=None)]
 b.close()
z['flank']=z[['bg0','bg1','bg2']].mean(axis=1)
z.to_csv(T/'distal_flanks.tsv.gz',sep='\t',float_format='%.8g')
v=z.groupby('gene_id')[['center','flank']].mean()
u=u.join(v);u['center_minus_flanks_log']=np.log2((u.center+1)/(u.flank+1))
u['dELS']=np.log2(u.d50_CA1+1)
u['prom']=np.log2(u.promoter_CA1+1)
u['IgG']=np.log2(u.d50_CA1_IgG+1)
u['n']=np.log2(u.n50+1);u['dist']=np.log2(u.d50_distance+1)
base=['log_abundance','log_length','n','dist']
rows=[]
for outcome,ctrl in [('dELS',base+['prom']),('dELS',base+['prom','IgG']),('center_minus_flanks_log',base)]:
 for gr in ['Superficial_only','Deep_only','Shared']:
  for question in ['vs_Neither','down_vs_up']:
   data=u[u.set.isin([gr,'Neither'])] if question=='vs_Neither' else u[(u.set==gr)&u.direction.isin(['up','down'])]
   data=data.dropna(subset=[outcome]+ctrl)
   test=data.set==gr if question=='vs_Neither' else data.direction=='down'
   block=data.chrom+'_'+(data.tss//1000000).astype(int).astype(str)
   mod=sm.OLS(data[outcome],sm.add_constant(data[ctrl].assign(group=test.astype(float)))).fit(cov_type='cluster',cov_kwds={'groups':block},use_t=True)
   rows.append([gr,question,outcome,','.join(ctrl),test.sum(),(~test).sum(),mod.params['group'],*mod.conf_int().loc['group'],mod.pvalues['group']])
d=pd.DataFrame(rows,columns=['set','contrast','measure','adjustment','n_A','n_B','beta','lower','upper','p'])
d['BH_q']=multipletests(d.p,method='fdr_bh')[1]
d.to_csv(T/'distal_sensitivity.tsv',sep='\t',float_format='%.8g',index=False)
print(d.drop(columns=['adjustment','lower','upper','p']).round(4).to_string(index=False))
u[['symbol','set','center','flank','center_minus_flanks_log']].dropna().to_csv(T/'gene_flanks.tsv',sep='\t',float_format='%.8g')
print(u.dropna(subset=['center']).groupby('set')[['center','flank','center_minus_flanks_log']].median())
