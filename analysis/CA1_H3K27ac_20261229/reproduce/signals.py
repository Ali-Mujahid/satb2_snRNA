from pathlib import Path
import pandas as pd,numpy as np,os,pyBigWig,time,hashlib
os.chdir(Path(__file__).resolve().parent)
T=Path('results/tables')
u=pd.read_pickle('genes.pkl').set_index('gene_id')
u=u[u.usable].copy()
e=pd.read_pickle('elements.pkl').set_index('element')
def windows(u):
 l=u[['chrom','start','end']].copy()
 center=(u.tss+(u.strand=='-').astype(int))
 return [l.assign(start=center-2000,end=center+2000),l.loc[~u.blacklist_body3k].copy(),e[['chrom','start','end']].copy()]
W=windows(u)
urls=Path('inputs/source_urls.txt').read_text().splitlines()
tracks=['CA1_1','CA1_2','CA1_3','DG_1','DG_2','DG_3','DG_4','CA1_IgG','DG_IgG']
assert [int(i.split('/')[-1][3:10]) for i in urls]==[8765511,8765512,8765513,8765519,8765520,8765521,8765522,8765526,8765527]
meta=[]
for name,url in zip(tracks,urls):
 path=Path('inputs')/url.split('/')[-1]
 for _ in range(330):
  if path.exists() and path.stat().st_size>10000:
   with path.open('rb') as f:
    f.seek(-4,2)
    if f.read().hex()=='26fc8f88':break
  time.sleep(3)
 else: raise ValueError(f'BigWig incomplete, {name}')
 b=pyBigWig.open(str(path))
 info=b.header()
 assert sum(b.chroms().values())==info['nBasesCovered']
 with path.open('rb') as f:sha=hashlib.file_digest(f,'sha256').hexdigest()
 print('reading',name,info['nBasesCovered'],flush=True)
 meta.append([name,path.name[:10],path.stat().st_size,sha,info['nBasesCovered'],info['sumData']/info['nBasesCovered'],url])
 for df,tag in zip(W,['promoter','body','distal']):
  cache=Path(name+'_'+tag+'.pkl')
  if cache.exists():
   prev=pd.read_pickle(cache)
   assert prev[['chrom','start','end']].equals(df[['chrom','start','end']])
   df[name]=prev[name];continue
  mat=df[['chrom','start','end']].sort_values(['chrom','start'])
  sig=[b.stats(c,int(s),int(r),type='mean',exact=True)[0] for c,s,r in mat.itertuples(index=False,name=None)]
  mat[name]=sig
  assert np.isfinite(sig).all()
  for c,s,r,v in mat.iloc[::1000].itertuples(index=False,name=None):
   assert np.isclose(b.values(c,s,r,numpy=True).mean(dtype='float64'),v,rtol=1e-5,atol=1e-5)
  mat.to_pickle(cache);df[name]=mat[name]
 b.close()
pd.DataFrame(meta,columns=['track','GEO','bytes','sha256','bases_covered','genome_mean_RPKM','URL']).to_csv(T/'tracks.tsv',sep='\t',index=False)
for df,tag in zip(W,['promoter','body','distal']):
 df['CA1']=df[tracks[:3]].mean(axis=1)
 df['DG']=df[tracks[3:7]].mean(axis=1)
 print(tag,'quantiles',df.CA1.quantile([.05,.5,.95]).tolist(),flush=True)
 df.to_pickle(tag+'.pkl')
 if tag=='distal':
  e=e.join(df[tracks+['CA1','DG']]);e.to_csv(T/'distal_loci.tsv.gz',sep='\t',float_format='%.8g')
 else:
  u=u.join(df[tracks+['CA1','DG']].add_prefix(tag+'_'))
for radius in [25,50,100]:
 ge=e[e.distance<=radius*1000].groupby('gene_id')
 u['n'+str(radius)]=ge.size().reindex(u.index,fill_value=0)
 u=u.join(ge[tracks+['CA1','DG','distance']].mean().add_prefix('d'+str(radius)+'_'))
u=u.join(e[(e.distance<=50000)&e.nearest].set_index('gene_id')[['CA1','DG','distance','CA1_IgG','DG_IgG']].add_prefix('nearest_'))
u['log_abundance']=np.log2(1+u[['S_baseMean','D_baseMean']].mean(axis=1))
u['log_length']=np.log2(u.length)
for tag in ['d50','promoter','body']:
 u[tag+'_rank_delta']=100*(u[tag+'_CA1'].rank(pct=True)-u[tag+'_DG'].rank(pct=True))
 u[tag+'_logratio']=np.log2((1+u[tag+'_CA1'])/(1+u[tag+'_CA1_IgG']))
u.to_csv(T/'gene_signals.tsv.gz',sep='\t',na_rep='NA',float_format='%.10g');u.to_pickle('u.pkl')
print(u.groupby('set')[['promoter_CA1','body_CA1','d50_CA1','d50_DG','d50_CA1_IgG','n50']].median().to_string())
