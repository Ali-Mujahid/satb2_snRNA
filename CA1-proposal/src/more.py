from pathlib import Path
import json,subprocess as sp,concurrent.futures as cf,hashlib
import pandas as pd
d=json.load(open('data/manifest.json'))['file_listing']
jobs={}
for prefix,n in [('a','MERFISH-C57BL6J-638850'),('z3','Zhuang-ABCA-3'),('z4','Zhuang-ABCA-4')]:
 jobs[prefix+'genes.csv']=d[n]['metadata']['gene']['files']['csv']
 jobs[prefix+'ccf.csv']=d[n+'-CCF']['metadata']['ccf_coordinates']['files']['csv']
 jobs[prefix+'meta.csv']=d[n]['metadata']['cell_metadata_with_cluster_annotation']['files']['csv']
 jobs[prefix+'.h5ad']=next(iter(d[n]['expression_matrices'].values()))['raw']['files']['h5ad']
Path('data/extra.json').write_text(json.dumps(jobs,indent=2))
def fetch(k):
 p=Path('data')/k;j=jobs[k]
 if not p.exists() or p.stat().st_size!=j['size']:
  sp.run(['curl','-fsSL','--retry','4','-C','-','--connect-timeout','20',j['url'],'-o',str(p)],check=True)
 with open(p,'rb') as r:md=hashlib.file_digest(r,'md5').hexdigest()
 print(k,md,md==j['file_hash'],flush=True);assert md==j['file_hash']
if __name__=="__main__":
 with cf.ThreadPoolExecutor(5) as pool:
  list(pool.map(fetch,[k for k in jobs if 'genes' in k]))
  for k in ['a','z3','z4']:
   g=pd.read_csv('data/'+k+'genes.csv')
   print(k,len(g),set(g.gene_symbol)&set('St18 Satb2 Ndst4 Col11a1 Calb1 Sox5 Ptn Grid2 Trib2 Lrmp Peg10'.split()),flush=True)
  list(pool.map(fetch,[k for k in jobs if k!='a.h5ad' and 'genes' not in k]))

