import subprocess as sp, json, concurrent.futures as cf, hashlib, os
from pathlib import Path
os.chdir("data")
x=json.load(open("manifest.json"))["file_listing"]
jobs={}
for i in [2,1]:
 n=f'Zhuang-ABCA-{i}'
 jobs[f'z{i}ccf.csv']=x[n+'-CCF']['metadata']['ccf_coordinates']['files']['csv']
 jobs[f'z{i}meta.csv']=x[n]['metadata']['cell_metadata_with_cluster_annotation']['files']['csv']
 jobs[f'z{i}.h5ad']=x[n]['expression_matrices'][n]['raw']['files']['h5ad']
 jobs[f'z{i}genes.csv']=x[n]['metadata']['gene']['files']['csv']
def fetch(pair):
 k,j=pair
 p=Path(k)
 if not p.exists() or p.stat().st_size!=j['size']:
  sp.run(['curl','-fLsS','-C','-','--retry','3','--connect-timeout','20',j['url'],'-o',k],check=True)
 assert p.stat().st_size==j['size']
 with open(p,'rb') as r:md=hashlib.file_digest(r,'md5').hexdigest()
 print(k,md,j['file_hash'],flush=True)
 assert md==j['file_hash']
json.dump(jobs,open('used_manifest.json','w'),indent=2)
with cf.ThreadPoolExecutor(5) as pool:list(pool.map(fetch,jobs.items()))
