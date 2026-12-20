from pathlib import Path
import numpy as np,pandas as pd,h5py,json,time,sys
m=json.load(open("data/used_manifest.json"))
A=pd.read_csv("data/acr.csv");ids=A.query('structure=="CA1"')
for i in [2,1]:
 stem=f"data/z{i}"
 a=pd.concat([q[q.parcellation_index.isin(ids.parcellation_index)] for q in pd.read_csv(stem+"ccf.csv",chunksize=180000)]).rename(columns={'x':'AP','y':'DV','z':'ML'})
 b=pd.concat([q[q.subclass=='016 CA1-ProS Glut'] for q in pd.read_csv(stem+"meta.csv",chunksize=110000,low_memory=False)])
 df=b.merge(a,validate="1:1").merge(ids,validate='m:1')
 assert df.donor_genotype.eq('wt/wt').all()
 df=df.loc[:,[k for k in df.columns if not k.endswith("color")]].copy()
 print(i,df.groupby("brain_section_label").agg(AP=("AP","median"),n=("AP","size"),DV=("DV","min"),r=("high_quality_transfer","mean")).round(3),flush=True)
 df.to_csv(stem+'CA1.csv',index=False)
 p=Path(stem+'.h5ad')
 while p.stat().st_size!=m[p.name]['size']: time.sleep(2)
 with h5py.File(p,'r',rdcc_nbytes=64*1024*1024) as z:
  X=z["X"];v=z['var/gene_symbol'].asstr()[:];arr=z["obs/cell_label"]; print(X.shape,X.chunks,flush=True)
  match=dict(zip(df.cell_label.str.encode('ascii'),range(len(df))))
  counts=np.zeros((len(df),len(v)),np.float32);found=np.zeros(len(df),int)
  sections=z['obs/brain_section_label']; cats=sections['categories'].asstr()[:]; codes=sections['codes'][:]
  step=X.chunks[0]*2
  for start in range(0,len(arr),step):
   end=min(len(arr),start+step)
   idx=np.array([match.get(a,-1) for a in arr[start:end]])
   ok=idx>=0
   if not ok.any():continue
   assert np.all(cats[codes[start:end][ok]]==df.brain_section_label.values[idx[ok]])
   counts[idx[ok],:]=X[start:end,:][ok];found[idx[ok]]+=1
  assert np.all(found==1) and np.all(counts>=0)
  print(i,counts.shape,counts.sum(),np.quantile(counts.sum(1),[0,.01,.5,.99,1]),(counts%1!=0).sum(),flush=True)
  np.savez_compressed(stem+'CA1.npz',genes=np.array(v,str),cells=np.array(df.cell_label,str),x=counts)
