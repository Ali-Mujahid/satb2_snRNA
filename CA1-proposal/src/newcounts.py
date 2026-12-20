from remote import *
import pandas as pd, concurrent.futures as cf, hashlib
from pathlib import Path
import scipy.sparse as sp
def wait(k):
 j=json.load(open("data/extra.json"))[k]
 p=Path('data')/k
 while not p.is_file() or p.stat().st_size<j['size']:time.sleep(2)
 assert p.stat().st_size==j['size'] and hashlib.file_digest(open(p,'rb'),'md5').hexdigest()==j['file_hash']
 return p
def meta(n):
 acr=pd.read_csv("data/acr.csv");ids=acr[acr.structure=='CA1']
 a=pd.concat([x[x.parcellation_index.isin(ids.parcellation_index)] for x in pd.read_csv(wait(n+'ccf.csv'),dtype={'cell_label':str},chunksize=140000)]).rename(columns={'x':'AP','y':'DV','z':'ML'})
 b=pd.concat([x[x.subclass=='016 CA1-ProS Glut'] for x in pd.read_csv(wait(n+'meta.csv'),dtype={'cell_label':str},chunksize=100000,low_memory=False)])

 m=b.merge(a,on="cell_label",validate='1:1').merge(ids,on='parcellation_index',validate='m:1')
 assert m.donor_genotype.eq('wt/wt').all()
 m['section']=m.brain_section_label.str.split('.').str[-1].astype(int)
 print(n,m.shape,m.groupby('section').agg(num=('x','size'),x=('x','median'),y=('y','median'),AP=('AP','median'),ap0=('AP','min'),ap1=('AP','max'),dv=('DV','min'),ml=('ML','median')).round(2).to_string(),flush=True)
 m.to_csv('data/'+n+'CA1.csv',index=False)
 return m
def more_z(n):
 m=meta(n)
 if len(m)==0:return
 with h5py.File(wait(n+'.h5ad'),'r') as h:
  genes=h['var/gene_symbol'].asstr()[:]
  assert np.array_equal(genes,pd.read_csv('data/'+n+'genes.csv').gene_symbol)
  match=dict(zip(m.cell_label.str.encode('ascii'),range(len(m))))
  y=np.zeros((len(m),len(genes)),np.int32);seen=np.zeros(len(m))
  X=h['X'];lab=h['obs/cell_label'];cs=h['obs/brain_section_label'];names=cs['categories'].asstr()[:];code=cs['codes'][:]
  for i in range(0,len(lab),X.chunks[0]*2):
   j=i+2*X.chunks[0];k=np.array([match.get(a,-1) for a in lab[i:j]]);ok=k>=0
   if ok.any():
    assert np.array_equal(m.brain_section_label.values[k[ok]],names[code[i:j][ok]])
    xx=X[i:j,:][ok];assert (xx%1==0).all()
    y[k[ok]]=xx;seen[k[ok]]+=1
  assert (seen==1).all()
  np.savez_compressed('data/'+n+'CA1.npz',genes=genes.astype(str),cells=m.cell_label.to_numpy(str),x=y)
def prefetch(ks):
 ks=list(k for k in ks if not (Path('data/blocks')/str(k)).exists())
 print('Fetch',len(ks),'blocks',flush=True)
 with cf.ThreadPoolExecutor(8) as w:
  for i,n in enumerate(w.map(lambda j:len(Bytes().get(j)),ks)):
   if i%50==49: print('got',i+1,flush=True)
def getA():
 v=Bytes();prefetch(range(7380000000//v.block,v.l//v.block+1))
 with h5py.File(v,'r') as h:
  codes=h['obs/brain_section_label/codes'][:];names=h['obs/brain_section_label/categories'].asstr()[:]
  where=np.flatnonzero((codes>=28)&(codes<=46))
  labels=h['obs/cell_label'].asstr()[where[0]:where[-1]+1]
  assert len(where)==len(labels)
  ix=pd.Series(where,index=labels)
  ptr=h['X/indptr'][:];print("ids and pointer array read",flush=True)
  m=meta('a')
  m=m.query('DV<=2.3 & 3.35<=ML<=4.85').copy()
  print(m.groupby('section').AP.agg(['median','size']),flush=True)
  m=m[m.groupby('section').AP.transform('median').between(6.45,8.05)].reset_index(drop=True)
  assert len(m)>400
  g=pd.read_csv('data/agenes.csv')
  assert np.array_equal(h['var/gene_symbol'].asstr()[:],g.gene_symbol)
  ind=ix.loc[m.cell_label].values
  assert np.array_equal(names[codes[ind]],m.brain_section_label)
  print('Rows',len(ind),min(ind),max(ind),flush=True)
  np.savez_compressed('data/aid.npz',ind=ind,ptr=ptr)
  m.to_csv('data/aD.csv',index=False)
if __name__=='__main__':
 import sys
 if sys.argv[1]=='a':getA()
 else:more_z(sys.argv[1])

