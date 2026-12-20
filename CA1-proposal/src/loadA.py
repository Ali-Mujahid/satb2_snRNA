from newcounts import *
import struct
# Only request HDF5 chunks covering selected CSR entries. h5py performs the actual reads.
v=Bytes()
m=pd.read_csv('data/aD.csv',dtype={'cell_label':str})
ii=np.load('data/aid.npz');ind,ptr=ii['ind'],ii['ptr']
items=set()
for k in ind:items.update(range(ptr[k]//37444,(ptr[k+1]-1)//37444+1))
def address(b):return b//v.block
def walk(roots):
 children=[]
 while roots:
  prefetch(set(address(p+j) for p in roots for j in [0,2095]))
  nxt=[]
  for p in roots:
   v.seek(p);s=v.read(2096);assert s[:5]==b'TREE\x01'
   level,num=struct.unpack_from('<BH',s,5)
   for i in range(num):
    n,_,a,offset,b=struct.unpack_from('<IIQQQ',s,24+i*32);assert offset==0
    j=a//37444
    if level:
     end=struct.unpack_from('<Q',s,24+(i+1)*32+8)[0]//37444
     if any(j<=u<(end if end>j else 10**8) for u in items):nxt.append(b)
    elif j in items:children.append((b,n))
  roots=nxt
 return children
c=walk([6848,v.block*2340+1147632]);print(len(items),len(c))
assert len(c)==2*len(items)
prefetch(sorted(set(address(a+k) for a,n in c for k in (0,n-1))))
genes=pd.read_csv('data/agenes.csv').gene_symbol.to_numpy(str)
with h5py.File(v,'r') as h:
 assert np.array_equal(h['var/gene_symbol'].asstr()[:],genes)
 y=np.zeros((len(m),len(genes)),np.int32)
 for j in np.argsort(ind):
  k=ind[j];r=slice(ptr[k],ptr[k+1]);xx=h['X/data'][r];assert (xx%1==0).all()
  y[j,h['X/indices'][r]]=xx
 assert np.array_equal(y.astype(bool).sum(1),np.diff(ptr)[ind])
 print(y.shape,y.sum(),np.quantile(y.sum(1),[0,.5,1]),flush=True)
 np.savez_compressed('data/aD.npz',genes=genes,cells=m.cell_label.to_numpy(str),x=y)

