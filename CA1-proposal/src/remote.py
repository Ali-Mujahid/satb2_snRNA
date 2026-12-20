from pathlib import Path
import io,h5py,numpy as np,requests,json,os,time
from requests.adapters import HTTPAdapter
from urllib3.util.retry import Retry
class Bytes(io.RawIOBase):
 def __init__(self):
  self.j=json.load(open('data/extra.json'))['a.h5ad'];self.l=self.j['size'];self.s=requests.Session();self.s.mount('https://', HTTPAdapter(max_retries=Retry(total=4,backoff_factor=.25,status_forcelist=[429,500,502,503,504])));self.i=0;self.block=2**21;self.blocks={};self.folder=Path('data/blocks');self.folder.mkdir(exist_ok=True)
 def tell(self):return self.i
 def seek(self,offset,whence=0):self.i=[0,self.i,self.l][whence]+offset;return self.i
 def get(self,k):
  start=k*self.block;end=min(start+self.block,self.l)-1;f=self.folder/str(k)
  if not f.exists():
   r=self.s.get(self.j['url'],headers={'Range':f'bytes={start}-{end}'},timeout=50,stream=True)
   assert r.status_code==206 and r.headers['Content-Range']==f'bytes {start}-{end}/{self.l}',(r.status_code,r.headers)
   b=r.content
   assert len(b)==end-start+1
   f.write_bytes(b)
  return f.read_bytes()
 def readinto(self,b):
  i=self.i;end=min(self.l,i+len(b));p=i
  while p<end:
   k=p//self.block;z=p%self.block;n=min(end-p,self.block-z)
   if k not in self.blocks:
    if len(self.blocks)>24:self.blocks.pop(next(iter(self.blocks)))
    self.blocks[k]=self.get(k)
   b[p-i:p-i+n]=self.blocks[k][z:z+n];p+=n
  self.i=p;return p-i
if __name__=="__main__":
 with h5py.File(Bytes(),'r') as h:
  for k in ['X','obs/cell_label','var','obs','obs/brain_section_label']:
   v=h[k]
   print(k,v, list(v)[:20] if isinstance(v,h5py.Group) else [v.chunks,v.id.get_offset(),v.compression],flush=True)
  print(h['obs/cell_label'][:2])

