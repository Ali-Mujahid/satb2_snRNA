"""CA1 promoter / distal support, mm10, zero-based half-open intervals."""
from pathlib import Path
import numpy as np, pandas as pd, pyBigWig, os, hashlib
from collections import defaultdict
os.chdir(Path(__file__).resolve().parent)
def read(f,**kw): return pd.read_csv(f,sep='\t',**kw)
def sha(f):
 with open(f,'rb') as z:return hashlib.file_digest(z,'sha256').hexdigest()
F=Path('output'); T=F/'tables'; B=F/'BED'; V=F/'figures'
for p in (T,B,V):p.mkdir(exist_ok=True,parents=True)
def tab(d,f): d.to_csv(T/f,sep='\t',index=False,na_rep='NA',float_format='%.10g')
ref=Path(os.environ.get('DISTAL','../CA1_enhancer_SATB2_20261229/output'))
src=ref/'tables'
I=Path('inputs')
for name in ['tables/gene_overlap.tsv','tables/candidate_windows.tsv.gz','tables/input_hashes.tsv','reproduce/CA1_tracks.tsv']:
 assert sha(ref/name)+'  '+name in (ref/'checksums.sha256').read_text()
gene=read(src/'gene_overlap.tsv')
elem=read(src/'candidate_windows.tsv.gz')
meta=read(ref/'reproduce/CA1_tracks.tsv')
expected=read(src/'input_hashes.tsv').set_index('source').SHA256
base=Path('../SATB2_PEAK_DEG_ASSOCIATION_20261130/run_v2/results/sources')
def pick(f):return I/f.name if (I/f.name).is_file() else f
files=[pick(base/('set_'+s+'.bed')) for s in 'AB']
bl=pick(Path.home()/'Downloads/mm10-blacklist.v2.bed.gz')
bw=[pick(Path('../CA1_H3K27ac_20261229/inputs')/x.split('/')[-1]) for x in meta.URL]
bw.append(pick(Path('../SATB2_WT_CUTTAG_LR_TRACKS_20261130/run_v1/results/sources/WT_CA1_SATB2.bw')))
assert list(meta.track)==['CA1_1','CA1_2','CA1_3','CA1_IgG']
assert len(gene)==8843 and gene.gene_id.is_unique and len(elem)==33523 and elem.element.is_unique
assert (gene[~gene.usable].assigned==0).all()
def triples(f):return read(f,header=None,usecols=[0,1,2],names=['chrom','start','end'])
def genome(x):
 d=defaultdict(list)
 for c,s,t in x[['chrom','start','end']].sort_values(['chrom','start','end']).itertuples(index=False,name=None):
  if d[c] and d[c][-1][1]>=s:d[c][-1][1]=max(t,d[c][-1][1])
  else:d[c].append([s,t])
 return {c:np.asarray(z) for c,z in d.items()}
def crop(d,c,x,y):
 z=d.get(c)
 if z is None:return []
 i=np.searchsorted(z[:,1],x,side='right');j=np.searchsorted(z[:,0],y)
 return [(max(s,x),min(t,y)) for s,t in z[i:j]]
def common(d1,d2):
 return {c:np.asarray(v) for c in d1 if (v:=[it for s,t in d1[c] for it in crop(d2,c,s,t)])}
def spans(regs,d):
 return np.array([sum(v-u for u,v in crop(d,c,s,t)) for c,s,t in regs[['chrom','start','end']].itertuples(index=False,name=None)])
def filtered():
 black=genome(triples(bl))
 sets=[]
 for f in files:
  x=triples(f)
  ok=x.chrom.isin(['chr'+str(k) for k in range(1,20)]+['chrX','chrY'])&(spans(x,black)==0)
  sets.append(x[ok])
 assert [len(x) for x in sets]==[33519,23500]
 return sets
def run():
 hashes=[]
 for f in files+[bl]+bw:
  h=sha(f);assert h==expected[f.name]
  hashes.append((f.name,h))
 for f in (src/'gene_overlap.tsv',src/'candidate_windows.tsv.gz'):hashes.append((f.name,sha(f)))
 tab(pd.DataFrame(hashes,columns=['source','sha256']),'input_hashes.tsv')
 A,C=map(genome,filtered());AC=common(A,C)
 # Widen on each side of the canonical transcript boundary, preserving BED6 strand.
 a=gene[gene.usable].copy().reset_index(drop=True)
 a['anchor']=a.tss+(a.strand=='-').astype(int)
 assert np.array_equal(a.anchor,np.where(a.strand=='+',a.start,a.end))
 a['start']=a.anchor-2000;a['end']=a.anchor+2000
 assert not spans(a,genome(triples(bl))).any()
 for k,r in zip(['A','B','AB'],[A,C,AC]):
  a[k+'_bp']=spans(a,r)
  assert np.array_equal(spans(elem,r),elem[k+'_bp'])
 print('Reproduced original enhancer peak overlaps.',len(a))
 ids=['H3_1','H3_2','H3_3','IgG','WT_SATB2']
 handles=[pyBigWig.open(str(f)) for f in bw]
 samples=np.stack([np.array([b.values(c,s,t,numpy=True).reshape(80,50).mean(axis=1,dtype=float)
    for c,s,t in a[['chrom','start','end']].itertuples(index=False,name=None)]) for b in handles],axis=1)
 assert np.isfinite(samples).all()
 a[ids]=samples.mean(axis=2)
 a['H3']=a[ids[:3]].mean(axis=1)
 assert np.allclose(a[['H3','IgG']],a[['promoter_CA1','promoter_CA1_IgG']],atol=1e-4)
 a['pools_above_IgG']=a[ids[:3]].gt(a.IgG,axis=0).sum(axis=1)
 a['supported']=(a.pools_above_IgG>=2)&(a.H3>a.IgG)
 a['strong']=a.supported&((a.H3+1)>=2*(a.IgG+1))
 # Local support within a fixed 500 bp window containing the midpoint of each shared segment.
 seg=[]
 for r in a.itertuples():
  for s,t in crop(AC,r.chrom,r.start,r.end):
   x=int(min(r.end-500,max(r.start,(s+t)//2-250)))
   vals=[b.stats(r.chrom,x,x+500,exact=True)[0] for b in handles]
   ok=np.mean(vals[:3])>vals[3] and sum(y>vals[3] for y in vals[:3])>=2
   seg.append([r.gene_id,r.symbol,r.set,r.direction,r.chrom,s,t,t-s,r.strand,r.anchor,x,x+500,*vals,ok,r.supported])
 for hand in handles:hand.close()
 zz=pd.DataFrame(seg,columns=['gene_id','symbol','set','direction','chrom','shared_start','shared_end','shared_bp','strand','TSS_boundary','local_start','local_end',*ids,'local_support','promoter_support'])
 zz['local_H3']=zz[ids[:3]].mean(axis=1)
 tab(zz[zz.set!='Neither'],'DEG_promoter_segments.tsv')
 a['local']=a.gene_id.isin(zz.loc[zz.local_support,'gene_id'])
 a['longest_AB_bp']=a.gene_id.map(zz.groupby('gene_id').shared_bp.max()).fillna(0).astype(int)
 a['segments']=a.gene_id.map(zz.gene_id.value_counts()).fillna(0).astype(int)
 assert np.array_equal(a.AB_bp,a.gene_id.map(zz.groupby('gene_id').shared_bp.sum()).fillna(0))
 a['dual']=a.supported&(a.AB_bp>0)
 for k in 'AB':a[k+'_support']=a.supported&(a[k+'_bp']>0)
 a['same_region']=a.A_support&a.B_support
 a['strong_dual']=a.strong&(a.AB_bp>0)
 a['local_dual']=a.local&a.dual
 a['long_dual']=a.dual&(a.AB_bp>=50)
 neg=a.strand.eq('-').values
 samples[neg]=samples[neg,:,::-1]
 np.savez_compressed('profiles.npz',id=a.gene_id.to_numpy(str),tracks=np.stack([samples[:,:3].mean(axis=1),samples[:,3],samples[:,4]],axis=1))
 tab(a[['gene_id','symbol','set','direction','chrom','start','end','strand','anchor',*ids,'H3','pools_above_IgG','supported','A_bp','B_bp','AB_bp','segments','longest_AB_bp','A_support','B_support','same_region','dual','strong_dual','local_dual','long_dual']],'promoters.tsv.gz')
 print(pd.crosstab([a.set,a.direction],[a.dual,a.H3_AB>0]))
 print(a[a.dual&(a.H3_AB>0)&(a.set!='Neither')].groupby(['set','direction']).symbol.apply(', '.join).to_string())
 print(a.groupby(['set','direction'])[['supported','A_support','B_support','same_region','dual','local_dual','long_dual','strong_dual']].sum().to_string())
if __name__=='__main__':run()
