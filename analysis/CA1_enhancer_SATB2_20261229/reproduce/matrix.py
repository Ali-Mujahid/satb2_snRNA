from shared import *
import subprocess as sp,json
def dt(exe):
 tool=R/'runtime/bin'/exe
 return [sys.executable,str(tool)] if tool.exists() else [exe]
def run(cmd):
 print(' '.join(cmd),flush=True);sp.run(cmd,check=True)
beds=[]
for lab in labels:
 x=e[e.set==lab].sort_values(['chrom','start'])[['chrom','start','end','element','strand']].copy()
 x.insert(4,'score',0)
 bed=B/(lab+'_500bp.bed');x.to_csv(bed,sep='\t',header=False,index=False);beds.append(str(bed))
out=Path('all.matrix.gz')
if not out.is_file():
 run(dt('computeMatrix')+['reference-point','--referencePoint','center','-R']+beds+['-S']+list(map(str,bws))+['--samplesLabel','CA1_1','CA1_2','CA1_3','CA1_IgG','WT_SATB2','-b','2000','-a','2000','--binSize','50','--sortRegions','keep','-p','4','-o',str(out)])
with gzip.open(out,'rt') as f:
 h=json.loads(next(f)[1:]);m=[l.split('\t') for l in f]
md=e.set_index('element').loc[[l[3] for l in m]]
a=np.array([l[6:] for l in m],dtype='float32').reshape(len(m),5,80)
assert np.isfinite(a).all() and len(a)==len(e)
diff=np.max(abs(a[:,:4,35:45].mean(axis=-1)-md[['CA1_1','CA1_2','CA1_3','CA1_IgG']].values))
print('Matrix, centre discrepancy',a.shape,diff,flush=True)
assert diff<.001
v=a[:,[0,3,4],:].copy();v[:,0,:]=a[:,:3].mean(axis=1)
np.save('coverage.npy',v);md.index.to_series().to_csv('order.txt',index=False,header=False)
# Preserve centre counts, exclude surrounding bins intersecting any mm10 blacklist segment.
black=read(bl,header=None,usecols=[0,1,2],names=['chrom','start','end'])
for j,row in enumerate(md.itertuples()):
 if not row.blacklist_2k:continue
 st=row.mid-2000+np.arange(80)*50
 x=black[black.chrom==row.chrom]
 bad=np.searchsorted(np.sort(x.start),st+50)>np.searchsorted(np.sort(x.end),st,side='right')
 if row.strand=='-':bad=bad[::-1]
 v[j,:,bad]=np.nan
assert np.isfinite(v[:,:,35:45]).all()
np.save('masked.npy',v)
print('complete')
