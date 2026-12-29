from pathlib import Path
import pandas as pd,numpy as np,sys,os,gzip,hashlib
W=Path(__file__).resolve().parent
os.chdir(W)
F=Path('output');T=F/'tables';D=F/'deepTools';V=F/'figures';B=F/'BED';I=Path('inputs')
for p in [T,D,V,B]:p.mkdir(exist_ok=True,parents=True)
R=Path(os.environ.get('REFERENCE','../CA1_H3K27ac_20261229'))
DT=R/'results/tables'
def read(p,**kwargs):return pd.read_csv(p,sep='\t',**kwargs)
def tab(d,f,idx=False):d.to_csv(T/f,sep='\t',index=idx,na_rep='NA',float_format='%.10g')
def getraw(file,path):
 return I/file if (I/file).is_file() else Path(path)
P=Path('../SATB2_PEAK_DEG_ASSOCIATION_20261130/run_v2/results/sources')
Peaks=[getraw('set_'+s+'.bed',P/('set_'+s+'.bed')) for s in ['A','B']]
SAT=getraw('WT_CA1_SATB2.bw','../SATB2_WT_CUTTAG_LR_TRACKS_20261130/run_v1/results/sources/WT_CA1_SATB2.bw')
cts=getraw('counts_24.tsv','../SATB2_CA1_spatial_20261219/outputs/counts_24.tsv')
gtf=getraw('mm10.knownGene.gtf.gz',Path.home()/'Downloads/mm10.knownGene.gtf.gz')
bl=getraw('mm10-blacklist.v2.bed.gz',Path.home()/'Downloads/mm10-blacklist.v2.bed.gz')
def sha(f):
 with open(f,'rb') as z:return hashlib.file_digest(z,'sha256').hexdigest()
labels=['Superficial_only','Deep_only','Shared','Neither']
names=['Superficial only','Deep only','Shared','Non-DE']
g=read(DT/'gene_membership.tsv',index_col='gene_id')
u=read(DT/'gene_signals.tsv.gz',index_col='gene_id')
g=g.join(u[['promoter_CA1','promoter_CA1_IgG','d50_CA1','d50_CA1_IgG','n50','d50_distance','log_length','log_abundance']])
e=read(DT/'distal_loci.tsv.gz')
e=e[(e.distance<=50000)].copy()
e=e[[x for x in e.columns if not x.startswith('DG')]].reset_index(drop=True)
assert len(g)==8843 and len(e)==33523
assert e.element.is_unique and g.index.is_unique
assert np.allclose(e.groupby('gene_id').CA1.mean().sort_index(),g.d50_CA1.dropna().sort_index())
e['direction']=e.gene_id.map(g.direction)
meta=read(DT/'tracks.tsv')
meta=meta[meta.track.str.startswith('CA1')]
bws=[R/'inputs'/x.split('/')[-1] for x in meta.URL]+[SAT]
assert list(meta.track)==['CA1_1','CA1_2','CA1_3','CA1_IgG']
