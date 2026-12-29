from pathlib import Path
import pandas as pd,numpy as np,os,glob,gzip,json,sys,importlib.metadata as md
from xml.etree import ElementTree as ET
os.chdir(Path(__file__).resolve().parent)
P=Path('results');T=P/'tables';B=P/'BED6'
def read(name):return pd.read_csv(T/(name+'.tsv'),sep='\t')
a=read('gene_membership')
u=pd.read_pickle('u.pkl')
g=pd.read_pickle('genes.pkl')
e=pd.read_pickle('elements.pkl')
assert a.gene_id.is_unique and len(a)==8843 and a.symbol_match.all() and (a.assignment=='stable_ID').all()
assert all(g.start>=g.spanStart) and all(g.end<=g.spanEnd)
assert (a.in_supplied_nonDE_S|a.in_supplied_nonDE_D).sum()==7738 and (a.set=='Neither').sum()==6900
assert ((a.in_supplied_nonDE_S|a.in_supplied_nonDE_D)&(a.set!='Neither')).sum()==838
checks=[]
for bed in sorted(B.rglob('*.bed')):
 v=pd.read_csv(bed,sep='\t',header=None)
 assert v.shape[1]==6 and v[5].isin(['-','+']).all() and (v[4]==0).all() and (v[1]>=0).all() and (v[2]>v[1]).all()
 assert not v.duplicated().any()
 checks.append([str(bed.relative_to(P)),len(v),(v[5]=='+').sum(),(v[5]=='-').sum()])
pd.DataFrame(checks,columns=['BED6','rows','plus','minus']).to_csv(T/'BED_checks.tsv',sep='\t',index=False)
qc=[]
for tag in ['Distal','TSS','Body']:
 with gzip.open(P/'deepTools'/(tag+'.matrix.gz'),'rt') as gf:
  h=json.loads(next(gf)[1:])
  info=pd.DataFrame([l.split('\t')[:6] for l in gf],columns=['chrom','start','end','symbol','score','strand'])
 for j in ('start','end'):info[j]=info[j].astype(int)
 x=np.load(tag+'.npy').reshape(len(info),3,-1)
 assert np.isfinite(x).all()
 if tag=='Distal':v=e[e.nearest&(e.distance<=50000)].set_index('element').join(pd.read_pickle('distal.pkl')[[f'CA1_{i}' for i in [1,2,3]]]);k='';y=x[:,:,35:45].mean(2)
 elif tag=='TSS':v=u;k='promoter_';y=x[:,:,30:70].mean(2)
 else:v=u;k='body_';y=x[:,:,30:80].mean(2)
 d=info.merge(v,on=['chrom','start','end','symbol','strand'],how='left',validate='1:1')
 for i in range(3):
  b=d[k+'CA1_'+str(i+1)]
  assert b.notna().all()
  dif=abs(b-y[:,i]);rho=np.corrcoef(b,y[:,i])[0,1]
  assert dif.max()<1e-6 if tag!='Body' else rho>.997
  qc.append([tag,i+1,len(d),dif.max(),dif.median(),rho])
 print(tag,len(d),qc[-1])
pd.DataFrame(qc,columns=['anchor','pool','genes','max_absolute_error','median_absolute_error','Pearson_r']).to_csv(T/'matrix_checks.tsv',sep='\t',index=False)
a['coverage_status']=np.select([~a.primary,a.blacklist_TSS2k],['nonprimary_or_mito','promoter_blacklist'],'eligible')
fkeys=['promoter_CA1','body_CA1','n50','d50_CA1','d50_CA1_IgG','d50_DG','nearest_distance','d50_rank_delta','promoter_rank_delta']
short=a[['gene_id','symbol','set','direction','chrom','start','end','strand','tx','coverage_status','S_log2FC','S_padj','D_log2FC','D_padj','paired_SminusD','paired_padj']].join(u[fkeys],on='gene_id')
for k in ['n50','nearest_distance']:short[k]=short[k].astype('Int64')
short.to_csv(T/'CA1_per_gene.txt',sep='\t',index=False,float_format='%.9g',na_rep='NA')
for key in ['CA1_per_gene.txt','gene_membership.tsv']:
 z=pd.read_csv(T/key,sep='\t')
 assert len(z)==8843
for key in ['adjusted_comparisons','unadjusted_comparisons','sensitivity','specificity','direction','correlations','distal_presence','distal_sensitivity']:
 from statsmodels.stats.multitest import multipletests
 z=read(key);assert np.allclose(multipletests(z.p,method='fdr_bh')[1],z.BH_q)
for f in (P/'figures').glob('*.svg'):ET.parse(f)
assert len(list((P/'figures').glob('*.svg')))==7
with (T/'environment.txt').open('w') as f:
 print('Python',sys.version.split()[0],file=f)
 for pkg in ['deepTools','deeptoolsintervals','pyBigWig','pysam','py2bit','scipy','pandas','numpy','matplotlib','statsmodels']:
  print(pkg,md.version(pkg),file=f)
print('All checks passed')
