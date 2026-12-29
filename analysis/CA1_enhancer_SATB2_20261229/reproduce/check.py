from shared import *
from xml.etree import ElementTree as ET
import json
from collections import defaultdict
from statsmodels.stats.multitest import multipletests
w=read(T/'gene_overlap.tsv',index_col=0)
a=read(T/'candidate_windows.tsv.gz')
cnt=read(T/'overlap_counts.tsv',index_col=0)
assert len(a)==33523 and len(a.gene_id.unique())==5587 and len(w)==8843
# Recheck A and B directly from original rows without merging intervals.
def indexed(p):
 peaks=read(p,header=None,usecols=[0,1,2],names=['chrom','start','end'])
 b=read(bl,header=None,usecols=[0,1,2],names=['chrom','start','end'])
 by=defaultdict(list)
 for row in b.itertuples():by[row.chrom].append((row.start,row.end))
 out=defaultdict(list)
 for c,s,t in peaks.itertuples(index=False,name=None):
  if any(s<v and t>u for u,v in by[c]):continue
  for k in range(s//10000,(t-1)//10000+1):out[(c,k)].append((s,t))
 return out
maps=[indexed(p) for p in Peaks]
def qry(d,c,x,y):
 return {i for k in range(x//10000,(y-1)//10000+1) for i in d[(c,k)] if i[0]<y and i[1]>x}
for r in a.itertuples():
 sa,sb=[qry(d,r.chrom,r.start,r.end) for d in maps]
 assert bool(sa)==r.raw_A and bool(sb)==r.raw_B
 assert bool(any(min(v,q,r.end)>max(u,p,r.start) for u,v in sa for p,q in sb))==r.raw_AB
 assert bool(any(min(v,q,r.right)>max(u,p,r.left) for u,v in sa for p,q in sb) and r.H3_support)==r.H3_AB_nativeCore
s=a[a.H3_AB&(a.set!='Neither')]
assert len(s)==142 and s.gene_id.nunique()==78
assert set(s.gene_id)==set(read(T/'DEGs_both_peaks_at_H3K27ac.tsv').gene_id)
assert s.groupby(['set','direction']).gene_id.nunique().sum()==78
assert cnt.loc['all_DEG','H3_AB']==78 and cnt.loc['Neither','H3_AB']==269
assert all(cnt.loc[lab+'_up','H3_AB']+cnt.loc[lab+'_down','H3_AB']==cnt.loc[lab,'H3_AB'] for lab in labels[:3])
rna=read(T/'NonDE_expression.tsv')
assert len(rna)==6900 and (rna.D_WT_detected_n==6).all() and (rna.S_WT_detected_n==6).all()
assert rna.ref_TPM.gt(5).sum()==5943 and rna.ref_TPM.lt(5).sum()==953 and rna.ref_TPM.isna().sum()==4
assert np.isclose(read(T/'RNA_QC.tsv').TPM_sum,1e6).all()
for fn,n in [('all_candidates',33523),('dual_support',587)]:
 with gzip.open(D/(fn+'.matrix.gz'),'rt') as mat:
  h=json.loads(next(mat)[1:])
  assert h['sample_labels']==['CA1 H3K27ac','CA1 IgG','WT SATB2'] and h['group_boundaries'][-1]==n
  assert sum(1 for _ in mat)==n
for group in [*labels,'all_DEG']:
 for metric in ['raw_A','raw_B','raw_AB','H3_AB','H3_support','H3_AB_nativeCore','strict_AB']:
  mask=(a.set!='Neither') if group=='all_DEG' else (a.set==group)
  assert cnt.loc[group,metric]==a[mask&a[metric]].gene_id.nunique()
for f in list(T.glob('*.tsv*')):
 with (gzip.open(f,'rt') if f.name.endswith('.gz') else open(f)) as x:assert 'DG' not in x.readline()
for f in V.glob('*.svg'):
 ET.parse(f)
 assert 'dentate' not in f.read_text().lower()
assert len(list(V.glob('*.svg')))==15
for f in ['expression_tests','expression_interactions','expression_stratified_tests','promoter_segments']:
 d=read(T/(f+'.tsv'))
 assert np.allclose(multipletests(d.p,method='fdr_bh')[1],d.BH_q)
# Compact peak-supported lists for use without parsing the full window matrix.
for l in labels[:3]:
 v=w[(w.set==l)&(w.H3_AB>0)].sort_values(['direction','symbol'])
 tab(v[['symbol','set','direction','S_log2FC','S_padj','D_log2FC','D_padj','paired_padj','assigned','H3_support','H3_AB','H3_AB_nativeCore','strict_AB','supported_elements_both']],l+'_WT_both.tsv',True)
tab(s[['element','chrom','start','end','left','right','gene_id','symbol','set','direction','distance','CA1_1','CA1_2','CA1_3','CA1','CA1_IgG','A_bp','B_bp','AB_bp','AB_core_bp','WT_SATB2_native','strict_AB']],'DEG_joint_windows.tsv')
sources=[*Peaks,SAT,cts,gtf,bl,I/'GSE288334_raw_counts.txt.gz',*bws[:4],R/'inputs/knownIsoforms.txt.gz',R/'inputs/knownCanonical.txt.gz']
tab(pd.DataFrame([(f.name,f.stat().st_size,sha(f)) for f in sources],columns=['source','bytes','SHA256']),'input_hashes.tsv')
print('All window, peak, RNA, correction, matrix and SVG checks passed.')
