from shared import *
from collections import defaultdict
a=read(R/'inputs/knownCanonical.txt.gz',header=None)
iso=read(R/'inputs/knownIsoforms.txt.gz',header=None)
a[5]=a[5].str.split('.').str[0]
links=iso[0].map(a.set_index(3)[5])
lookup=dict(zip(iso[1],links))
assert len(lookup)==len(iso)
ex=defaultdict(list)
for ln in gzip.open(gtf,'rt'):
 if '\texon\t' not in ln:continue
 c,_,ft,s,r,_,st,_,att=ln.split('\t')
 tx=att.split('transcript_id "')[1].split('"')[0]
 ex[lookup[tx]].append((c,int(s)-1,int(r)))
def union(xs):
 tot=0;last=0;prev=None
 for c,s,r in sorted(xs):
  if c!=prev:last=0;prev=c
  tot+=max(0,r-max(last,s));last=max(last,r)
 return tot
length=pd.Series({k:union(x) for k,x in ex.items()})
print(len(length))
ref=read('inputs/GSE288334_raw_counts.txt.gz',index_col=0)[['NC1_CA1','NC2_CA1','NC3_CA1']]
count=read(cts,index_col=0)
count=count[[c for c in count if '_wt_' in c]]
assert len(count.columns)==12 and (count>=0).all().all() and len(count)==32285
assert count.index.is_unique and ref.index.is_unique
qc=[]
def tpm(x):
 l=length.reindex(x.index)
 rates=x.div(l/1000,axis=0)
 vals=rates.div(rates.sum(),axis=1)*1e6
 for s in x.columns:qc.append([s,len(x),l.count(),x[s].sum(),x.loc[l.isna(),s].sum(),vals[s].sum()])
 assert np.allclose(vals.sum(),1e6)
 return vals
tp=tpm(ref);wt=tpm(count)
upm=count/count.sum()*1e6
def bin5(x):
 return np.select([x>5,x<5,x==5],['above5','below5','equal5'],'unknown')
out=g[['symbol','set','direction']].copy()
out['union_exon_bp']=length
out['ref_TPM']=tp.mean(axis=1)
out['ref_class']=bin5(out.ref_TPM)
for j in range(3):out[f'ref_CA1_TPM_{j+1}']=tp.iloc[:,j]
out['ref_above5_n']=tp.gt(5).sum(axis=1)
for k in ['D','S']:
 ids=[i for i in count if i.startswith(k+'_')]
 out[k+'_WT_UPM']=upm[ids].mean(axis=1)
 out[k+'_WT_TPM_proxy']=wt[ids].mean(axis=1)
 out[k+'_WT_detected_n']=(count[ids]>0).sum(axis=1)
out['WT_UPM']=upm.mean(axis=1)
out['WT_TPM_proxy']=wt.mean(axis=1)
out['WT_UPM_class']=bin5(out.WT_UPM)
out['WT_proxy_class']=bin5(out.WT_TPM_proxy)
out['WT_both_UPM']=np.where((out.D_WT_UPM>5)&(out.S_WT_UPM>5),'both_above',np.where((out.D_WT_UPM<5)&(out.S_WT_UPM<5),'both_below','mixed_or_equal'))
out=out.join(g[['promoter_CA1','d50_CA1','d50_CA1_IgG','n50']])
ctrl=out[out.set=='Neither'].copy()
tab(ctrl,'NonDE_expression.tsv',True)
tab(out,'all_expression.tsv.gz',True)
tab(pd.DataFrame(qc,columns=['library','count_rows','length_matched','total','unmatched_counts','TPM_sum']).assign(library=['ref_CA1_1','ref_CA1_2','ref_CA1_3']+['WT_'+k+'_'+str(i+1) for k in ['D','S'] for i in range(6)]),'RNA_QC.tsv')
out.to_pickle('rna.pkl')
print(pd.crosstab(ctrl.ref_class,ctrl.WT_UPM_class,margins=True));print(pd.crosstab(ctrl.ref_class,ctrl.WT_proxy_class,margins=True))
print(ctrl.groupby('ref_class')[['ref_TPM','d50_CA1','promoter_CA1','WT_UPM']].agg(['size','count','median']).to_string())
print((ctrl.D_WT_detected_n+ctrl.S_WT_detected_n).value_counts().head(6))
