"""Assign one reference transcript per stable ID and identify candidate distal loci."""
from pathlib import Path
import pandas as pd,numpy as np,os,gzip,hashlib
W=Path(__file__).resolve().parent
os.chdir(W)
src=Path(os.environ.get("LISTS",Path.home()/"Downloads"))
I=Path("inputs"); O=Path("results"); B=O/"BED6"; T=O/"tables"
for p in [T,B,B/"as_supplied",B/"gene_spans",B/"distal",O/"deepTools",O/"figures"]:p.mkdir(exist_ok=True,parents=True)
def write(x,path,head=True):
 x.to_csv(path,sep="\t",index=False,header=head,na_rep='NA',float_format='%.10g')
def lookup(f):
 return I/f if (I/f).exists() else src/f
def bed(x,path,col='symbol',start='start',end='end'):
 y=x[['chrom',start,end,col,'strand']].copy()
 y.insert(4,'score',0)
 assert y.strand.isin(['+','-']).all() and (y[start]>=0).all() and (y[end]>y[start]).all()
 write(y.sort_values(['chrom',start,end,col]),path,False)
labels=['Superficial_only','Deep_only','Shared','Neither']
files=['CA1_Superficial_only.txt','CA1_Deep_only.txt','CA1_shared.txt','CA1_sublayers_cKO_vs_WT.non-regulated_genes.txt']
inputs=[lookup(f) for f in files]
D=[pd.read_csv(x,sep='\t') for x in inputs]; gr=[set(d.gene_id) for d in D]
F=lookup('CA1_sublayers_cKO_vs_WT.txt')
J=I/'interaction_full.tsv' if (I/'interaction_full.tsv').exists() else Path('../SATB2_CA1_spatial_20261219/outputs/interaction_full.tsv')
ref=pd.read_csv(F,sep='\t')
assert not ref.duplicated(['gene_id','CA1_sublayer']).any()
all_names=pd.concat([d[['gene_id','gene_symbol']] for d in D]).drop_duplicates().set_index('gene_id').gene_symbol
assert not all_names.index.duplicated().any()
a=all_names.rename('symbol').to_frame()
for layer,L in [('Superficial','S'),('Deep','D')]:
 d=ref[ref.CA1_sublayer==layer].set_index('gene_id')
 assert gr[0 if L=='S' else 1]|gr[2]==set(d.index[d.padj<.05])
 a=a.join(d[['log2FoldChange','padj','baseMean']].rename(columns={'log2FoldChange':'log2FC'}).add_prefix(L+'_'))
 a['in_supplied_nonDE_'+L]=a.index.isin(D[3].loc[D[3].CA1_sublayer==layer,'gene_id'])
 for dt in D[:3]:
  for key,sourcekey in [('log2FC','log2FC'),('padj','padj')]:
   assert np.allclose(dt[layer+'_'+key],a.loc[dt.gene_id,L+'_'+sourcekey],equal_nan=True)
for j,g in enumerate(gr[:3]):a.loc[a.index.isin(g),'set']=labels[j]
a['set']=a['set'].fillna('Neither')
a['both_testable']=a.S_padj.notna()&a.D_padj.notna()
assert (a.loc[a.set=='Neither',['S_padj','D_padj']]>=.05).all().all()
assert len(a)==8843
a=a.join(pd.read_csv(J,sep='\t',index_col='gene_id')[['log2FoldChange','padj']].rename(columns={'log2FoldChange':'paired_SminusD','padj':'paired_padj'}))
a['direction']=np.select([(a.set=='Shared')&(a.S_log2FC*a.D_log2FC<0),a.set=='Neither',np.where(a.set=='Deep_only',a.D_log2FC,a.S_log2FC)>0],['opposite','nonDE','up'],'down')
chroms=['chr'+str(c) for c in list(range(1,20))+['X','Y']]
def gtf(f):
 for l in gzip.open(f,'rt'):
  if '\ttranscript\t' not in l: continue
  c,_,feat,s,e,_,st,_,att=l.rstrip().split('\t')
  yield(c,int(s)-1,int(e),st,att.split('transcript_id "')[1].split('"')[0],att.split('gene_id "')[1].split('"')[0])
kg=lookup('mm10.knownGene.gtf.gz'); efile=I/'knownIsoforms.txt.gz'
tx=pd.DataFrame(gtf(kg),columns=['chrom','start','end','strand','tx','gtf_id']).drop(columns='gtf_id')
tx['tss']=np.where(tx.strand=='+',tx.start,tx.end-1)
can=pd.read_csv(I/'knownCanonical.txt.gz',sep='\t',header=None,names=['chrom','start','end','cluster','tx','gene_id'])
can.gene_id=can.gene_id.str.split('.').str[0]
xr=pd.read_csv(I/'kgXref.txt.gz',sep='\t',header=None,usecols=[0,4],names=['tx','mm10_symbol'],keep_default_na=False,quoting=3)
m=tx.merge(can,on=['chrom','start','end','tx'],validate='1:1').merge(xr,on='tx',validate='1:1')
print("GTF transcripts, canonical matched",len(tx),len(m),flush=True)
assert m.gene_id.is_unique
m['assignment']='stable_ID'
# Allow only unique, unambiguous exact symbols for IDs not present in the mm10 release.
remainder=a[~a.index.isin(m.gene_id)]
recover=m[~m.mm10_symbol.duplicated(False)&~m.gene_id.isin(a.index)&m.mm10_symbol.isin(remainder.symbol[~remainder.symbol.duplicated(False)])]
m['mm10_gene_id']=m.gene_id
m.loc[recover.index,'gene_id']=recover.mm10_symbol.map(remainder.reset_index().set_index('symbol').gene_id)
m.loc[recover.index,'assignment']='unique_symbol'
assert m.gene_id.is_unique
a=a.join(m.set_index('gene_id').drop(columns='cluster'))
a['assignment']=a.assignment.fillna('unmapped')
a['symbol_match']=a.symbol==a.mm10_symbol
a['length']=a.end-a.start
print(pd.crosstab(a.set,a.assignment));print('unmapped',a[a.assignment=='unmapped'].symbol.tolist()[:50]);print('renamed',a[~a.symbol_match&(a.assignment!='unmapped')].shape)
# Coordinates exclusively from knownGene, grouped by UCSC knownIsoforms.
links=pd.read_csv(efile,sep='\t',names=['cluster','tx']).merge(can[['cluster','gene_id']],on='cluster',validate='m:1')
tx['mm10_gene_id']=tx.tx.map(links.set_index('tx').gene_id)
assert tx.mm10_gene_id.notna().all()
print("GTF with gene link",tx.mm10_gene_id.notna().sum())
spans=tx.groupby(['mm10_gene_id','chrom','strand']).agg(spanStart=('start','min'),spanEnd=('end','max'),transcripts=('tx','size')).reset_index()
a=a.reset_index().merge(spans,how='left',on=['mm10_gene_id','chrom','strand'],validate='m:1')
bl=lookup('mm10-blacklist.v2.bed.gz')
blk=pd.read_csv(bl,sep='\t',header=None,usecols=[0,1,2],names=['chrom','start','end'])
def touches(x,y):
 # half open [start,end)
 out=pd.Series(False,index=x.index)
 for c,mt in x.groupby('chrom'):
  bt=y.loc[y.chrom==c]
  left=np.searchsorted(np.sort(bt.end),mt.start,side='right')
  right=np.searchsorted(np.sort(bt.start),mt.end,side='left')
  out.loc[mt.index]=right>left
 return out
a['blacklist_TSS2k']=touches(a[['chrom','start','end']].assign(start=a.tss-2000,end=a.tss+2000),blk)
a['blacklist_body3k']=touches(a[['chrom','start','end']].assign(start=a.start-3000,end=a.end+3000),blk)
a['primary']=a.chrom.isin(chroms)
a['usable']=a.primary&~a.blacklist_TSS2k
a['TSS5k_mask']=touches(a[['chrom','start','end']].assign(start=a.tss-5000,end=a.tss+5000),blk)
write(a,T/'gene_membership.tsv')
u=a.loc[a.assignment!='unmapped'].copy()
for c in ['start','end','tss','spanStart','spanEnd']:u[c]=u[c].astype(int)
for j,l in enumerate(labels):
 mask=u.set==l
 bed(u[mask],B/(l+'.bed'))
 bed(u[mask],B/'gene_spans'/(l+'.bed'),start='spanStart',end='spanEnd')
 bed(u[u.gene_id.isin(gr[j])],B/'as_supplied'/(files[j][:-4]+'.bed'))
 bed(u[mask&u.usable&~u.TSS5k_mask],B/(l+'.TSS_clean.bed'))
 bed(u[mask&u.primary&~u.blacklist_body3k],B/(l+'.body_clean.bed'))
print('usable',u.groupby('set')[['usable','blacklist_body3k']].sum())
# Use ENCODE Registry v3 distal enhancer-like signatures, including CTCF-bound dELS.
e=pd.read_csv(I/'mm10-cCREs.bed',sep='\t',names=['chrom','left','right','DHS','element','type'])
e=e[e.type.str.split(',').str[0].eq('dELS')&e.chrom.isin(chroms)].copy()
e['mid']=(e.left+e.right)//2;e['start']=e.mid-250;e['end']=e.mid+250
print('distal entries',len(e))
e=e[~touches(e,blk)&~touches(e,tx.assign(start=tx.tss-2000,end=tx.tss+2000))]
print('after masks',len(e))
# exclude tied nearest canonical TSSs
mapped=[]
for ch,x in e.groupby('chrom'):
 y=m[m.chrom==ch].sort_values('tss').reset_index(drop=True)
 i=y.tss.to_numpy(); z=x.mid.to_numpy()
 upper=np.searchsorted(i,z);left=np.clip(upper-1,0,len(i)-1);right=np.clip(upper,0,len(i)-1)
 dl=np.abs(i[left]-z);dr=np.abs(i[right]-z)
 j=np.where(dl<dr,left,right)
 dist=np.minimum(dl,dr)
 sel=((dl!=dr)|(left==right))&~y.tss.duplicated(False).to_numpy()[j]&(dist<=100000)
 zt=x[sel].copy();zt['gene_id']=y.gene_id.to_numpy()[j[sel]];zt['distance']=dist[sel]
 mapped.append(zt)
e=pd.concat(mapped,ignore_index=True).merge(u[u.usable][['gene_id','set','strand','symbol','tss']],on='gene_id',validate='m:1')
e["blacklist_2k"]=touches(e.assign(start=e.mid-2000,end=e.mid+2000),blk)
e=e.sort_values(['gene_id','distance','element'])
e['nearest']=~e.gene_id.duplicated()
write(e,T/'distal_loci.tsv.gz')
for l in labels:
 seg=e[(e.set==l)&(e.distance<=50000)]
 print(l,len(seg),seg.gene_id.nunique())
 bed(seg[seg.nearest&~seg.blacklist_2k],B/'distal'/(l+'.nearest_dELS.bed'))
bed(e[e.distance<=50000],B/'distal'/'all_dELS_50kb.bed',col='element')
m.to_pickle('genome.pkl');u.to_pickle('genes.pkl');e.to_pickle('elements.pkl')
write(pd.DataFrame([(f.name,hashlib.sha256(f.read_bytes()).hexdigest()) for f in inputs+[F,J,kg,efile,bl,I/'knownCanonical.txt.gz',I/'kgXref.txt.gz',I/'mm10-cCREs.bed']],columns=['input','sha256']),T/'input_checksums.tsv')
