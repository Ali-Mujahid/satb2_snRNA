"""Recreate the minimal RNA inputs from the published membership table in an empty replay folder."""
from pathlib import Path
import pandas as pd,os
os.chdir(Path(__file__).resolve().parent)
a=pd.read_csv('../tables/gene_membership.tsv',sep='\t')
I=Path('inputs');I.mkdir(exist_ok=True)
def write(d,f):
 p=I/f
 if p.exists(): raise FileExistsError(p)
 d.to_csv(p,sep='\t',na_rep='NA',index=False)
d=a[['gene_id','symbol']].rename(columns={'symbol':'gene_symbol'}).copy()
frames=[]
for label,letter,clusters in [('Superficial','S','C2+C3'),('Deep','D','C1+C5')]:
 v=a[['gene_id','symbol',letter+'_baseMean',letter+'_padj',letter+'_log2FC']].copy()
 v.columns=['gene_id','gene_symbol','baseMean','padj','log2FoldChange']
 v['CA1_sublayer']=label
 v['CA1_clusters']=clusters
 v['control']=a['in_supplied_nonDE_'+letter]
 d[label+'_log2FC']=v.log2FoldChange
 d[label+'_padj']=v.padj
 frames.append(v)
for group,name in [('Superficial_only','CA1_Superficial_only.txt'),('Deep_only','CA1_Deep_only.txt'),('Shared','CA1_shared.txt')]:
 write(d[a.set==group],name)
x=pd.concat(frames)
write(x[x.control],'CA1_sublayers_cKO_vs_WT.non-regulated_genes.txt')
write(x,'CA1_sublayers_cKO_vs_WT.txt')
write(a[['gene_id','paired_SminusD','paired_padj']].rename(columns={'paired_SminusD':'log2FoldChange','paired_padj':'padj'}),'interaction_full.tsv')
