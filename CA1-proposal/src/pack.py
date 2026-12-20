from pathlib import Path
import numpy as np,pandas as pd,os,json,shutil,zlib,hashlib,zipfile,sys
root=Path(__file__).resolve().parents[1]
src=Path(sys.argv[1]).resolve();out=src/'outputs';ex=src/'expanded'
dest=root/'downloads'
def load(s,folder=out):return pd.read_csv(folder/(s+'.tsv'),sep='\t',dtype={'cell_label':str})
def rows(df,fields):return json.loads(df[fields.split()].to_json(orient='values',double_precision=10))
genes=load('results');genes['key']=genes.gene.mask(genes.gene.duplicated(keep=False),genes.gene+' '+genes.gene_id)
emp=load('donor_genes',ex);m=load('cells',ex)
w=load('design_full')
c=load('counts_24').set_index('gene_id')
n=load('norm_24').set_index('gene_id')
assert np.array_equal(w.mouse[:12],w.mouse[12:])
genekeys=dict(zip(genes.gene_id,genes.key));idmap=dict(zip(genes.key,genes.gene_id))
D={'donors':['WT1','WT2','WT3','P56'],'names':{},'ids':idmap,'mouse':w.mouse[:12].tolist(),'included':w.shared_partition[:12].tolist(),'genes':{},'cells':[],'spatial':[],'stats':[]}
cf=['S_log2FoldChange','D_log2FoldChange','S_padj','D_padj','full_log2FoldChange','full_low95','full_high95','full_padj','shared_log2FoldChange','shared_low95','shared_high95','shared_padj','limma_q','WT_diff','KO_diff','full_pvalue']
def fmt(x):return None if pd.isna(x) else float('%.7g'%x)
for r in genes.itertuples():
 gene=r.key
 D['genes'][gene]=[fmt(getattr(r,i)) for i in cf]
 if r.paired_estimate:
  D['genes'][gene].extend([np.log2(1+n.loc[r.gene_id].values[1:].astype(float)).round(6).tolist(),c.loc[r.gene_id].values[1:].astype(int).tolist()])
D['fields']=cf+['log2_norm','raw']
a=np.load(ex/'spatial.npz')
for i,name in enumerate(D['donors']):
 t=m[m.donor==name].copy()
 x=a['x'+str(i)];g=a['g'+str(i)]
 assert np.array_equal(x.sum(1),t.total)
 D['cells'].append(rows(t.round(6),'section x y rank depth_um total UMAP1 UMAP2 AP ML substructure'))
 data={};stats={}
 for j,z in enumerate(emp[emp.donor==name].itertuples()):
  assert g[j]==z.gene
  k=genekeys.get(z.gene_id,z.gene)
  if k in idmap:assert z.gene_id==idmap[k]
  idmap[k]=z.gene_id;idx=np.flatnonzero(x[:,j]);data[k]=np.stack([idx,x[idx,j]],1).flatten().tolist()
  stats[k]=[float(z.section_avg_S_minus_D),float(z.pct)]
 D['spatial'].append(data);D['stats'].append(stats)
D['ish']=rows(load('ISH_P56',ex),'gene experiment donor sex CA1_density CA1_energy source')
D['ref']=rows(load('Pachicano_CA1d_S5').round(5),'x_um y_um Lrmp_log Ndst4_log Trib2_log Peg10_log')
D['clusters']=rows(load('component_fits'),'gene cluster log2FoldChange lower upper padj')
D['archive']=rows(load('WT_cross_atlas'),'gene WT_diff spatial_mean WT1_pct WT2_pct')
D['archive_stats']=rows(load('WT_sensitivity'),'min_percent_each_donor genes agree rho')
D['agreement']=rows(load('agreement',ex),'donor min_pct genes same_sign rho')
f=ex/'viewer.json';f.write_text(json.dumps(D,separators=(',',':'),allow_nan=False).replace('</','<\\/'))
print('Viewer',len(idmap),f.stat().st_size,len(zlib.compress(f.read_bytes())))
data=root/'data'
for k in ['donor_genes','sensitivity','agreement','section_markers','ISH_P56']:
 shutil.copyfile(ex/(k+'.tsv'),data/(k+'.tsv'))
for k in ['candidate_effects','247_interactions','component_fits','per_mouse','composition_check','WT_sensitivity','matched_sections']:
 shutil.copyfile(out/(k+'.tsv'),data/(k+'.tsv'))
for k in ['proposal.py','newcounts.py','remote.py','loadA.py','more.py','ish_query.py','recheck.R','components.py','paired.R','reference.py','spatial.py','extract.py','stat.py','check.R','combine.py','figures.py','get_atlas.py']:
 shutil.copyfile(src/'src'/k,root/'src'/k)
for k in ['used_manifest.json','extra.json','acr.csv','ABC_probe_list.tsv','retrieval.log','recheck.log']:
 shutil.copyfile(src/'data'/k,root/'src'/k)
for k in ['Session_R.txt','Session_python.txt']:
 shutil.copyfile(out/k,root/'src'/k)
def arch(k,items):
 with zipfile.ZipFile(dest/k,'w',compression=zipfile.ZIP_DEFLATED) as z:
  for p,s in items:z.write(p,s)
 with zipfile.ZipFile(dest/k) as z:assert z.testzip() is None
 print(k,(dest/k).stat().st_size)
arch('SVGs.zip',[(p,p.name) for p in sorted((out/'figures').glob('*.svg'))])
shutil.copyfile(out/'CA1_figure_book.pdf',dest/'Figures.pdf')
arch('Tables.zip',[(p,'P60_and_original_reference/'+p.name) for p in out.glob('*.tsv') if p.name!='source_hashes.tsv']+[(p,'Expanded_WT/'+p.name) for p in ex.glob('*.tsv')])
arch('AnnData.zip',[(p,p.name) for p in [out/'Allen_dorsal_CA1.h5ad',ex/'WT3.h5ad',ex/'P56.h5ad']])
report=(out/'CA1_report.html').read_text().replace('Explore_CA1.html','../index.html')
arch('Original_report.zip',[(out/'CA1_report.html','CA1_report.html'),(out/'Explore_CA1.html','Explore_CA1.html'),(out/'CA1_figure_book.pdf','CA1_figure_book.pdf')]+[(p,'figures/'+p.name) for p in (out/'figures').glob('*') if p.suffix in ['.svg','.png']]+[(p,p.name) for p in out.glob('*') if p.suffix in ['.tsv','.h5ad','.txt'] and p.name!='source_hashes.tsv'])

