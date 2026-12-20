import os
os.environ['NUMBA_NUM_THREADS']='2'
os.environ['OMP_NUM_THREADS']='2'
from pathlib import Path
import numpy as np,pandas as pd, scipy.sparse as sp, scanpy as sc, anndata as ad
from scipy.stats import spearmanr,rankdata
from importlib.metadata import version
out=Path('outputs')
def tab(x,k):x.to_csv(out/(k+'.tsv'),sep='\t',index=False,float_format='%.9g',na_rep='NA')
marker=['Satb2','St18','Ndst4','Calb1','Col11a1','Sox5']
G=pd.read_csv("data/z1genes.csv")
assert G.equals(pd.read_csv("data/z2genes.csv"))
gen=G.gene_symbol.values
cn=pd.read_csv('data/ABC_probe_list.tsv',sep='\t')
assert set(marker)<=set(cn[cn.panels=='l1, l2'].symbol)
assert set('Ptn Grid2 Lrmp Trib2 Peg10'.split()).isdisjoint(set(cn.symbol)|set(gen))
frame=[];XX=[]
for i in [1,2]:
 m=pd.read_csv(f'data/z{i}CA1.csv');u=np.load(f'data/z{i}CA1.npz')
 assert np.array_equal(gen,u['genes']) and np.array_equal(m.cell_label,u['cells'])
 m['donor']='WT'+str(i);m['section']=m.brain_section_label.str[-3:].astype(int);m['i']=np.arange(len(m))+sum(len(w) for w in frame)
 frame.append(m);XX.append(u['x'])
M=pd.concat(frame,ignore_index=True);X=np.concatenate(XX)
assert M.high_quality_transfer.all()
roi=M.query("DV<=2.3 & 3.35<=ML<=4.85").copy()
sec=roi.groupby(['donor','section']).AP.agg(['median','size']).reset_index()
a=sec.query("donor=='WT1'");b=sec.query("donor=='WT2' & 6.5<=median<=8.0")
outlist=[];matches=[]
for num,(_,r) in enumerate(b.iterrows(),1):
 e=a.iloc[np.argmin(abs(a['median']-r['median']))]
 assert abs(r['median']-e['median'])<0.10
 pair=pd.concat([roi[(roi.donor==row.donor)&(roi.section==row.section)] for row in [e,r]])
 lower=pair.groupby('donor').ML.min().max();upper=pair.groupby('donor').ML.max().min()
 pair=pair[pair.ML.between(lower,upper)].copy()
 pair['pair']=num;outlist.append(pair);matches.append([num,e.section,r.section,e['median'],r['median'],lower,upper])
print(matches,flush=True)
tab(pd.DataFrame(matches,columns=['pair','section1','section2','AP1','AP2','ML_start','ML_end']),'matched_sections')
assert len(set(i[1] for i in matches))==len(matches)
def radial(g,w):
 # Locally quadratic fit with a median residual offset. x/y in mm, y rises ventrally in aligned sections.
 x=g.x.values;y=g.y.values;depth=[];ranks=[]
 for j in range(len(x)):
  take=np.argsort(np.abs(x-x[j]))[:w];dist=x[take]-x[j]
  coefficients=np.polyfit(dist,y[take],2);res=y[take]-np.polyval(coefficients,dist)
  depth.append((res[0]-np.median(res))*1000/(1+coefficients[1]**2)**.5)
  ranks.append((rankdata(res)[0]-.5)/w)
 return np.array(depth),np.array(ranks)
stack=[]
for (i,p),g in pd.concat(outlist).groupby(['donor','pair']):
 g=g.copy()
 for w in [41,61,81]:
  g['um'+str(w)],g['rank'+str(w)]=radial(g,w)
 stack.append(g)
m=pd.concat(stack,ignore_index=True);m['depth_um']=m.um61;m['rank']=m.rank61
m['band']=np.select([m['rank']<1/3,m['rank']>2/3],['Deep side','Superficial side'],'Middle')
m['peripheral']=m.depth_um.abs()>90
x=X[m.i].astype('int32');m['total']=x.sum(1);m['n_genes']=(x>0).sum(1)
assert m.cell_label.is_unique and (m.total>0).all()
L=np.log1p(1000*x/m.total.values[:,None])
for name in marker:
 j=list(gen).index(name);m[name]=x[:,j];m[name+'_log']=L[:,j]
print(m.groupby(['donor','band']).agg(n=('donor','size'),depth=('depth_um','median'),periph=('peripheral','sum'),mRNA=('total','median'),genes=('n_genes','median')).to_string())
print(m.groupby(['donor','band'])[[g+'_log' for g in marker]].mean().round(3).to_string())
print(pd.crosstab(m.substructure,m.band))
summary=[]
for (i,p,band),g in m.groupby(['donor','pair','band']):
 for k in marker:
  summary.append([i,p,g.section.iloc[0],g.AP.median(),band,k,len(g),(g[k]>0).sum(),100*(g[k]>0).mean(),g[k].mean(),g[k+'_log'].mean(),g.depth_um.median(),g.total.median()])
df=pd.DataFrame(summary,columns=['donor','pair','section','median_AP','band','gene','cells','detected','pct','mean_counts','mean_log1p_per1000','median_depth_um','median_panel_total'])
tab(df,'section_markers')
sens=[]
for mode in ['primary','w41','w81','central','CA1sp','anterior','posterior']:
 sub={'primary':m,'w41':m,'w81':m,'central':m[~m.peripheral],'CA1sp':m[m.substructure=='CA1sp'],'anterior':m[m.pair<=3],'posterior':m[m.pair>=4]}[mode]
 for donor,s in sub.groupby('donor'):
  key={'w41':'rank41','w81':'rank81'}.get(mode,'rank61')
  for gene in marker:
   for what in [gene,gene+'_log']:
    a=s[s[key]<1/3].groupby('pair')[what].mean()
    b=s[s[key]>2/3].groupby('pair')[what].mean()
    sens.append([mode,donor,what,(b-a).count(),(b-a).mean(),(b>a.reindex(b.index)).sum()])
tab(pd.DataFrame(sens,columns=['subset','donor','measure','sections','S_minus_D','higher_on_S']),'spatial_sensitivity')
# Mean of section contrasts, separately by animal, to avoid weighting by cell yield.
contrasts=[]
for donor in ['WT1','WT2']:
 idx=m.donor==donor
 groups=[m.index[idx & (m.pair==p)] for p in sorted(m.pair.unique())]
 P=[(ii[m.loc[ii,'rank']>2/3],ii[m.loc[ii,'rank']<1/3]) for ii in groups]
 diff=np.stack([L[u].mean(0)-L[v].mean(0) for u,v in P])
 contrasts.append(pd.DataFrame({donor+'_S_minus_D':diff.mean(0),donor+'_positive_sections':(diff>0).sum(0),donor+'_n_detect':(x[idx]>0).sum(0),donor+'_pct':(x[idx]>0).mean(0)*100}))
spatial=pd.concat([G[['gene_identifier','gene_symbol']]]+contrasts,axis=1)
tab(spatial,'Allen_all_1122')
m.index=m.cell_label
a=ad.AnnData(X=sp.csr_matrix(x.astype('float32')),obs=m.drop(columns=['cell_label']),var=G.set_index('gene_symbol')[['gene_identifier']])
a.layers['counts']=a.X.copy();a.obsm['spatial_mm']=m[['x','y']].to_numpy();a.obsm['CCF_mm']=m[['AP','DV','ML']].to_numpy()
sc.pp.normalize_total(a,target_sum=1000);sc.pp.log1p(a)
a.var['for_embedding']=((x>0).sum(0)>=np.ceil(.01*len(m)))
print("embedding",a.shape,int(a.var.for_embedding.sum()),flush=True)
sc.pp.pca(a,n_comps=30,mask_var="for_embedding",random_state=42,svd_solver='arpack')
sc.pp.neighbors(a,n_neighbors=25,n_pcs=20,random_state=42)
sc.tl.umap(a,min_dist=.45,random_state=42)
m[['UMAP1','UMAP2']]=a.obsm['X_umap']
tab(m,'Allen_dorsal_cells');a.write_h5ad(out/'Allen_dorsal_CA1.h5ad',compression='gzip')
(out/'Session_python.txt').write_text('\n'.join(f'{n} {version(n)}' for n in ['scanpy','anndata','h5py','numpy','scipy','umap-learn','pandas','matplotlib','scikit-learn']))

