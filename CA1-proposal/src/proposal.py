from pathlib import Path
import os,json
os.environ['NUMBA_NUM_THREADS']='2'
os.environ['OMP_NUM_THREADS']='2'
import pandas as pd,numpy as np,scanpy as sc, scipy.sparse as sp, anndata as ad
from scipy.stats import rankdata,spearmanr
O=Path('outputs');U=Path('expanded');U.mkdir(exist_ok=True)
def rd(k):return pd.read_csv(O/(k+'.tsv'),sep='\t',dtype={'cell_label':str})
def save(x,k):x.to_csv(U/(k+'.tsv'),index=False,sep='\t',na_rep='NA',float_format='%.10g')
def radial(g,w):
 x=g.x.to_numpy();y=g.y.to_numpy();rr=[];dd=[]
 for j in range(len(x)):
  take=np.r_[j,np.argsort(np.where(np.arange(len(x))==j,np.inf,abs(x-x[j])))[:w-1]]
  a=x[take]-x[j]; b=np.polyfit(a,y[take],2);r=y[take]-np.polyval(b,a)
  rr.append((rankdata(r)[0]-.5)/w);dd.append((r[0]-np.median(r))*1000/(1+b[1]**2)**.5)
 return rr,dd
marks='Satb2 St18 Calb1 Ndst4 Col11a1 Sox5 Grid2 Ptn Trib2 Lrmp Peg10'.split()
A=rd('Allen_dorsal_cells')
allm=[];summary=[];bysection=[];sensitivity=[];xx=[];gg=[];ge=rd('results')
for n in range(1,5):
 w='WT'+str(n) if n!=4 else 'P56'
 if n<=2:
  t=A.loc[A.donor==w].copy()
  a=ad.read_h5ad(O/'Allen_dorsal_CA1.h5ad')
  a=a[t.cell_label].copy()
  x=a.layers['counts'].toarray().astype(int)
  g=pd.read_csv('data/z1genes.csv')
  assert np.array_equal(a.var_names,g.gene_symbol) and np.array_equal(x.sum(1),t.total)
 else:
  src='z3CA1' if n==3 else 'aD'
  t=pd.read_csv('data/'+src+'.csv',dtype={'cell_label':str});f=np.load('data/'+src+'.npz')
  g=pd.read_csv('data/'+('z3' if n==3 else 'a')+'genes.csv')
  assert np.array_equal(f['cells'],t.cell_label) and np.array_equal(f['genes'],g.gene_symbol)
  t=t.query('DV<=2.30 & 6.50<=AP<=8.00 & 3.35<=ML<=4.85')
  t=t[t.groupby('section').x.transform('size')>=100].copy()
  assert t.donor_genotype.eq('wt/wt').all()
  if n==3:assert t.high_quality_transfer.all()
  t['donor']=w
  for s,a in t.groupby('section'):
   assert a.y.corr(a.DV)>.9
   for win in [41,61,81]:
    t.loc[a.index,'rank'+str(win)],t.loc[a.index,'um'+str(win)]=radial(a,win)
  t['rank']=t.rank61;t['depth_um']=t.um61
  t['band']=np.select([t['rank']<1/3,t['rank']>2/3],['Deep side','Superficial side'],'Middle')
  keep=g.gene_identifier.str.startswith('ENSMUSG')
  x=f['x'][t.index][:,keep];g=g[keep].reset_index(drop=True)
  t['total']=x.sum(1)
  a=ad.AnnData(sp.csr_matrix(x.astype('float32')),obs=t.set_index('cell_label')[['donor','donor_genotype','donor_sex','section','band','rank','total','substructure','AP','DV','ML','x','y','depth_um']],var=g.set_index('gene_symbol')[['gene_identifier']])
  a.layers['counts']=a.X.copy();a.obsm['spatial_mm']=t[['x','y']].to_numpy();a.obsm['CCF_mm']=t[['AP','DV','ML']].to_numpy()
  sc.pp.normalize_total(a,target_sum=1000);sc.pp.log1p(a)
  a.var['for_embedding']=((x>0).sum(0)>=np.ceil(.01*len(t)))
  sc.pp.pca(a,n_comps=30,mask_var="for_embedding",random_state=42,svd_solver='arpack')
  sc.pp.neighbors(a,n_neighbors=25,n_pcs=20,random_state=42);sc.tl.umap(a,min_dist=.45,random_state=42)
  t[['UMAP1','UMAP2']]=a.obsm['X_umap']
  a.write_h5ad(U/(w+'.h5ad'),compression='gzip')
 t=t.reset_index(drop=True)
 assert not t.cell_label.duplicated().any()
 print(w,len(t),t.section.nunique(),len(g),t.groupby('section').size().tolist(),flush=True)
 x=x.astype(int);L=np.log1p(1000*x/t.total.to_numpy()[:,None]);assert np.isfinite(L).all()
 genes=g.gene_symbol.tolist();sec=[]
 for s,r in t.groupby('section'):
  d=r.index[r['rank']<1/3];b=r.index[r['rank']>2/3]
  sec.append(L[b].mean(0)-L[d].mean(0))
  for band,h in r.groupby('band'):
   for name in marks:
    if name not in genes:continue
    j=genes.index(name);q=h.index
    bysection.append([w,s,band,name,len(q),(x[q,j]>0).sum(),L[q,j].mean(),x[q,j].mean()])
 for name in marks:
  if name not in genes:continue
  j=genes.index(name)
  for win,mask in [(41,False),(61,False),(81,False),(61,True)]:
   eff=[]
   for s,r in t.groupby('section'):
    if mask:r=r[r.substructure=='CA1sp']
    d=r.index[r['rank'+str(win)]<1/3];b=r.index[r['rank'+str(win)]>2/3]
    if min(len(d),len(b))>0:eff.append(L[b,j].mean()-L[d,j].mean())
   sensitivity.append([w,name,win,mask,len(eff),np.mean(eff) if eff else np.nan,sum(e>0 for e in eff)])
 ds=t['rank']<1/3;ss=t['rank']>2/3
 res=pd.DataFrame(dict(donor=w,gene_id=g.gene_identifier,gene=genes,sections=len(sec),cells=len(t),deep_n=ds.sum(),deep_detected=(x[ds]>0).sum(0),superficial_n=ss.sum(),superficial_detected=(x[ss]>0).sum(0),deep_pct=(x[ds]>0).mean(0)*100,superficial_pct=(x[ss]>0).mean(0)*100,deep_mean=L[ds].mean(0),superficial_mean=L[ss].mean(0),section_avg_S_minus_D=np.mean(sec,axis=0),S_higher_sections=(np.array(sec)>0).sum(0),pct=(x>0).mean(0)*100))
 print(res[res.gene.isin(marks)][['gene','deep_pct','superficial_pct','section_avg_S_minus_D','S_higher_sections']].round(3).to_string(index=False),flush=True)
 summary.append(res);allm.append(t[['cell_label','donor','donor_label','donor_sex','section','AP','DV','ML','x','y','band','rank','depth_um','total','UMAP1','UMAP2','substructure']]);xx.append(x);gg.append(genes)
m=pd.concat(allm,ignore_index=True);save(m,'cells');full=pd.concat(summary);save(full,'donor_genes')
save(pd.DataFrame(bysection,columns=['donor','section','band','gene','cells','detected','mean_log','mean_counts']),'section_markers')
save(pd.DataFrame(sensitivity,columns=['donor','gene','window','restrict_CA1sp','paired_sections','mean_S_minus_D','S_higher_sections']),'sensitivity')
matches=full.merge(ge.loc[ge.paired_estimate,['gene_id','WT_diff']],on='gene_id')
stats=[]
for n,s in matches.groupby('donor'):
 for minpct in [0,5]:
  u=s[s.pct>=minpct];stats.append([n,minpct,len(u),int((u.WT_diff*u.section_avg_S_minus_D>0).sum()),spearmanr(u.WT_diff,u.section_avg_S_minus_D).statistic])
print(stats);save(pd.DataFrame(stats,columns=['donor','min_pct','genes','same_sign','rho']),'agreement')
save(matches,'cross')
refs=[]
for z in json.load(open('data/ish_ages.json'))['msg']:
 if z['plane_of_section']['name']!='coronal':continue
 donor=z['specimen']['donor'];assert donor['age']['name']=='P56' and donor['strain']=='C57BL/6J'
 u=next(x for x in json.load(open('data/ISHCA1.json'))['msg'] if x['section_data_set_id']==z['id']);assert u['structure']['acronym']=='CA1'
 refs.append([z['genes'][0]['acronym'],z['id'],donor['id'],donor['sex'],u['expression_density'],u['expression_energy'],'https://mouse.brain-map.org/experiment/show/'+str(z['id'])])
save(pd.DataFrame(refs,columns=['gene','experiment','donor','sex','CA1_density','CA1_energy','source']),'ISH_P56')
np.savez_compressed(U/'spatial.npz',**{'x'+str(i):x for i,x in enumerate(xx)},**{'g'+str(i):np.array(g) for i,g in enumerate(gg)})

