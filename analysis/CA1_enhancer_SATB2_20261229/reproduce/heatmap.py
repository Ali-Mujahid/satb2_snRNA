from shared import *
import subprocess as sp,json
w=pd.read_pickle('gene.pkl')
el=pd.read_pickle('elements.pkl').set_index('element').loc[Path('order.txt').read_text().splitlines()]
v=np.load('masked.npy')
with gzip.open('all.matrix.gz','rt') as f:h=json.loads(next(f)[1:])
# Original element-centred matrix. Collapse only the three H3K27ac columns, keeping each control/signal track distinct.
for k,x in h.items():
 if type(x)==list and len(x)==5 and k!='group_boundaries' and k!='group_labels':h[k]=x[:3]
h['sample_boundaries']=[0,80,160,240];h['sample_labels']=['CA1 H3K27ac','CA1 IgG','WT SATB2']
for name,select,title in [('all_candidates',np.ones(len(el),bool),'Assigned distal windows'),('dual_support',el.H3_AB.values,'H3K27ac with intersecting WT SATB2 peaks')]:
 h['group_boundaries']=[0]+np.cumsum([(select&(el.set==l).values).sum() for l in labels]).tolist()
 h['group_labels']=['Superficial only','Deep only','Shared','Non-DE']
 matrix=D/(name+'.matrix.gz')
 with gzip.open(matrix,'wt') as f:
  f.write('@'+json.dumps(h)+'\n')
  for i in np.flatnonzero(select):
   row=el.iloc[i]
   f.write('\t'.join(map(str,[row.chrom,row.start,row.end,row.name,0,row.strand]))+'\t'+'\t'.join('%.7g'%x for x in v[i].ravel())+'\n')
 exe=R/'runtime/bin/plotHeatmap'
 tool=[sys.executable,str(exe)] if exe.exists() else ['plotHeatmap']
 sp.run(tool+['-m',str(matrix),'-out',str(D/(name+'.pdf')),'--plotTitle',title,'--sortRegions','descend','--sortUsingSamples','1','--sortUsing','mean','--colorMap','magma','Greys','viridis','--heatmapHeight','28','--heatmapWidth','5.5','--refPointLabel','Centre','--xAxisLabel','Distance from centre','--zMin','0','0','0','--zMax','40','40','10','--dpi','240','--regionsLabel','S','D','Both','Non-DE','--whatToShow','heatmap and colorbar','--missingDataColor','#dce2e7'],check=True)
 print(name,'finished')
