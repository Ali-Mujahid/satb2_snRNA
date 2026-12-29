from pathlib import Path
import os,subprocess as sp,sys,shutil,gzip,json,numpy as np
os.chdir(Path(__file__).resolve().parent)
P=Path('results/deepTools');B=Path('results/BED6')
def tool(name):
 local=Path('runtime/bin')/name
 return [sys.executable,str(local)] if local.exists() else [name]
def execute(cmd):
 print(' '.join(cmd),flush=True);sp.run(cmd,check=True)
gr=['Superficial_only','Deep_only','Shared','Neither']
rep=sorted(str(p) for p in Path('inputs').glob('GSM876551[123]_*.bw'))
assert len(rep)==3
for key,suffix,opt,flank,binsize in [
 ('Distal','distal/{}.nearest_dELS.bed',['reference-point','--referencePoint','center'],2000,50),
 ('TSS','{}.TSS_clean.bed',['reference-point','--referencePoint','TSS'],5000,100),
 ('Body','{}.body_clean.bed',['scale-regions','--regionBodyLength','5000'],3000,100)]:
 beds=[str(B/suffix.format(g)) for g in gr]
 gz=str(P/(key+'.matrix.gz'))
 if not Path(gz).is_file():
  execute(tool('computeMatrix')+opt+['-R']+beds+['-S']+rep+['-b',str(flank),'-a',str(flank),'--binSize',str(binsize),'--missingDataAsZero','--sortRegions','keep','-p','4','-o',gz,'--samplesLabel','CA1 pool 1','CA1 pool 2','CA1 pool 3'])
 with gzip.open(gz,'rt') as f:
  h=json.loads(f.readline()[1:])
  mat=np.array([line.split('\t')[6:] for line in f],float)
 print(key,mat.shape,h['group_boundaries'],np.percentile(mat,[50,90,95,98,99,99.9]),flush=True)
 assert np.all(np.diff(h['group_boundaries'])==[sum(1 for _ in open(b)) for b in beds])
 assert np.isfinite(mat).all()
 np.save(key+'.npy',mat)


 for fmt in ['pdf','png']:
  opts=['--refPointLabel','dELS centre'] if key=='Distal' else []
  extra=['--outFileSortedRegions',str(P/(key+'.sorted.bed'))] if fmt=='pdf' else []
  execute(tool('plotHeatmap')+['-m',gz,'-out',str(P/(key+'.heatmap.'+fmt)),'--dpi','300','--sortRegions','descend','--sortUsing','mean','--colorMap','magma','--zMin','0','--zMax','40','--heatmapHeight','27','--whatToShow','heatmap and colorbar','--heatmapWidth','5.2','--regionsLabel','Sup. only','D','Shared','Neither','--yAxisLabel','RPKM','--xAxisLabel','D = deep only    |    RPKM','--plotTitle','CA1 H3K27ac  |  '+{'Distal':'Nearest distal candidate per gene','TSS':'Transcription start sites','Body':'Scaled canonical transcripts'}[key],'--legendLocation','none','--interpolationMethod','bilinear']+opts+extra)
