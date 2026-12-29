from pathlib import Path
import os,json,gzip
import pandas as pd,numpy as np,pyBigWig
import matplotlib as mpl
mpl.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.backends.backend_pdf import PdfPages
from matplotlib import colors as mc
from matplotlib.patches import Rectangle
from matplotlib.lines import Line2D
os.chdir(Path(__file__).resolve().parent)
P=Path('results');T=P/'tables';F=P/'figures';F.mkdir(exist_ok=True)
def read(s):return pd.read_csv(T/(s+'.tsv'),sep='\t')
u=pd.read_pickle('u.pkl')
G=['Superficial_only','Deep_only','Shared','Neither']
names=['Superficial only','Deep only','Shared','Neither']
short=['Sup. only','Deep only','Shared','Neither']
col=['#C43854','#286DA4','#078578','#88949E']
ink='#112E3E';gray='#455F70';line='#D6E0E5'; teal='#067F7B';purple='#765296';gold='#DA8514'
keys=['d50_CA1','promoter_CA1','body_CA1']
regions=['Distal candidates','Promoters','Gene bodies']
mpl.rcParams.update({'font.family':'DejaVu Sans','axes.spines.right':False,'axes.spines.top':False,'axes.spines.left':False,'axes.edgecolor':line,'axes.labelcolor':gray,'axes.titlecolor':ink,'text.color':ink,'font.size':10,'xtick.color':gray,'ytick.color':gray,'xtick.major.size':0,'ytick.major.size':0,'svg.fonttype':'none','pdf.fonttype':42,'axes.linewidth':.8,'xtick.major.pad':7,'ytick.major.pad':5,'axes.titleweight':'bold','axes.labelsize':10,'axes.titlesize':13,'figure.dpi':110,'savefig.dpi':300})
pdf=PdfPages(P/'CA1_H3K27ac_report.pdf',metadata={'Title':'CA1 H3K27ac at genes responsive to Satb2 deletion','Author':'CA1 analysis'})
def text(x,y,s,fs=10,c=ink,b=False,ha='left',**kw):
 return fig.text(x,y,s,fontsize=fs,color=c,weight='bold' if b else 'normal',ha=ha,va='center',**kw)
def rule(y,x=.052,r=.95):fig.add_artist(Line2D([x,r],[y,y],color=line,lw=.9,transform=fig.transFigure))
def page(no,tag,title,sub):
 global fig
 fig=plt.figure(figsize=(13,8.35),facecolor='white')
 text(.052,.95,'SATB2    /    MOUSE CA1     •     '+tag.upper(),10,teal,True)
 text(.95,.95,f'{no:02d}   /   07',10,gray,True,'right')
 text(.052,.887,title,21.5,ink,True)
 text(.052,.83,sub,11,gray)
 rule(.794)
def save(name,foot):
 rule(.083);text(.052,.047,foot,9,gray);text(.95,.047,'mm10   /   GSE288333',9,teal,True,'right')
 pdf.savefig(fig);fig.savefig(F/(name+'.png'),dpi=300);fig.savefig(F/(name+'.svg'));fig.savefig(name+'_view.png',dpi=82);plt.close(fig)
def style(ax):
 ax.set_axisbelow(True);ax.grid(axis='y',color=line,alpha=.72,lw=.72);ax.tick_params(labelsize=9)
def qa(x):
 if x<.0001:return f'{x:.1e}'.replace('e-0','e−')
 return ('%.4f'%x).rstrip('0').rstrip('.')
def box(ax,values,pos,colors,width=.52):
 for v,j,c in zip(values,pos,colors):
  d=np.asarray(v.dropna())
  a=ax.boxplot([d],positions=[j],widths=width,whis=(5,95),patch_artist=True,showfliers=False,manage_ticks=False,boxprops={'facecolor':mc.to_rgba(c,.18),'edgecolor':c,'linewidth':1.5},whiskerprops={'color':c,'lw':1.1},capprops={'color':c,'lw':1.2},medianprops={'color':c,'lw':2.5})
  ax.text(j,np.percentile(d,95)+.75,f'{np.median(d):.2f}',ha='center',va='bottom',fontsize=9.6,color=c if c!=col[3] else gray,fontweight='bold')
 style(ax)
def leg(y):
 for i,x in enumerate([.188,.38,.54,.678]):
  text(x,y,'●',15,col[i]);text(x+.02,y,names[i],10,ink)
def label(ax,s):ax.set_title(s,loc='left',pad=13)
def footer_axis(ax):ax.spines['bottom'].set_visible(False);ax.set_xticks([]);ax.set_yticks([])
adj=read('adjusted_comparisons')
di=read('direction')
page(1,'Reference chromatin','Where is H3K27ac higher near CA1 response genes?',
 'RNA groups come from P60 cKO versus WT mice. H3K27ac comes from three independent CA1 pyramidal pools at about P105.')
for j,k in enumerate(keys):
 ax=fig.add_axes([.065+j*.309,.438,.262,.275]);label(ax,regions[j])
 vals=[u.loc[u.set==g,k] for g in G]
 box(ax,vals,range(4),col)
 ax.set_xticks(range(4),[f'{s}\n{v.count():,}' for s,v in zip(short,vals)],fontsize=9)
 ax.set_xlim(-.48,3.48);ax.set_ylim(0,[27,30,18][j]);ax.set_yticks([0,5,10,15,20,25] if j!=2 else [0,4,8,12,16])
 if not j:ax.set_ylabel('Mean signal per gene (RPKM)')
text(.052,.334,'Values above boxes are medians. Boxes show the middle 50%, whiskers the 5th–95th percentiles. Counts below are genes measured.',9.5,gray)
rule(.301)
text(.052,.262,'Adjusted comparisons with genes significant in neither sublayer',12,ink,True)
for j,s in enumerate(['Gene set','Distal candidates','Promoters','Gene bodies']):text([.052,.31,.535,.76][j],.219,s,10,gray,True)
for i,g in enumerate(G[:3]):
 y=.183-i*.036
 text(.052,y,names[i],10.5,col[i],True)
 for j,k in enumerate(keys):
  r=adj[(adj.metric==k)&(adj.A==g)&(adj.B=='Neither')].iloc[0]
  text(.31+j*.225,y,f'β {r.beta:+.3f}    q {qa(r.BH_q)}',10.4,ink if r.BH_q<.05 else gray,r.BH_q<.05)
save('01_Coverage','β is the adjusted difference in log₂(1 + RPKM). Benjamini–Hochberg correction covers 18 comparisons.')
page(2,'deepTools profiles','Promoters and distal elements show distinct signal profiles',
 'We averaged the three CA1 tracks for each gene before calculating the mean or median across genes in each set.')
leg(.75);profile=[]
for j,tag in enumerate(['TSS','Body','Distal']):
 with gzip.open(P/'deepTools'/(tag+'.matrix.gz'),'rt') as gf:h=json.loads(gf.readline()[1:])
 x=np.load(tag+'.npy').reshape(h['group_boundaries'][-1],3,-1).mean(1)
 for r,fn in enumerate([np.mean,np.median]):
  ax=fig.add_axes([.073+j*.307,.464-r*.298,.255,.197])
  if r==0:label(ax,['Canonical TSS','Scaled gene body','Nearest distal candidate'][j])
  for v in [[50],[30,80],[40]][j]:ax.axvline(v,color='#8199A7',ls=':',lw=1)
  for i,arr in reversed(list(enumerate(np.split(x,h['group_boundaries'][1:-1])))):
   vals=fn(arr,axis=0);coords=np.arange(len(vals))+.5
   ax.plot(coords,vals,color=col[i],lw=1.6 if i!=3 else 1.8,ls='--' if i==3 else '-')
   for k,v in enumerate(vals):profile.append([tag,G[i],len(arr),['mean','median'][r],k+1,v])
  ax.set_xlim(0,x.shape[1]);ax.set_ylim(0,[31,31,12][j] if r==0 else [27,27,10][j])
  ax.set_xticks([[0,50,100],[0,30,80,110],[0,40,80]][j],[['−5 kb','TSS','+5 kb'],['−3 kb','TSS','TES','+3 kb'],['−2 kb','Centre','+2 kb']][j])
  if j==0:ax.set_ylabel(['Mean RPKM','Median RPKM'][r])
  style(ax)
pd.DataFrame(profile,columns=['feature','group','genes','summary','bin_1based','RPKM']).to_csv(T/'profiles.tsv',sep='\t',index=False,float_format='%.7g')
save('02_Profiles','Profiles use strand-aware deepTools matrices. The distal summary on page 1 averages all eligible elements per gene.')
page(3,'RNA direction','Shared downregulated genes have higher reference H3K27ac',
 'Up and down refer to cKO versus WT RNA. The direction comparison excludes Grid2, which changes in opposite directions.')
for j,k in enumerate(keys):
 ax=fig.add_axes([.07+j*.307,.398,.254,.293]);label(ax,regions[j])
 vals=[u[(u.set==g)&(u.direction==d)][k] for g in G[:3] for d in ['up','down']]
 box(ax,vals,[0,.78,2,2.78,4,4.78],[purple,teal]*3,.57)
 ax.set_xlim(-.58,5.35);ax.set_ylim(0,[30,34,21][j]);ax.set_xticks([.39,2.39,4.39],short[:3],fontsize=9)
 if not j:ax.set_ylabel('Mean signal per gene (RPKM)')
 for i,g in enumerate(G[:3]):
  v=di[(di.metric==k)&(di.A==g+'_up')].iloc[0]
  ax.text(i*2+.39,.965,f'q {qa(v.BH_q)}',transform=ax.get_xaxis_transform(),ha='center',va='top',fontsize=9,fontweight='bold' if v.BH_q<.05 else 'normal')
text(.334,.297,'●  Up in cKO',11,purple,True);text(.51,.297,'●  Down in cKO',11,teal,True)
rule(.254);text(.052,.211,'The largest distal contrast occurs among genes changing in both sublayers.',13,ink,True)
text(.052,.166,'The median is 8.20 RPKM for 213 downregulated genes and 6.19 for 187 upregulated genes (adjusted q = 0.007).',11,gray)
text(.052,.125,'The contrast weakens after adjusting for promoter signal and IgG (q = 0.130). The data leave the regulatory mechanism open.',11,gray)
save('03_Direction','Boxes show quartiles and 5th–95th percentiles. Each q compares up versus down within one RNA set, corrected across nine tests.')
page(4,'Correlation','Distal H3K27ac correlates weakly with RNA fold change',
 'Gene-level Spearman correlations use all available estimates in the supplied sets. Each hexagon counts genes at similar values.')
cr=read('correlations');cmap=mc.LinearSegmentedColormap.from_list('dens',['#D1E4E9','#63ADAA','#127D82','#0B344C'])
for j,(g,k) in enumerate([('Superficial','S_log2FC'),('Deep','D_log2FC'),('SminusD','paired_SminusD')]):
 for r,kind in enumerate(['signed','absolute']):
  ax=fig.add_axes([.076+j*.302,.459-r*.302,.254,.208])
  a=u.dropna(subset=['d50_CA1',k]);z=a[k] if not r else a[k].abs()
  if not r:ax.set_title(['Superficial CA1','Deep CA1','Sublayer interaction'][j],loc='left',pad=8)
  xx=np.log2(1+a.d50_CA1);yy=np.arcsinh(z/.125)
  hx=ax.hexbin(xx,yy,gridsize=(44,29),mincnt=1,cmap=cmap,norm=mc.LogNorm(1,300),linewidths=0,extent=(0,7.5,0 if r else -4.5,4.5))
  limits=[0,.25,1,4] if r else [-4,-1,-.25,0,.25,1,4]
  ax.set_yticks(np.arcsinh(np.array(limits)/.125),[str(t) for t in limits]);ax.set_ylim(0 if r else -4.6,4.6);ax.set_xlim(0,7.5);ax.set_xticks(range(0,8))
  co=cr[(cr.scope=='all')&(cr.metric=='d50_CA1')&(cr.layer==g)&(cr.response==kind)].iloc[0]
  ax.text(.975,.96,f'ρ {co.rho:+.3f}   ·   n {co.n:,}',transform=ax.transAxes,ha='right',va='top',fontsize=9.2,fontweight='bold')
  if j==0:ax.set_ylabel('RNA log₂ fold change' if not r else '|RNA log₂ fold change|')
  if r:ax.set_xlabel('Distal log₂(1 + RPKM)')
  style(ax)
cb=fig.colorbar(hx,cax=fig.add_axes([.778,.723,.155,.014]),orientation='horizontal');cb.set_ticks([1,10,100,300],labels=['1','10','100','300']);cb.outline.set_visible(False);cb.ax.tick_params(labelsize=8);text(.711,.73,'Genes / bin',8.5,gray)
save('04_Correlations','RNA axes use an asinh transform with original units labelled. Interaction is the superficial minus deep genotype effect.')
page(5,'Specificity','Distal enrichment also appears in the dentate gyrus',
 'Each row compares a DEG set with genes significant in neither layer. Dots show adjusted estimates with 95% confidence intervals.')
sens=read('sensitivity');spec=read('specificity');ds=read('distal_sensitivity')
legpos=[.17,.392,.565]
for j in range(3):text(legpos[j],.752,'●   '+names[j],10.3,col[j],True)
for j,(tag,secondary) in enumerate([('d50','Distal candidates'),('promoter','Promoters')]):
 ax=fig.add_axes([.157+j*.469,.354,.287,.315]);label(ax,secondary)
 ax.axvline(0,color=gray,lw=1,ls='--')
 for m,sub in enumerate(['CA1','DG','CA1_IgG','logratio']):
  d=adj if sub=='CA1' else sens
  for i,g in enumerate(G[:3]):
   a=d[(d.scope=='all')&(d.A==g)&(d.B=='Neither')&(d.metric==tag+'_'+sub)].iloc[0]
   ax.plot([a.CI_low,a.CI_high],[3-m+.22-.22*i]*2,color=col[i],lw=1.55)
   ax.scatter(a.beta,3-m+.22-.22*i,s=34,facecolor=col[i] if a.BH_q<.05 else 'white',edgecolor=col[i],lw=1.5,zorder=4)
  if m<3:ax.axhline(2.5-m,color=line,lw=.7)
 ax.set_yticks([3,2,1,0],['CA1','Dentate gyrus','CA1 IgG','CA1 / IgG']);ax.set_xlim(-.25,.4);ax.set_ylim(-.5,3.5);ax.tick_params(labelsize=9);ax.set_xlabel('Adjusted difference on log₂ scale')
text(.052,.24,'What remains after accounting for genomic background?',13,ink,True)
text(.052,.193,'After adjusting for promoter and IgG signal, distal enrichment remains significant only for superficial-only DEGs (q = 0.004).',11,gray)
text(.052,.15,'No distal set contrast survives adjustment for local flanking signal. CA1 ranks exceed dentate ranks most clearly at shared-gene promoters.',10.6,gray)
text(.052,.109,'The paired genotype × sublayer test identifies RNA effects. Genes passing that test show no clear distal enrichment (q = 0.493).',10.6,gray)
save('05_Specificity','Filled points have q < 0.05 within the respective test family. The IgG ratio uses a +1 pseudocount in both tracks.')


e=pd.read_pickle('elements.pkl')
m=pd.read_pickle('genome.pkl'); tracks=read('tracks')
bw=[pyBigWig.open('inputs/'+url.split('/')[-1]) for url in tracks.URL]
def source(name):
 p=Path('inputs')/name
 return p if p.exists() else Path(os.environ.get("LISTS",Path.home()/"Downloads"))/name
loc=['St18','Pcdh10','Ptn','Grid2','Dok5','Grin1']
sel=u[u.symbol.isin(loc)]
exons={k:[] for k in sel.tx}
for ln in gzip.open(source('mm10.knownGene.gtf.gz'),'rt'):
 if '\texon\t' not in ln:continue
 tx=ln.split('transcript_id "')[1].split('"')[0]
 if tx in exons:
  v=ln.split('\t');exons[tx].append([int(v[3])-1,int(v[4])])
tracksOut=[]
for pg in range(2):
 page(6+pg,'Locus tracks', ['Examples from each DEG set','Opposite responses and a comparison gene'][pg],
  'The vertical line marks the canonical TSS. Gold bands mark assigned distal windows. All tracks within a locus use the same RPKM scale.')
 for j,g in enumerate(loc[pg*3:pg*3+3]):
  a=sel[sel.symbol==g].iloc[0];ch=a.chrom;c=int(a.tss);L=c-30000;R=c+30000
  order=G.index(a.set);color=col[order]
  ys=.745-j*.228
  text(.053,ys,g,15,color,True,fontstyle='italic')
  text(.16,ys,names[order]+('  ·  opposite' if g=='Grid2' else ''),10.5,ink,True)
  text(.385,ys,f'RNA log₂FC    S {a.S_log2FC:+.2f}     D {a.D_log2FC:+.2f}',10,gray)
  text(.95,ys,f'{ch}   {L+1:,} – {R:,}   ({a.strand})',9.4,gray,False,'right')
  yy=np.stack([b.values(ch,L,R,numpy=True).reshape(600,100).mean(1,dtype=float) for b in bw])
  vals=[yy[:3].mean(0),yy[3:7].mean(0),yy[7]]
  vmax=int(np.ceil(max(np.max(arr) for arr in vals)/10)*10)
  sub=e[(e.gene_id==a.name)&(e.distance<=50000)&(e.start<R)&(e.end>L)]
  xy=np.linspace(-30,30,601);xx=(xy[1:]+xy[:-1])/2
  for i in range(600):tracksOut.append([g,ch,L+i*100,L+i*100+100,*[v[i] for v in vals]])
  for k,(v,lab,cc) in enumerate(zip(vals,['CA1','DG','CA1 IgG'],[teal,purple,'#9AA4B1'])):
   ax=fig.add_axes([.13,ys-.056-.038*k,.794,.036])
   ax.set_xlim(-30,30);ax.set_ylim(0,vmax)
   for t in sub.itertuples():ax.axvspan((t.start-c)/1000,(t.end-c)/1000,color='#FFDE91',alpha=.83,lw=0)
   ax.stairs(v,xy,baseline=0,fill=True,color=cc,lw=.4)
   ax.plot(xx,v,color=cc,lw=.42)
   ax.axvline(0,color=ink,lw=.85,ls=':')
   ax.axhline(0,color=line,lw=.8);footer_axis(ax)
   text(.118,ys-.039-.038*k,lab,9,cc if k<2 else gray,True,'right')
   if not k:text(.93,ys-.037,'0–'+str(vmax),8.6,gray)
  ax=fig.add_axes([.13,ys-.153,.794,.017]);ax.set_xlim(-30,30);ax.set_ylim(0,1);footer_axis(ax)
  x0=(a.start-c)/1000;x1=(a.end-c)/1000
  ax.hlines(.5,x0,x1,color=ink,lw=1.3)
  for b1,b2 in exons[a.tx]:ax.add_patch(Rectangle(((b1-c)/1000,.13),max(.055,(b2-b1)/1000),.74,facecolor=ink))
  arr=np.arange(max(-30,x0)+1.2,min(30,x1),1.85)
  ax.scatter(arr,[.5]*len(arr),s=13,c=ink,marker='>' if a.strand=='+' else '<',lw=0)
  text(.118,ys-.144,"Gene",8.5,gray,False,'right')
  for px,lb in [(.13,'−30 kb'),(.527,'TSS'),(.924,'+30 kb')]:text(px,ys-.17,lb,8,gray,False,'center')
  if not len(sub):text(.143,ys-.144,'No assigned distal window in view',8,gray)
  if j!=2:rule(ys-.196)
 save(f'0{pg+6}_Tracks','100 bp means on genomic coordinates. Arrows mark transcription. Only the focal transcript is drawn. S = superficial, D = deep.')
for b in bw:b.close()
pd.DataFrame(tracksOut,columns=['symbol','chrom','start','end','CA1_mean','DG_mean','CA1_IgG']).to_csv(T/'example_tracks_100bp.tsv',sep='\t',index=False,float_format='%.7g')
pdf.close()
