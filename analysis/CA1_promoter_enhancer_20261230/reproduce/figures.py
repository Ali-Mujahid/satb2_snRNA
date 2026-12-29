from regions import *
import matplotlib as mpl
mpl.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
from matplotlib.backends.backend_pdf import PdfPages
from matplotlib.patches import Rectangle
from matplotlib.colors import LinearSegmentedColormap
ink='#102E41';soft='#435E70';teal='#007B70';lg='#D6E2E7';gray='#697B8B';gold='#AD6716';plum='#75458E'
blue='#225F96'; rose='#BB3555';dn='#107B89';up='#BA3A67';bt='#683B83';ecl='#008776';pcl='#316FA6'
pal={'Promoter_only':pcl,'Enhancer_only':ecl,'Both':bt}
layers=['Superficial_only','Deep_only','Shared'];nm=['Superficial only','Deep only','Shared']
cl=[rose,blue,teal]
mpl.rcParams.update({'font.family':'DejaVu Sans','axes.spines.right':False,'axes.spines.top':False,'axes.spines.left':False,'axes.edgecolor':lg,'axes.labelcolor':soft,'axes.titlecolor':ink,'text.color':ink,'svg.fonttype':'none','pdf.fonttype':42,'font.size':10,'xtick.color':soft,'ytick.color':soft,'ytick.major.size':0,'xtick.major.size':0,'xtick.major.pad':5,'ytick.major.pad':5,'axes.titlesize':13,'axes.titleweight':'bold','savefig.dpi':300})
pdf=PdfPages(F/'CA1_promoters_and_enhancers.pdf')
def tx(x,y,s,fs=10,col=ink,b=False,ha='left',**kw):fig.text(x,y,s,fontsize=fs,color=col,ha=ha,va='center',weight='bold' if b else 'normal',**kw)
def rule(y,x=.05,end=.95):fig.add_artist(Line2D([x,end],[y,y],color=lg,lw=.8,transform=fig.transFigure))
def rect(x,y,w,h,c):fig.add_artist(Rectangle((x,y),w,h,transform=fig.transFigure,facecolor=c,edgecolor='none',zorder=-1))
def page(n,tag,title,sub):
 global fig
 fig=plt.figure(figsize=(13,8.35),facecolor='white')
 tx(.05,.95,'SATB2    /    MOUSE CA1     •     '+tag.upper(),10,teal,True)
 tx(.95,.95,f'{n:02d}   /   05',10,soft,True,'right')
 tx(.05,.888,title,21,ink,True);tx(.05,.831,sub,10.8,soft)
 rule(.795)
def save(name,foot):
 rule(.083);tx(.05,.047,foot,9,soft);tx(.95,.047,'CA1   /   mm10',9,teal,True,'right')
 pdf.savefig(fig);fig.savefig(V/(name+'.png'));fig.savefig(V/(name+'.svg'));fig.savefig(name+'_view.png',dpi=82);plt.close(fig)
def tabline(xs,y,vals,colors,bold=False,size=10.6):
 for i,(x,lab,c) in enumerate(zip(xs,vals,colors)):tx(x,y,str(lab),size,c,bold or (0<i<=4),'left' if i==0 else 'center')
w=read(T/'All_DEGs.tsv')
d=read(T/'Counts_eligible.tsv').set_index(['RNA_set','direction'])
a=read(T/'promoters.tsv.gz').set_index('gene_id')
p=np.load('profiles.npz');mp=dict(zip(p['id'],p['tracks']))
both=read(T/'Both_checked.tsv')
page(1,'WT peak overlap','614 DEGs have promoter support and 78 have distal support',
 'Both WT SATB2 files must overlap at the same bases within a region with CA1 H3K27ac support. Gene counts below are mutually exclusive.')
for x,cap,n,count,c in [(.05,'Promoter only',585,'309 up   /   275 down   /   1 opposite',pcl),(.39,'Enhancer only',49,'23 up   /   26 down',ecl),(.70,'Both regions',29,'15 up   /   14 down',bt)]:
 tx(x,.723,str(n),26,c,True)
 tx(x+.085,.727,cap,13,c,True);tx(x,.662,count,10.5,soft)
rule(.62)
xs=[.052,.313,.44,.56,.67,.77,.886]
labs=['RNA group','Eligible','Promoter only','Enhancer only','Both','Any hit','No joint hit']
cols=[soft,soft,pcl,ecl,bt,ink,gray]
tabline(xs,.578,labs,cols,True,10.4)
configs=[(k,v) for k in layers for v in ['up','down']]+[('Shared','opposite'),('All_DEGs','all')]
for i,(l,v) in enumerate(configs):
 r=d.loc[l,v]; y=.528-i*.048
 if i==7:rect(.05,y-.022,.9,.044,'#EAF2F4')
 elif i in [1,3]:rule(y-.023)
 lab='All eligible DEGs' if i==7 else nm[layers.index(l)]+('   ↑' if v=='up' else '   ↓' if v=='down' else '   ↕  Grid2')
 vals=[lab]+[f'{int(r[k]):,}' for k in ['included','P_only','E_only','both','either','no_joint_hit']]
 tabline(xs,y,vals,[ink if i==7 else cl[layers.index(l)]]+cols[1:],i==7,10.9)
tx(.05,.125,'RNA direction is cKO vs WT. Grid2 increases in superficial CA1 and decreases in deep CA1. Thirty DEGs failed promoter quality filters.',9.8,soft)
save('01_Overlap_by_direction','P60 RNA groups    •    Superficial C2+C3    /    Deep C1+C5    •    A promoter-only call may lack an assigned enhancer.')
page(2,'Comparison with non-DE genes','Promoter overlap is less frequent among DEGs',
 'Each comparison includes genes with H3K27ac support in the indicated region or regions. The denominators differ across rows.')
stat=read(T/'Association_tests.tsv')
q=stat[(stat.model=='primary')&(stat.contrast=='DEGs_vs_nonDE')].set_index('metric')
for x,s in [(.05,'Region'),(.254,'DEGs'),(.426,'Non-DE'),(.674,'Adjusted odds ratio'),(.915,'BH q')]:tx(x,.744,s,10.7,soft,True,ha='left' if x==.05 else 'center')
ax=fig.add_axes([.543,.459,.262,.245])
ax.set_xlim(.38,1.51);ax.set_ylim(-.5,2.5);ax.set_xticks([.5,.75,1,1.25,1.5],['0.5','0.75','1','1.25','1.5']);ax.set_yticks([])
ax.axvline(1,lw=1,color=soft,ls='--');ax.grid(axis='x',lw=.6,color=lg);ax.set_axisbelow(True)
for j,(k,cap,c) in enumerate(zip(['promoter','enhancer','both'],['Promoter','Enhancer','Both regions'],[pcl,ecl,bt])):
 r=q.loc[k];y=.459+.245*(2.5-j)/3
 tx(.05,y,cap,11.3,c,True)
 for x,hits,total in [(.254,r.hits1,r.n1),(.426,r.hits0,r.n0)]:
  tx(x,y+.011,f'{hits/total*100:.1f}%',11.1,ink,True,'center')
  tx(x,y-.015,f'{int(hits):,} / {int(total):,}',9.3,soft,False,'center')
 ax.plot([r.low,r.high],[2-j]*2,lw=2.3,color=c);ax.scatter(r.OR,2-j,s=60,c=c,zorder=3)
 tx(.843,y,f'{r.OR:.2f}',10.7,c,True,'center');tx(.915,y,['7.56 × 10⁻⁸','1.00','0.257'][j],10.1,ink,False,'center')
tx(.05,.401,'Intervals show 95% confidence limits. An odds ratio of 1 indicates equal adjusted odds of overlap.',10,soft)
rule(.36)
tx(.05,.31,'Why the promoter-only count needs context',14,ink,True)
tx(.05,.253,'Of 585 promoter-only DEGs, 211 have no assigned distal element and 19 have no assigned element above the H3K27ac threshold.',10.6)
tx(.05,.211,'The remaining 355 have at least one supported distal element without a common WT peak call.',10.6)
tx(.05,.145,'Among 1,149 DEGs with H3K27ac at both types of region, 355 have promoter-only support, 46 enhancer-only and 29 both.',10.3,teal,True)
save('02_Background_comparison','Models adjust for RNA abundance and transcript length, plus element count and distance for distal tests. See Association_tests.tsv.')
# Stranded promoter matrices for all 614 hits
page(3,'Promoter profiles','WT SATB2 and CA1 H3K27ac at 614 promoters',
 'Each row is one promoter with overlapping calls in both files. Within each RNA group, rows follow decreasing WT SATB2 signal.')
hits=w[w.P_dual.eq(True)].copy()
hits['rank']=hits.set.map(dict(zip(layers,range(3))))*2+hits.direction.map({'up':0,'down':1,'opposite':2})
hits=hits.sort_values(['rank','P_WT_SATB2','gene_id'],ascending=[True,False,True]).reset_index(drop=True)
assert len(hits)==614
m=np.stack([mp[g] for g in hits.gene_id])
order=hits[['gene_id','symbol','set','direction','neighbourhood','P_H3','P_IgG','P_WT_SATB2']].copy()
order.insert(0,'heatmap_row',range(1,len(order)+1));tab(order,'Promoter_heatmap_order.tsv')
def tablemat(arr,ids,name):
 z=pd.DataFrame(arr.reshape(len(arr),240),columns=[f'{s}_{b}' for s in ['H3','IgG','SATB2'] for b in range(-1975,2000,50)])
 z.insert(0,'gene_id',list(ids));tab(z,name+'.tsv.gz')
tablemat(m,hits.gene_id,'Promoter_matrix')
def heat(ax,z,k,divs):
 im=ax.imshow(z,aspect='auto',interpolation='nearest',cmap=['magma','Greys','viridis'][k],vmin=0,vmax=[40,40,10][k],extent=[-2,2,len(z),0],rasterized=True)
 ax.set_yticks([]);ax.set_xticks([-2,0,2],['−2','0','+2']);ax.tick_params(labelsize=8);ax.axvline(0,color='#879CAB' if k==1 else 'white',lw=.45,alpha=.64,ls=':')
 if len(z)==29:
  ax.get_xticklabels()[0].set_ha('left');ax.get_xticklabels()[-1].set_ha('right')
 for i in divs:ax.axhline(i,color='#96ACB9' if k==1 else 'white',lw=.6)
 return im
hs=['H3K27ac','IgG','WT SATB2'];divs=hits.groupby('rank').size().cumsum().values[:-1]
for j in range(3):
 x=.233+j*.234
 ax=fig.add_axes([x,.212,.211,.49]);im=heat(ax,m[:,j,:],j,divs)
 tx(x+.105,.755,'CA1 '+hs[j] if j<2 else hs[j],11.4,ink,True,'center')
 tx(x+.105,.723,'0–40 RPKM' if j<2 else '0–10 native units',9.4,soft,False,'center')
 cb=fig.colorbar(im,cax=fig.add_axes([x,.146,.211,.013]),orientation='horizontal',ticks=[0,20,40] if j<2 else [0,5,10])
 cb.outline.set_visible(False);cb.ax.tick_params(labelsize=8,length=0,pad=2)
for i,(l,direction) in enumerate(configs[:-1]):
 ix=hits[(hits.set==l)&(hits.direction==direction)].index
 y=.702-(ix.min()+len(ix)/2)*.49/614
 c=cl[layers.index(l)];cap=nm[layers.index(l)]+' '+('↑' if direction=='up' else '↓')+'   '+str(len(ix))
 if i==6:cap='Grid2  ↕   1';y=.196
 tx(.213,y,cap,9.6,c,True,'right')
for r in hits[hits.neighbourhood=='Both'].index:
 y=.702-(r+.5)*.49/614;rect(.921,y-.00073,.01,.00146,bt)
tx(.94,.455,'29 with distal support',9.3,bt,True,'center',rotation=90)
save('03_Promoter_heatmaps','Gene strand aligned    •    Distance from TSS in kb    •    50 bp bins    •    Colour scales are capped for display. Purple ticks mark dual-site genes.')

page(4,'Paired regions','29 DEGs have support at a promoter and an enhancer',
 'Each gene appears once. For genes with multiple joint distal hits, the example with the highest mean H3K27ac is shown.')
eh=read(T/'All_DEG_enhancers_with_support.tsv')
show=eh[eh.neighbourhood=='Both'].sort_values(['CA1','element'],ascending=[False,True]).drop_duplicates('gene_id').set_index('gene_id').loc[both.gene_id]
assert (show.symbol.values==both.symbol.values).all()
handles=[pyBigWig.open(str(z)) for z in bw]
def binned(c,l,r,b):
 z=np.stack([f.values(c,int(l),int(r),numpy=True).reshape(-1,b).mean(axis=1,dtype=float) for f in handles])
 return np.stack([z[:3].mean(axis=0),z[3],z[4]])
def align(x):
 v=binned(x.chrom,x.mid-2000,x.mid+2000,50)
 return v if x.strand=='+' else v[:,::-1]
M=np.stack([mp[g] for g in both.gene_id]);N=np.stack([align(r) for r in show.itertuples()])
assert np.allclose(N[:,0,35:45].mean(1),show.CA1,atol=.0001)
tablemat(N,both.gene_id,'Displayed_distal_matrix')
tab(show[['symbol','set','direction','chrom','start','end','element','distance','CA1','CA1_IgG','AB_bp']].reset_index(),'Paired_heatmap_order.tsv')
bounds=np.flatnonzero(both.set.values[:-1]!=both.set.values[1:])+1
y0=.189;hh=.475
for j,(left,arr,cap,c) in enumerate([(.244,M,'Promoter  /  centred at TSS',pcl),(.583,N,'Enhancer  /  centred at midpoint',ecl)]):
 tx(left+.149,.753,cap,11.3,c,True,'center')
 for k in range(3):
  x=left+k*.102
  ax=fig.add_axes([x,y0,.096,hh]);im=heat(ax,arr[:,k,:],k,bounds)
  tx(x+.048,.709,hs[k],9.5,ink,True,'center');tx(x+.048,.683,'0–40' if k<2 else '0–10',8.4,soft,False,'center')
for x,cap in [(.05,'RNA group'),(.141,'Gene'),(.923,'kb to TSS')]:tx(x,.689,cap,9.3,soft,True,'center' if x>.9 else 'left')
for i,r in both.iterrows():
 y=y0+hh*(1-(i+.5)/29);j=layers.index(r['set'])
 tx(.05,y,['Sup.','Deep','Shared'][j]+('  ↑' if r.direction=='up' else '  ↓'),8.1,cl[j],True)
 tx(.141,y,r.symbol+(' *' if r.symbol=='Gse1' else ''),8.1,ink,False,'left',fontstyle='italic')
 tx(.925,y,f'{show.iloc[i].distance/1000:.1f}',8.2,soft,False,'center')
tx(.05,.116,'* Gse1 shares a peak across the two windows. The other 28 genes have at least one pair of regions supported by distinct peaks.',9.9,soft)
save('04_Paired_regions','Distances in kb    •    H3K27ac and IgG in RPKM, SATB2 in native units    •    All 58 distal windows appear in Both_site_checks.tsv.')
page(5,'Example loci','Three patterns of WT SATB2 overlap',
 'A and B are the two peak files. Shading marks the promoter (4 kb) or the distal element window (500 bp). Each panel spans 6 kb.')
rows=[]
Ab,Bb=filtered();peaks=[genome(Ab),genome(Bb)]
for j,g in enumerate(['App','Ptn','Alcam']):
 r=w[w.symbol==g].iloc[0]
 target=elem[(elem.gene_id==r.gene_id)&elem.H3_support].sort_values(['H3_AB','CA1'],ascending=False).iloc[0]
 top=.748-.222*j
 tx(.05,top,g,13.2,ink,True,fontstyle='italic')
 tx(.136,top,r.neighbourhood.replace('_',' '),11.1,pal[r.neighbourhood],True)
 tx(.31,top,nm[layers.index(r['set'])]+'   '+r.direction+' in cKO',10.3,soft)
 tx(.95,top,f'{target.element}   /   {target.distance/1000:.1f} kb to TSS',9.7,soft,False,'right')
 info=[]
 for cen in [int(a.loc[r.gene_id,'anchor']),int(target.mid)]:
  l=cen-3000;u=cen+3000
  z=binned(r.chrom,l,u,25);info.append((cen,l,u,z))
 mx=[max(10,np.ceil(max(np.max(z[:2]) for _,_,_,z in info)/10)*10)]*2+[max(5,np.ceil(max(z[2].max() for _,_,_,z in info)/5)*5)]
 for col,(cen,l,u,z) in enumerate(info):
  x=.127+.424*col;delta=2000 if col==0 else 250
  for ii in range(240):rows.append([g,['Promoter','Enhancer'][col],r.chrom,l+25*ii,l+25*(ii+1),*z[:,ii]])
  for k,(vals,color) in enumerate(zip(z,[teal,gray,plum])):
   ax=fig.add_axes([x,top-.058-.03*k,.383,.028]);ax.set_xlim(l,u);ax.set_ylim(0,mx[k]);ax.axis('off')
   ax.axvspan(cen-delta,cen+delta,color='#DAEAF6' if col==0 else '#CAF1E7',lw=0)
   ax.stairs(vals,np.arange(l,u+1,25),fill=True,color=color,lw=.4)
   ax.axhline(0,color=lg,lw=.85)
   if col==0:
    tx(.118,top-.044-.03*k,hs[k],8.4,color,True,'right')
   if col==1:tx(.941,top-.044-.03*k,str(int(mx[k])),8.3,soft)
  ax=fig.add_axes([x,top-.148,.383,.026]);ax.set_xlim(l,u);ax.set_ylim(0,2);ax.axis('off')
  ax.axvspan(cen-delta,cen+delta,color='#DAEAF6' if col==0 else '#CAF1E7',lw=0)
  for k,pk in enumerate(peaks):
   for s,t in crop(pk,r.chrom,l,u):ax.add_patch(Rectangle((s,1.15-k),t-s,.7,color=['#163C58','#717CA4'][k],lw=0))
   tx(x-.008,top-.128-.013*k,'AB'[k],7.9,soft,True,'right')
  ok=bool(r.P_dual) if col==0 else bool(target.H3_AB)
  tx(x,top-.171,('Promoter' if col==0 else 'Enhancer')+('  •  joint hit' if ok else '  •  no joint hit'),9,([pcl,ecl][col] if ok else soft),True)
  tx(x+.383,top-.171,f'{r.chrom}    {l+1:,}–{u:,}',8.5,soft,False,'right')
 if j<2:rule(top-.196)
tab(pd.DataFrame(rows,columns=['symbol','region','chrom','start','end','H3','IgG','WT_SATB2']),'Track_bins.tsv')
for f in handles:f.close()
save('05_Example_tracks','25 bp bins    •    Matching scales within each gene    •    H3K27ac and IgG in RPKM, SATB2 in native units    •    Genomic coordinates increase to the right.')
pdf.close()
fig=plt.figure(figsize=(10.8,5.8),facecolor='white')
tx(.032,.934,'WT SATB2 overlap at H3K27ac-supported regions',17.2,ink,True)
tx(.033,.86,'Proportion of eligible CA1 DEGs with promoter, enhancer or dual support',10.7,soft)
ax=fig.add_axes([.25,.195,.411,.566])
barrows=[d.loc[l,v] for l,v in configs[:6]]
yp=[5.55,4.55,3.28,2.28,1.01,.01]
ax.set_xlim(0,45);ax.set_ylim(-.6,6.15);ax.set_yticks([])
ax.set_xticks(np.arange(0,46,10),[f'{k}%' for k in range(0,46,10)])
ax.set_axisbelow(True);ax.grid(axis='x',color=lg,lw=.75)
offs=np.zeros(6)
for k,c in zip(['P_only','E_only','both'],[pcl,ecl,bt]):
 z=np.array([r[k]/r.included*100 for r in barrows])
 ax.barh(yp,z,left=offs,color=c,height=.62,lw=0)
 offs+=z
for x,cap,c in zip([.716,.825,.936],['Promoter only','Enhancer only','Both'],[pcl,ecl,bt]):
 tx(x,.799,cap,8.5,c,True,'center')
for j,(l,v) in enumerate(configs[:6]):
 y=.195+.566*(yp[j]+.6)/6.75
 tx(.032,y,nm[j//2]+('  ↑' if j%2==0 else '  ↓'),10.3,cl[j//2],True)
 tx(.233,y,f'n = {barrows[j].included:.0f}',9,soft,False,'right')
 for x,k,c in zip([.716,.825,.936],['P_only','E_only','both'],[pcl,ecl,bt]):
  tx(x,y,str(int(barrows[j][k])),11,c,True,'center')
tx(.033,.085,'Values at right are exclusive gene counts. Arrows indicate cKO vs WT. Grid2 has opposite signs and is listed separately.',9.4,soft)
tx(.033,.04,'A promoter-only call includes genes without an assigned distal element. A hit requires both WT peak files at the same site.',9.4,soft)
for ext in ['.png','.svg','.pdf']:fig.savefig(V/('Directional_bars'+ext))
fig.savefig('bars_view.png',dpi=92)
plt.close(fig)
print('Done')
