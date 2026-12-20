from pathlib import Path
import matplotlib as mpl
mpl.use('Agg')
import matplotlib.pyplot as plt, numpy as np,pandas as pd
from matplotlib.lines import Line2D
from matplotlib.colors import LinearSegmentedColormap,Normalize
from matplotlib.backends.backend_pdf import PdfPages
from matplotlib.ticker import MaxNLocator
O=Path('outputs');F=O/'figures';F.mkdir(exist_ok=True)
def rd(n):return pd.read_csv(O/(n+'.tsv'),sep='\t')
S='#D13D52';D='#2378B6';T='#008577';N='#112E3E';M='#526C7A';G='#DBE5EB';W='#FFFFFF';P='#72449A';OCH='#BB671E'
C=['Grid2','St18','Ptn']
pal={'Deep side':D,'Middle':'#B3C5D0','Superficial side':S}
cm=LinearSegmentedColormap.from_list('ink',['#DCE5EB','#8DC7C2','#199589','#064B54'])
plt.rcParams.update({'font.family':'DejaVu Sans','font.size':10,'axes.spines.right':False,'axes.spines.top':False,'axes.edgecolor':'#A6B7C2','axes.labelcolor':N,'text.color':N,'xtick.color':M,'ytick.color':M,'axes.titleweight':'bold','axes.titlecolor':N,'axes.labelpad':7,'xtick.major.size':3,'ytick.major.size':3,'svg.fonttype':'none','pdf.fonttype':42,'axes.linewidth':.8,'figure.facecolor':'white','savefig.facecolor':'white'})
pdf=PdfPages(O/'CA1_figure_book.pdf')
def txt(x,y,s,fs=11,b=False,c=N,**kw):
 return fig.text(x,y,s,fontsize=fs,weight='bold' if b else 'normal',color=c,va='top',**kw)
def rule(x,xx,y,c=G,w=1):
 fig.add_artist(Line2D([x,xx],[y,y],color=c,lw=w,transform=fig.transFigure))
def page(num,section,title,sub,foot):
 global fig
 fig=plt.figure(figsize=(13.6,8.35))
 txt(.052,.957,f'SATB2    /    CA1      +      {section.upper()}',10,True,T)
 txt(.948,.957,'%02d'%num,11,True,T,ha='right')
 txt(.05,.904,title,22,True)
 txt(.052,.84,sub,11,False,M)
 rule(.052,.948,.79);rule(.052,.948,.085)
 txt(.052,.064,foot,9,False,M)
def done(name):
 pdf.savefig(fig);fig.savefig(F/(name+'.svg'));fig.savefig(F/(name+'.png'),dpi=320)
 fig.savefig('data/'+name+'.png',dpi=85);plt.close(fig)
def grid(ax):
 ax.set_axisbelow(True);ax.grid(axis='y',color=G,lw=.6)
def h(ax,s,c=N):ax.set_title(s,loc='left',pad=10,fontsize=12,color=c)
def zero(ax):
 ax.axhline(0,color='#9EB0BB',lw=.8,zorder=-2);ax.axvline(0,color='#9EB0BB',lw=.8,zorder=-2)
def note(ax,row,label,dx,dy,color=N,size=10):
 x,y=row;ax.scatter(x,y,color=color,s=51,edgecolor=W,linewidth=1,zorder=6)
 ax.annotate(label,(x,y),xytext=(dx,dy),textcoords='offset points',ha='left' if dx>=0 else 'right',va='center',color=color,fontsize=size,weight='bold',fontstyle='italic',zorder=8,bbox=dict(facecolor='white',pad=1.6,edgecolor='none',alpha=.93),arrowprops=dict(arrowstyle='-',lw=1,color=color,shrinkB=4))
d=rd('results');j=d[d.paired_estimate];e=rd('candidate_effects').set_index('gene');p=rd('per_mouse');m=rd('Allen_dorsal_cells');b=rd('section_markers');marker=['Satb2','Calb1','St18','Ndst4','Col11a1','Sox5']
page(1,'P60  •  saved DESeq2 effects','573 of 574 shared DEGs change in the same direction','Full lists include 1,775 superficial and 742 deep calls. Only genes with estimates in both layers are plotted. The diagonal marks equal effects.','Full cohort   /   6 WT and 6 cKO mice     •     Superficial C2 + C3, excluding C8     •     Deep C1 + C5     •     Calls use the original within-layer FDR < 0.05.')
for i,(l,r) in enumerate([(.078,4.95),(.536,1.9)]):
 ax=fig.add_axes([l,.197,.327,.533])
 zero(ax);ax.plot([-r,r],[-r,r],ls=(0,(4,4)),color=M,lw=1,zorder=0)
 for t,c,k,s in [('Neither','#B5C2CC',.33,4),('Deep only',D,.66,9),('Superficial only',S,.60,8),('Both',T,.82,10)]:
  a=j[j.call==t];ax.scatter(a.D_log2FoldChange,a.S_log2FoldChange,color=c,s=s,alpha=k,linewidths=0)
 ax.set(xlim=(-r,r),ylim=(-r,r),xlabel='Deep   ·   log₂(cKO / WT)',ylabel='Superficial   ·   log₂(cKO / WT)')
 ax.set_xticks(np.arange(-4,5,2) if i==0 else np.arange(-1.5,1.6,.5));ax.set_yticks(ax.get_xticks())
 h(ax,'All 13,347 paired estimates' if not i else 'Detail around zero')
 if i:
  for a,dx,dy in [('Grid2',-34,32),('Ptn',-30,-26),('St18',32,5),('Ndst4',50,3)]:
   note(ax,e.loc[a,['D_log2FoldChange','S_log2FoldChange']],a,dx,dy,P if a=='Grid2' else N)
 else:
  ax.text(.03,.94,'Spearman ρ = 0.563',transform=ax.transAxes,color=M)
for i,(name,col) in enumerate([('Both   574',T),('Superficial only   1,113',S),('Deep only   156',D),('Neither   11,504',M)]):
 txt([.076,.224,.438,.625][i],.123,'●  '+name,10,True,col)
txt(.945,.123,'In plot only',9,False,M,ha='right')
done('01_effects')

page(2,'P60  •  paired mouse profiles','Grid2 is higher in deep WT and superficial cKO pools','Each line joins the two sublayers from one mouse. Below, each dot shows that mouse’s superficial minus deep difference.','Joint DESeq2 size factors   /   13,347 genes     •     Boxes show the middle 50% of six mice. Whiskers use the 1.5 × IQR rule.     •     Hollow dots mark mice omitted from the subset.')
for i,name in enumerate(C):
 xx=.085+i*.304
 ax=fig.add_axes([xx,.452,.244,.268]);grid(ax)
 h(ax,name, N)
 v=p[p.gene==name].pivot(index='mouse',columns='layer',values='log2_plus1')
 a2=fig.add_axes([xx,.155,.244,.202]);grid(a2)
 low=min(.0,min(v.Superficial-v.Deep));hi=max(0.,max(v.Superficial-v.Deep));pad=max(.04,.13*(hi-low))
 for h0,grp in enumerate(['wt_','cKO_']):
  u=v[v.index.str.startswith(grp)].sort_index()
  k0=h0*2.7
  for k,(mouse,g) in enumerate(u.iterrows()):
   shift=(k-2.5)*.045;f=mouse not in ['cKO_1138','cKO_933','cKO_991']
   ax.plot([k0+shift,k0+1+shift],[g.Deep,g.Superficial],lw=1.35,c='#95A8B5',zorder=1)
   for a0,q,col in [(0,g.Deep,D),(1,g.Superficial,S)]:
    ax.scatter(k0+a0+shift,q,s=24,fc=col if f else W,ec=col,lw=1.15,zorder=2)
  diff=(u.Superficial-u.Deep).values
  a2.boxplot(diff,positions=[h0],widths=.52,patch_artist=True,showfliers=False,boxprops=dict(fc='#EEF3F5',ec='#A6B7C2'),medianprops=dict(color=N),capprops=dict(color=M),whiskerprops=dict(color=M))
  for k,(mouse,y0) in enumerate(zip(u.index,diff)):
   f=mouse not in ['cKO_1138','cKO_933','cKO_991'];c0=[N,T][h0]
   a2.scatter(h0+(k-2.5)*.052,y0,s=28,fc=c0 if f else W,ec=c0,lw=1.2,zorder=4)
 ax.set_xlim(-.48,4.18);ax.set_xticks([0,1,2.7,3.7],['Deep','Sup.','Deep','Sup.'])
 for t,c in zip(ax.get_xticklabels(),[D,S,D,S]):t.set_color(c)
 ax.margins(y=.12);ax.yaxis.set_major_locator(MaxNLocator(4))
 ax.axvline(1.85,color=G,lw=1)
 for xx0,txt0 in [(.21,'WT'),(.79,'cKO')]:ax.text(xx0,-.17,txt0,transform=ax.transAxes,ha='center',weight='bold')
 a2.set_xticks([0,1],['WT','cKO']);a2.set_xlim(-.62,1.62);a2.set_ylim(low-pad,hi+pad)
 a2.axhline(0,c=M,lw=1,ls='--');a2.yaxis.set_major_locator(MaxNLocator(4))
 if not i:ax.set_ylabel('log₂(normalised UMI + 1)');a2.set_ylabel('Superficial − deep')
done('02_paired_mice')

page(3,'P60  •  genotype by sublayer','Grid2 and St18 retain a sublayer interaction in both checks','Δ = (superficial − deep) in cKO minus (superficial − deep) in WT, on the log₂ scale. Positive values indicate a more positive cKO effect in superficial cells.','Wald intervals are pointwise 95% CIs. FDR is BH-adjusted across 13,347 genes per fit. Both checks reuse animals from the full cohort.')
ax=fig.add_axes([.138,.29,.42,.4])
show=['Grid2','St18','Ptn','Ndst4','Col11a1','Calb1']
ax.axvline(0,c=M,ls='--',lw=1)
for i,g in enumerate(show):
 row=e.loc[g]
 for name,offset,col in [('full',.12,N),('shared',-.12,T)]:
  x=row[name+'_log2FoldChange'];lo=row[name+'_low95'];hi=row[name+'_high95']
  ax.errorbar(x,5-i+offset,xerr=[[x-lo],[hi-x]],fmt='o',ms=6.4,color=col,mfc=col if row[name+'_padj']<.05 else W,lw=1.6,capsize=2.8)
ax.set_yticks(np.arange(6),show[::-1],fontstyle='italic',fontweight='bold',color=N);ax.set(xlim=(-.87,2.03),ylim=(-.5,5.5),xlabel='Interaction estimate   Δ  (log₂)');ax.spines['left'].set_visible(False)
txt(.078,.751,'●   All 12 mice',11,True,N);txt(.246,.751,'●   Shared partition, 6 WT + 3 cKO',11,True,T)
def fmt(x):return ('%.2g'%x) if x<.0001 else ('%.4f'%x).rstrip('0').rstrip('.')
for xx,tt in [(.645,'Full Δ'),(.737,'Full q'),(.84,'Subset q'),(.941,'limma q')]:txt(xx,.751,tt,10,True,M,ha='right')
for i,g in enumerate(show):
 yy=.69-(i+.5)*.4/6;row=e.loc[g]
 rule(.592,.945,yy-.032)
 for xx,st in zip([.645,.737,.84,.941],[f'{row.full_log2FoldChange:+.2f}',fmt(row.full_padj),fmt(row.shared_padj),fmt(row.limma_q)]): txt(xx,yy+.013,st,10,True if xx==.645 else False,N,ha='right')
txt(.078,.188,'247 genes pass in the full model. Of these, 145 also pass in the shared partition and 136 pass both sensitivity checks.',12,True)
txt(.078,.139,'The second check uses limma on within-mouse log differences. Open circles denote q ≥ 0.05. Ptn declines in both layers, with weaker evidence for a difference between them.',9.4,False,M)
done('03_interactions')

page(4,'WT spatial reference  •  matched sections','Dorsal CA1 across two wild-type brains','Six matched coronal levels per donor. We estimated relative depth from section coordinates along the curved CA1 band.','Allen ABC   /   Zhuang-ABCA-1 and -2, WT, P56–62 age range     •     Measured section coordinates, equal aspect ratio, dorsal up. Scale bars are 200 µm. AP is the CCF coordinate in mm.')
def phys(ax,u,what='band',size=8,bar=.20,local=False):
 x=u.x.to_numpy();y=u.y.to_numpy()
 if what=='band':col=u.band.map(pal).values; order=np.arange(len(u))
 else:
  z=u[what].values;order=np.argsort(z);col=cm(np.clip(z/(3 if not local else 2.8),0,1));col[z==0]=[.86,.89,.92,.78]
 ax.scatter(x[order],y[order],s=size,c=col[order],lw=0)
 span=(.81 if (x.max()-x.min())<.78 else 1.53) if local==False else 2.26
 if not local:span=1.53
 mx=(x.max()+x.min())/2;my=(y.max()+y.min())/2
 ax.set_xlim(mx-span/2,mx+span/2);height=.60 if not local else 1.18
 ax.set_ylim(my+height/2,my-height/2);ax.set_aspect('equal')
 ax.plot([mx+span*.45-bar,mx+span*.45],[my+height*.43]*2,color=N,lw=1.4)
 ax.set_axis_off()
for k,(lab,col) in enumerate(pal.items()):txt([.054,.225,.349][k],.755,'●  '+lab,10,True,col)
txt(.945,.755,'WT1   female   /   WT2   male',10,False,M,ha='right')
for i in range(6):
 for j0,don in enumerate(['WT1','WT2']):
  a=m[(m.pair==i+1)&(m.donor==don)];xx=.048+i%3*.308;yy=.459-.29*(i//3)-.14*j0
  ax=fig.add_axes([xx,yy+.075,.286,.135]);phys(ax,a,size=5)
  txt(xx+.009,yy+.224,f'{don}    ·    section {a.section.iloc[0]:03}    ·    AP {a.AP.median():.2f}',8.5,True,M)
done('04_dorsal_sections')

page(5,'WT spatial reference  •  measured RNA','Satb2 and St18 favour different sides of dorsal CA1','The same cells are shown in each row. Colours encode measured RNA after normalisation. The section pair shown is centred near AP 7.7 mm in the Allen CCF.','Zhuang-ABCA-1.088 and Zhuang-ABCA-2.041   /   Scale bars are 200 µm. Grey denotes zero counts. Ptn, Grid2, Lrmp, Trib2 and Peg10 were not assayed in this panel.')
for i,what in enumerate(['Satb2','St18','Ndst4','Calb1']):
 for j0,don in enumerate(['WT1','WT2']):
  a=m[(m.pair==5)&(m.donor==don)];xx=.134+.406*j0; yy=.582-.144*i
  if not i:txt(xx+.19,.758,f'{don}     /     {len(a)} cells',10.5,True,M,ha='center')
  ax=fig.add_axes([xx,yy,.39,.148]);phys(ax,a,what+'_log',size=9)
  if not j0:txt(.056,yy+.091,what,12,True,N,fontstyle='italic')
cb=fig.add_axes([.39,.105,.2,.012]);cbar=fig.colorbar(mpl.cm.ScalarMappable(norm=Normalize(0,3),cmap=cm),cax=cb,orientation='horizontal',ticks=[0,1,2,3]);cbar.outline.set_visible(False);cb.xaxis.set_ticks_position('top');cb.tick_params(labelsize=8,pad=1)
txt(.613,.124,'ln(1 + counts per 1,000 panel transcripts)   ·   clipped at 3',8.4,False,M)
done('05_physical_RNA')

page(6,'WT spatial reference  •  Scanpy','The expression map shows both depth and donor structure','One UMAP of 3,810 CA1–ProS glutamatergic cells in dorsal CA1. Depth and donor are overlaid after fitting. Distances are not anatomical.','30 PCs computed, 20 used   /   25 neighbours, minimum distance 0.45, seed 42. The four expression panels share a colour range from grey (zero) to dark teal (≥3 log-normalised units).')
for i,key in enumerate(['band','donor','Satb2','St18','Ndst4','Calb1']):
 xx=.053+.303*(i%3);yy=.449-.335*(i//3)
 ax=fig.add_axes([xx,yy,.28,.266])
 if key=='band' or key=='donor':
  cols=pal if key=='band' else {'WT1':P,'WT2':OCH}
  a=m.sample(frac=1,random_state=42);col=a[key].map(cols)
  for j0,(lab,c0) in enumerate(cols.items()):txt(xx+.008+.09*j0,yy+.01,'● '+lab.replace(' side',''),8.3,True,c0)
 else:
  a=m.sort_values(key+'_log');col=cm(np.clip(a[key+'_log'].values/3,0,1))
 ax.scatter(a.UMAP1,a.UMAP2,c=col,s=3.1,lw=0,alpha=.84)
 ax.set_aspect('equal',adjustable='datalim');ax.axis('off')
 txt(xx+.012,yy+.298,{'band':'Radial position','donor':'WT donor'}.get(key,key),11,True,N,fontstyle='italic' if i>1 else 'normal')
done('06_UMAP')

page(7,'WT spatial reference  •  marker detection','St18 is sparse and more often detected on the deep side','Each dot summarises one donor and radial band. Each box summarises six sections from a single donor. Sections from the same brain are repeated measurements.','MERFISH   /   Mean ln(1 + counts per 1,000 panel transcripts). Dot area gives the detection fraction. Box plots show section means, median and IQR. Lines link depths in one section.')
donm=rd('donor_markers')
ax=fig.add_axes([.147,.505,.61,.228])
for i,don in enumerate(['WT1','WT2']):
 for j0,lab in enumerate(pal):
  for k,key in enumerate(marker):
   g=donm.query('gene==@key and donor==@don and band==@lab').iloc[0]
   ax.scatter(k,5-i*3-j0,s=g.pct*4.5,c=[cm(min(g.mean_log1p_per1000/2,1))],edgecolor=M,lw=.38)
ax.set(xlim=(-.5,5.5),ylim=(-.5,5.5));ax.axhline(2.5,lw=1,c='#AABFC8');ax.set_axisbelow(True);ax.grid(color=G,lw=.5)
ax.set_yticks(range(6),[(don+'  '+lab.replace(' side','')) for don in ['WT1','WT2'] for lab in pal][::-1],size=9)
for t,c in zip(ax.get_yticklabels(),list(pal.values())[::-1]*2):t.set_color(c if c!=pal['Middle'] else M)
ax.set_xticks(range(6),marker,size=10,fontstyle='italic');ax.tick_params(length=0,pad=8)
for spine in ax.spines.values():spine.set_visible(False)
txt(.792,.734,'Detected cells',10,True)
for j0,val in enumerate([5,25,75]):
 fig.add_artist(Line2D([.806],[.678-.042*j0],marker='o',ms=np.sqrt(val*4.5),markerfacecolor=W,markeredgecolor=M,transform=fig.transFigure))
 txt(.832,.69-.042*j0,str(val)+'%',9)
txt(.792,.558,'Mean expression',9,True)
cb=fig.add_axes([.792,.509,.139,.017]);fig.colorbar(mpl.cm.ScalarMappable(norm=Normalize(0,2),cmap=cm),cax=cb,orientation='horizontal',ticks=[0,1,2]);cb.tick_params(labelsize=8)
for i,key in enumerate(['Satb2','St18','Ndst4','Calb1']):
 ax=fig.add_axes([.076+i*.227,.158,.18,.211]);grid(ax);h(ax,key)
 for k,don in enumerate(['WT1','WT2']):
  a=b.query('gene==@key and donor==@don').pivot(index='pair',columns='band',values='mean_log1p_per1000')[['Deep side','Superficial side']]
  x0=3*k
  for j0,r0 in enumerate(a.values):
   ax.plot([x0+(j0-2.5)*.043,x0+1+(j0-2.5)*.043],r0,color='#9FB5C0',lw=.8,alpha=.85)
  for j0,col in enumerate([D,S]):
   ax.boxplot(a.iloc[:,j0],positions=[x0+j0],widths=.52,showfliers=False,patch_artist=True,boxprops=dict(fc=col+'1F',ec=col),medianprops=dict(color=col),whiskerprops=dict(c=col),capprops=dict(c=col))
   ax.scatter(x0+j0+np.arange(-2.5,3)*.043,a.iloc[:,j0],s=13,color=col,zorder=4)
 ax.set_xticks([.5,3.5],['WT1','WT2']);ax.set_xlim(-.58,4.58);ax.set_ylim(bottom=-.05*ax.get_ylim()[1]);ax.yaxis.set_major_locator(MaxNLocator(4));ax.tick_params(labelsize=8)
 if not i:ax.set_ylabel('Section mean',size=9)
txt(.642,.425,'●  Deep side',9,True,D);txt(.754,.425,'●  Superficial side',9,True,S)
done('07_marker_summary')

page(8,'WT spatial reference  •  independent laminar atlas','Four markers place dorsal CA1 in its longitudinal context','Dorsal CA1 at HGEA level 82. All four maps use 1,501 cellular regions in the same section. The labels follow Supplementary Fig. 5.','Pachicano et al., Nature Communications (2025), Fig. 4 and Figs. S4–S5. The Fig. 4 CSV swaps Lrmp and Peg10 relative to S5. See the accompanying evidence note.')
lam=rd('Pachicano_CA1d_S5')
for i,gene in enumerate(['Lrmp','Ndst4','Trib2','Peg10']):
 xx=.052+i*.228
 ax=fig.add_axes([xx,.38,.213,.325])
 a=lam.sort_values(gene+'_log');v=a[gene+'_log'].values;col0=['#B57D0D','#7245A0','#148169','#BD4457'][i]
 cm1=LinearSegmentedColormap.from_list('roi',['#E1E9EB',col0]);cols=cm1(np.clip(v/2.5,0,1));cols[v==0]=[.84,.87,.89,.73]
 ax.scatter(a.x_um,a.y_um,s=3.1,c=cols,lw=0)
 ax.plot([2350,2850],[1190]*2,color=N,lw=1.5)
 ax.invert_yaxis();ax.set_aspect('equal');ax.axis('off')
 txt(xx+.009,.744,gene,13,True,col0,fontstyle='italic')
 txt(xx+.009,.698,f'{(v>0).sum():,} of 1,501 ROIs detected',9.4,False,M)
txt(.061,.411,'500 µm scale bars     /     Grey denotes zero signal. Darker colours show increasing ln(1 + exported value × ROI area / 100), capped at 2.5.',9,False,M)
rule(.052,.948,.36)
txt(.061,.325,'Dorsal landmarks',12,True)
txt(.061,.272,'Lrmp marks the more superficial layer and Ndst4 the deeper layer here.\\nTrib2 and Peg10 help distinguish more intermediate and ventral territories.'.replace('\\n','\n'),10,False,M,linespacing=1.65)
txt(.56,.325,'Use the local anatomy',12,True)
txt(.56,.272,'Ndst4 can occupy a more superficial position farther ventrally.\\nNo marker was used to split the Allen cells.'.replace('\\n','\n'),10,False,M,linespacing=1.65)
done('08_laminar_reference')

page(9,'WT cross-check  •  two technologies','WT sublayer differences agree for 353 of 494 genes','Each point compares the superficial minus deep contrast in six WT mice with the average spatial contrast in two WT MERFISH donors.','Descriptive agreement only   /   Matched Ensembl IDs. The 494 genes have two frozen estimates and an Allen measurement. Genotype effects cannot be tested in WT tissue alone.')
df=rd('WT_cross_atlas')
ax=fig.add_axes([.107,.203,.466,.505]);zero(ax)
col=np.where(df.WT_diff*df.spatial_mean>0,T,'#B2BFC9');ax.scatter(df.WT_diff,df.spatial_mean,c=col,s=15,lw=0,alpha=.64)
ax.set(xlim=(-4.4,3.8),ylim=(-1.45,1.05),xlabel='WT snRNA-seq   ·   mean paired log₂ difference',ylabel='WT MERFISH   ·   mean log-expression difference')
for name,(dx,dy) in {'Ndst4':(25,6),'Col11a1':(32,-12),'St18':(-15,-21),'Calb1':(25,12),'Satb2':(40,1),'Penk':(-19,12)}.items():
 a=df[df.gene==name].iloc[0];note(ax,(a.WT_diff,a.spatial_mean),name,dx,dy,size=9)
txt(.628,.726,'Spearman ρ = 0.573',17,True,T)
txt(.629,.661,'WT1    0.579            WT2    0.506',10.6,True,M)
txt(.629,.579,'Detection sensitivity',11,True)
for x,t in zip([.629,.764,.845,.92],['Min. per donor','Genes','Agree','ρ']):txt(x,.52,t,9,True,M)
for i,r in rd('WT_sensitivity').iterrows():
 y=.47-i*.052
 for x,t in zip([.629,.764,.845,.92],[str(int(r.iloc[0]))+'%',str(int(r.genes)),str(int(r.agree)),f'{r.rho:.2f}']):txt(x,y,t,10)
 rule(.629,.946,y-.033)
txt(.629,.233,'More frequently detected genes show closer agreement.\\nThe full comparison includes sparse genes.'.replace('\\n','\n'),9.5,False,M,linespacing=1.5)
done('09_WT_agreement')
page(10,'P60  •  individual clusters','Grid2 decreases in C2 and increases in C3','The pooled superficial increase masks opposing cluster responses. The deep decrease is strongest in C1.','Separate archived DESeq2 fits on the same mice. Bars are 95% Wald intervals. Filled dots indicate within-cluster BH q < 0.05. Each cluster has its own testing set.')
fits=rd('component_fits').set_index(['gene','cluster'])
comp=rd('composition_check').set_index(['gene','method'])
for i,gene in enumerate(['Grid2','St18','Ptn','Ndst4']):
 ax=fig.add_axes([.09+i*.227,.419,.173,.27])
 ax.axvline(0,c=M,ls='--',lw=.8)
 ax.set_ylim(-.5,3.55)
 for k,cl in enumerate(['C2','C3','C1','C5']):
  a=fits.loc[(gene,cl)];c=S if k<2 else D
  ax.errorbar(a.log2FoldChange,3-k,xerr=1.959964*a.lfcSE,fmt='o',ms=7,color=c,mfc=c if a.padj<.05 else W,capsize=3,linewidth=1.4)
 ax.set_xlim(-1.85,2.7);ax.set_xticks([-1,0,1,2]);ax.set_yticks([3,2,1,0],['C2','C3','C1','C5'])
 for j,label in enumerate(ax.get_yticklabels()):label.set_color(S if j<2 else D);label.set_fontweight('bold')
 ax.spines['left'].set_visible(False);ax.tick_params(axis='y',length=0);ax.set_xlabel('log₂(cKO / WT)')
 ax.set_title(gene,loc='left',pad=10,fontsize=14,fontstyle='italic',fontweight='bold')
 ax.axhline(1.5,color=G,lw=.8)
txt(.052,.302,'Does the balance of C2 and C3 explain the superficial Grid2 increase?',13,True)
txt(.052,.242,'C3 contributed 44% of superficial UMIs in WT and 51% in cKO on average. Holding the cluster weights constant across mice,',11)
txt(.052,.201,'Grid2 still rose superficially (+0.29) and fell in the deep pool (−0.88). Deep was higher in all six WT mice and superficial in all six cKO mice.',11)
txt(.052,.137,'This descriptive check uses mean log₂(1 + CPM) differences at fixed UMI weights. It cannot rule out changes in cell state or cluster assignment.',9,False,M)
done('10_component_clusters')
pdf.close()



