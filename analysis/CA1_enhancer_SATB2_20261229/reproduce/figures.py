from shared import *
import matplotlib as mpl
mpl.use('Agg')
import matplotlib.pyplot as plt,pyBigWig
from matplotlib.lines import Line2D
from matplotlib.backends.backend_pdf import PdfPages
from matplotlib.patches import Rectangle
from matplotlib.colors import to_rgba,LinearSegmentedColormap
from statsmodels.stats.proportion import proportion_confint
w=pd.read_pickle('gene.pkl')
el=pd.read_pickle('elements.pkl')
rna=pd.read_pickle('rna.pkl')
prof=read(T/'profiles.tsv')
pro=read(T/'promoter_profiles.tsv')
co=read(T/'overlap_counts.tsv').set_index('group')
adj=read(T/'reference_models.tsv')
di=read(T/'direction_models.tsv')
cmp=read(T/'expression_stratified_tests.tsv')
qcmp=read(T/'expression_interactions.tsv')
ink='#102E41';soft='#435E70';teal='#007B70';lg='#D6E2E7';gray='#697B8B';gold='#BD781B';plum='#80558B'
cs=['#CB3656','#2769A4',teal,gray];dn='#107B89';up='#BA3A67'
mpl.rcParams.update({'font.family':'DejaVu Sans','axes.spines.right':False,'axes.spines.top':False,'axes.spines.left':False,'axes.edgecolor':lg,'axes.labelcolor':soft,'axes.titlecolor':ink,'text.color':ink,'svg.fonttype':'none','pdf.fonttype':42,'font.size':10,'xtick.color':soft,'ytick.color':soft,'ytick.major.size':0,'xtick.major.size':0,'xtick.major.pad':7,'ytick.major.pad':5,'axes.titlesize':13,'axes.titleweight':'bold','savefig.dpi':300})
pdf=PdfPages(F/'CA1_enhancers_and_SATB2.pdf')
def tx(x,y,s,fs=10,col=ink,b=False,ha='left',**kw):fig.text(x,y,s,fontsize=fs,color=col,ha=ha,va='center',weight='bold' if b else 'normal',**kw)
def rule(y,x=.05,end=.95):fig.add_artist(Line2D([x,end],[y,y],color=lg,lw=.9,transform=fig.transFigure))
def page(n,tag,title,sub):
 global fig
 fig=plt.figure(figsize=(13,8.35),facecolor='white')
 tx(.05,.95,'SATB2    /    MOUSE CA1     •     '+tag.upper(),10,teal,True)
 tx(.95,.95,f'{n if n<=2 else (3 if n==10 else n+1):02d}   /   10',10,soft,True,'right')
 tx(.05,.886,title,21.5,ink,True);tx(.05,.83,sub,10.8,soft)
 rule(.794)
def save(name,foot):
 rule(.083);tx(.05,.047,foot,9,soft);tx(.95,.047,'CA1   /   mm10',9,teal,True,'right')
 pdf.savefig(fig);fig.savefig(V/(name+'.png'));fig.savefig(V/(name+'.svg'));fig.savefig(name+'_view.png',dpi=81);plt.close(fig)
def style(ax):
 ax.set_axisbelow(True);ax.grid(axis='y',color=lg,lw=.75,alpha=.72);ax.tick_params(labelsize=9)
def title(ax,s):ax.set_title(s,loc='left',pad=11)
def qstr(x):
 if x<.0001:return f'{x:.2g}'.replace('e-0','e−')
 return ('%.4f'%x).rstrip('0').rstrip('.')
def box(ax,d,nms,colors,top,step=5,fs=9.6):
 for i,(vals,c) in enumerate(zip(d,colors)):
  z=vals.dropna().values
  ax.boxplot(z,positions=[i],widths=.52,whis=(5,95),patch_artist=True,showfliers=False,manage_ticks=False,boxprops={'facecolor':to_rgba(c,.18),'edgecolor':c,'linewidth':1.5},whiskerprops={'color':c,'lw':1.25},capprops={'color':c,'lw':1.25},medianprops={'color':c,'lw':2.5})
  ax.text(i,np.percentile(z,95)+top*.028,f'{np.median(z):.2f}',ha='center',va='bottom',fontsize=fs,color=c,fontweight='bold')
 ax.set_xticks(range(len(d)),[s+'\n'+f'{a.count():,}' for s,a in zip(nms,d)])
 ax.set_xlim(-.5,len(d)-.5);ax.set_ylim(0,top);ax.set_yticks(np.arange(0,top+.001,step));style(ax)
def profile(ax,groups,cols,igs='all',top=12,field='mean',data=prof,lower=0):
 ax.axvspan(-.25,.25,facecolor='#F5E9CD',alpha=.6);ax.axvline(0,color='#9F9075',ls=':',lw=.85)
 for g1,c in reversed(list(zip(groups,cols))):
  x=data[(data.group==g1)&(data.track=='H3K27ac')]
  ax.plot(x.distance_bp/1000,x[field],lw=1.75,color=c)
 ix=data[(data.group.isin(groups if igs=='all' else igs))&(data.track=='IgG')]
 if field=='mean':
  pooled=(ix[field]*ix.genes).groupby(ix.distance_bp).sum()/ix.groupby('distance_bp').genes.sum()
  ax.plot(pooled.index/1000,pooled.values,color='#273F4B',lw=1.45,ls=(0,(4,2)))
 ax.set_xticks([-2,-1,0,1,2],['−2','−1','Centre','1','2']);ax.set_xlim(-2,2);ax.set_ylim(lower,top);style(ax)
def legend(xy,cols,strings):
 for x,c,t in zip(xy,cols,strings):tx(x,.745,'●  '+t,10,c,True)
def comp(j,metric='d50_CA1'):return adj[(adj.metric==metric)&(adj.A==labels[j])&(adj.B=='Neither')].iloc[0]
page(1,'Distal chromatin','H3K27ac at candidate distal enhancers in CA1',
 'The RNA groups come from P60 cKO versus WT mice. All groups use the same three external CA1 H3K27ac pools and one CA1 IgG track.')
legend([.105,.319,.484,.618,.769],cs+[ink],names+['IgG  – – –'])
ax=fig.add_axes([.09,.373,.369,.305]);title(ax,'Signal per gene')
box(ax,[w.loc[w.set==k,'d50_CA1'] for k in labels],['Sup. only','Deep only','Shared','Non-DE'],cs,26);ax.set_ylabel('H3K27ac (RPKM)')
ax=fig.add_axes([.566,.373,.364,.305]);title(ax,'Mean profile across assigned elements');profile(ax,labels,cs);ax.set_xlabel('Distance from candidate centre (kb)');ax.set_ylabel('Mean signal (RPKM)')
tx(.05,.262,'Gene set',10,soft,True)
for x,t in zip([.32,.471,.607,.785],['Input genes','Genes measured','Median RPKM','Adjusted q vs non-DE']):tx(x,.262,t,10,soft,True)
for j,k in enumerate(labels):
 y=.221-j*.035;s=co.loc[k];tx(.05,y,names[j],10.6,cs[j],True)
 for x,t in zip([.32,.471,.607,.785],[f'{s.genes:,.0f}',f'{s.assigned:,.0f}',f'{w.loc[w.set==k,"d50_CA1"].median():.2f}',qstr(comp(j).BH_q) if j<3 else 'Reference']):tx(x,y,t,10.5,ink,j<3 and comp(j).BH_q<.05)
save('01_Distal_box_and_profile','Gold marks the central 500 bp. Each gene has equal weight. Boxes show quartiles and medians, with 5th–95th percentile whiskers.')
page(2,'Reading the evidence','The deep-only estimate is similar but less precise',
 'The deep-only group has 108 measured genes versus 826 superficial-only. Both point estimates are positive and almost identical.')
for j,k in enumerate(['d50_CA1','promoter_CA1']):
 ax=fig.add_axes([.168+.459*j,.405,.302,.277]);title(ax,['Distal candidates','Promoters, TSS ±2 kb'][j])
 ax.axvline(0,ls='--',color=gray,lw=1)
 for i in range(3):
  v=comp(i,k);y=2-i
  ax.plot([v.CI_low,v.CI_high],[y,y],lw=2,color=cs[i])
  ax.scatter(v.beta,y,facecolor=cs[i] if v.BH_q<.05 else 'white',edgecolor=cs[i],s=64,lw=1.8,zorder=4)
  ax.text(v.beta,y+.25,f'β {v.beta:+.3f}   q {qstr(v.BH_q)}',color=ink,fontsize=9.5,ha='center')
 ax.set_xlim(-.115,.35);ax.set_ylim(-.45,2.63);ax.set_yticks([2,1,0],names[:3]);ax.set_xticks([-.1,0,.1,.2,.3]);ax.set_xlabel('Adjusted difference vs non-DE, log₂(1 + RPKM)');ax.tick_params(labelsize=9)
tx(.05,.286,'Direct comparison of superficial-only and deep-only genes',13,ink,True)
tx(.05,.237,'The adjusted distal difference is −0.023 (95% CI −0.180 to +0.133, q = 0.822). The data do not establish a sublayer difference.',10.9,soft)
tx(.05,.176,'Shared genes show the clearest promoter association',13,ink,True)
tx(.05,.13,'The median promoter signal is 11.66 RPKM for shared genes and 9.86 for non-DE genes (q = 0.0000428).',10.9,soft)
save('02_Distal_and_promoter_effects','Lines show pointwise 95% confidence intervals. Filled dots pass q < 0.05 after correction across 18 contrasts.')
page(10,'Promoter shape','Shared DEGs show broader signal around the start site',
 'We split the ±2 kb promoter window into three regions after aligning all genes by transcriptional strand. These are exploratory comparisons.')
legend([.105,.319,.484,.618,.769],cs+[ink],names+['IgG  – – –'])
ax=fig.add_axes([.09,.386,.385,.29]);title(ax,'Mean promoter profile')
ax.axvspan(-.25,.25,facecolor='#F5E9CD',alpha=.7)
for m1,lab in enumerate(labels):
 p=pro[(pro.group==lab)&(pro.track=='H3K27ac')]
 ax.plot(p.distance_bp/1000,p['mean'],color=cs[m1],lw=1.65)
a=pro[(pro.group.isin(labels))&(pro.track=='IgG')]
zz=(a['mean']*a.genes).groupby(a.distance_bp).sum()/a.groupby('distance_bp').genes.sum()
ax.plot(zz.index/1000,zz.values,color=ink,ls='--',lw=1.45)
ax.axvline(0,color=gray,lw=.8,ls=':');ax.set_xlim(-2,2);ax.set_ylim(0,30)
ax.set_xticks([-2,-1,0,1,2],['−2','−1','TSS','1','2']);ax.set_xlabel('Position relative to TSS (kb)');ax.set_ylabel('Mean RPKM');style(ax)
ax=fig.add_axes([.59,.386,.345,.29]);title(ax,'Median signal in each region')
ss=read(T/'promoter_segments.tsv')
for ii,reg in enumerate(['upstream','core','downstream']):
 row=ss[ss.region==reg]
 vals=[float(row.loc[row.set==k,'median_DEG'].iloc[0]) for k in labels[:3]]+[row.median_NonDE.iloc[0]]
 for j,x in enumerate(vals):
  ax.bar(ii+(j-1.5)*.198,x,width=.168,color=cs[j])
ax.set_xticks([0,1,2],['Upstream\n−2 to −0.25 kb','Core\n±0.25 kb','Downstream\n+0.25 to +2 kb']);ax.set_ylabel('Median RPKM');ax.set_ylim(0,22);style(ax)
tx(.05,.268,'The wider window and the central peak answer different questions.',13,ink,True)
tx(.05,.217,'Shared genes have lower signal in the central 500 bp than non-DE genes (15.98 vs 19.69 RPKM). On either side, the pattern reverses.',10.5,soft)
tx(.05,.169,'The largest difference lies downstream (11.96 vs 8.64 RPKM, q = 5.58 × 10⁻¹²). Deep-only genes also have higher downstream signal',10.5,soft)
tx(.05,.13,'(10.60 vs 8.64, q = 0.0064). This region can include transcribed DNA. Its signal alone cannot identify a distal enhancer.',10.5,soft)
save('02b_Promoter_shape','Gold marks the central 500 bp. Results use canonical transcript start sites. The nine segment contrasts form a separate test family.')
page(3,'RNA direction','Which response groups have higher distal H3K27ac?',
 'Up and down refer to RNA in cKO versus WT. Non-DE genes are split by mean reference CA1 nuclear RNA abundance.')
legend([.096,.239,.418,.607,.784],[up,dn,teal,gold,ink],['Up in cKO','Down in cKO','TPM > 5','TPM < 5','IgG  – – –'])
for j,k in enumerate(labels):
 x=.076+.226*j
 groups=[k+'_up',k+'_down'] if j<3 else ['nonDE_above5','nonDE_below5']
 colors=[up,dn] if j<3 else [teal,gold]
 ax=fig.add_axes([x,.452,.181,.22]);title(ax,names[j])
 box(ax,[w.loc[w.label==key,'d50_CA1'] for key in groups],['Up','Down'] if j<3 else ['TPM > 5','TPM < 5'],colors,27,step=5,fs=9.5)
 if j==0:ax.set_ylabel('RPKM per gene')
 q=di[(di.metric=='d50_CA1')&(di.A==k+'_up')].BH_q.iloc[0] if j<3 else read(T/'expression_tests.tsv').BH_q.iloc[0]
 tx(x+.09,.356,'q = '+qstr(q),10,ink,q<.05,'center')
 ax=fig.add_axes([x,.167,.181,.148]);profile(ax,groups,colors)
 if j==0:ax.set_ylabel('Mean RPKM')
tx(.502,.106,'Distance from candidate centre (kb)',9.3,soft,False,'center')
save('03_Direction_box_and_profiles','Counts are measured genes. Grid2 changes in opposite directions and has no assigned window. Four non-DE genes lack reference TPM.')
page(4,'Expression thresholds','Low RNA and transcriptional silence are different calls',
 'All 6,900 non-DE genes had detectable RNA in both CA1 layers of each of the six WT mice. The 5 TPM cutoff defines an abundance group.')
r=rna[rna.set=='Neither']
for j,(key,cap) in enumerate([('ref_TPM','Reference CA1 nuclear RNA'),('WT_TPM_proxy','P60 WT length-adjusted UMI proxy')]):
 ax=fig.add_axes([.079+.46*j,.467,.388,.22]);title(ax,cap)
 z=r[key].dropna();hist=np.log2(z+1);bins=np.linspace(0,np.ceil(hist.max()),61)
 for test,c in [(z<5,gold),(z>5,teal)]:ax.hist(hist[test],bins=bins,color=c,alpha=.87)
 ax.axvline(np.log2(6),ls='--',lw=1.4,color=ink);style(ax)
 ax.set_xlabel(['log₂(1 + gene TPM)','log₂(1 + proxy)'][j]);ax.set_ylabel('Genes')
 tx(.076+.46*j,.378,f'{(z>5).sum():,} above 5',11,teal,True);tx(.219+.46*j,.378,f'{(z<5).sum():,} below 5',11,gold,True);tx(.351+.46*j,.378,f'{len(r)-len(z)} missing',10,soft)
rule(.331)
tx(.05,.291,'What changes with the threshold?',13,ink,True)
tx(.05,.243,'The public reference has 5,943 genes above and 953 below 5 TPM. Four genes could not be matched. In the WT 3′ data,',10.7,soft)
tx(.05,.208,'all 6,900 genes exceed 5 mean UMIs per million. Applying exon-length correction to those UMIs places just 20 below 5.',10.7,soft)
tx(.05,.151,'The reference groups differ at promoters (10.01 vs 8.81 RPKM, q = 2.16 × 10⁻¹⁹). Distal medians are similar (6.49 vs 6.46, q = 0.115).',10.3,ink,True)
save('04_NonDE_expression','Reference TPM uses GSE288334 and union exon lengths. The 3′ UMI proxy is a sensitivity analysis. Both use the full mapped library.')
page(5,'Expression context','Distal enrichment is clearest in genes above 5 TPM',
 'Each contrast compares DEGs and non-DE genes in the same expression range. This exploratory test uses the external CA1 RNA reference.')
legend([.268,.53],[teal,gold],['Higher RNA   ·   TPM > 5','Lower RNA   ·   TPM < 5'])
for j,k in enumerate(['d50_CA1','promoter_CA1']):
 ax=fig.add_axes([.164+.465*j,.415,.292,.266]);title(ax,['Distal candidates','Promoters'][j]);ax.axvline(0,ls='--',lw=1,color=gray)
 for i,grp in enumerate(labels[:3]):
  for b,s in enumerate(['above5','below5']):
   v=cmp[(cmp.metric==k)&(cmp.group==grp)&(cmp.expression==s)].iloc[0];c=[teal,gold][b]
   y=2-i+.16-.32*b
   ax.plot([v.lower,v.upper],[y,y],lw=1.65,color=c);ax.scatter(v.estimate,y,facecolor=c if v.BH_q<.05 else 'white',edgecolor=c,s=45,lw=1.5,zorder=3)
 ax.set_ylim(-.5,2.5);ax.set_xlim(-.38,.49);ax.set_yticks([2,1,0],names[:3]);ax.set_xticks([-.2,0,.2,.4]);ax.set_xlabel('Adjusted difference vs non-DE, log₂(1 + RPKM)');ax.tick_params(labelsize=9)
tx(.05,.292,'Does the association differ above and below the expression cutoff?',13,ink,True)
tx(.05,.245,'Yes for distal signal at superficial-only (interaction q = 0.0109) and shared genes (q = 0.0052). The deep-only estimate remains',10.6,soft)
tx(.05,.208,'uncertain (q = 0.718). This test asks about expression range. It does not test whether SATB2 loss changes H3K27ac.',10.6,soft)
tx(.05,.145,'Against nearby flanking DNA, no DEG group shows significant excess centre enrichment. A broad active region could explain the pattern.',10.2,ink,True)
save('05_Expression_context','Filled points pass q < 0.05. Intervals are pointwise 95% CIs. Different study ages and RNA protocols limit cross-study interpretation.')


page(6,'WT SATB2 overlap','Both peak sets support candidate elements near 78 DEGs',
 'A hit requires a common base in both SATB2 files inside the same 500 bp window, with CA1 H3K27ac above the IgG background.')
ax=fig.add_axes([.165,.392,.29,.286]);title(ax,'DEGs with both peak calls')
for j,k in enumerate(labels[:3]):
 y=2-j;upn=co.loc[k+'_up'].H3_AB;dnn=co.loc[k+'_down'].H3_AB
 for m,h,c in [(0,upn,up),(upn,dnn,dn)]:
  ax.barh(y,h,left=m,height=.47,color=c)
  ax.text(m+h/2,y,str(int(h)),ha='center',va='center',color='white',weight='bold',fontsize=11)
 ax.text(upn+dnn+1,y,str(int(upn+dnn)),ha='left',va='center',fontsize=11,weight='bold')
ax.set_yticks([2,1,0],names[:3]);ax.set_xlim(0,49);ax.set_xticks(range(0,50,10));ax.set_ylim(-.48,2.48);ax.set_axisbelow(True);ax.grid(axis='x',color=lg,lw=.7)
tx(.179,.31,'●  Up in cKO',10.7,up,True);tx(.309,.31,'●  Down in cKO',10.7,dn,True)
ax=fig.add_axes([.62,.392,.303,.286]);title(ax,'Among genes with H3K27ac support')
for j,k in enumerate(labels):
 v=co.loc[k];p=100*v.H3_AB/v.H3_support;lo,hi=100*np.array(proportion_confint(v.H3_AB,v.H3_support,method='wilson'))
 y=3-j
 ax.plot([lo,hi],[y,y],color=cs[j],lw=1.9);ax.scatter(p,y,s=53,color=cs[j],zorder=4)
 ax.text(hi+.6,y,f'{int(v.H3_AB)}/{int(v.H3_support):,}',fontsize=9.4,va='center')
ax.set_yticks([3,2,1,0],names);ax.set_xlim(0,24);ax.set_ylim(-.48,3.48);ax.set_xticks([0,5,10,15,20],['0','5%','10%','15%','20%']);ax.grid(axis='x',color=lg,lw=.7);ax.set_axisbelow(True)
tx(.636,.31,'Points show proportions with 95% Wilson intervals.',9.4,soft)
rule(.272);tx(.05,.234,'Do DEGs show more joint overlap than non-DE genes?',13,ink,True)
tx(.05,.191,'We found 78/1,249 DEGs (6.2%) and 269/3,873 non-DE genes (6.9%) with joint overlap. The adjusted odds ratio is 1.00',10.8,soft)
tx(.05,.153,'(95% CI 0.75–1.33, q = 0.997). The overlap identifies candidate loci. It provides little evidence for enrichment across all DEGs.',10.8,soft)
save('06_Overlap','The 78 genes map to 142 candidate windows. Restricting the overlap to the original ENCODE boundaries retains 72 genes.')
page(7,'Aligned heatmaps','H3K27ac and WT SATB2 at the same candidate windows',
 'Each row is one of 142 DEG-linked windows. All three heatmaps use the same row order, sorted by H3K27ac within each group.')
order=Path('order.txt').read_text().splitlines();v=np.load('masked.npy')
z=el.set_index('element').loc[order].reset_index();z['idx']=np.arange(len(z))
z=z[z.H3_AB&(z.set!='Neither')]
groups=[g+'_'+d for g in labels[:3] for d in ['up','down']]
keys=[z[(z.set+'_'+z.direction)==grp].sort_values('CA1',ascending=False) for grp in groups]
seq=pd.concat(keys);m=v[seq.idx];assert len(m)==142
tab(seq[['element','gene_id','symbol','set','direction','chrom','start','end','CA1','CA1_IgG','WT_SATB2_native']],'heatmap_order.tsv')
bounds=np.r_[0,np.cumsum(list(map(len,keys)))]
for j,(cap,cmap,lim,unit) in enumerate([('CA1 H3K27ac','magma',40,'RPKM'),('CA1 IgG','Greys',40,'RPKM'),('WT SATB2','viridis',10,'native units')]):
 xx=.193+j*.258
 ax=fig.add_axes([xx,.23,.223,.48]);title(ax,cap)
 im=ax.imshow(m[:,j,:],aspect='auto',interpolation='nearest',vmin=0,vmax=lim,cmap=cmap,extent=[-2,2,len(m),0])
 ax.set_xticks([-2,0,2],['−2 kb','Centre','+2 kb']);ax.set_yticks([])
 for b in bounds[1:-1]:ax.axhline(b,color='white',lw=1.3)
 for l in [-.25,.25]:ax.axvline(l,color='#D0B46C',lw=.8,ls=':')
 cb=fig.colorbar(im,cax=fig.add_axes([xx,.153,.145,.014]),orientation='horizontal')
 cb.set_ticks([0,lim/2,lim]);cb.outline.set_visible(False);cb.ax.tick_params(labelsize=8);tx(xx+.157,.159,unit,8.7,soft)
 if not j:
  for i,t in enumerate(['Sup. up','Sup. down','Deep up','Deep down','Shared up','Shared down']):
   mid=(bounds[i]+bounds[i+1])/2
   if i==2:mid-=1.1
   if i==3:mid+=.9
   ax.text(-2.10,mid,t+f'  ({len(keys[i])})',va='center',ha='right',color=cs[i//2],weight='bold',fontsize=9.1,clip_on=False)
save('07_Same_window_heatmaps','Rows count windows, so genes can appear more than once. SATB2 signal has a separate scale. Dotted lines mark the 500 bp window.')
bw=[pyBigWig.open(str(f)) for f in bws]
peaks=[read(p,header=None,usecols=[0,1,2],names=['chrom','start','end']) for p in Peaks]
out=[]
for pg,loci in enumerate([['Ptn','Ptprg','Cntn3'],['Nr4a1','Npas2','Id2']]):
 page(8+pg,'Example coverage tracks',['Ptn, Ptprg and Cntn3 carry overlapping WT peaks','Examples from both layer-only RNA sets'][pg],
  'Gold marks the candidate window. Bars A and B show the two WT SATB2 peak calls. The heading gives distance to the assigned TSS.')
 for j,gene in enumerate(loci):
  row=el[el.H3_AB&(el.symbol==gene)&el.strict_AB&(el.AB_core_bp>0)].sort_values('CA1',ascending=False).iloc[0]
  a=w.loc[row.gene_id]
  ch=row.chrom;cen=row.mid;L=cen-3000;R1=cen+3000
  yy=.75-.228*j;idx=labels.index(row.set)
  tx(.05,yy,gene,14,cs[idx],True,fontstyle='italic');tx(.146,yy,names[idx]+'  ·  '+row.direction,10.5,ink,True)
  tx(.394,yy,f'RNA log₂FC   S {a.S_log2FC:+.2f}    D {a.D_log2FC:+.2f}',9.7,soft)
  tx(.95,yy,f'{ch}  {L+1:,}–{R1:,}    |    {row.distance/1000:.1f} kb to TSS',9.4,soft,False,'right')
  xx=np.stack([b.values(ch,L,R1,numpy=True).reshape(240,25).mean(1,dtype=float) for b in bw])
  vals=[xx[:3].mean(axis=0),xx[3],xx[4]]
  ymax=int(np.ceil(max(np.max(arr) for arr in vals[:2])/10)*10)
  sy=int(np.ceil(vals[2].max()/5)*5)
  for ii in range(240):out.append([gene,row.element,ch,L+ii*25,L+ii*25+25,*[v1[ii] for v1 in vals]])
  for k,(v1,lab,cc) in enumerate(zip(vals,['H3K27ac','IgG','SATB2'],[teal,gray,plum])):
   ax=fig.add_axes([.14,yy-.056-.036*k,.748,.034]);ax.set_xlim(L,R1);ax.set_ylim(0,sy if k==2 else ymax)
   ax.axvspan(cen-250,cen+250,color='#F9E7B8',lw=0)
   ax.stairs(v1,np.arange(L,R1+1,25),fill=True,color=cc,lw=.5)
   ax.axhline(0,color=lg,lw=.8);ax.axis('off')
   tx(.126,yy-.038-.036*k,lab,9.3,cc,True,'right')
   tx(.899,yy-.038-.036*k,'0–'+str(sy if k==2 else ymax),8.6,soft)
  ax=fig.add_axes([.14,yy-.155,.748,.026]);ax.set_xlim(L,R1);ax.set_ylim(0,2)
  ax.axvspan(cen-250,cen+250,color='#F9E7B8',lw=0)
  for i,t in enumerate(peaks):
   p=t[(t.chrom==ch)&(t.start<R1)&(t.end>L)]
   for iv in p.itertuples():ax.add_patch(Rectangle((iv.start,1.14-i),iv.end-iv.start,.62,color=[ink,plum][i],linewidth=0))
   tx(.126,yy-.136-i*.013,['A','B'][i],8,ink,True,'right')
  ax.axis('off')
  tx(.14,yy-.172,'−3 kb',8.5,soft,False,'center');tx(.514,yy-.172,row.element,8.6,soft,False,'center');tx(.888,yy-.172,'+3 kb',8.5,soft,False,'center')
  if j!=2:rule(yy-.196)
 save(f'0{pg+8}_Loci','25 bp bins. H3K27ac and IgG share an RPKM scale within each locus. SATB2 uses native units. Coordinates increase left to right.')
for b in bw:b.close()
tab(pd.DataFrame(out,columns=['symbol','element','chrom','start','end','H3K27ac','IgG','WT_SATB2_native']),'example_track_bins.tsv')
pdf.close()
def standalone(name):
 for fmt in ['png','svg','pdf']:fig.savefig(V/(name+'.'+fmt),dpi=320)
 fig.savefig(name+'_view.png',dpi=69)
 plt.close(fig)
for j,(cap,key,data) in enumerate([('Distal candidates','d50_CA1',prof),('Promoters','promoter_CA1',pro)]):
 for k in ['Boxes','Profile']:
  fig=plt.figure(figsize=(7.4,5.25));tx(.075,.935,'CA1 H3K27ac   /   '+cap,16,ink,True)
  ax=fig.add_axes([.13,.205,.824,.58])
  if k=='Boxes':
   box(ax,[w.loc[w.set==lab,key] for lab in labels],names,cs,27 if not j else 30)
   ax.set_ylabel('H3K27ac per gene (RPKM)')
   tx(.075,.852,'Median and middle 50% of genes, with 5th–95th percentile whiskers',10,soft)
   tx(.075,.049,'Counts below labels give the number of measured genes.',9,soft)
  else:
   if not j:profile(ax,labels,cs)
   else:
    for m,lab in enumerate(labels):
     p=data[(data.group==lab)&(data.track=='H3K27ac')]
     ax.plot(p.distance_bp/1000,p['mean'],color=cs[m],lw=1.65)
    a=data[(data.group.isin(labels))&(data.track=='IgG')]
    zz=(a['mean']*a.genes).groupby(a.distance_bp).sum()/a.groupby('distance_bp').genes.sum()
    ax.plot(zz.index/1000,zz.values,color=ink,ls='--',lw=1.45)
    ax.axvline(0,color=gray,lw=.8,ls=':');ax.set_xlim(-2,2);ax.set_ylim(0,30)
    ax.set_xticks([-2,-1,0,1,2],['−2','−1','TSS','1','2']);style(ax)
   ax.set_ylabel('Mean signal (RPKM)');ax.set_xlabel('Distance from '+('TSS' if j else 'candidate centre')+' (kb)')
   for x,lab,c in zip([.072,.313,.51,.663,.812],names+['IgG – –'],cs+[ink]):tx(x,.852,'● '+lab,9.5,c,True)
   tx(.075,.052,'Three H3K27ac pools and one IgG control. Each gene carries equal weight.',9,soft)
  standalone(('Distal' if not j else 'Promoter')+'_'+k)
fig=plt.figure(figsize=(12,6.6));tx(.054,.93,'Non-DE genes   /   Sensitivity to the RNA abundance measure',18,ink,True)
tx(.054,.856,'Profiles use the same CA1 chromatin tracks. Gene groups change with the RNA assay and length correction.',10.8,soft)
for j,(tag,cap) in enumerate([('nonDE','Reference nuclear RNA TPM'),('proxy','P60 WT UMI length proxy')]):
 keys=[tag+'_above5',tag+'_below5']
 ax=fig.add_axes([.08+.475*j,.318,.16,.37]);box(ax,[r.loc[r['ref_class' if j==0 else 'WT_proxy_class']==s,'d50_CA1'] for s in ['above5','below5']],['>5','<5'],[teal,gold],35)
 tx(.075+.475*j,.762,cap,13,ink,True)
 ax.set_ylabel('Distal signal (RPKM)')
 ax=fig.add_axes([.27+.475*j,.318,.208,.37]);profile(ax,keys,[teal,gold],top=15);ax.set_xlabel('Distance (kb)')
tx(.23,.175,'●  Above 5',10,teal,True);tx(.41,.175,'●  Below 5',10,gold,True);tx(.587,.175,'– –   CA1 IgG',10,ink,True)
tx(.056,.097,'The P60 low proxy group contains 20 non-DE genes. Only 11 have assigned distal windows, so the profile is sensitive to individual genes.',10,soft)
tx(.056,.048,'Every non-DE gene exceeds 5 mean UMIs per million across the twelve WT mouse-by-sublayer pseudobulks.',10,soft)
standalone('NonDE_TPM_sensitivity')
