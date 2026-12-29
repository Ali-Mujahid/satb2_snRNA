from regions import *
from collections import defaultdict
a=read(T/'promoters.tsv.gz');dt=read(T/'All_DEGs.tsv')
d=read(T/'All_DEG_enhancers_with_support.tsv')
def index(x):
 ix=defaultdict(list)
 for c,s,t in x[['chrom','start','end']].itertuples(index=False,name=None):
  for k in range(s//10000,(t-1)//10000+1):ix[c,k].append((s,t))
 return ix
def query(ix,c,s,t):
 return {(x,y) for k in range(s//10000,(t-1)//10000+1) for x,y in ix[c,k] if x<t and y>s}
black=index(triples(bl))
def independent(f):
 x=triples(f)
 ix=index(x.loc[[not query(black,c,s,t) for c,s,t in x.itertuples(index=False,name=None)]])
 return ix
def intersect(c,s,t):
 u=query(A,c,s,t);v=query(C,c,s,t)
 hits=[(i,j,(max(i[0],j[0],s),min(i[1],j[1],t))) for i in u for j in v if max(i[0],j[0],s)<min(i[1],j[1],t)]
 return u,v,hits
A,C=map(independent,files)
prom={}
for r in a.itertuples():
 u,v,h=intersect(r.chrom,r.start,r.end)
 assert bool(u)==(r.A_bp>0) and bool(v)==(r.B_bp>0)
 strong=(np.mean([r.H3_1,r.H3_2,r.H3_3])>r.IgG and sum(z>r.IgG for z in [r.H3_1,r.H3_2,r.H3_3])>=2)
 assert strong==r.supported and (strong and bool(h))==r.dual
 assert bool(h)==(r.AB_bp>0)
 if r.dual:prom[r.gene_id]=h
dist=defaultdict(list)
for r in elem.itertuples():
 _,_,h=intersect(r.chrom,r.start,r.end)
 strong=np.mean([r.CA1_1,r.CA1_2,r.CA1_3])>r.CA1_IgG and sum(z>r.CA1_IgG for z in [r.CA1_1,r.CA1_2,r.CA1_3])>=2
 assert (strong and bool(h))==r.H3_AB
 if r.H3_AB:dist[r.gene_id].append(r.element)
ids=set(dt.gene_id)
P=set(prom)&ids;E=set(dist)&ids
for k,s in [('Both',P&E),('Promoter_only',P-E),('Enhancer_only',E-P),('No_joint_hit',set(dt[dt.P_start.notna()].gene_id)-(P|E))]:
 assert s==set(read(T/(k+'.tsv')).gene_id)
assert (len(P),len(E),len(P&E),len(P|E))==(614,78,29,663)
print('Independent check passed for 8,609 promoters, 33,523 elements and all DEG assignments.')
pp=a.set_index('gene_id')
rows=[]
for r in d[d.neighbourhood=='Both'].itertuples():
 pr=pp.loc[r.gene_id];ph=prom[r.gene_id]
 assert r.start>=pr.end or r.end<=pr.start
 _,_,eh=intersect(r.chrom,r.start,r.end)
 sep=any(i!=x and j!=y for i,j,_ in ph for x,y,_ in eh)
 different=not any(i==x or j==y for i,j,_ in ph for x,y,_ in eh)
 inside=any(max(s,r.left)<min(t,r.right) for _,_,(s,t) in eh)
 robust=(pr.strong_dual and pr.local_dual and pr.AB_bp>=50 and r.strict_AB and r.AB_bp>=50 and inside and different)
 rows.append([r.gene_id,r.symbol,r.set,r.direction,r.element,r.distance,r.chrom,int(pr.start),int(pr.end),r.start,r.end,
              pr.H3,pr.IgG,pr.AB_bp,r.CA1,r.CA1_IgG,r.AB_bp,inside,sep,different,robust])
v=pd.DataFrame(rows,columns=['gene_id','symbol','set','direction','element','distance','chrom','P_start','P_end','E_start','E_end','P_H3','P_IgG','P_AB_bp','E_H3','E_IgG','E_AB_bp','E_inside_native_and_window','distinct_pair_possible','no_reused_peak','combined_check'])
tab(v,'Both_site_checks.tsv')
z=v.groupby('gene_id').agg(joint_windows=('element','size'),max_distance=('distance','max'),distinct_pair_possible=('distinct_pair_possible','max'),no_reused_peak=('no_reused_peak','max'),combined_check=('combined_check','max')).reset_index()
b=read(T/'Both.tsv').merge(z,on='gene_id')
tab(b,'Both_checked.tsv')
print('Distinct pair, no reused peak, combined, >=5 kb, >=10 kb',b.distinct_pair_possible.sum(),b.no_reused_peak.sum(),b.combined_check.sum(),(b.max_distance>=5000).sum(),(b.max_distance>=10000).sum())
print(b.loc[~b.no_reused_peak,'symbol'].tolist(),b.loc[b.combined_check,'symbol'].tolist())
print('local',a[a.dual&a.local_dual&(a.set!='Neither')].shape)
print('Shared interval reuse',v[~v.no_reused_peak].symbol.unique())
for nm in ['eligible','assigned','both_H3']:
 s=read(T/('Counts_'+nm+'.tsv'))
 for rec in s.itertuples():
  assert rec.P_only+rec.both==rec.P_total and rec.E_only+rec.both==rec.E_total
  assert rec.P_total+rec.E_total-rec.both==rec.either and rec.no_joint_hit+rec.either==rec.included
assert dt.loc[dt.direction=='opposite','symbol'].tolist()==['Grid2']

tab(dt[dt.P_dual.eq(True)],'All_promoter_hits.tsv')
tab(dt[dt.E_dual_windows>0],'All_enhancer_hits.tsv')
tab(b[b.combined_check],'Both_stricter_checks.tsv')
den=read(T/'Counts_eligible.tsv')
cols=['RNA_set','direction','input_genes','included','P_H3','P_A','P_B','P_total','E_total','P_only','E_only','both','either','no_joint_hit']
tab(den[cols],'Summary.tsv')
ids=dt.loc[dt.neighbourhood=='Excluded','gene_id']
hits3=read(T/'Both_checked.tsv')
print('Both eligible cohorts:',len(b),b.combined_check.sum())
