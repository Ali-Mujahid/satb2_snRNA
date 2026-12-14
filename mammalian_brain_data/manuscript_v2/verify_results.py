"""Run with Python 3, NumPy, pandas and SciPy from a checkout of the mammalian_brain_data directory."""
from pathlib import Path
import pandas as pd,numpy as np
from scipy.stats import binomtest,false_discovery_control
p=Path(__file__).resolve().parent
def table(k):return pd.read_table(p.parent/'evidence_v1'/'tables'/(k+'.tsv'))
def new(k):return pd.read_table(p/'data'/(k+'.tsv'))
m=table('mouse_paired').query("selection=='cluster'")
for label,expected in [('GLU',48.66),('GABA',32.06)]:
 d=m.loc[m.lin==label,'difference']
 assert len(d)==40 and min(d)>0 and round(d.median(),2)==expected
 print(label,len(d),d.median(),binomtest(40,40).pvalue)
t=table('PsychAD_TE_tests');assert len(t)==184
x=t.query("region=='PFC' and cell=='Astro' and gate=='markers' and feature=='promoter'").iloc[0]
assert x.donors==152 and x.up==106 and round(x.median_pp,2)==4.43
assert np.allclose(t.BH_all,false_discovery_control(t.p),rtol=1e-5)
w=new('window_tests');assert len(w)==36
assert np.allclose(w.q36,false_discovery_control(w.p),rtol=1e-5)
pfc=new('window_donors').query("region=='PFC'")
for i,k in enumerate(['strand_2kb_1kb','all_TSS_1kb','central_TSS_1kb','extended_only']):
 v=pfc[k];ref=w[(w.region=='PFC')&(w.feature==k)].iloc[0]
 assert abs(ref.median_pp-v.median())<1.e-6
 assert abs(binomtest((v>1.e-9).sum(),(v.abs()>1.e-9).sum()).pvalue-ref.p)<1.e-8
 print(k,ref.median_pp,ref.q36)
e=table('EAE_tests');assert len(e)==14 and e.q.notna().sum()==12
h=table('HiC_loop_calls');assert h.within_500kb.sum()==68 and h.promoter.sum()==12
assert h[h.view.str.contains('cerebellum')].within_500kb.tolist()==[2,1]
d=new('boundary_offsets');assert len(d)==78 and d.qc.sum()==62 and (d.nearest.abs()<=25000).sum()==40
for sp,g in d[d.cell.isin(['L2_3_IT','ASC'])].groupby('species'):
 assert g.nearest.nunique()==1 and dict(zip(g.cell,g.consensus))=={'ASC':'B','L2_3_IT':'A'}
 print(sp,int(g.nearest.iloc[0]))
r=table('TE_signal').query("region=='600kb'")
assert len(r)==160
for assay,n in [('ATAC',80),('RNA',75)]:
 t=r[r.assay==assay];assert (t.TE_mean<t.nonTE_mean).sum()==n
print("Verified mouse contrasts, human promoter estimates, EAE coverage, loop totals, compartment and edge comparisons and repeat track counts.")
