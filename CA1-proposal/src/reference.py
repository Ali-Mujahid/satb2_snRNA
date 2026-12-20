from zipfile import ZipFile
from io import BytesIO
import pandas as pd,numpy as np, struct
z=ZipFile('data/lam.zip')
get=lambda k:z.read(next(n for n in z.namelist() if n.endswith('/'+k)))
a=ZipFile(BytesIO(get("Figure_4_CA1d_ROIs.zip")))
ls=[]
for k in a.namelist():
 b=a.read(k);y,x,y1,x1,n=struct.unpack(">5H",b[8:18])
 u,v=np.frombuffer(b,dtype='>i2',count=n*2,offset=64).astype(float).reshape(2,n)
 area=abs(u@np.roll(v,1)-v@np.roll(u,1))/2
 ls.append(((x+x1)/2,(y+y1)/2,area,k))
co=pd.DataFrame(ls,columns=['x','y','area','roi'])
d=pd.read_csv(BytesIO(get("Figure_4_CA1d_Detections.csv")))
q=pd.read_csv(BytesIO(get('Supplementary_Figure_4_Detections_CA1d.csv')),low_memory=False)
q=q[q['Object type']=='Cell'].copy()

dd=pd.read_csv(BytesIO(get("Supplementary_Figure_5_Detections_CA1d.csv")))
assert np.all(dd.iloc[:,2:].values==d.iloc[:,2:].values)
assert d.columns.tolist()[3:]==['Lrmp','Ndst4','Trib2','Peg10'] and dd.columns.tolist()[3:]==['Peg10','Ndst4','Trib2','Lrmp']
c=q[q.Parent=='CA1d'].reset_index(drop=True)
assert np.all(c['Cell: Area']==dd.ROI_Area)
assert np.corrcoef(co.x,c.iloc[:,7])[0,1]>.9999 and np.corrcoef(co.y,c.iloc[:,8])[0,1]>.9999
for i in [2,3,4,5]:
 print(i, q.filter(regex='^Nucleus: Layer . mean').columns[i-2],dd.columns[i+1],np.corrcoef(dd.iloc[:,i+1],c['Subcellular: Channel %d: Num spots estimated'%i])[0,1])
from scipy.spatial import cKDTree
coord=['Centroid X µm','Centroid Y µm']
# Separate annotation masks for layer 1 and 2. Transfer only proximity to a single layer, discard ties.
l1,l2=[cKDTree(q[q.Parent==l][coord]).query(c[coord])[0] for l in ['CA1d_Layer1','CA1d_Layer2']]
dd['x_um']=c[coord[0]];dd['y_um']=c[coord[1]]
dd['d_L1_um']=l1;dd['d_L2_um']=l2
dd['local_mask']=np.select([(l1<=3)&(l2>3),(l2<=3)&(l1>3)],['L1','L2'],'unclear')
genes=['Lrmp','Ndst4','Trib2','Peg10']
for g in genes:dd[g+'_log']=np.log1p(dd[g]*dd.ROI_Area/100)
print(dd.groupby('local_mask')[genes].mean(),dd.local_mask.value_counts())
print(dd[genes].gt(0).sum(),dd.filter(regex='_log').max())
dd.to_csv('outputs/Pachicano_CA1d_S5.tsv',index=False,sep='\t')
d.to_csv('outputs/Pachicano_CA1d_F4_original_headers.tsv',index=False,sep='\t')

