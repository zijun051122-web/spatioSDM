"""Use reported natal and nest encounter positions, no precision corrections."""
import pandas as pd, numpy as np, hashlib
from download import root,folder,get_bluebirds,metadata,fetch
files=metadata()
fetch(files[1])
file=get_bluebirds(files[6])
codes={'7660':'Sialia sialis','7670':'Sialia mexicana','7680':'Sialia currucoides'}
df=pd.read_csv(file,low_memory=False,dtype=str,usecols=['original_band','event_type','event_year','event_month','event_day','lat_dd','lon_dd','coordinates_precision_code','age_code','bird_status','extra_info_code','species_id','how_obtained_code','record_id','record_source'])
import numpy as np
d=df[df.species_id.isin(codes)&df.original_band.notna()].copy()
for c in ['event_month','event_day','event_year','lat_dd','lon_dd','coordinates_precision_code']:d[c]=pd.to_numeric(d[c],errors='coerce')
d=d[(d.event_month.between(4,8))&d.event_year.between(1960,2024)&d.lat_dd.between(20,80)&d.lon_dd.between(-170,-45)]
b=d[(d.event_type=='B')&(d.age_code=='4')&(d.bird_status=='3')].copy()
b=b[~b.original_band.duplicated(keep=False)]
a=d[(d.event_type=='E')&(d.how_obtained_code=='33')].copy()
u=b.merge(a,on=['original_band','species_id'],suffixes=['_src','_dst'])
u=u[u.event_year_dst>u.event_year_src]
u=u.sort_values(['event_year_dst','event_month_dst','event_day_dst','record_id_dst'])
u=u.drop_duplicates(subset='original_band')

print('Before precision screen',len(u))
u=u[u.coordinates_precision_code_src.isin([0,1,10])&u.coordinates_precision_code_dst.isin([0,1,10])].copy()
lat1,lat2,lon1,lon2=(np.radians(u[k]) for k in ['lat_dd_src','lat_dd_dst','lon_dd_src','lon_dd_dst'])
a=np.sin((lat1-lat2)/2)**2+np.cos(lat1)*np.cos(lat2)*np.sin((lon1-lon2)/2)**2
dist=12742*np.arcsin(np.sqrt(a))
sites=u.lat_dd_src.astype(str)+'/'+u.lon_dd_src.astype(str)
idx={s:'s%04d'%i for i,s in enumerate(sorted(sites.unique(),key=lambda t:hashlib.sha256(t.encode()).hexdigest()),1)}
out=pd.DataFrame(dict(dataset='NABBP2025',series=u.species_id.map(codes),group=sites.map(idx),distance=dist,
  year=u.event_year_dst.astype(int),birth=u.event_year_src.astype(int),
  src_prec=u.coordinates_precision_code_src.astype(int),dst_prec=u.coordinates_precision_code_dst.astype(int)))
assert not out.isnull().any().any() and out.distance.ge(0).all() and out.year.gt(out.birth).all()
print(out.groupby('series').agg({'distance':['size','mean','median',lambda x:(x==0).sum()],'group':'nunique','year':['min','max','nunique']} ).to_string())
print(pd.crosstab(out.src_prec,out.dst_prec))
print('Groups',len(idx))
out.to_csv(root/'distances.csv',index=False)
