"""Do moved stars survive in the public list exactly when a proper-motion correction WITHOUT cos(Dec) would miss them by more than 5 arcsec?
All Gaia stars (G 13.5-17.5, moved >6 arcsec) within 2.8 deg of the centre of the plates at Dec>30: share present in the list, by the residual such a correction leaves."""
import glob,numpy as np,pandas as pd
from scipy.spatial import cKDTree
W='/home/claude/vasco/extra_plates/svo_pm/'; uv=lambda r,d:np.c_[np.cos(np.radians(d))*np.cos(np.radians(r)),np.cos(np.radians(d))*np.sin(np.radians(r)),np.sin(np.radians(d))]
T=pd.read_csv("/home/claude/poss1-plate-dates/downloads/svo_full/vanish-bruehl26.csv"); T.columns=[c.lstrip('#') for c in T.columns]
G=np.vstack([np.loadtxt(f,delimiter=',',skiprows=1) for f in sorted(glob.glob(W+'dl/g_*.csv')) if float(f.split('_')[-2])>=26]); KG=cKDTree(uv(G[:,0],G[:,1])); L=pd.read_csv('/home/claude/vasco/extra_plates/tables/plate_list.csv').set_index('plate'); A=[]
for p,X in T.groupby('name'):
    if L.de0[p]<30: continue
    t=pd.Timestamp(X.ut_observation.iloc[0]); dt=t.year+t.dayofyear/365.25-2016; q=G[KG.query_ball_point(uv([L.ra0[p]],[L.de0[p]])[0],2*np.sin(np.radians(2.8)/2))]; c=np.cos(np.radians(q[:,1])); mv=np.hypot(q[:,2],q[:,3])*abs(dt)/1000
    k=(q[:,4]>13.5)&(q[:,4]<17.5)&(mv>6); q,c,mv=q[k],c[k],mv[k]; U=uv(q[:,0]+q[:,2]*dt/3.6e6/c,q[:,1]+q[:,3]*dt/3.6e6); inl=np.degrees(cKDTree(uv(X.RA.values,X.DEC.values)).query(U)[0])*3600<3
    A.append(pd.DataFrame(dict(plate=p,res=np.abs(q[:,2]*dt/1000)*(1-c),mv=mv,inl=inl)))
A=pd.concat(A); A['resid_arcsec']=pd.cut(A.res,[-1,2,4,4.5,5,5.5,6,8,12,1e4]); R=A.groupby('resid_arcsec',observed=True).inl.agg(['size','sum','mean']); print(R); R.to_csv(W+'cosdec_test.csv')
B=A[A.mv.between(12,20)]; print('stars that all moved 12-20":'); print(B.groupby('resid_arcsec',observed=True).inl.agg(['size','sum','mean']))
