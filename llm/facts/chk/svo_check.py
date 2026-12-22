#!/usr/bin/env python3
"""How many of the 107,875 public transients (SVO vanish-bruehl26) are ordinary stars that moved since the plate was taken?
Gaia DR3 stars, PM>45 mas/yr, G<20.5, moved back to each plate's date, matched to the listed positions. Controls: PM reversed; list positions shifted."""
import glob,numpy as np,pandas as pd
from scipy.spatial import cKDTree
W='/home/claude/vasco/extra_plates/svo_pm/'; uv=lambda r,d:np.c_[np.cos(np.radians(d))*np.cos(np.radians(r)),np.cos(np.radians(d))*np.sin(np.radians(r)),np.sin(np.radians(d))]
T=pd.read_csv("/home/claude/poss1-plate-dates/downloads/svo_full/vanish-bruehl26.csv"); T.columns=[c.lstrip('#') for c in T.columns]
G=np.vstack([np.loadtxt(f,delimiter=',',skiprows=1) for f in sorted(glob.glob(W+'dl/g_*.csv'))]); print('Gaia stars',len(G),'dec',G[:,1].min(),G[:,1].max())
T=T[T.DEC>-3.9]; pt=T.groupby('name').ut_observation.first(); U0=uv(G[:,0],G[:,1]); KG=cKDTree(U0); L=pd.read_csv('/home/claude/vasco/extra_plates/tables/plate_list.csv').set_index('plate')
rad=(2,3,4,5); out=[]; off=[]; T['star']=False; T['sep']=np.nan
for p,X in T.groupby('name'):
    t=pd.Timestamp(pt[p]); dt=t.year+t.dayofyear/365.25-2016; k=KG.query_ball_point(uv([L.ra0[p]],[L.de0[p]])[0],2*np.sin(np.radians(5.2)/2)); g=G[k]; cg=np.cos(np.radians(g[:,1])); ra,de=X.RA.values,X.DEC.values; cd=np.cos(np.radians(de))
    q=lambda sgn,dx=0,dy=0:np.degrees(cKDTree(uv(g[:,0]+sgn*g[:,2]*dt/3.6e6/cg,g[:,1]+sgn*g[:,3]*dt/3.6e6)).query(uv(ra+dx/3600/cd,de+dy/3600))[0])*3600
    s=q(1); T.loc[X.index,'sep']=s; r=dict(plate=p,n=len(X))
    rv=q(-1); sh=[q(1,a,b) for a,b in((40,0),(-40,0),(0,40),(0,-40))]
    for x in rad: r[f'm{x}']=int((s<x).sum()); r[f'rev{x}']=int((rv<x).sum()); r[f'shift{x}']=np.mean([(z<x).sum() for z in sh])
    out.append(r)
O=pd.DataFrame(out); O.to_csv(W+'svo_moving_stars_per_plate.csv',index=False); N=O.n.sum(); print('transients',N,'plates',len(O)); rng=np.random.default_rng(1)
for x in rad:
    f=lambda D:100*(D[f'm{x}'].sum()-D[f'rev{x}'].sum())/D.n.sum(); b=[f(O.iloc[rng.integers(0,len(O),len(O))]) for _ in range(1000)]
    print(f'<{x}": matched {O[f"m{x}"].sum()} ({100*O[f"m{x}"].sum()/N:.2f}%) reversed {O[f"rev{x}"].sum()} ({100*O[f"rev{x}"].sum()/N:.2f}%) shifted {O[f"shift{x}"].sum():.0f} ({100*O[f"shift{x}"].sum()/N:.2f}%)  net {f(O):.2f}% (plate bootstrap 95% {np.percentile(b,2.5):.2f}-{np.percentile(b,97.5):.2f})')
T['pb']=pd.cut(T.prob,[-1,.2,.4,.6,.8,1.01]); print(T.assign(s3=T.sep<3).groupby('pb',observed=True).s3.agg(['size','sum','mean']))
O['f']=O.m3/O.n; print(O[O.n>=30].sort_values('f').tail(12)[['plate','n','m3','rev3','f']].to_string())
# where they are, and how they move
T['m3']=T.sep<3; T['band']=pd.cut(T.DEC,[-4,15,30,45,55,65,75,91]); b=T.groupby('band',observed=True).m3.agg(['size','sum','mean']); print(b); b.to_csv(W+'svo_moving_stars_by_dec.csv')
T[T.m3][['id','name','RA','DEC','ut_observation','prob','sep']].to_csv(W+'svo_moving_stars.csv',index=False,float_format='%.6f')
x=T[T.m3&(T.DEC>55)]; g=[]
for p,X in T[T.m3].groupby('name'):
    t=pd.Timestamp(pt[p]); dt=t.year+t.dayofyear/365.25-2016; k=np.array(KG.query_ball_point(uv([L.ra0[p]],[L.de0[p]])[0],2*np.sin(np.radians(5.2)/2))); q=G[k]; i=cKDTree(uv(q[:,0]+q[:,2]*dt/3.6e6/np.cos(np.radians(q[:,1])),q[:,1]+q[:,3]*dt/3.6e6)).query(uv(X.RA.values,X.DEC.values))[1]; g.append(pd.DataFrame(dict(dec=X.DEC.values,pmra=q[i,2],pmde=q[i,3],G=q[i,4],mv=np.hypot(q[i,2],q[i,3])*abs(dt)/1000)))
g=pd.concat(g); g['band']=pd.cut(g.dec,[-4,15,30,45,55,65,75,91]); g['ra_share']=np.abs(g.pmra)/np.hypot(g.pmra,g.pmde); print(g.groupby('band',observed=True).agg(n=('G','size'),ra_share=('ra_share','median'),moved_arcsec=('mv','median'),G=('G','median')))
# what a missing cos(Dec) in the RA correction would leave behind: residual if RA motion were applied without dividing by cos(Dec)
g['resid_no_cosdec']=np.abs(g.pmra)*60.6/1000*(1-np.cos(np.radians(g.dec))); print('residual>5" if cos(Dec) were ignored, by band:',g.assign(z=g.resid_no_cosdec>5).groupby('band',observed=True).z.mean().round(2).to_dict())
print(O.set_index('plate').loc[['XE369','XE415','XE422','XE472','XE532'],['n','m3','rev3']])
