"""Realistic limits: rate code of feas.py with the pilot's measured efficiency eps(kind, rho class, expected SNR), instead of a sharp SNR cut."""
import sys,json,os; sys.path.insert(0,'./src'); os.chdir('.')
import numpy as np, analyse as A, feas as Q, fast
Dt=json.load(open('out/thr.json'))['Dt']; SB=np.array([0,5,10,15,20,30,45,70,110,200,400,1000,1e9]); RC={'E':[0,1,3,99],'N':[0,2,6,99]}
def table(tel,kind,full=True):
    J=[(x['q']['rho'],x['Sexp'],x['pk'] is not None and A.cuts(tel,x['pk'],r['id']) is None and x['pk']['D']>=Dt) if full else (x['q']['rho'],x['Sexp'],x['Srec']>=10) for r in A.B[tel] for x in r['inj'] if x['ik']==kind]
    r,s,k=map(np.array,zip(*J)); n=np.zeros((3,len(SB)-1)); g=n.copy()
    for i in range(3):
        for j in range(len(SB)-1): m=(r>=RC[kind][i])&(r<RC[kind][i+1])&(s>=SB[j])&(s<SB[j+1]); n[i,j]=m.sum(); g[i,j]=k[m].sum()
    return n,g
def eps(tel,kind,full=True):
    n,g=table(tel,kind,full); n0,g0=table('t',kind,full); e=np.zeros_like(n)
    for i in range(3):
        for j in range(n.shape[1]): e[i,j]=g[i,j]/n[i,j] if n[i,j]>=8 else (g[i,j]+g0[i,j])/max(1,n[i,j]+n0[i,j])      # few Kepler injections in a cell: pool with TESS
    return e
def rate(tel,kind,size,R,D,cd,v,ep,dmin,dmax,nx=10):
    tot=np.zeros(len(R))
    for x in (np.arange(nx)+.5)/nx:
        RE=(np.pi/4*x*(1-x)*D*Q.PC*size**2)**(1/3) if kind=='E' else np.sqrt(4*Q.GMC2*size*x*(1-x)*D*Q.PC); rho=R*Q.RS*x/RE; tE=RE/v/3600; ii=np.clip(np.round(np.interp(np.log(rho),np.log(Q.RHO),np.arange(len(Q.RHO)))).astype(int),0,len(Q.RHO)-1); good=rho<Q.RHO[-1]*1.3
        for j in np.unique(ii[good]):
            m=np.where((ii==j)&good)[0]; e,_=Q.TAB[kind][j]; u=Q.ugrid(Q.RHO[j]); l=1.5 if kind=='E' else 2.3; dh=(2*np.sqrt(np.maximum((Q.RHO[j]+l)**2-u*u,.3)))[None]*tE[m,None]  # same T definition as run.inject
            c=cd[m]
            sg=np.where(dh<3,c[:,:1]*3**.5,np.where(dh<6,c[:,1:2]*6**.5,c[:,2:]*12**.5))*1e-6; sg=np.where(dh>12,sg*np.sqrt(dh/12),sg); S=np.sqrt(e[None]*tE[m,None])/sg
            rc=np.searchsorted(RC[kind],Q.RHO[j],side='right')-1; ef=ep[min(rc,2)][np.clip(np.searchsorted(SB,S,side='right')-1,0,len(SB)-2)]*((dh>=dmin)&(dh<=dmax)&(u<=Q.RHO[j]+l)); w=np.zeros(len(u)); d=np.diff(u); w[:-1]+=d/2; w[1:]+=d/2
            tot[m]+=2*(ef*w).sum(1)*RE[m]*v*Q.YR/Q.PC**2*D[m]/nx
    return tot
if __name__=='__main__':
    for t in 'tk':
        for k in 'EN':
            n,g=table(t,k); n1,g1=table(t,k,False); print(t,k,'expected SNR bins',SB[:-1].astype(int)); 
            for i in range(3): print('   rho',RC[k][i],'-',RC[k][i+1],'seen ',' '.join(f'{int(a)}/{int(b)}' for a,b in zip(g1[i],n1[i])),'\n              shape',' '.join(f'{int(a)}/{int(b)}' for a,b in zip(g[i],n[i])))
    KR,KD,KS,KT=Q.kep(); TR,TD,TS,na,nk=Q.tess(); import csv; M=[]
    for r in csv.DictReader(open('data/tess_sample.csv')):
        try: M.append((float(r['rad']),float(r['d']),float(r['Tmag']))[2])
        except ValueError: pass
    TS=TS*np.interp(np.array(M),[9,11,12.5,13.4],[1.0,1.37,1.65,2.03])[:,None]   # measured pilot noise / model
    nS=sum(json.load(open('data/qlp_nstars.json')).values()); got=len(A.B['t'])/A.NT; day=np.mean([r['days'] for r in A.B['t']]); sy=nS*got*day/365.25*nk/na; ky=np.mean([r['days'] for r in A.B['k']])/365.25*len(KR)
    print('QLP star-sectors %.3g, star-years %.3g; Kepler star-years %.3g'%(nS,sy,ky)); res=[]
    for v in (220.,40.):
        for k,Z in (('E',10.**np.arange(0,7)),('N',10.**np.arange(-8,0.))):
            for z in Z:
                o=dict(v=v,kind=k,size=z)
                for full,l in ((False,'seen'),(True,'shape')):
                    a=rate('k',k,z,KR[::5],KD[::5],KS[::5],v,eps('k',k,full),2.5,144.).mean()*ky; b=rate('t',k,z,TR,TD,TS,v,eps('t',k,full),2.5,36.).mean()*sy
                    o['K_'+l]=3/a if a>0 else None; o['T_'+l]=3/b if b>0 else None; o['pilot_'+l]=3/(a*len(A.B['k'])/len(KR)+b*sum(r['days'] for r in A.B['t'])/365.25/sy) if a+b>0 else None
                res.append(o); print(v,k,'%.0e'%z,{q:float('%.2g'%w) if w else None for q,w in o.items() if '_' in q},flush=True)
    json.dump(res,open('out/limits.json','w'),default=float)
