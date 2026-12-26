"""Synthetic test without network or decoder: lines found on lettered sheets at 75 mm, less at 35 mm, control quiet, geometry check catches a shift."""
import os,sys,json,tempfile,numpy as np
T=tempfile.mkdtemp(); os.environ.update(F_OUT=T+'/o',F_PRIV=T+'/p',F_WORK=T+'/w'); [os.makedirs(T+x) for x in('/o','/p','/w')]
import run,lib; from fold import *
rng=np.random.default_rng(3); mm=.2997; n,w=252,128*24; y=np.arange(n)*mm; x=np.arange(w)*mm; P=np.zeros((n,w*4,3),np.float32); P[...,2]=(np.arange(n)*32+20)[:,None]; P[...,0]=np.arange(w*4)*8+20; P[...,1]=900; C=np.full((n,w),4,np.uint8); S=dict(P=P,C=C,X=P.reshape(n,w,4,3).mean(2))
A=rng.gamma(1.,20,(n,w)).astype(np.float32); L=[]
for u in range(24):
    ph,per=rng.uniform(0,6),rng.uniform(5.5,7)
    for k in range(12):
        for c in range(0,128,11):
            r=int((k*per+ph)/mm); q=np.s_[r:r+7,u*128+c:u*128+c+8]
            if r+7<n and rng.random()<.8:
                A[q]+=22*(rng.random(A[q].shape)<.6)
                if rng.random()<.05: L.append([r+3.5,u*128+c+4,r,u*128+c,r+7,u*128+c+8])
L=np.array(L); M=C>=2; ok=run.mapping(A,M,L); bad=run.mapping(np.roll(A,300,1),M,L); print('letters',len(L),'geometry right/shifted',ok,bad); assert ok['brighter_than_ring']>.9 and bad['brighter_than_ring']<.65
R=run.heights('T',S,L,mm,{'argus':(A,M),'noise':(A+400*rng.normal(size=A.shape).astype(np.float32),M)},M,(75,50,35),75,3); a=[R[h]['argus']['lettered_area']['share'] for h in('75','50','35')]; print(a,R['75']['argus']['letters_on_lines'],run.verdict(R['75']['argus']))
assert a[0]>.6 and a[2]<=a[0] and R['75']['argus']['rot90']['share']<=.1 and R['75']['noise']['lettered_area']['share']<.2 and R['75']['argus']['letters_on_lines']['p_chance']<1e-3; assert '"u"' not in open(T+'/o/STATUS.txt').read(); print('ALL OK')
import shutil; shutil.rmtree(T)
