"""Aggregate the per-detector time-series outputs: precision, false-alarm calibration with flipped light curves,
vetting of real and flipped events with the same cuts, injection completeness, and the earlier 21 dips."""
import json,glob,os,sys,numpy as np
from collections import defaultdict
B=sys.argv[1]  # directory holding <prog>_<det>/ outputs of ts_det.py
out={}
def cut(e,thr):
    """planet-like vetting; returns list of failed tests"""
    f=[]
    if (e.get('snr') or 0)<thr: f.append('snr')
    dep=e.get('dep') or 0
    if dep>0.03: f.append('deep')
    if dep<=0: f.append('nodepth')
    if e.get('oddeven_sig') is not None and e['oddeven_sig']>3: f.append('oddeven')
    if e.get('sec_sig') is not None and e['sec_sig']>3: f.append('secondary')
    if e.get('cen_sig') is not None and e['cen_sig']==e['cen_sig'] and e['cen_sig']>4: f.append('centroid')
    if e.get('sys_frac') is not None and e['sys_frac']>max(3*(e.get('sys_base') or 0),0.003): f.append('systematic')
    nb=e.get('nbrs') or []
    if any(n[3]>max(3,0.5*(e.get('snr') or 0)) and n[2]>0 for n in nb): f.append('neighbour')
    if e['kind'] in ('n','f') and (e.get('n_tr') or 0)<2: f.append('ntr<2')
    if e.get('D') and e.get('P') and e['P']==e['P'] and e['D']>0.25*e['P']: f.append('dur/P')
    return f
for prog in ('1055','1054'):
    dirs=sorted(glob.glob(f'{B}/{prog}_*/summary.json'))
    P=defaultdict(list); P1=defaultdict(list); nst=0; ev=[]; inj=[]; groups=[]
    cols=[]
    for s in dirs:
        d=os.path.dirname(s); S=json.load(open(s)); det=S['det']
        for g in S['groups']:
            groups.append(dict(det=det,**{k:g[k] for k in ('group','n_epochs','n_good','span_d','cadence_min','n_lc')}))
            for m,n,r,b in g['precision']: P[m].append((n,r)); P1[m].append((n,b))
        z=np.load(f'{d}/stars.npz'); C=z['cols']; N=list(z['names']); nst+=len(C)
        cols.append(np.c_[C,np.full(len(C),det)])
        for e in json.load(open(f'{d}/events.json')): e['det']=det; ev.append(e)
        if os.path.exists(f'{d}/inj.json'):
            for g in json.load(open(f'{d}/inj.json')): inj.append(g)
    if not dirs: continue
    C=np.concatenate(cols); N=N+['det']; c=lambda k:C[:,N.index(k)]
    prec=[(m,int(sum(n for n,_ in P[m])),float(np.median([r for _,r in P[m]])),float(np.nanmedian([b for _,b in P1[m]])) if any(b==b for _,b in P1[m]) else None) for m in sorted(P)]
    res=dict(n_det=len(dirs),n_lc=int(nst),groups=groups,precision=prec)
    # raw search statistics, real vs flipped
    for k1,k2 in (('snr','snr_f'),('se_snr','se_snr_f')):
        a,b=c(k1),c(k2); res[f'counts_{k1}']=[(th,int(np.nansum(a>th)),int(np.nansum(b>th))) for th in (7,8,10,12,15,20,30,50)]
    # vetting with the same cuts on real and flipped events
    vt={}
    for kind,pair in (('bls',('n','f')),('single',('se_n','se_f'))):
        for thr in (7,8,10,12,15,20):
            r=[e for e in ev if e['kind']==pair[0] and not cut(e,thr)]; f=[e for e in ev if e['kind']==pair[1] and not cut(e,thr)]
            vt[f'{kind}_{thr}']=(len(r),len(f))
        fails=defaultdict(int)
        for e in ev:
            if e['kind']==pair[0] and (e.get('snr') or 0)>=10:
                for x in cut(e,10): fails[x]+=1
        vt[f'{kind}_fails_snr10']=dict(fails)
    res['vetting_real_vs_flipped']=vt
    # deep (EB-like) events
    res['eb_like_real']=sum(1 for e in ev if e['kind'] in ('n','se_n') and (e.get('snr') or 0)>=10 and (e.get('dep') or 0)>0.03)
    res['eb_like_flip']=sum(1 for e in ev if e['kind'] in ('f','se_f') and (e.get('snr') or 0)>=10 and (e.get('dep') or 0)>0.03)
    # injection completeness (single-event detection at SNR>=10 at the injected time; BLS within 2% of P, P/2 or 2P)
    if inj:
        dep=np.concatenate([g['dep'] for g in inj]); rms=np.concatenate([g['rms'] for g in inj]); mg=np.concatenate([g['mag'] for g in inj]); Dd=np.concatenate([g['D'] for g in inj])
        se=np.concatenate([np.array(g['se_hit'])&(np.array(g['se_snr'])>=10) for g in inj])
        npt=Dd/(np.median([x['cadence_min'] for x in groups])/1440)
        x=dep/rms*np.sqrt(npt)
        comp={'single_vs_expected_snr':[(lo,hi,int(((x>=lo)&(x<hi)).sum()),float(se[(x>=lo)&(x<hi)].mean())) for lo,hi in ((0,5),(5,8),(8,10),(10,12),(12,15),(15,20),(20,30),(30,1e9)) if ((x>=lo)&(x<hi)).sum()]}
        for dd in (0.003,0.01,0.03):
            s=(dep>dd/1.6)&(dep<dd*1.6); comp[f'single_depth~{dd}_by_mag']=[(m,int(((mg>=m)&(mg<m+1)&s).sum()),float(se[(mg>=m)&(mg<m+1)&s].mean())) for m in range(15,24) if ((mg>=m)&(mg<m+1)&s).sum()>=10]
        if all('bls_snr' in g for g in inj):
            bs=np.concatenate([g['bls_snr'] for g in inj]); bp=np.concatenate([g['bls_P'] for g in inj]); pp=np.concatenate([g['P'] for g in inj])
            hit=(bs>=10)&np.any([np.abs(bp/(pp*m)-1)<0.02 for m in (0.5,1,2)],0)
            comp['bls_vs_expected_snr']=[(lo,hi,int(((x>=lo)&(x<hi)).sum()),float(hit[(x>=lo)&(x<hi)].mean())) for lo,hi in ((0,5),(5,8),(8,10),(10,12),(12,15),(15,20),(20,30),(30,1e9)) if ((x>=lo)&(x<hi)).sum()]
        res['injection']=comp; res['n_inj']=int(len(dep))
    out[prog]=res
    # candidates (real, passing) for the private list
    cand=[]
    for e in ev:
        if e['kind'] in ('n','se_n') and not cut(e,10):
            cand.append(e)
    json.dump(sorted(cand,key=lambda e:-e['snr']),open(f'{B}/cands_{prog}.json','w'),indent=1)
    json.dump([e for e in ev if e['kind'] in ('n','se_n') and (e.get('snr') or 0)>=10 and (e.get('dep') or 0)>0.03],open(f'{B}/eb_{prog}.json','w'),indent=1)
    out[prog]['n_cand_snr10']=len(cand)
json.dump(out,open(f'{B}/aggregate.json','w'),indent=1)
for p,r in out.items():
    print(p,'det',r['n_det'],'lc',r['n_lc'],'cands',r.get('n_cand_snr10'))
    for k,v in r.items():
        if k.startswith('counts') or k.startswith('vetting') or k.startswith('eb_like'): print(' ',k,v)
    print('  prec',[(m,n,round(a*1e6),round(b*1e6) if b else None) for m,n,a,b in r['precision']])
    if 'injection' in r:
        for k,v in r['injection'].items(): print('  inj',k,v)
