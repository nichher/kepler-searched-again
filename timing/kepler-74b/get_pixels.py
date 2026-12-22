import sys,os; sys.path.insert(0,os.path.dirname(os.path.abspath(__file__)))
import csv,io,numpy as np,mast
from astropy.io import fits; from astropy.wcs import WCS
P=7.340714203; T0=134.345774
for p in csv.DictReader(open('products.csv')):
    if p['target_name']!='137903329' or p['provenance_name']!='SPOC' or not p['dataURL'].endswith('s_lc.fits'): continue
    s=p['sequence_number']; fn=f'k74pix/s{s}.npz'
    if os.path.exists(fn): continue
    b=mast.fetch(p['dataURL'].replace('_lc.fits','_tp.fits'))
    with fits.open(io.BytesIO(b)) as h:
        d=h[1].data; t=np.array(d['TIME'],float); tc=np.array(d['TIMECORR'],float); f=np.array(d['FLUX'],'f4'); bk=np.array(d['FLUX_BKG'],'f4'); q=np.array(d['QUALITY'],int); ap=np.array(h[2].data); w=WCS(h[2].header); x0,y0=w.all_world2pix([[h[0].header['RA_OBJ'],h[0].header['DEC_OBJ']]],0)[0]; hd=h[1].header; info=str([(k,hd.get(k)) for k in('TIMEREF','TIMESYS','BJDREFI','CROWDSAP','FLFRCSAP','EXPOSURE','TIMEPIXR')])+str(h[0].header.get('PROCVER'))+str((h[0].header.get('TICID'),h[0].header.get('KEPLERID'),h[0].header.get('OBJECT')))
    with fits.open(io.BytesIO(mast.fetch(p['dataURL']))) as h: l=h[1].data; tl=np.array(l['TIME'],float); pdc=np.array(l['PDCSAP_FLUX'],float); pe=np.array(l['PDCSAP_FLUX_ERR'],float); sap=np.array(l['SAP_FLUX'],float); ql=np.array(l['QUALITY'],int)
    assert np.allclose(tl[np.isfinite(tl)],t[np.isfinite(tl)]) 
    ph=(t+2457000-2454833-T0+P/2)%P-P/2; m=np.isfinite(t)&(np.abs(ph)<.6)
    np.savez_compressed(fn,t=t[m]+2457000-2454833,tc=tc[m],f=f[m],bk=bk[m],q=q[m],ap=ap,x0=x0,y0=y0,pdc=pdc[m],pe=pe[m],sap=sap[m],ql=ql[m],med=np.nanmedian(pdc[ql==0]),info=info,tall=t[np.isfinite(t)][[0,-1]]); print(s,m.sum(),f.shape[1:],round(x0,2),round(y0,2),info,flush=True); del b
