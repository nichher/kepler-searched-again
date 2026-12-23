"""Gaia DR3 stars brighter than G lim in all-sky source_id slices -> /dev/shm/hp/gaia_XX.npy (ra,de deg f8->f4 pairs kept as f8 ra/de, G, BP-RP, pmra, pmde)"""
import urllib.request,urllib.parse,io,numpy as np,sys,time,os
def cone(ra,de,r,g=13.0,pad=''):
    q=f"SELECT ra,dec,phot_g_mean_mag,bp_rp,pmra,pmdec,phot_variable_flag FROM gaiadr3.gaia_source WHERE phot_g_mean_mag<{g} AND 1=CONTAINS(POINT(ra,dec),CIRCLE({ra},{de},{r})) {pad}"
    return tap(q)
def tap(q):
    u="https://gea.esac.esa.int/tap-server/tap/sync"; p=urllib.parse.urlencode(dict(REQUEST='doQuery',LANG='ADQL',FORMAT='csv',QUERY=q)).encode()
    for k in range(4):
        try:
            b=urllib.request.urlopen(u,p,timeout=300).read(); return b
        except Exception as e: print('tap',repr(e)[:150]); time.sleep(10)
if __name__=='__main__':
    t=time.time(); b=cone(202.6,0.4,2,14.5); print(len(b),time.time()-t); 
    t=time.time(); n=3458764513820540928*2//40   # id span/40... healpix level0 has 12 pixels of 2^59
    b=tap(f"SELECT ra,dec,phot_g_mean_mag FROM gaiadr3.gaia_source WHERE phot_g_mean_mag<12 AND source_id BETWEEN 0 AND {2**59//4}"); print(len(b),b[:100],time.time()-t)
