# basis: normal pass invoices (131,784 listed, Vast): GPU 14.19, DL 15.43, storage+upload 2.08 (excl retries)
L=131.784
gpu,dl,sto=14.19/L,15.43/L,2.08/L   # $/1k listed per run
cheap_dl=7.5e-3*0.003*1000          # 7.5 MB/source at $0.003/GB -> $/1k
rp_rate,rp_thr=0.22,1600*gpu/gpu    # RunPod 3090 $0.22/h, ~1,600 listed/h (kbv6)
rp_gpu=0.22/1.6                      # $/1k listed per run
B02=dict(runs=168.071*2.25)          # flip+scr+0.25 inj, normal already done
B03=dict(runs=168.071*2.25+238.477*3.25)
dlsrc={'B02':168.071,'B03':406.548}
SP=1.13; EXT=1.12; RISK=1.25
def row(name,runs,base,ext):
    g=1.0/(1 if base else SP)*(EXT if ext else 1)
    ndl=runs if base else dlsrc[name]   # downloads: per run (base) or once per source (perf-opt)
    vast=runs*gpu*g + ndl*cheap_dl + runs*sto*g
    vast_obs=runs*gpu*g + ndl*dl + runs*sto*g
    rp=(runs*rp_gpu*g)*RISK
    return vast,vast_obs,rp
for n,d in (('B02',B02),('B03',B03)):
  for base in (True,False):
    for ext in (False,True):
      v,vo,r=row(n,d['runs'],base,ext)
      print(f"{n} {'nasa-gpu' if base else 'perf-opt'} ext={ext}: Vast cheap-bw ${v:.0f} (at observed avg bw ${vo:.0f}); RunPod ${r:.0f}")
# GPU part $/1k listed per run, perf-opt, by card (bandwidth scaling vs 3090 936 GB/s)
for card,bw,price in (('3090',936,0.153),('3060',360,0.06),('3060Ti',448,0.07),('2080Ti',616,0.09)):
    thr=1600*SP*bw/936
    print(card, f"{thr:.0f} listed/h, ${price/thr*1000:.3f}/1k listed/run")
