import glob,os,csv,collections,sys
dirs=sys.argv[1].split(','); tag=sys.argv[2]
s20k={l.split()[0] for l in open('data/lists/s20k.txt') if l.split()}
koi=collections.defaultdict(list)
for r in csv.DictReader(open('data/known/all_known_signals.csv')):
    if r['source']!='KOI': continue
    try: koi[r['kic']].append((float(r['period_d']),float(r['epoch_bkjd'])+54832.5,float(r['duration_h'] or 'nan'),r['label'],r['disposition']))
    except ValueError: pass
best={}
for d in dirs:
    for f in glob.glob(f'/tmp/ho/{d}/**/stars/*.txt',recursive=True):
        k=os.path.basename(f)[:-4]
        if k in s20k: continue
        tces=[]
        for l in open(f):
            x=l.split()
            if x and x[0]=='tce':
                kv={x[j]:x[j+1] for j in range(10,len(x)-1,2)}
                if kv.get('det')=='1': tces.append((float(x[5]),float(x[6]),float(x[3]),float(x[4])))
        if tces: best[k]=tces
rows={}
for k,tces in best.items():
    for P,E,D,mes in tces:
        for (Pk,Ek,Dk,lab,disp) in koi.get(k,()):
            if abs(P/Pk-1)>0.01: continue
            dt=((E-Ek)/Pk+0.5)%1-0.5
            if abs(dt*Pk)*24 > 0.5*(D+Dk): continue
            if (k,lab) not in rows or mes>rows[(k,lab)]['mes']:
                rows[(k,lab)]=dict(kic=k,period_d=P,epoch_mjd=E,duration_h=D,mes=mes,koi=lab,disposition=disp)
print(tag,'matched',dict(collections.Counter(r['disposition'] for r in rows.values())))
for disp,fn in (('CONFIRMED','confirmed'),('FALSE POSITIVE','fp')):
    sel=sorted((r for r in rows.values() if r['disposition']==disp),key=lambda r:(int(r['kic']),r['koi']))
    with open(f'/tmp/s1/heldout_{tag}_{fn}.csv','w',newline='') as fh:
        w=csv.DictWriter(fh,fieldnames=['kic','period_d','epoch_mjd','duration_h','mes','koi','disposition']); w.writeheader(); w.writerows(sel)
