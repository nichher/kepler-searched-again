import json,sys
for f in sys.argv[1:]:
    for l in open(f):
        r=json.loads(l)
        if 'sec' not in r: print(r); continue
        g=lambda L:[(round(o['S']),o.get('kind2',o['kind']),round(o['D'],1),o['best_riv'],round(o['chinu'],1),round(o['bkg_keep'],2),round(o.get('sap_ratio',1),2)) for o in L or []]
        print(r['id'],r['sec'],len(r['times']),'R',g(r['real']),'F',g(r['flip']),'S',g(r['scr']))
        for i in r['inj']: print('   inj',i['ik'],round(i['T'],2),{k:round(v,3) for k,v in i['q'].items() if k!='t0'},round(i['Sexp'],1),round(i['Srec'],1),g([i['pk']]) if i['pk'] else None)
