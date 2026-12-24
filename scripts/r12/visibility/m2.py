import json,sys
for f in sys.argv[1:]:
    for l in open(f):
        r=json.loads(l); 
        pats=r.get('pats') or r.get('top') or []
        m=0;mk=0
        for p in pats:
            m=max(m,sum(1 for x in p['v'] if x>=2)); mk=max(mk,sum(1 for x in p['k'] if x>=2))
        print(f.split('/')[-1],r['D'],r['s'],r.get('S2'),'max2val',m,'maxk2',mk)
