import sys, pickle
from th import *
from collections import Counter
for a in map(int, sys.argv[1:]):
    K=Field(a); tg=Targets(K); rho=K.rho
    res=pickle.load(open(f'full7_{a}.pkl','rb')) if os.path.exists(f'full7_{a}.pkl') else None
    smax=max(r[0] for r in res)
    out=Counter()
    for r in res:
        if r[0]<smax-0: continue
        s,nd,i,j,g=r[:5]
        al,be=tg.elts[i],tg.elts[j]; gg=pari.Mod(pari(g),K.pol)
        d=al*be-gg*gg
        cls=[name for name,u in (('1',1+0*rho),('rho',rho)) if K.issq(d*u)]
        out[(s, 'Ndet=%d'%nd, tuple(cls))]+=1
    print(a, dict(out))
