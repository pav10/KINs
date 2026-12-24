import sys, pickle
from collections import Counter
import th
from nf import table
a=int(sys.argv[1])
K=th.Field(a); tg=th.Targets(K); tab=table(K,tg)
res=pickle.load(open(f'full7_{a}.pkl','rb'))
h=Counter(); hc=Counter(); ex={}
for r in res:
    key=[tab[i] for i in r[6]]
    for k in (0,1):
        idx=[i for i in r[6] if tab[i][0]==k]
        ne=len(idx); ncl=len({tg.cls[i] for i in idx})
        h[ne]+=1; hc[ncl]+=1
        if ncl>=4: ex.setdefault(tuple(sorted(tab[i][1:] for i in idx)),r[:6])
print('elements per cone',sorted(h.items()),'classes per cone',sorted(hc.items()))
for k,v in list(ex.items())[:40]: print(k,v)
