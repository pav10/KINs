import sys, pickle
from collections import Counter
a=int(sys.argv[1]); b=2*a+3
lab=[]
for u in (1,2):
    for v in range(0,b-a):
        for w in range(v*a,(v+1)*a): lab.append((u,w-v*a,v))   # (u, c, v): target = rho^u x_{c,v}
res=pickle.load(open(f'full7_{a}.pkl','rb'))
perlayer=Counter(); best={}
for r in res:
    S=r[6]
    lay=Counter((lab[x][0],lab[x][1]) for x in S)
    m=max(lay.values()) if lay else 0
    perlayer[m]+=1
    # same-v pairs: count per (u,v)
    key=(r[0],m)
    if key not in best: best[key]=[(lab[x]) for x in S]
print('a',a,'hist of max per-(u,c) layer count:',dict(perlayer))
for k in sorted(best, reverse=True)[:8]: print(k, best[k])
