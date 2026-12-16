import sys, pickle
from collections import Counter
for a in map(int, sys.argv[1:]):
    b=2*a+3; lab=[]
    for u in (1,2):
        for v in range(0,b-a):
            for w in range(v*a,(v+1)*a): lab.append((u,w-v*a,v))
    res=pickle.load(open(f'full7_{a}.pkl','rb'))
    smax=max(r[0] for r in res)
    sets=Counter()
    for r in res:
        if r[0]>=smax-0:
            S=tuple(sorted(lab[x] for x in r[6])); sets[S]+=1
    print('a',a,'smax',smax,'distinct represented sets',len(sets))
    for S in sets: print('   ', [(u,c,v if v<=3 else 'a%+d'%(v-a)) for (u,c,v) in S], 'c rel:', [c if c<3 else 'a%+d'%(c-a) for (u,c,v) in S])
