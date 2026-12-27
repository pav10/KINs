import random, sys, json, time
from gen import G2
random.seed(int(sys.argv[1])); N=int(sys.argv[2]); nmax=int(sys.argv[3]); emax=int(sys.argv[4])
best={}
t0=time.time()
for it in range(N):
    half=random.randint(2,nmax//2)
    # structured: repeat small motifs
    mode=random.random()
    if mode<0.5:
        Lh=[random.randint(1,emax) for _ in range(half)]
    else:
        a=random.randint(1,emax); b=random.randint(1,emax); V=random.randint(1,emax+3)
        Lh=[random.choice([a,b,V]) for _ in range(half)]
    P=Lh+Lh[::-1]
    try: S,bb,_=G2(P,KU=0)
    except AssertionError: continue
    c=S['c']; ex=bb[0]-c
    if c not in best or bb[0]>best[c][0]:
        best[c]=(bb[0],P)
print(json.dumps({c:(v[0],v[0]-c,v[1]) for c,v in sorted(best.items())}))
print('done',time.time()-t0)
