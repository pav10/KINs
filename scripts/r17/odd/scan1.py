import random, sys, json, time
from gen import G2
random.seed(int(sys.argv[1])); N=int(sys.argv[2]); nmax=int(sys.argv[3]); emax=int(sys.argv[4])
best={}
t0=time.time()
for it in range(N):
    half=random.randint(1,nmax//2)
    Lh=[random.randint(1,emax) for _ in range(half)]
    P=Lh+Lh[::-1]
    try:
        S,b,_=G2(P,KU=0)
    except AssertionError as e:
        continue
    c=S['c']; r=b[0]/c
    key=c
    if key not in best or b[0]>best[key][0]:
        best[key]=(b[0],P,b[1],b[2])
        print(json.dumps(dict(c=c,G2=b[0],ratio=round(r,3),P=P,edge=b[1],X=b[2])),flush=True)
print('done',time.time()-t0)
