import random, sys, json, time
from gen import G2
random.seed(int(sys.argv[1])); N=int(sys.argv[2])
best={}
t0=time.time()
for it in range(N):
    a=random.choice([1,2,3,4,5,6,8,9,12]); 
    nb=random.randint(1,4)
    Lh=[]
    for _ in range(nb):
        V=random.randint(a+1,a+6)
        r=random.randint(0,3)
        Lh+= [V]+[a]*random.choice([2*r+1,2*r])
    if random.random()<0.5: Lh=Lh+[random.randint(1,a+6)]
    P=Lh+Lh[::-1]
    if len(P)>26: continue
    try: S,bb,_=G2(P,KU=0)
    except AssertionError: continue
    c=S['c']; ex=bb[0]-c
    if c not in best or ex>best[c][1]:
        best[c]=(bb[0],ex,P)
        print(c,bb[0],ex,P,bb[1:],flush=True)
print('done',time.time()-t0)
