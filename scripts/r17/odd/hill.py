import random, sys, time
from gen import G2
random.seed(int(sys.argv[1])); T=float(sys.argv[2])
def score(h):
    P=h+h[::-1]
    try: S,b,_=G2(P,KU=0)
    except AssertionError: return -99,None
    return b[0]-S['c'],P
t0=time.time(); best=-99
while time.time()-t0<T:
    L=random.randint(3,9); h=[random.randint(1,10) for _ in range(L)]
    sc,P=score(h)
    for it in range(60):
        h2=h[:]
        m=random.random()
        if m<0.5: h2[random.randrange(len(h2))]=random.randint(1,12)
        elif m<0.75 and len(h2)<11: h2.insert(random.randrange(len(h2)+1),random.randint(1,12))
        elif len(h2)>3: del h2[random.randrange(len(h2))]
        s2,P2=score(h2)
        if s2>=sc: h,sc,P=h2,s2,P2
    if sc>best or sc>=1:
        best=max(best,sc); print(sc,P,flush=True)
print('best',best)
