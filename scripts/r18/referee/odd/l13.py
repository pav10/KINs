# Lemma 1.3 for ARBITRARY w in C° (not only sail vertices), random limit-positive planes: N(w)=1, non-split => N(tau w) >= 1
import random, sys
sys.path.insert(0,'.')
from planes_aud import sail, gw, dt, limpos, issq
random.seed(int(sys.argv[1])); cnt=[0,0,0]
for trial in range(int(sys.argv[2])):
    half=[random.randint(1,6) for _ in range(random.randint(1,3))]; P=half+half[::-1]
    S=sail(P); h,g,h2=S['h'],S['g'],S['h2']
    R=lambda: random.randint(-12,12)
    G=((R(),R(),R()),(abs(R()),R(),abs(R())))
    if not limpos(S,G): continue
    e=[gw(S,G,(1,0)),gw(S,G,(0,1)),gw(S,G,(1,1))]
    N00=dt(e[0]); N11=dt(e[1]); N01=dt(e[2])-N00-N11
    split=issq(N01*N01-4*N00*N11)
    N=lambda w: N00*w[0]**2+N01*w[0]*w[1]+N11*w[1]**2
    tau=lambda v:(g*v[0]-h2*v[1], h*v[0]-g*v[1])
    for q in range(1,40):
        for p in range(-5,60):
            if q<=0 or h*p-g*q<=0: continue   # C°
            w=(p,q)
            if N(w)==1:
                cnt[0]+=1; Nt=N(tau(w))
                if not split:
                    assert Nt>=1,(P,G,w,Nt); cnt[1]+=1
                elif Nt<1: cnt[2]+=1
print('N(w)=1 instances',cnt[0],'nonsplit checked',cnt[1],'split with N(iw)<1',cnt[2])
