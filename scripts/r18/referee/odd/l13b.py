# Lemma 1.3 on planes BUILT to have g_w = U^T U for a chosen w in C° (arbitrary, not a sail vertex)
import random, sys
from math import gcd
sys.path.insert(0,'.')
from planes_aud import sail, gw, dt, limpos, issq, ip
random.seed(int(sys.argv[1])); cnt=[0,0,0,0]
for trial in range(int(sys.argv[2])):
    half=[random.randint(1,6) for _ in range(random.randint(1,3))]; P=half+half[::-1]
    S=sail(P); h,g,h2=S['h'],S['g'],S['h2']
    q=random.randint(1,8); p=random.randint((g*q)//h+1,(g*q)//h+8); w=(p,q)
    if gcd(p,q)!=1: continue
    a=ip(S,w,(1,0)); b=ip(S,w,(0,1))
    if a==0: continue
    U=[[random.randint(-3,3) for _ in range(2)] for _ in range(2)]
    if abs(U[0][0]*U[1][1]-U[0][1]*U[1][0])!=1: continue
    I=(U[0][0]**2+U[1][0]**2, U[0][0]*U[0][1]+U[1][0]*U[1][1], U[0][1]**2+U[1][1]**2)
    m=abs(a)
    if gcd(b,m)!=1: continue
    binv=pow(b,-1,m) if m>1 else 0
    Gq=[]
    for x in I:
        r=(x*binv)%m if m>1 else 0
        Gq.append(r+m*random.randint(-3,3))
    Gq=tuple(Gq)
    Gp=tuple((I[i]-b*Gq[i])//a for i in range(3))
    assert all((I[i]-b*Gq[i])%a==0 for i in range(3))
    G=(Gp,Gq)
    if not limpos(S,G): continue
    assert gw(S,G,w)==I
    e=[gw(S,G,(1,0)),gw(S,G,(0,1)),gw(S,G,(1,1))]
    N00=dt(e[0]); N11=dt(e[1]); N01=dt(e[2])-N00-N11
    split=issq(N01*N01-4*N00*N11)
    tau=lambda v:(g*v[0]-h2*v[1], h*v[0]-g*v[1])
    Nt=dt(gw(S,G,tau(w)))
    cnt[0]+=1
    if not split: assert Nt>=1,(P,G,w,Nt); cnt[1]+=1
    else:
        cnt[2]+=1; cnt[3]+=(Nt<1)
print('planes with g_w=I',cnt[0],'non-split (all N(iw)>=1)',cnt[1],'split',cnt[2],'split with N(iw)<1',cnt[3])
