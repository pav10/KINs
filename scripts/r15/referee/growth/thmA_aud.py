import os as _os
import sys
sys.path.insert(0,_os.path.join(_os.path.dirname(_os.path.abspath(__file__)), "."))
from aud_common import *
from math import gcd, log
for r in (4,5,7,8,10,11):
    P=[2]+[1]*(2*r+1)+[2]; n=len(P)
    h,g,h2,t0=family(P); h1=gcd(h,g-1); h2p=gcd(h,g+1)
    for k in range(1,40):
        t=t0+k*h
        if t%2==0: continue
        n0=(t*g+h2)//h; D=t*t+4*n0
        L1=(h*t+2*g-2)//(h1*h1); L2=(h*t+2*g+2)//(h2p*h2p); assert L1*L2==D
        if not(squarefree(L1) and squarefree(L2)): continue
        y,beta=sail(P,t,D); al=lambda j: beta[2*j-1]; mu=lambda j: beta[2*j]
        G=[[al(1),mu(1)],[mu(1),al(2)]]
        Gdet=add(mul(al(1),al(2),D),sc(-1,mul(mu(1),mu(1),D)))
        assert totpos(al(1),D) and totpos(Gdet,D)
        W=[[0,1],[1,1]]
        def Qv(v): return add(add(sc(v[0]**2,G[0][0]),sc(2*v[0]*v[1],G[0][1])),sc(v[1]**2,G[1][1]))
        # v_j = W^{j-1} e1, j = 0..r+2 ; v_0 = W^{-1} e1
        Winv=[[-1,1],[1,0]]
        vs=[(Winv[0][0],Winv[1][0])]; v=(1,0)
        for j in range(1,r+3):
            vs.append(v); v=(W[0][0]*v[0]+W[0][1]*v[1], W[1][0]*v[0]+W[1][1]*v[1])
        vals=[Qv(v) for v in vs]
        assert vals[0]==add(al(0),mu(0)) and vals[-1]==add(al(r+1),mu(r+1))
        assert all(vals[j]==al(j) for j in range(1,r+2))
        cls=[]
        for q in vals:
            if not any(is_Ksq(mul(q,c,D),D) for c in cls): cls.append(q)
        print(f"r={r} k={k} D={D} s={n+1} values={len(vals)} classes={len(cls)} (r+3)/lnD={(r+3)/log(D):.3f}")
        break
