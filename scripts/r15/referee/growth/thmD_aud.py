import os as _os
import sys, time
sys.path.insert(0,_os.path.join(_os.path.dirname(_os.path.abspath(__file__)), "."))
from aud_common import *
from math import isqrt

def cf_quad(t,D,nterms):
    # CF of (t+sqrtD)/2 exactly: x=(Pp+sqrtD)/Q
    Pp,Q=t,2; out=[]
    r=isqrt(D)
    for _ in range(nterms):
        a=(Pp+r)//Q if Q>0 else None
        # floor((Pp+sqrtD)/Q) for Q>0
        out.append(a)
        Pp=a*Q-Pp; Q=(D-Pp*Pp)//Q
    return out

def run(m, kmax=60, want=2, full=False):
    P=[2,1]+[3,1,1]*m+[3,1,2]
    n=len(P); assert n%2==1 and P==P[::-1]
    h,g,h2,t0=family(P)
    X=[[1,2],[2,2]]; W=[[3,4],[4,5]]
    found=0
    for k in range(1,kmax):
        t=t0+k*h
        if t%2==0: continue
        n0=(t*g+h2)//h; D=t*t+4*n0
        from math import gcd as _g
        h1=_g(h,g-1); h2p=_g(h,g+1); assert h1*h2p==h
        L1=(h*t+2*g-2)//(h1*h1); L2=(h*t+2*g+2)//(h2p*h2p)
        assert L1*L2==D and _g(L1,L2)==1
        if not (squarefree(L1) and squarefree(L2)): continue
        assert D%4==1
        cf=cf_quad(t,D,2*n+3)
        assert cf==[t]+P+[t]+P+[t], "CF mismatch"
        y,beta=sail(P,t,D)
        al=lambda j: beta[2*j-1]; mu=lambda j: beta[2*j]
        u=lambda j: P[2*j]  # u_j = P_{2j+1}
        def G_of(j): return [[add(al(j),sc(X[0][0],mu(j))), sc(X[0][1],mu(j))],[sc(X[1][0],mu(j)), add(al(j),sc(X[1][1],mu(j)))]]
        G=G_of(1)
        detG=add(mul(G[0][0],G[1][1],D), sc(-1,mul(G[0][1],G[1][0],D)))
        ok_pos = totpos(G[0][0],D) and totpos(detG,D)
        # propagate
        vecs=[(F(1),F(0)),(F(0),F(1))]
        def Qv(v):
            a,b=v
            return add(add(sc(a*a,G[0][0]),sc(2*a*b,G[0][1])),sc(b*b,G[1][1]))
        vals=[]; cur=[[1,0],[0,1]]
        for kk in range(m//2+1):
            j=1+3*kk
            for i in range(2):
                v=(cur[0][i],cur[1][i])
                q=Qv(v)
                exp=add(al(j),sc(X[i][i],mu(j)))
                assert q==exp, (kk,i)
                assert 0<X[i][i]<u(j)
                dl=sc(-1,mul(conj(mu(j)),(F(0),F(1,D)),D))  # -sigma(mu)/sqrtD
                assert totpos(dl,D) and tr(dl).denominator==1 and tr(mul(dl,y,D)).denominator==1
                assert tr(mul(dl,q,D))==1
                vals.append((j,X[i][i],q))
            cur=[[sum(cur[a][c]*W[c][b] for c in range(2)) for b in range(2)] for a in range(2)]
        # mirror closure
        half=(n-1)//2
        keys={(j,qq) for j,qq,_ in vals}
        assert all((half-j,u(j)-qq) in keys for j,qq in keys)
        # distinct classes (own test)
        cls=[]
        for _,_,q in vals:
            if not any(is_Ksq(mul(q,c,D),D) for c in cls): cls.append(q)
        line=f"m={m} k={k} D={D} s={n+1} pos={ok_pos} values={len(vals)} classes={len(cls)}"
        if full:
            sys.path.insert(0,_os.path.join(_os.path.dirname(_os.path.abspath(__file__)), "..", "..", "..", "..")+"/"+'src')
            from rqf import QF
            from lattice import exact_sq_classes
            Gp=[[QF(D,*G[a][b]) for b in range(2)] for a in range(2)]
            om=QF(D,F(1,2),F(1,2)); one=QF(D,1,0); z=QF(D,0,0)
            basis=[(one,z),(om,z),(z,one),(z,om)]
            t1=time.time()
            c,pe=exact_sq_classes(D,Gp,basis)
            line+=f" | complete(repo R1 evaluator): classes={len(c)} per_edge={pe} ({time.time()-t1:.0f}s)"
        print(line, flush=True)
        found+=1
        if found>=want: break

if __name__=="__main__":
    full = len(sys.argv)>2 and sys.argv[2]=="full"
    for m in map(int,sys.argv[1].split(',')):
        run(m, full=full)
