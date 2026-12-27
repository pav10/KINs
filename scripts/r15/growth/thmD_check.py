import os as _os
"""Lemma tests for Theorem D (proofs.txt): P = (U, 1, (3,1,1)^m, 3, 1, U), m even, X = [[1,2],[2,2]].
Values: sail points (1+3k, 1), (1+3k, 2), k = 0..m/2.  Checks exactly: h odd for which U; mirror closure;
(L1) N(x) = a k + b with a = A(x)A(xbar), gcd(a,b) = 1, a <= h^2, |b| <= 2h^2; (L3) all condition resultants nonzero;
(Pos) G = alpha_1 I + mu_1 X totally positive; (P2) values lie on their edges (delta-trace 1, Lemma 21.0);
(E) smallest admissible k with D squarefree, and (S_lower = m+2)/ln D.  Failure of L1/L3/Pos/P2 would break Thm D."""
import sys, math
sys.path.insert(0,_os.path.join(_os.path.dirname(_os.path.abspath(__file__)), "..", "..", "..")+"/"+'scripts/r14/frames')
from lib import tvals, yfield, betas, QF
from math import gcd, isqrt
import cypari2; pari=cypari2.Pari()
def P_of(U,m): return [U,1]+[3,1,1]*m+[3,1,U]
def sq(n): return n>=0 and isqrt(n)**2==n
X=[[1,2],[2,2]]
def data(P,t):
    D,y,n0=yfield(P,t); n=len(P); B=betas(P,t,y,n+2)
    beta=lambda i:B[i+1]; al=lambda j:beta(2*j-1); mu=lambda j:beta(2*j)
    return D,y,al,mu
def runs_max(P):
    # longest flanked constant run (u=a, b=b, a=b c^2) inside the cyclic period (P,t) ignoring t: crude, within P only
    u=lambda j:P[2*j]; b=lambda j:P[2*j-1]
    best=0; J=(len(P)-1)//2
    for j0 in range(1,J+1):
        r=0
        while j0+r<=J and u(j0+r)==u(j0) and b(j0+r)==b(j0) and (j0+r+1>J or b(j0+r+1)==b(j0)) : r+=1
        a,bb=u(j0),b(j0)
        if r and a%bb==0 and isqrt(a//bb)**2==a//bb: best=max(best,r)
    return best
for U in (2,3,4,5,6,7):
  for m in (2,4,6,8,10,12,16,20,30,40):
    P=P_of(U,m); h,g,h2,t0=tvals(P)
    if h%2==0: 
        if m==2: print('U',U,'h even'); 
        continue
    n=len(P); half=(n-1)//2
    pts=[(1+3*k,q) for k in range(m//2+1) for q in (1,2)]
    mir=lambda p:(half-p[0],3-p[1])
    assert all(mir(p) in pts for p in pts) and all(mir(p)!=p for p in pts)
    ks=[k for k in range(1,6) if (t0+k*h)%2==1][:2]
    forms={}
    for k in ks:
        D,y,al,mu=data(P,t0+k*h)
        for p in pts:
            x=al(p[0])+mu(p[0])*p[1]
            forms.setdefault(p,[]).append((k,int(x.norm()),int(x.b/y.b)))
    F={}
    for p,((k1,N1,A1),(k2,N2,_)) in forms.items():
        a=(N2-N1)//(k2-k1); b=N1-a*k1; F[p]=(a,b,A1)
    for p,(a,b,A1) in F.items():
        assert a==A1*F[mir(p)][2] and gcd(a,b)==1 and 1<=a<=h*h and abs(b)<=2*h*h, (U,m,p)
        assert F[mir(p)][:2]==(a,b)
    h1=gcd(h,g-1); h2p=gcd(h,g+1); assert h1*h2p==h
    L1=(h*h//(h1*h1),(h*t0+2*g-2)//(h1*h1)); L2=(h*h//(h2p*h2p),(h*t0+2*g+2)//(h2p*h2p))
    res=lambda f1,f2:f1[0]*f2[1]-f2[0]*f1[1]
    reps=[p for p in pts if p<=mir(p)]
    conds=[]
    for i,p in enumerate(reps):
        for q in reps[i+1:]: conds.append((F[p][:2],F[q][:2]))
        conds+=[(L1,F[p][:2]),(L2,F[p][:2])]
    assert all(res(f1,f2)!=0 for f1,f2 in conds)
    # positivity and edge membership at the first member
    D,y,al,mu=data(P,t0+ks[0]*h)
    G=[[al(1)+mu(1)*X[0][0],mu(1)*X[0][1]],[mu(1)*X[0][1],al(1)+mu(1)*X[1][1]]]
    det=G[0][0]*G[1][1]-G[0][1]*G[0][1]
    assert G[0][0].is_tot_pos() and det.is_tot_pos()
    yp=y.conj()
    for p in pts:
        dl=(QF(D,0,0)-mu(p[0]).conj())/(y-yp); x=al(p[0])+mu(p[0])*p[1]
        assert dl.is_tot_pos() and (dl*x).trace()==1 and x.is_tot_pos()
    line=dict(U=U,m=m,s=len(P)+1,values=len(pts),runmax_in_P=runs_max(P),h_digits=len(str(h)))
    if len(str(h))<=16:
        for k in range(1,300):
            t=t0+k*h
            if t%2==0: continue
            if not all(not sq((f1[0]*k+f1[1])*(f2[0]*k+f2[1])) for f1,f2 in conds): continue
            D=t*t+4*((t*g+h2)//h)
            if not pari.issquarefree(D): continue
            line.update(k_min=k,D=D if D<10**25 else None,S_lower_over_lnD=round((m+2)/math.log(D),4)); break
    print(line,flush=True)
print('Theorem D lemma checks OK')
