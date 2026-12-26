"""Generic-limit pencil count G2(P) for odd periods (s = len(P)+1).
Left sail of Z[y], y = [t; P, y], t -> infinity: points p + q y with (p,q) in Z^2, cone C = {q>=0, p - x0 q > 0}, x0 = g/h.
For each left edge E_j (j < c) and frame X (non-scalar, Sym_2(Z)), lattice O (x) Z^2 with Gram alpha_j I + mu_j X;
count u in Z^2/(+-) with u^T G u a left sail point (or unit-edge point with k <= KU).  Pure integer arithmetic."""
from fractions import Fraction as F
from math import isqrt
import sys, itertools

def matP(P):
    A=[[1,0],[0,1]]
    for p in P:
        A=[[A[0][0]*p+A[0][1],A[0][0]],[A[1][0]*p+A[1][1],A[1][0]]]
    return A  # [[h,g],[g,h2]]

def sail(P):
    n=len(P); assert n%2==0 and list(P)==list(P)[::-1]
    A=matP(P); h,g=A[0][0],A[0][1]; h2=A[1][1]; assert A[1][0]==g and h*h2-g*g==1
    b={-1:(1,0),0:(0,1)}
    for i in range(1,n+1):
        b[i]=(b[i-2][0]+P[i-1]*b[i-1][0], b[i-2][1]+P[i-1]*b[i-1][1])
    assert b[n]==(g,h), (b[n],g,h)
    c=n//2
    edges=[]
    for j in range(c):
        al=b[2*j-1]; mu=b[2*j]; u=P[2*j]
        edges.append((al,mu,u))
    return dict(h=h,g=g,h2=h2,x0=F(g,h),edges=edges,beta=b,c=c,eps=b[n],alc=b[n-1])

def points(S, KU=0):
    pts={}
    for j,(al,mu,u) in enumerate(S['edges']):
        for k in range(u+1):
            pts[(al[0]+k*mu[0],al[1]+k*mu[1])]=('L',j,k)
    al=S['alc']; e=S['eps']
    for k in range(1,KU+1):
        pts[(al[0]+k*e[0],al[1]+k*e[1])]=('U',S['c'],k)
    return pts

def pos(Q0,Q1,x0):
    # Q1 psd, Q0 - x0 Q1 pd
    a,b,c=Q1
    if a<0 or c<0 or a*c-b*b<0: return False
    A=Q0[0]-x0*Q1[0]; B=Q0[1]-x0*Q1[1]; C=Q0[2]-x0*Q1[2]
    return A>0 and A*C-B*B>0

def interval(al,mu,x0):
    # lambda with q(lam)=al1+lam mu1 >= 0 and p - x0 q > 0 ; returns (lo,hi) as Fractions (None = inf)
    lo,hi=None,None
    def upd(a,b,strict):  # a + lam b >= 0
        nonlocal lo,hi
        if b>0:
            v=F(-a)/b; lo=v if lo is None or v>lo else lo
        elif b<0:
            v=F(-a)/b; hi=v if hi is None or v<hi else hi
    upd(al[1],mu[1],False)
    upd(al[0]-x0*al[1], mu[0]-x0*mu[1], True)
    return lo,hi

def sos(n):
    out=[]
    a=0
    while a*a<=n:
        r=n-a*a; b=isqrt(r)
        if b*b==r:
            for sa in ([a,-a] if a else [0]):
                for sb in ([b,-b] if b else [0]):
                    out.append((sa,sb))
        a+=1
    return out

def count_frame(S,pts,j,X):
    al,mu,u=S['edges'][j]
    x1,a,x2=X
    hits=[]
    # coordinates of point gamma in basis (al,mu): gamma = n al + m mu
    det=al[0]*mu[1]-al[1]*mu[0]
    tr=x1+x2; dX=x1*x2-a*a
    for g,lab in pts.items():
        n=F(g[0]*mu[1]-g[1]*mu[0],det); m=F(al[0]*g[1]-al[1]*g[0],det)
        assert n.denominator==1 and m.denominator==1
        n=int(n); m=int(m)
        if n<=0: continue
        # need -(m^2 - tr m n + dX n^2) = k^2 >= 0
        v=-(m*m-tr*m*n+dX*n*n)
        if v<0: continue
        k=isqrt(v)
        if k*k!=v: continue
        ok=False
        for (p,q) in sos(n):
            if x1*p*p+2*a*p*q+x2*q*q==m: ok=True; break
        if ok: hits.append(lab)
    return hits

def frames(S,j,box=60):
    al,mu,u=S['edges'][j]; x0=S['x0']
    lo,hi=interval(al,mu,x0)
    if lo is None: lo=F(-box)
    if hi is None: hi=F(box)
    L=int(lo)-1; H=int(hi)+1
    for x1 in range(L,H+1):
        for x2 in range(x1,H+1):
            amax=isqrt(max(0,((x2-x1)**2)//4+ (H-L)**2))+1
            for a in range(0,amax+1):
                if a==0 and x1==x2: continue
                Q0=(al[0]+mu[0]*x1, mu[0]*a, al[0]+mu[0]*x2)
                Q1=(al[1]+mu[1]*x1, mu[1]*a, al[1]+mu[1]*x2)
                if pos(Q0,Q1,x0): yield (x1,a,x2)

def G2(P,KU=6,verbose=False):
    S=sail(P); pts=points(S,KU)
    best=(0,None,None)
    allres=[]
    for j in range(S['c']):
        for X in frames(S,j):
            hits=count_frame(S,pts,j,X)
            nl=sum(1 for h in hits if h[0]=='L'); nu=sum(1 for h in hits if h[0]=='U')
            allres.append((nl,nu,j,X,hits))
            if nl>best[0]: best=(nl,j,X)
    return S,best,allres

if __name__=='__main__':
    P=eval(sys.argv[1])
    S,best,allres=G2(P)
    print('s',len(P)+1,'c',S['c'],'best left count',best)
    allres.sort(key=lambda r:-r[0])
    for r in allres[:8]: print(r[0],r[1],'edge',r[2],'X',r[3],sorted(set((h[0],h[1]) for h in r[4])))
