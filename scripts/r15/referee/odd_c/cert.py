# Independent certificate: complete s-box(M) for a frame lattice alpha_j I + c mu_j S built from (P, t).
# Own arithmetic (qd.py), own CF, own sail, own LLL + exact Fincke-Pohst, own square test. PARI only for isprime proofs.
import sys, json, math
from fractions import Fraction as F
from math import isqrt
from qd import Q, is_square_in_K
from sympy import factorint
import cypari2; pari=cypari2.Pari()

def continuants(P):
    p,q,r,s=1,0,0,1
    for x in P: p,q,r,s=p*x+q,p,r*x+s,r
    return p,q,r,s   # [[h,g],[g',h2]]

def prove_squarefree(d):
    f=factorint(d)
    ok=all(e==1 for e in f.values()) and all(bool(pari.isprime(p)) for p in f)
    return ok, {str(k):v for k,v in f.items()}

def cf_quadratic(Pn,Qn,d,nterms):
    # x = (Pn + sqrt d)/Qn, Qn | d - Pn^2
    assert (d-Pn*Pn)%Qn==0
    out=[]; r=isqrt(d)
    for _ in range(nterms):
        a=(Pn+r)//Qn if Qn>0 else -((-(Pn+r))//(-Qn))
        # exact floor: floor((Pn+sqrt d)/Qn)
        a=math.floor(F(Pn,1)/Qn + 0) if False else a
        out.append(a)
        Pn=a*Qn-Pn; Qn=(d-Pn*Pn)//Qn
    return out

def run(P,t,j0,c,S,label=""):
    n=len(P); s=n+1
    h,g,g2,h2=continuants(P); assert g==g2
    assert (t*g+h2)%h==0; n0=(t*g+h2)//h
    Dp=t*t+4*n0
    if t%2: d=Dp
    else: d=Dp//4; assert d%4!=1
    sq,fac=prove_squarefree(d)
    # omega and y in Q(sqrt d)
    if d%4==1: om=Q(d,F(1,2),F(1,2)); y=Q(d,F(t,2),F(1,2)); cf=cf_quadratic(1,2,d,3*s+2)
    else: om=Q(d,0,1); y=Q(d,F(t,2),1); cf=cf_quadratic(0,1,d,3*s+2)
    assert y*y==y*t+n0
    period=list(P)+[t]
    cf_ok = cf[1:2*s+1]==period+period
    # beta for y
    seq=[t]+period*6
    beta=[Q(d,1),y]
    for i in range(1,4*s+4): beta.append(beta[-1]*seq[i]+beta[-2])
    B=lambda i: beta[i+1]
    al,mu=B(2*j0-1),B(2*j0)
    G=[[al+mu*(c*S[0][0]), mu*(c*S[0][1])],[mu*(c*S[1][0]), al+mu*(c*S[1][1])]]
    det=G[0][0]*G[1][1]-G[0][1]*G[1][0]
    def coords(x):  # x = a + b*omega
        if d%4==1: b=2*x.y; a=x.x-b/2
        else: b=x.y; a=x.x
        return a,b
    integral=all(all(v.denominator==1 for v in coords(G[i][j])) for i in range(2) for j in range(2))
    posdef=G[0][0].totpos() and det.totpos()
    # omega-sail
    omc=om.conj()
    p=[1,cf[0]]; q=[0,1]
    for i in range(1,2*s+2): p.append(cf[i]*p[-1]+p[-2]); q.append(cf[i]*q[-1]+q[-2])
    gam=lambda i: Q(d,p[i+1])-omc*q[i+1]          # i >= -1
    eps0=gam(s-1); assert abs(eps0.norm())==1
    assert gam(2*s-1)==eps0*eps0
    # Z-basis of M
    E=[(Q(d,1),0),(om,0),(Q(d,1),1),(om,1)]
    def Bf(u,v): return u[0]*v[0]*G[u[1]][v[1]]
    Bm=[[Bf(E[i],E[j]) for j in range(4)] for i in range(4)]
    allvals=[]; per_edge=[]
    for j in range(s):
        A,Mu=gam(2*j-1),gam(2*j)
        ma,mb=coords(Mu)
        f=lambda x: (lambda a,b: mb*a-ma*b)(*coords(x))
        sg=f(A); assert abs(sg)==1 and A.totpos()
        T=[[int(f(Bm[i][k])*sg) for k in range(4)] for i in range(4)]
        vecs=short1(T)
        vals=set()
        for v in vecs:
            x=sum((Bm[i][k]*(v[i]*v[k]) for i in range(4) for k in range(4)),Q(d,0))
            assert x.totpos() and f(x)*sg==1
            vals.add(x)
        per_edge.append(len(vals)); allvals+=list(vals)
    reps=[]
    for x in allvals:
        if not any(is_square_in_K(x*r) for r in reps): reps.append(x)
    eps_unit = det.norm()==1
    res=dict(label=label,s=s,t=t,d=str(d),d_squarefree_proven=sq,cf_period_ok=cf_ok,N_eps0=int(eps0.norm()),
             integral=integral,posdef=posdef,Ndet=str(det.norm()),det_is_eps0=(det==eps0),values=len(allvals),
             classes=len(reps),per_edge=per_edge)
    return res

def lll_gram(G):
    n=len(G); Bv=[[int(i==j) for j in range(n)] for i in range(n)]
    Gm=[[F(x) for x in r] for r in G]
    def ip(u,v): return sum(u[i]*Gm[i][j]*v[j] for i in range(n) for j in range(n))
    k=1
    def gso():
        mu=[[F(0)]*n for _ in range(n)]; Bs=[F(0)]*n
        for i in range(n):
            for j in range(i):
                mu[i][j]=(ip(Bv[i],Bv[j])-sum(mu[j][l]*mu[i][l]*Bs[l] for l in range(j)))/Bs[j]
            Bs[i]=ip(Bv[i],Bv[i])-sum(mu[i][l]**2*Bs[l] for l in range(i))
        return mu,Bs
    while k<n:
        mu,Bs=gso()
        for j in range(k-1,-1,-1):
            r=round(mu[k][j])
            if r: Bv[k]=[Bv[k][i]-r*Bv[j][i] for i in range(n)]; mu,Bs=gso()
        if Bs[k]>=(F(3,4)-mu[k][k-1]**2)*Bs[k-1]: k+=1
        else: Bv[k],Bv[k-1]=Bv[k-1],Bv[k]; k=max(k-1,1)
    return Bv

def short1(T):
    """all v in Z^4 with v^T T v = 1 (T integral positive definite), exact."""
    n=len(T)
    Bv=lll_gram(T)
    R=[[sum(Bv[a][i]*T[i][j]*Bv[b][j] for i in range(n) for j in range(n)) for b in range(n)] for a in range(n)]
    # exact Cholesky-type decomposition: x^T R x = sum q_ii (x_i + sum_{j>i} q_ij x_j)^2
    qm=[[F(x) for x in r] for r in R]
    for i in range(n):
        for j in range(i+1,n):
            qm[j][i]=qm[i][j]; qm[i][j]=qm[i][j]/qm[i][i]
        for k in range(i+1,n):
            for l in range(k,n):
                qm[k][l]-=qm[k][i]*qm[i][l]
    out=[]
    x=[0]*n
    def rec(i,Rem):
        if i<0:
            out.append(list(x)); return
        cen=-sum(qm[i][j]*x[j] for j in range(i+1,n))
        w=math.sqrt(float(Rem/qm[i][i]))+1
        lo=math.floor(float(cen)-w)-1; hi=math.ceil(float(cen)+w)+1
        for xi in range(lo,hi+1):
            val=qm[i][i]*(xi-cen)**2
            if val<=Rem:
                x[i]=xi; rec(i-1,Rem-val)
        x[i]=0
    rec(n-1,F(1))
    res=[]
    for v in out:
        if any(v):
            w=[sum(Bv[a][i]*v[a] for a in range(n)) for i in range(n)]
            assert sum(w[i]*T[i][j]*w[j] for i in range(n) for j in range(n))==1
            res.append(w)
    return res
if __name__=="__main__":
    pass
