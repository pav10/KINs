# Referee test of Theorem H: for limit-positive G = Gp + y Gq (small entries, distinct roots), P=(1,2,2,1),
# set Z(G1,G2) = {t admissible <= tmax : d1(y) sigma(d2(y)) in K^{x2}}.  Report pairs hitting many t, and classify.
import itertools, random
from fractions import Fraction as Fr
from math import isqrt
h,g,h2=10,7,5; x0=Fr(g,h)
def issq(q):
    q=Fr(q)
    if q<0: return False
    n,d=q.numerator,q.denominator
    return isqrt(n)**2==n and isqrt(d)**2==d
def sqrtq(q): return Fr(isqrt(q.numerator),isqrt(q.denominator))
def Ksq(a,b,t):   # a + b y in K^{x2}? y=(t+sqrtDel)/2
    n0=Fr(t*g+h2,h); Del=t*t+4*n0
    A=a+b*Fr(t,2); B=b/Fr(2)
    N=A*A-Del*B*B
    if not issq(N): return False
    if B==0: return issq(A) or issq(A/Del)
    n=sqrtq(N)
    return issq((A+n)/2) or issq((A-n)/2)
Gs=[]
R=range(-2,3)
for q11,q12,q22 in itertools.product(range(0,3),R,range(0,3)):
    if q11*q22-q12*q12<0: continue
    for p11,p12,p22 in itertools.product(range(-1,5),range(-3,4),range(-1,5)):
        a11=p11-x0*q11; a12=p12-x0*q12; a22=p22-x0*q22
        if a11<=0 or a11*a22-a12*a12<=0: continue
        if (q11,q12,q22)==(0,0,0): continue
        # d(y)= det(Gp + y Gq) = A y^2 + B y + C
        A=q11*q22-q12*q12; B=p11*q22+p22*q11-2*p12*q12; C=p11*p22-p12*p12
        if A>0 and B*B-4*A*C==0: continue   # double root (excluded in Lst_P)
        Gs.append((A,B,C))
Gs=sorted(set(Gs)); print('distinct d polys',len(Gs))
ts=[5+10*k for k in range(1,121)]
def dval(d,t):  # value of d at y, and sigma, as (p,q) in basis 1,y ; y^2 = t y + n0
    A,B,C=d; n0=Fr(t*g+h2,h)
    return (C+A*n0, B+A*t)
def mul(u,v,t):
    n0=Fr(t*g+h2,h); return (u[0]*v[0]+u[1]*v[1]*n0, u[0]*v[1]+u[1]*v[0]+u[1]*v[1]*t)
def sig(u,t): return (u[0]+u[1]*t,-u[1])
vals={d:[dval(d,t) for t in ts] for d in Gs}
nrm={d:[v[0]**2+v[0]*v[1]*t-v[1]**2*Fr(t*g+h2,h) for v,t in zip(vals[d],ts)] for d in Gs}
worst=[];tot=0
for i,d1 in enumerate(Gs):
  for d2 in Gs:
    hits=[]
    for j,t in enumerate(ts):
        if not issq(nrm[d1][j]*nrm[d2][j]): continue
        x=mul(vals[d1][j],sig(vals[d2][j],t),t)
        if Ksq(x[0],x[1],t): hits.append(t)
    if hits: tot+=1; worst.append((len(hits),d1,d2,hits[:8]))
worst.sort(reverse=True)
print('pairs with hits',tot,'of',len(Gs)**2)
for w in worst[:15]: print(w)
nd=[w for w in worst if w[1][0]>0 and w[2][0]>0]
print('nondeg pairs with hits',len(nd)); 
for w in nd[:12]:
    d1,d2=w[1],w[2]; prop = d1[0]*d2[1]==d2[0]*d1[1] and d1[0]*d2[2]==d2[0]*d1[2]
    print(w, 'proportional' if prop else '')
mx=[w for w in worst if (w[1][0]>0)!=(w[2][0]>0)]
print('mixed pairs with hits',len(mx), mx[:5])
