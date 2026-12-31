import os as _os; _R = _os.path.abspath(_os.path.join(_os.path.dirname(_os.path.abspath(__file__)), '../../../..'))
_R=(_R + '')
"""For all pairs (c, c') of 7-window configs: test K-isometry (K^3,G_c) ~ (K^3, eps*G_c') (det + Hasse at all
finite primes; both tp definite) and |classes(c) u eps*classes(c')| = 14."""
import sys, pickle, cypari2
from fractions import Fraction as F
R=(_R + ''); sys.path.insert(0,R+'/src')
from rqf import QF, same_square_class
pari=cypari2.Pari(); pari.allocatemem(2*10**9)
D,shape,cfgs,epsab=pickle.load(open(sys.argv[1],'rb'))
eps=QF(D,*epsab)
nf=pari('nfinit(x^2-%d)'%D)
def P(q): return pari('Mod(%s+(%s)*x,x^2-%d)'%(q.a,q.b,D))
def det3(G):
    return (G[0][0]*(G[1][1]*G[2][2]-G[1][2]*G[2][1])-G[0][1]*(G[1][0]*G[2][2]-G[1][2]*G[2][0])+G[0][2]*(G[1][0]*G[2][1]-G[1][1]*G[2][0]))
def diag(G):
    a1=G[0][0]; d2=G[0][0]*G[1][1]-G[0][1]*G[0][1]; d3=det3(G)
    return [a1, d2*QF(D,1,0)/a1 if False else d2, d3*d2]   # scaled by squares: (a1, d2/a1 ~ d2*a1, d3/d2 ~ d3*d2)
def diagfix(G):
    a1=G[0][0]; d2=G[0][0]*G[1][1]-G[0][1]*G[0][1]; d3=det3(G)
    return [a1, d2*a1, d3*d2]
C=[]
for (typ,X,spl,Gab,wc,pe) in cfgs:
    G=[[QF(D,*e) for e in r] for r in Gab]
    C.append((typ,X,spl,G,[QF(D,*v) for v in wc],pe,diagfix(G),det3(G)))
# primes: 2, and those dividing norms of diag entries
def primes_of(elts):
    S=set([2])
    for e in elts:
        n=e.norm(); n=F(n)
        for m in (abs(n.numerator),n.denominator):
            if m>1:
                for p in pari.factor(m)[0]: S.add(int(p))
    return S
Pr=set([2]); 
for c in C: Pr|=primes_of(c[6]+[eps])
Pr|=primes_of([QF(D,0,1)])
prids=[pr for p in sorted(Pr) for pr in pari.idealprimedec(nf,p)]
print("primes",sorted(Pr),"#ideals",len(prids))
def hasse(dg):
    a=[P(x) for x in dg]
    return tuple(int(pari.nfhilbert(nf,a[0],a[1],pr))*int(pari.nfhilbert(nf,a[0],a[2],pr))*int(pari.nfhilbert(nf,a[1],a[2],pr)) for pr in prids)
H=[hasse(c[6]) for c in C]
He=[hasse([eps*x for x in c[6]]) for c in C]
cnt=0
for i,c in enumerate(C):
    for j,cp in enumerate(C):
        detok=same_square_class(c[7], eps*cp[7])
        if not detok: continue
        if H[i]!=He[j]: print("det ok, Hasse differs",c[0],c[1],cp[0],cp[1]); continue
        U=list(c[4])
        for v in cp[4]:
            ev=eps*v
            if not any(same_square_class(ev,u) for u in U): U.append(ev)
        cnt+=1
        print("ISOMETRIC",c[0],c[1],'split' if c[2] else 'nonsplit',"|",cp[0],cp[1],'split' if cp[2] else 'nonsplit',"classes",len(U),flush=True)
print("isometric pairs",cnt)
