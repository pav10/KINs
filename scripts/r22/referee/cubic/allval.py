import os as _os; _R = _os.path.abspath(_os.path.join(_os.path.dirname(_os.path.abspath(__file__)), '../../../..'))
"""R22/CO: all indecomposable values of a line-family run lattice with trace <= B (exact).
usage: python3 allval.py m s Bfactor
Q(x e1 + y e2) = gamma (x^2 + 2 psi x y + (1+psi) y^2), x,y in O_K = Z[g].  Reports per value: indecomposable?,
orbit invariant |N_{E/Q}(z)| = |N_K(x^2+xy-y^2)|, square class id; compares with run classes gamma p_k."""
import sys, os, math, itertools, time
sys.path.insert(0,(_R + '/scripts/r17/referee/cubic')); sys.path.insert(0,(_R + '/scripts/r18/cubic'))
import aud17 as A
from aud17 import Field, solve3, isolate, ival, lll, enum_ball, pari, mp
from fractions import Fraction as Fr
from family import data, coeffs, Dval
import sympy as sp
m,s,Bf=int(sys.argv[1]),int(sys.argv[2]),float(sys.argv[3])
d=data(m); v,u=d['v'],d['u']; j=(v+1)//2+v*s
cf,n1,n=coeffs(d,j); a3,a2,a1,a0=cf
K=Field(list(cf)); R=isolate(list(cf),A.DPS-60); D=Dval(d,j); mp.mp.dps=160
one=[Fr(1),Fr(0),Fr(0)]; psi=[Fr(0),Fr(1),Fr(0)]; pm1=[Fr(-1),Fr(1),Fr(0)]
g=[-x for x in K.inv(pm1)]; g2=K.mul(g,g); Zg=[one,g,g2]
zeta=[Fr(u),Fr(v),Fr(0)]; gam=K.inv(K.mul(zeta,pm1))
# traces of 1, psi, psi^2 (Newton): psi roots of a3 x^3 + a2 x^2 + a1 x + a0
e1_=-Fr(a2,a3); e2_=Fr(a1,a3); p1=e1_; p2=e1_*p1-2*e2_
tr=lambda X: 3*X[0]+p1*X[1]+p2*X[2]
add=lambda X,Y:[a+b for a,b in zip(X,Y)]; sc=lambda c,X:[c*a for a in X]
def Bf_(x,y,x2,y2):  # B(x e1+y e2, x2 e1 + y2 e2)
    t=add(K.mul(x,x2), add(K.mul(psi,add(K.mul(x,y2),K.mul(x2,y))), K.mul(add(one,psi),K.mul(y,y2))))
    return K.mul(gam,t)
basis=[(Zg[i],[Fr(0)]*3) for i in range(3)]+[([Fr(0)]*3,Zg[i]) for i in range(3)]
G=[[2*tr(Bf_(bi[0],bi[1],bj[0],bj[1])) for bj in basis] for bi in basis]
assert all(x.denominator==1 for r in G for x in r)
G=[[int(x) for x in r] for r in G]
# run values
F=A.fib(4*m+20)
runtr=[tr(K.mul(gam,[Fr(F[2*k-1]),Fr(F[2*k]),Fr(0)])) for k in range(-(m//2),m//2+1)]
Bmax=Bf*float(min(runtr))
print(f'm={m} j={j} log d={math.log(abs(D)):.1f} min run trace={float(min(runtr)):.4g} max={float(max(runtr)):.4g}; B={Bmax:.4g}',flush=True)
Gp=pari.matrix(6,6,[x for r in G for x in r])
qm=pari.qfminim(Gp,int(2*Bmax),flag=2)
Mv=qm[2]; vecs=[[int(Mv[c][i]) for i in range(6)] for c in range(len(Mv))]; print("qm",qm[0],qm[1])
print('vectors (mod ±):',len(vecs),flush=True)
mpsi=[(mp.mpf(r[0].numerator)/r[0].denominator+mp.mpf(r[1].numerator)/r[1].denominator)/2 for r in R]
emb=lambda X:[mp.mpf(X[0].numerator)/X[0].denominator+mp.mpf(X[1].numerator)/X[1].denominator*x+mp.mpf(X[2].numerator)/X[2].denominator*x*x for x in mpsi]
Ob=[g for g in Zg]; Obemb=[emb(b) for b in Ob]
def indec(P):
    for Bq in PRE:
        if all(ival([P[l]-Bq[l] for l in range(3)],Rj)[0]>0 for Rj in R): return False
    pe=emb(P)
    Am=[[Obemb[i][jj]/pe[jj] for jj in range(3)] for i in range(3)]
    Bred,U=lll(Am)
    cand=enum_ball(Bred,[mp.mpf(1)/2]*3,mp.sqrt(3)/2*(1+mp.mpf(10)**-40))
    for tt in cand:
        coef=[sum(tt[i]*U[i][jj] for i in range(3)) for jj in range(3)]
        a=[sum(coef[jj]*Ob[jj][ll] for jj in range(3)) for ll in range(3)]
        if all(x==0 for x in a) or a==P: continue
        ok=True
        for jj in range(3):
            I=ival(a,R[jj]); D2=ival([P[ll]-a[ll] for ll in range(3)],R[jj])
            if not (I[0]>0 and D2[0]>0):
                if I[1]>0 and D2[1]>0: raise RuntimeError('undecided')
                ok=False;break
        if ok: return False
    return True
def elt(c): return [sum(c[i]*Zg[i][l] for i in range(3)) for l in range(3)]

def topari(X): return pari(f'{X[0]}+({X[1]})*x+({X[2]})*x^2')
Mz=[[Zg[jj][i] for jj in range(3)] for i in range(3)]
Yv=sp.symbols('Y'); hpol=sp.Poly(sp.expand(a3*(Yv-1)**3+a2*(Yv-1)**2*Yv+a1*(Yv-1)*Yv**2+a0*Yv**3),Yv)
hco=[int(c) for c in hpol.all_coeffs()]; assert hco[0]==1
pari(f'NFH=nfinit(t^3+({hco[1]})*t^2+({hco[2]})*t+({hco[3]}))')
reps=[]  # (element, norm)
def sqclass(al):
    N=K.norm(al)
    for i,(b,Nb) in enumerate(reps):
        q=N*Nb
        if q>0 and math.isqrt(q.numerator)**2==q.numerator and math.isqrt(q.denominator)**2==q.denominator:
            ab=K.mul(al,b); co=solve3(Mz,ab)
            if len(pari(f'nffactor(NFH, x^2 - ({co[0]}+({co[1]})*t+({co[2]})*t^2))')[0])==2: return i
    reps.append((al,N)); return len(reps)-1
PRE=[one]
# run classes first
runcl=set()
for k in range(-(m//2),m//2+1):
    P=K.mul(gam,[Fr(F[2*k-1]),Fr(F[2*k]),Fr(0)])
    if all(ival(P,Rj)[0]>0 for Rj in R) and indec(P): runcl.add(sqclass(P)); PRE.append(P)
print('run classes:',len(runcl),flush=True)
seen={}; t0=time.time()
for c in vecs:
    x=elt(c[:3]); y=elt(c[3:])
    al=Bf_(x,y,x,y)
    key=tuple(al)
    if key in seen: continue
    if abs(K.norm(al))>abs(D): seen[key]=None; continue
    if not indec(al): seen[key]=None; continue
    nz=abs(K.norm(add(add(K.mul(x,x),K.mul(x,y)),sc(-1,K.mul(y,y)))))
    cl=sqclass(al)
    seen[key]=(cl,nz)
ind=[vv for vv in seen.values() if vv]
cls=set(c for c,_ in ind); new=cls-runcl
from collections import Counter
print(f'indecomposable values: {len(ind)}; classes {len(cls)} (run {len(runcl)}, new {len(new)}); orbit invariants |N(z)|: {sorted(Counter(nz for _,nz in ind).items())[:20]}; {time.time()-t0:.0f}s')
print('new classes with N(z):',sorted(set((c,nz) for c,nz in ind if c in new))[:40])
