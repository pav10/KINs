import os as _os; _R = _os.path.abspath(_os.path.join(_os.path.dirname(_os.path.abspath(__file__)), '../../..'))
"""R18 certificate for the line family (family.py): exact, complete enumeration (aud17 engine, imported read-only).
usage: python3 cert18.py m s   (j = (v+1)/2 + v*s)"""
import sys, math, itertools, time
sys.path.insert(0,(_R + '/scripts/r17/referee/cubic'))
import aud17 as A
from aud17 import Field, solve3, isolate, ival, dedekind, lll, enum_ball, pari, mp
from fractions import Fraction as Fr
from family import data, coeffs, Dval, disc_form
def certify18(m,s,Kmax=None,factor_timeout=None):
    T0=time.time()
    d=data(m); v,u,W=d['v'],d['u'],d['W']
    j=(v+1)//2+v*s
    cf,n1,n=coeffs(d,j)
    a3,a2,a1,a0=cf
    F=A.fib(4*m+20)
    assert sum(cf)==1, 'F(1,1)=1'
    K=Field(list(cf))
    R=isolate(list(cf),A.DPS-60)
    psi=[0,1,0]; one=[1,0,0]; pm1=[Fr(-1),Fr(1),Fr(0)]
    g=[-x for x in K.inv(pm1)]
    # h(y)=F(y-1,y): coefficients
    import sympy as sp
    Y=sp.symbols('Y')
    hpol=sp.Poly(sp.expand(a3*(Y-1)**3+a2*(Y-1)**2*Y+a1*(Y-1)*Y**2+a0*Y**3),Y)
    hco=[int(c) for c in hpol.all_coeffs()]; assert hco[0]==1 and len(hco)==4
    g2=K.mul(g,g); g3=K.mul(g2,g)
    assert all(g3[i]+hco[1]*g2[i]+hco[2]*g[i]+hco[3]*one[i]==0 for i in range(3)), 'h(g)!=0'
    Zg=[[Fr(1),Fr(0),Fr(0)],g,g2]
    D=disc_form(cf); assert D==Dval(d,j)
    assert int(pari.poldisc(pari(f'y^3+({hco[1]})*y^2+({hco[2]})*y+({hco[3]})')))==D
    # factor D via its three factors
    l=u*u*W*W*j-4; qv=(d['a']*j*j+d['b']*j+d['c']); assert qv%(v*v)==0; qv//=v*v
    assert j*l*qv==D
    t=time.time(); ps={}
    for N in (j,l,qv):
        fa=pari.factor(abs(N))
        for i in range(len(fa[0])):
            p=int(fa[0][i]); e=int(fa[1][i]); assert bool(pari.isprime(p)); ps[p]=ps.get(p,0)+e
    prod=1
    for p,e in ps.items(): prod*=p**e
    assert prod==abs(D)
    sq=sorted(p for p,e in ps.items() if e>=2)
    M_ok=all(dedekind(hco,p) for p in sq)
    print(f'm={m} s={s} v={v} j={j} n={n}\n  D = j*l*Q/v^2 (digits {len(str(abs(D)))}), proven factorisation ({time.time()-t:.1f}s); p^2|D: {sq}; (M) by Dedekind: {M_ok}',flush=True)
    assert M_ok
    zeta=[Fr(u),Fr(v),Fr(0)]; assert K.norm(zeta)==Fr(-1,n1)
    zp=K.mul(zeta,pm1); gam=K.inv(zp)
    Mz=[[Zg[jj][i] for jj in range(3)] for i in range(3)]
    for el,name in ((gam,'gamma'),(K.mul(gam,psi),'gamma psi')):
        co=solve3(Mz,el); assert all(x.denominator==1 for x in co), name
    sz=[ival(zeta,Rj) for Rj in R]; sp_=[ival(pm1,Rj) for Rj in R]
    assert sz[1][0]>0 and sz[2][0]>0 and sp_[0][1]<0 and sp_[1][0]>0 and sp_[2][0]>0
    q=lambda x:x*x-x-1
    assert all(q(R[i][0])<0 and q(R[i][1])<0 for i in range(3))
    Jb=[K.mul(zp,e) for e in Zg]
    den=1
    for b in Jb:
        for x in b: den=den*x.denominator//math.gcd(den,x.denominator)
    Mi2=pari.matrix(3,3,[int(Jb[jj][i]*den) for i in range(3) for jj in range(3)])
    H2=pari.mathnf(Mi2); Hm2=[[Fr(int(H2[i,jj]),den) for jj in range(3)] for i in range(3)]
    plane=Hm2[0][0]==1 and Hm2[1][1]==1 and Hm2[1][0]==0 and Hm2[2][0]==0 and Hm2[2][1]==0 and Hm2[0][1].denominator==1
    print(f'  J cap (Q+Q psi) = Z+Z psi: {plane}; H = {Hm2[2][2]} (= v: {Hm2[2][2]==v})',flush=True)
    Jbasis=[[Hm2[0][jj],Hm2[1][jj],Hm2[2][jj]] for jj in range(3)]
    mpsi=[(mp.mpf(r[0].numerator)/r[0].denominator+mp.mpf(r[1].numerator)/r[1].denominator)/2 for r in R]
    emb=lambda X:[mp.mpf(X[0].numerator)/X[0].denominator+mp.mpf(X[1].numerator)/X[1].denominator*x+mp.mpf(X[2].numerator)/X[2].denominator*x*x for x in mpsi]
    Bemb=[emb(b) for b in Jbasis]
    if Kmax is None: Kmax=(m+1)//2
    res={}
    for k in list(range(0,Kmax+1))+list(range(-1,-Kmax-1,-1)):
        x0,y0=F[2*k-1],F[2*k]; P=[Fr(x0),Fr(y0),Fr(0)]
        Pi=[ival(P,Rj) for Rj in R]
        if not all(I[0]>0 for I in Pi): res[k]='not tp'; continue
        pe=emb(P)
        Am=[[Bemb[i][jj]/pe[jj] for jj in range(3)] for i in range(3)]
        Bred,U=lll(Am)
        cand=enum_ball(Bred,[mp.mpf(1)/2]*3,mp.sqrt(3)/2*(1+mp.mpf(10)**-40))
        genuine=[]
        for tt in cand:
            coef=[sum(tt[i]*U[i][jj] for i in range(3)) for jj in range(3)]
            a=[sum(coef[jj]*Jbasis[jj][ll] for jj in range(3)) for ll in range(3)]
            inside=True; dec=True
            for jj in range(3):
                I=ival(a,R[jj]); D2=ival([P[ll]-a[ll] for ll in range(3)],R[jj])
                if I[1]<=0 or D2[1]<=0: inside=False
                elif not (I[0]>0 and D2[0]>0): dec=False
            if not dec: raise RuntimeError(('undecided',k,a))
            if inside: genuine.append(a)
        res[k]=('indec' if not genuine else 'DEC',len(cand),len(genuine))
    run=sorted(k for k in res if res[k]!='not tp' and res[k][0]=='indec')
    lo=0
    while lo-1 in run: lo-=1
    hi=0
    while hi+1 in run: hi+=1
    print(f'  indecomposable gamma p_k (complete enumeration) for k in [{lo},{hi}]: {hi-lo+1} values',flush=True)
    ks=list(range(lo,hi+1))
    nr={k:K.norm([Fr(F[2*k-1]),Fr(F[2*k]),Fr(0)]) for k in ks}
    def issq(x):
        x=Fr(x)
        if x<0: return False
        a,b=x.numerator,x.denominator; return math.isqrt(a)**2==a and math.isqrt(b)**2==b
    sqp=[(k,l) for k,l in itertools.combinations(ks,2) if issq(nr[k]*nr[l])]
    print(f'  pairs with square norm product: {sqp} => distinct square classes >= {len(ks)-len(set(x for p in sqp for x in p[1:]))}',flush=True)
    import math as _m
    print(f'  log d_K = {_m.log(abs(D)):.1f};  time {time.time()-T0:.1f}s',flush=True)
    return lo,hi,sqp
if __name__=='__main__':
    certify18(int(sys.argv[1]),int(sys.argv[2]))
