import os as _os; _R = _os.path.abspath(_os.path.join(_os.path.dirname(_os.path.abspath(__file__)), '../../..'))
"""R18 degree-4 twisted run lattice (scratch): F = n x(x-y)(x^2-xy-y^2) + y^2 (c x^2 - c x y - y^2), n = v^2 (c-1),
v=F_m, u=F_{m-1} (m odd). zeta = u + v psi, gamma = 1/(zeta psi), G = gamma (I + psi X).
Exact certificate: O_K from nfbasis with a PROVEN factorisation of disc; J = zeta psi O_K; complete enumeration of
b in J with 0 << b << p_k (4-D Fincke-Pohst, exact interval re-check).  usage: python3 deg4.py m c"""
import sys, math, itertools, time
sys.path.insert(0,(_R + '/scripts/r17/referee/cubic'))
from aud17 import lll, enum_ball, pari, mp
from fractions import Fraction as Fr
mp.mp.dps=400
def fib(N):
    F={-1:1,0:0}
    for k in range(1,N): F[k]=F[k-1]+F[k-2]
    for k in range(-2,-N,-1): F[k]=F[k+2]-F[k+1]
    return F
class Field:
    def __init__(s,cf): s.cf=[Fr(c) for c in cf]; s.d=len(cf)-1
    def red(s,r):
        d=s.d; r=list(r)+[Fr(0)]*(2*d-1-len(r)); lead=s.cf[0]
        for e in range(2*d-2,d-1,-1):
            t=r[e]; r[e]=Fr(0)
            for i in range(1,d+1): r[e-i]-=t*s.cf[i]/lead
        return r[:d]
    def mul(s,A,B):
        r=[Fr(0)]*(2*s.d-1)
        for i in range(s.d):
            for j in range(s.d): r[i+j]+=A[i]*B[j]
        return s.red(r)
    def mat(s,A):
        cols=[s.mul(A,[Fr(1) if i==k else Fr(0) for i in range(s.d)]) for k in range(s.d)]
        return [[cols[j][i] for j in range(s.d)] for i in range(s.d)]
    def norm(s,A): return det(s.mat(A))
    def inv(s,A): return solve(s.mat(A),[Fr(1)]+[Fr(0)]*(s.d-1))
def det(M):
    M=[list(r) for r in M]; n=len(M); dd=Fr(1)
    for c in range(n):
        p=next((r for r in range(c,n) if M[r][c]!=0),None)
        if p is None: return Fr(0)
        if p!=c: M[c],M[p]=M[p],M[c]; dd=-dd
        dd*=M[c][c]
        for r in range(c+1,n):
            f=M[r][c]/M[c][c]; M[r]=[M[r][i]-f*M[c][i] for i in range(n)]
    return dd
def solve(M,b):
    n=len(M); M=[list(map(Fr,M[i]))+[Fr(b[i])] for i in range(n)]
    for c in range(n):
        p=next(r for r in range(c,n) if M[r][c]!=0); M[c],M[p]=M[p],M[c]
        for r in range(n):
            if r!=c and M[r][c]!=0:
                f=M[r][c]/M[c][c]; M[r]=[M[r][i]-f*M[c][i] for i in range(n+1)]
    return [M[i][n]/M[i][i] for i in range(n)]
def ev(cf,x):
    r=0
    for c in cf: r=r*x+c
    return r
def run(m,c,Kmax=None):
    T0=time.time(); F=fib(4*m+20); v,u=F[m],F[m-1]; n=v*v*(c-1)
    cf=[n,-2*n,c,n-c,-1]; K=Field(cf)
    # F(-u,v) = -v^2
    Fxy=lambda x,y: n*x**4-2*n*x**3*y+c*x*x*y*y+(n-c)*x*y**3-y**4
    assert Fxy(-u,v)==-v*v
    # roots: isolate 4 real roots with exact sign checks
    rts=sorted(mp.re(r) for r in mp.polyroots(cf,maxsteps=4000,extraprec=2000))
    w=Fr(1,10**300); R=[]
    for r in rts:
        cc=Fr(mp.nstr(r,330,strip_zeros=False)); lo,hi=cc-w,cc+w; assert ev(cf,lo)*ev(cf,hi)<0; R.append((lo,hi))
    assert all(R[i][1]<R[i+1][0] for i in range(3))
    lam=(1+5**.5)/2
    q=lambda x:x*x-x-1
    assert all(q(R[i][0])<0 and q(R[i][1])<0 for i in range(4)), 'roots in (lam\',lam)'
    # monic model psi'=n psi : f1(x)=n^3 f(x/n)
    f1=f'x^4+({-2*n})*x^3+({c*n})*x^2+({(n-c)*n*n})*x+({-n**3})'
    D1=int(pari.poldisc(pari(f1)))
    fa=pari.factor(abs(D1)); ps=[int(fa[0][i]) for i in range(len(fa[0]))]
    assert all(bool(pari.isprime(p)) for p in ps)
    zk=pari.nfbasis([pari(f1),pari(ps)])   # proven: all prime divisors supplied
    nfd=int(pari.nfdisc([pari(f1),pari(ps)]))
    # basis elements as polynomials in psi' -> coordinates in (1,psi,psi^2,psi^3)
    basis=[]
    for b in zk:
        co=[Fr(0)]*4
        pol=pari.Vec(pari.lift(b)) if False else None
        bb=pari(b)
        # bb is a polynomial in x (=psi') with rational coeffs
        deg=int(pari.poldegree(bb))
        for e in range(deg+1):
            ce=pari.polcoef(bb,e); co[e]+=Fr(int(pari.numerator(ce)),int(pari.denominator(ce)))*Fr(n)**e
        basis.append(co)
    Mz=[[basis[j][i] for j in range(4)] for i in range(4)]
    inOK=lambda el: all(x.denominator==1 for x in solve(Mz,el))
    zeta=[Fr(u),Fr(v),Fr(0),Fr(0)]; psi=[Fr(0),Fr(1),Fr(0),Fr(0)]
    zp=K.mul(zeta,psi); gam=K.inv(zp)
    assert inOK(gam) and inOK(K.mul(gam,psi)), 'gamma, gamma psi in O_K'
    # signs of zeta psi at roots (all +)
    iv=mp.iv; iv.dps=380
    def ival(A,Rj):
        x=iv.mpf([str(Rj[0].numerator/1) if False else mp.mpf(Rj[0].numerator)/Rj[0].denominator, mp.mpf(Rj[1].numerator)/Rj[1].denominator])
        s=iv.mpf(0)
        for e in range(len(A)-1,-1,-1): s=s*x+iv.mpf(mp.mpf(A[e].numerator)/A[e].denominator) if False else s*x+iv.mpf([mp.mpf(A[e].numerator)/A[e].denominator]*2)
        return s
    def sgn(A,Rj):
        I=ival(A,Rj)
        if I.a>0: return 1
        if I.b<0: return -1
        return 0
    assert all(sgn(zp,Rj)==1 for Rj in R), 'zeta psi >> 0'
    Jb=[K.mul(zp,b) for b in basis]
    den=1
    for b in Jb:
        for x in b: den=den*x.denominator//math.gcd(den,x.denominator)
    Mi=pari.matrix(4,4,[int(Jb[j][i]*den) for i in range(4) for j in range(4)])
    H=pari.mathnf(Mi); Hm=[[Fr(int(H[i,j]),den) for j in range(4)] for i in range(4)]
    plane=(Hm[0][0]==1 and Hm[1][1]==1 and all(Hm[i][0]==0 for i in (1,2,3)) and all(Hm[i][1]==0 for i in (2,3)) and Hm[0][1].denominator==1)
    Jbasis=[[Hm[i][j] for i in range(4)] for j in range(4)]
    idx2=Fr(abs(D1),abs(nfd)); i_index=math.isqrt(int(idx2*1)) if idx2.denominator==1 else None
    print(f'deg4 m={m} c={c} v={v} n={n}; disc(f1) digits {len(str(abs(D1)))}, d_K={nfd} (log {math.log(abs(nfd)):.1f}); [O_K:Z[psi\']] = {i_index}; J cap plane = Z+Z psi: {plane}',flush=True)
    mpsi=[(mp.mpf(r[0].numerator)/r[0].denominator+mp.mpf(r[1].numerator)/r[1].denominator)/2 for r in R]
    emb=lambda X:[sum(mp.mpf(X[e].numerator)/X[e].denominator*x**e for e in range(4)) for x in mpsi]
    Bemb=[emb(b) for b in Jbasis]
    if Kmax is None: Kmax=(m+3)//2
    res={}
    for k in list(range(0,Kmax+1))+list(range(-1,-Kmax-1,-1)):
        x0,y0=F[2*k-1],F[2*k]; P=[Fr(x0),Fr(y0),Fr(0),Fr(0)]
        if not all(sgn(P,Rj)==1 for Rj in R): res[k]='not tp'; continue
        pe=emb(P)
        A=[[Bemb[i][j]/pe[j] for j in range(4)] for i in range(4)]
        Bred,U=lll(A)
        cand=enum_ball(Bred,[mp.mpf(1)/2]*4,mp.mpf(1)*(1+mp.mpf(10)**-40))
        genuine=0
        for tt in cand:
            coef=[sum(tt[i]*U[i][j] for i in range(4)) for j in range(4)]
            a=[sum(coef[j]*Jbasis[j][l] for j in range(4)) for l in range(4)]
            inside=True
            dec=True
            for Rj in R:
                I1=ival(a,Rj); I2=ival([P[l]-a[l] for l in range(4)],Rj)
                if I1.b<=0 or I2.b<=0: inside=False
                elif not (I1.a>0 and I2.a>0): dec=False
            if not dec: raise RuntimeError('undecided')
            genuine+=inside
        res[k]='indec' if genuine==0 else 'DEC'
    runk=sorted(k for k in res if res[k]=='indec')
    lo=0
    while lo-1 in runk: lo-=1
    hi=0
    while hi+1 in runk: hi+=1
    ks=list(range(lo,hi+1))
    nr={k:K.norm([Fr(F[2*k-1]),Fr(F[2*k]),Fr(0),Fr(0)]) for k in ks}
    def issq(x):
        x=Fr(x)
        return x>0 and math.isqrt(x.numerator)**2==x.numerator and math.isqrt(x.denominator)**2==x.denominator
    sqp=[(k,l) for k,l in itertools.combinations(ks,2) if issq(nr[k]*nr[l])]
    print(f'   indecomposable gamma p_k for k in [{lo},{hi}] ({hi-lo+1} values); square-norm pairs {sqp}; time {time.time()-T0:.1f}s',flush=True)
    return lo,hi,sqp
if __name__=='__main__':
    run(int(sys.argv[1]),int(sys.argv[2]))
