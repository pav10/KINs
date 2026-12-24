import os as _os, sys as _sys
_HERE = _os.path.dirname(_os.path.abspath(__file__)); _ROOT = _os.path.join(_HERE, "..", "..", "..")
for _p in ("scripts/r11/edges", "scripts/r11/thomas", "scripts/r9/thomas", "scripts/r11/sporadic", "scripts/r12/s34", "scripts/r12/visibility", "src"):
    _sys.path.append(_os.path.join(_ROOT, _p))
# (i) exact check of the "b in Z e" criterion  Tr(Pi e'^2) + 2 sqrt(N Pi) N(e) < disc  for every case of the frame classification,
# with Tr computed independently in Z[g]/(g^2 - T g + q^2) (no closed forms assumed).
from fractions import Fraction as Fr
from sympy import divisors
class El:  # x + y*g, g^2 = T g - q^2
    def __init__(s,x,y,T,N): s.x=Fr(x); s.y=Fr(y); s.T=T; s.N=N
    def __mul__(s,o):
        if not isinstance(o,El): return El(s.x*o,s.y*o,s.T,s.N)
        yy=s.y*o.y
        return El(s.x*o.x-yy*s.N, s.x*o.y+s.y*o.x+yy*s.T, s.T,s.N)
    def __add__(s,o): return El(s.x+o.x,s.y+o.y,s.T,s.N)
    def __sub__(s,o): return El(s.x-o.x,s.y-o.y,s.T,s.N)
    def conj(s): return El(s.x+s.y*s.T,-s.y,s.T,s.N)
    def tr(s): return 2*s.x+s.y*s.T
    def nm(s): return (s*s.conj()).x
    def pw(s,k):
        r=El(1,0,s.T,s.N)
        for _ in range(k): r=r*s
        return r
bad=0; cases=0
for q in range(2,14):
  for n in range(2,7):
    for A in divisors(q*q-1):
        B=(q*q-1)//A; c0=A*q**(2*n)-B; disc=c0*c0-4*q**(2*n); T=A*c0-2
        g=El(0,1,T,q*q); gc=g.conj(); one=El(1,0,T,q*q)
        v1=(one+g)*Fr(1,A); eta=v1*g.pw(n)*Fr(1,q**(2*n)); etac=eta.conj()
        assert eta.nm()==1 and (eta*gc.pw(n)+one*B-etac*g.pw(n+1)).tr()==0 and (eta*gc.pw(n)+one*B-etac*g.pw(n+1)).y==0
        jm=n if A>1 else n-1
        G=lambda i: g.pw(i) if i>=0 else gc.pw(-i)
        def crit(Pi,e):
            global bad,cases
            cases+=1
            rho=Pi*e.conj()*e.conj()
            NP=Pi.nm(); r=int(round(float(NP)**0.5)); assert r*r==NP
            ok = rho.tr()+2*r*abs(e.nm()) < disc
            if not ok: bad+=1; print("FAIL",q,n,A)
            return ok
        def below1(x):  # some conjugate of x < 1  <=> not (x>1 and x'>1): x,x'>0 ; both >1 iff (x-1)>>0
            y=x+one*(-1); return not (y.tr()>0 and y.nm()>0)
        for j in range(1,jm+1):
            for k in range(1,jm+1):
                s=j+k
                # (a) Pi = g^s, s odd, e = eta g'^i, 2i = 2n+1-s
                if s%2==1:
                    i=(2*n+1-s)//2; e=eta*gc.pw(i); Pi=g.pw(s); crit(Pi,e)
                    r=n-2*i
                    # admissible m: m^2 e^2 << Pi  iff  m <= q^r (r>=0), none if r<0
                    R=Pi*e.conj()*e.conj()*Fr(1,q**(4*i))   # Pi/e^2
                    ex=(q**r if r>=0 else 0)
                    assert below1(R*Fr(1,(ex+1)**2)) and (ex==0 or not below1(R*Fr(1,ex**2))), ("a",q,n,A,j,k)
                # (b) Pi = eta g^s ; e = eta*G(i), 2i in {s-n-1, s-n}
                i2=s-n-1 if (s-n-1)%2==0 else s-n
                i=i2//2; e=eta*G(i); Pi=eta*g.pw(s); crit(Pi,e)
                R=Pi*e.conj()*e.conj()*Fr(1,int(e.nm())**2)
                if (s-n-1)%2==0: exp_=(int(B**0.5+1e-9) if A>1 else q) if i>=0 else 0
                else: exp_=(1 if A==1 else 0) if i>=0 else 0
                assert below1(R*Fr(1,(exp_+1)**2)) and (exp_==0 or not below1(R*Fr(1,exp_**2))), ("b",q,n,A,j,k)
                # (c) Pi = eta g^j g'^k ; e = g^i, 2i in {n+j-k, n+j-k+1}
                i=(n+j-k+1)//2; e=g.pw(i); Pi=eta*g.pw(j)*gc.pw(k); crit(Pi,e)
                R=Pi*e.conj()*e.conj()*Fr(1,int(e.nm())**2)
                assert below1(R), ("c",q,n,A,j,k)
                # (d) Pi = g^j g'^k, j-k odd >0 ; e = eta g'^i2, i2 = n-(j-k-1)/2
                if (j-k)%2==1 and j>k:
                    i=n-(j-k-1)//2; e=eta*gc.pw(i); Pi=g.pw(j)*gc.pw(k); crit(Pi,e)
                    R=Pi*e.conj()*e.conj()*Fr(1,int(e.nm())**2)
                    assert below1(R), ("d",q,n,A,j,k)
print("criterion cases checked:",cases," failures:",bad)
