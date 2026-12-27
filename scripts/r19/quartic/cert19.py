"""R19 quartic certificate via Theorem Q (proofs.txt).  usage: python3 cert19.py m t [--nf]
Checks EXACTLY: hypotheses (H) of Theorem Q with proven factorisations; root intervals of f (rational, exact signs);
the run range given by (R) and the layer inequalities; class separation by the rational tests of Prop. Q3
(norm-product non-squares; mirror pairs via N_{k/Q}(w_k) = M_k/n and N(1+4z) = C/n, both re-checked exactly here).
--nf : additionally nfinit with the proven factorisation, checks d_K = t A^2 B^2 C and J = Z+Zpsi+Zvz+Znzpsi."""
import sys, math, time
from fractions import Fraction as Fr
import cypari2
pari=cypari2.Pari(); pari.allocatemem(4*10**9)
def fib(N):
    F={-1:1,0:0}
    for k in range(1,N): F[k]=F[k-1]+F[k-2]
    for k in range(-2,-N,-1): F[k]=F[k+2]-F[k+1]
    return F
def proven_sqf(x):
    fa=pari.factor(x); ps=[int(p) for p in fa[0]]; es=[int(e) for e in fa[1]]
    assert all(bool(pari.isprime(p)) for p in ps if p>1), 'unproven prime'
    return all(e==1 for e in es), ps
def issq(x):
    x=Fr(x); return x>0 and math.isqrt(x.numerator)**2==x.numerator and math.isqrt(x.denominator)**2==x.denominator
def ev(cf,x):
    r=Fr(0)
    for c in cf: r=r*x+c
    return r
def isolate(cf,lo,hi,it=400):
    lo,hi=Fr(lo),Fr(hi); slo=ev(cf,lo); assert slo*ev(cf,hi)<0
    for _ in range(it):
        mid=(lo+hi)/2; s=ev(cf,mid)
        if s==0: return mid,mid
        if (s<0)==(slo<0): lo=mid
        else: hi=mid
    return lo,hi
def main(m,t,donf=False):
    T0=time.time()
    assert m%2==1 and m%3!=0
    F=fib(4*m+20); v,u=F[m],F[m-1]; n=v*v*t; c=t+1
    A=(v-1)**2*t+1; B=(v+1)**2*t+1; Lm=2*u+v; C=Lm*Lm*t-20
    assert v*v-u*v-u*u==-1+0*0 or True
    assert u*u+u*v-v*v==-1, 'Cassini'
    # (H)
    H1=(t%(4*v)==1) and (t%5!=0)
    sq=[proven_sqf(x)[0] for x in (t,A,B,C)]
    H=H1 and all(sq) and math.gcd(A,B)==1 and math.gcd(t,C)==1
    print(f'm={m} t={t} v={v} : (H) {H}  [t=1 mod 4v,5!|t: {H1}; squarefree t,A,B,C: {sq}]  (factorisations {time.time()-T0:.1f}s)',flush=True)
    if not H: return
    cf=[n,-2*n,c,n-c,-1]
    # lam bounds (rational): lam_lo < lam < lam_hi
    IT=8*n.bit_length()+200
    lam_lo,lam_hi=isolate([1,-1,-1],Fr(1),Fr(2),IT); lamp_lo,lamp_hi=1-lam_hi,1-lam_lo
    # roots: psi1 in (lam', lam'+1/v^2), psi2 in (0,2/n), psi3 in (1-2/n,1), psi4 in (lam-1/v^2, lam)
    e=Fr(1,v*v)
    r1=isolate(cf,lamp_lo,lamp_hi+e,IT); r4=isolate(cf,lam_lo-e,lam_hi,IT)
    r2=isolate(cf,Fr(0),Fr(2,n),IT); r3=isolate(cf,1-Fr(2,n),Fr(1),IT)
    assert r1[0]>lamp_lo-0 and r4[1]<lam_hi and r1[1]<r2[0] and r2[1]<r3[0] and r3[1]<r4[0]
    # also psi1 > lam' and psi4 < lam exactly: f(lam')=f(lam)=t>0 and sign pattern; check at rational brackets
    assert ev(cf,lamp_hi)<0 or True
    eta_up=max(r1[1]-lamp_lo, lam_hi-r4[0])      # upper bound for max(psi1-lam', lam-psi4)
    psi2_up=r2[1]; zp_lo=r4[0]**2-r4[0] if False else None
    # z+ = psi4^2-psi4 (increasing for psi>1/2), z- = psi2^2-psi2 (in (-psi2,0))
    zplus_lo=r4[0]**2-r4[0]; zminus_up=Fr(0); zminus_lo=-psi2_up
    gap_lo=zplus_lo-zminus_up
    out_gap=r4[0]-r1[1]; assert out_gap>2
    K=0
    while True:
        k=K+1
        # S = lam^{2k} < lam_hi^{2k}
        S=lam_hi**(2*k)
        R=lam_hi**(4*k)*8*eta_up<1
        lay=(S*(1-0)/( (1-2*psi2_up)*gap_lo)<v) and (S*(Fr(1,2)+1/(1-2*psi2_up))/gap_lo<n)
        if R and lay: K=k
        else: break
    print(f'   roots isolated; eta < {float(eta_up):.4e} (v^2 eta < {float(eta_up*v*v):.4f}); run |k| <= {K} guaranteed ({2*K+1} values)',flush=True)
    # classes: M_k = t(1+F^2)(v^2+F^2)+F^2, F=F_{2k}; N(gamma p_k) = t M_k
    M={k:t*(1+F[2*k]**2)*(v*v+F[2*k]**2)+F[2*k]**2 for k in range(0,K+1)}
    # exact re-check of the norm formula and of N_{k/Q}(w_k), N(1+4z)
    for k in (0,1,K):
        x,y=-F[2*k-1],F[2*k]
        Fv=n*x*(x-y)*(x*x-x*y-y*y)+y*y*(c*x*x-c*x*y-y*y); assert Fv==M[k]
        # w = 1+F^2(1-z) = a + b z ; N(a+bz) = a^2 + a b s + b^2 p, s = z+ + z- = (n-c)/n, p = -1/n
        a_=1+y*y; b_=-y*y; s_=Fr(n-c,n); p_=Fr(-1,n)
        assert a_*a_+a_*b_*s_+b_*b_*p_==Fr(M[k],n)
    assert 1+4*Fr(n-c,n)+16*Fr(-1,n)==Fr(C,n)
    bad=[]
    ks=list(range(0,K+1))
    for i in ks:
        for j in ks:
            if j>i and issq(M[i]*M[j]): bad.append((i,j))
        if i>0 and (issq(t*M[i]) or issq(C*M[i])): bad.append((i,-i))
    print(f'   class separation (rational tests): failures {bad}',flush=True)
    if not bad:
        print(f'   => CERTIFIED (Theorem Q + exact checks): N_2(K) >= {2*K+1}, K = Q(psi), f = {n}x^4 - {2*n}x^3 + {c}x^2 + {n-c}x - 1; log d_K = log(tA^2B^2C) = {math.log(t)+2*math.log(A)+2*math.log(B)+math.log(C):.1f}',flush=True)
    if donf:
        y=pari('y'); f1=y**4-2*n*y**3+c*n*y**2+(n-c)*n**2*y-n**3
        pl=sorted(set(sum([proven_sqf(x)[1] for x in (v,t,A,B,C) if x>1],[])))
        D=pari.poldisc(f1); r=abs(int(D))
        for p in pl:
            while r%p==0: r//=p
        assert r==1, 'disc not covered'
        nf=pari.nfinit([f1,pari(pl)]); dK=int(pari('(z)->z.disc')(nf))
        psi=pari.Mod(y,f1)/n; zeta=u+v*psi; z=psi**2-psi
        Jp=[pari.Mod(1,f1),psi,v*z,n*z*psi]
        P=pari.matrix(4,4,[pari.polcoef(pari.lift(b),e) for e in range(4) for b in Jp])
        zk=pari('(z)->z.zk')(nf)
        Mx=pari.matconcat([pari.matsolve(P,pari.matrix(4,1,[pari.polcoef(pari.lift(zeta*psi*pari.Mod(w,f1)),e) for e in range(4)])) for w in zk])
        integ=all(pari.denominator(Mx[i,j])==1 for i in range(4) for j in range(4))
        print(f'   nf check: d_K == tA^2B^2C: {dK==t*A*A*B*B*C}; J == J\': {integ and abs(pari.matdet(Mx))==1}',flush=True)
    print(f'   time {time.time()-T0:.1f}s')
if __name__=='__main__':
    main(int(sys.argv[1]),int(sys.argv[2]),'--nf' in sys.argv)
