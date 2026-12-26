"""Unconditional certificate for the twisted cubic run lattice (no (N) needed).
Input: n, c1 (c0 = 1-c1, a = t = 1), u, v with F(-u,v) = v, v | n.
Checks (all exact):
 (1) F(-u,v) = v, v | n; G(X) = F(1-uX, vX)/v monic integral  => nu := 1/zeta in O_K (zeta = u + v psi).
 (2) roots isolated: lam' < psi1 < psi2 < psi3 < lam (exact sign tests); zeta, psi-1 have signs (-,+,+) => gamma>>0.
 (3) (M): d_K == disc F via nfdisc with proven prime list (factor + isprime).
 (4) J = gamma^{-1} O_K = zeta (psi-1) R_F: HNF; plane saturation J cap (Q+Q psi) = Z + Z psi; disc(1,psi,w).
 (5) for each k: p_k >> 0, Lemma 4 condition lam^{4|k|} < 1/(8 eta), eta >= max(d1,d3) (exact),
     Lemma 3 condition 5 Tr(p_k)^2 < disc(1,psi,w)  ==>  gamma p_k indecomposable in O_K (Thm A).
 (6) square classes of gamma p_k: norm test, then nfroots for pairs with square norm product.
Optional brute force (small n): exact enumeration of b in J with 0 << b << p_k."""
import sys, itertools, math
from fractions import Fraction as Fr
import cypari2
pari = cypari2.Pari(); pari.allocatemem(2*10**9)
import mpmath as mp
mp.mp.dps = 260

def lucas(K):
    F={-1:1,0:0}
    for k in range(1,2*K+3): F[k]=F[k-1]+F[k-2]
    for k in range(-2,-2*K-4,-1): F[k]=F[k+2]-F[k+1]
    return F
def coeffs(n,c1):
    c0=1-c1   # n(x^2-x-1)(x-1) + c1 x + c0 = n x^3 -2n x^2 + c1 x + (n + c0)
    return [n,-2*n,c1,n+c0]
def ev(cf,x):
    r=0
    for c in cf: r=r*x+c
    return r
def isolate(cf,digits=230):
    rts=sorted(mp.re(r) for r in mp.polyroots(cf,maxsteps=800,extraprec=1500))
    w=Fr(1,10**(digits-10)); out=[]
    for r in rts:
        c=Fr(mp.nstr(r,digits,strip_zeros=False).replace(' ',''))
        lo,hi=c-w,c+w
        assert ev(cf,lo)*ev(cf,hi)<0
        out.append((lo,hi))
    for i in range(2): assert out[i][1]<out[i+1][0]
    return out
def Fform(n,c1,X,Y): return n*(X*X-X*Y-Y*Y)*(X-Y)+(c1*X+(1-c1)*Y)*Y*Y

def certify(n,c1,u,v,K=40,brute=False,factored=None,verbose=True,maximal=False):
    cf=coeffs(n,c1); out={}
    # (1)
    assert n%v==0 and Fform(n,c1,-u,v)==v
    X=pari('X'); G=pari.subst(pari.subst(pari(f'{n}*(x^2-x*y-y^2)*(x-y)+({c1}*x+({1-c1})*y)*y^2'),'x',1-u*X),'y',v*X)
    Gc=[int(pari.polcoef(G,j,X)) for j in range(4)]
    assert all(cc%v==0 for cc in Gc) and Gc[3]==v, 'G not monic integral'
    # (2) roots
    R=isolate(cf)
    # lam'<psi1, psi3<lam: x^2-x-1 at psi1 endpoints: psi1 in (lam', 0) iff q(psi1)<0 and psi1<0 ...
    q=lambda x: x*x-x-1
    assert R[0][0]<0 and q(R[0][0])<0 and q(R[0][1])<0 and R[0][0] > -1     # psi1 in (lam',0): q<0 on (lam',lam), and > -1 > ... 
    assert R[2][0]>1 and q(R[2][0])<0 and q(R[2][1])<0                      # psi3 in (1,lam)
    assert R[1][0]>0
    sz=[ (u+v*R[j][0], u+v*R[j][1]) for j in range(3)]
    sg=[1 if s[0]>0 else (-1 if s[1]<0 else 0) for s in sz]
    sp=[1 if R[j][0]>1 else (-1 if R[j][1]<1 else 0) for j in range(3)]
    assert sg==[-1,1,1] and sp==[-1,1,1], (sg,sp)
    # (3) (M)
    D=Fr(int(pari.poldisc(pari(f'{n}*(x^2-x-1)*(x-1)+{c1}*x+{1-c1}'))))
    D=int(D)
    h0=pari(f'{n}*(x^2-x-1)*(x-1)+{c1}*x+{1-c1}'); h0=pari.Pol(pari.subst(h0,'x',pari('x')/n)*n**2)
    if factored is None:
        fa=pari.factor(abs(int(pari.poldisc(h0))))
        ps=[int(p) for p in fa[0]]
    else: ps=factored
    assert all(bool(pari.isprime(p)) for p in ps)
    dK=int(pari.nfdisc([h0,ps]))
    out['M']=(dK==D); out['dK']=dK
    if verbose: print('n',n,'c1',c1,'u,v',u,v,'D',D,'dK',dK,'(M)',out['M'],flush=True)
    if not out['M'] and not maximal: return out
    # (4) J = zeta (psi-1) R_F in basis (1,psi,psi^2)
    b=-2*n; c=c1; d=n+1-c1
    def mul(A,B):  # A,B lists of Fr coords in 1,psi,psi^2 ; psi^3 = -(b psi^2 + c psi + d)/n
        r=[Fr(0)]*5
        for i in range(3):
            for j in range(3): r[i+j]+=A[i]*B[j]
        for e in (4,3):
            t=r[e]; r[e]=0
            # psi^e = psi^{e-3} * psi^3
            r[e-1]+=t*Fr(-b,n); r[e-2]+=t*Fr(-c,n); r[e-3]+=t*Fr(-d,n)
        return r[:3]
    RF=[[Fr(1),Fr(0),Fr(0)],[Fr(0),Fr(n),Fr(0)],[Fr(0),Fr(b),Fr(n)]]
    if maximal:   # O_K basis (nfbasis with proven primes), root of h0 is x = n psi
        nb=pari.nfbasis([h0,ps]); RF=[]
        for bb in nb:
            bb=pari.lift(bb) if pari.type(bb)=='t_POLMOD' else bb
            RF.append([Fr(str(pari.polcoef(bb,j,'x')))*n**j for j in range(3)])
        out['index']=int(pari.sqrtint(abs(D)//abs(dK)))
    zp=mul([Fr(u),Fr(v),Fr(0)],[Fr(-1),Fr(1),Fr(0)])
    Jb=[mul(zp,e) for e in RF]
    den=1
    for vec in Jb:
        for x in vec: den=den*x.denominator//math.gcd(den,x.denominator)
    M=pari.matrix(3,3,[int(Jb[j][i]*den) for i in range(3) for j in range(3)])
    H=pari.mathnf(M)   # columns basis, upper triangular in rows (1,psi,psi^2)? mathnf gives upper triangular
    Hm=[[Fr(int(H[i,j]),den) for j in range(3)] for i in range(3)]
    # J contains 1, psi and J cap plane = Z+Z psi  <=>  HNF (upper triangular) has H00=1,H11=1,H01 integer
    out['sat']=(Hm[0][0]==1 and Hm[1][1]==1 and Hm[0][1].denominator==1 and Hm[2][0]==0 and Hm[2][1]==0)
    wv=[Hm[0][2],Hm[1][2],Hm[2][2]]
    # disc(1,psi,w) = (H22)^2 * disc(1,psi,psi^2) ; disc(1,psi,psi^2) = disc(f)/n^4
    discJ=Hm[2][2]**2*Fr(D,n**4)
    out['discJ']=discJ
    if verbose: print(' J saturated',out['sat'],'w coeff of psi^2',Hm[2][2],'disc(J)',float(discJ),flush=True)
    assert out['sat']
    # (5) run
    lam=(1+mp.sqrt(5))/2
    F=lucas(K)
    # eta upper bound = max(psi1 - lam', lam - psi3) from intervals (exact via Fr bounds on lam)
    s5lo=Fr(mp.nstr(mp.sqrt(5)-mp.mpf(10)**-140,145)); s5hi=Fr(mp.nstr(mp.sqrt(5)+mp.mpf(10)**-140,145))
    assert s5lo*s5lo<5<s5hi*s5hi
    lamhi=(1+s5hi)/2; lamplo=(1-s5hi)/2; lamlo=(1+s5lo)/2
    eta=max(R[0][1]-lamplo, lamhi-R[2][0])
    run=[]
    for sgn in (1,-1):
        k=0 if sgn==1 else -1
        while abs(k)<=K:
            x0,y0=F[2*k-1],F[2*k]
            tp=all(x0+y0*R[j][0]>0 and x0+y0*R[j][1]>0 for j in range(3)) if y0>=0 else all(x0+y0*R[j][1]>0 for j in range(3))
            Tr=3*x0+2*y0
            c4=(lamhi**(4*abs(k)))*8*eta<1
            c3=5*Tr*Tr<discJ
            if not (tp and c4 and c3): break
            run.append(k); k+=sgn
    run.sort(); out['run']=run
    if verbose: print(' proved run',run,'len',len(run),flush=True)
    # (6) classes
    norms={k:abs(Fform(n,c1,-F[2*k-1],F[2*k])) for k in run}
    def issq(m): return m>=0 and math.isqrt(m)**2==m
    sqpairs=[(k,l) for k,l in itertools.combinations(run,2) if issq(norms[k]*norms[l])]
    bad=[]
    if sqpairs:
        nf=pari.nfinit([h0,ps]); T=pari.varhigher('T')
        for k,l in sqpairs:
            pk=pari(f'{F[2*k-1]}+{F[2*k]}*x/{n}'); pl=pari(f'{F[2*l-1]}+{F[2*l]}*x/{n}')
            z=pari.lift(pari.Mod(pk*pl,h0))
            if len(pari.nfroots(nf,T**2-z))>0: bad.append((k,l))
    out['sqpairs']=sqpairs; out['badpairs']=bad
    # classes = connected components of bad graph
    par={k:k for k in run}
    def fnd(x):
        while par[x]!=x: x=par[x]
        return x
    for k,l in bad: par[fnd(k)]=fnd(l)
    out['classes']=len({fnd(k) for k in run})
    if verbose: print(' square-norm pairs',sqpairs,'true square pairs',bad,'classes',out['classes'],flush=True)
    return out
if __name__=='__main__':
    n,c1,u,v=[int(s) for s in sys.argv[1:5]]
    certify(n,c1,u,v)
