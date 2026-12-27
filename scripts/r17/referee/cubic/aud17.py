"""Independent referee certificate (R17 audit) for the twisted cubic run lattice, a = t = 1.
Own code: K-arithmetic in basis (1,psi,psi^2) with Fractions; Z[g] built from g = -1/(psi-1) (not R_F's basis);
J = zeta(psi-1) Z[g]; (M) via proven factorisation + own Dedekind criterion (no nfdisc);
indecomposability by complete enumeration of ALL b in J with 0 << b << p_k (3-D: scaled box, LLL, Fincke-Pohst
with padded radius, exact interval re-check) -- no Lemma 3/4/S/V used; square classes by exact norms."""
import sys, itertools, math, time
from fractions import Fraction as Fr
import mpmath as mp
import cypari2
pari = cypari2.Pari(); pari.allocatemem(2*10**9)
sys.path.insert(0,'.')
DPS=700; mp.mp.dps=DPS

def fib(N):
    F={-1:1,0:0}
    for k in range(1,N): F[k]=F[k-1]+F[k-2]
    for k in range(-2,-N,-1): F[k]=F[k+2]-F[k+1]
    return F

class Field:
    def __init__(s,cf):  # cf = [a3,a2,a1,a0]
        s.cf=[Fr(c) for c in cf]
    def red(s,r):
        a3,a2,a1,a0=s.cf
        r=list(r)+[Fr(0)]*(5-len(r))
        for e in (4,3):
            t=r[e]; r[e]=Fr(0)
            r[e-1]-=t*a2/a3; r[e-2]-=t*a1/a3; r[e-3]-=t*a0/a3
        return r[:3]
    def mul(s,A,B):
        r=[Fr(0)]*5
        for i in range(3):
            for j in range(3): r[i+j]+=A[i]*B[j]
        return s.red(r)
    def mat(s,A):  # columns = A*1, A*psi, A*psi^2
        cols=[s.mul(A,e) for e in ([1,0,0],[0,1,0],[0,0,1])]
        return [[cols[j][i] for j in range(3)] for i in range(3)]
    def norm(s,A):
        M=s.mat(A)
        return (M[0][0]*(M[1][1]*M[2][2]-M[1][2]*M[2][1])-M[0][1]*(M[1][0]*M[2][2]-M[1][2]*M[2][0])
                +M[0][2]*(M[1][0]*M[2][1]-M[1][1]*M[2][0]))
    def inv(s,A):
        M=s.mat(A); return solve3(M,[Fr(1),Fr(0),Fr(0)])

def solve3(M,b):
    M=[list(map(Fr,row))+[Fr(b[i])] for i,row in enumerate(M)]
    for c in range(3):
        p=next(r for r in range(c,3) if M[r][c]!=0); M[c],M[p]=M[p],M[c]
        for r in range(3):
            if r!=c and M[r][c]!=0:
                f=M[r][c]/M[c][c]; M[r]=[M[r][i]-f*M[c][i] for i in range(4)]
    return [M[i][3]/M[i][i] for i in range(3)]

def ev(cf,x):
    r=0
    for c in cf: r=r*x+c
    return r
def isolate(cf,digits):
    rts=sorted(mp.re(r) for r in mp.polyroots(cf,maxsteps=2000,extraprec=4*DPS))
    w=Fr(1,10**(digits)); out=[]
    for r in rts:
        c=Fr(mp.nstr(r,digits+30,strip_zeros=False).replace(' ',''))
        lo,hi=c-w,c+w; assert ev(cf,lo)*ev(cf,hi)<0
        out.append((lo,hi))
    assert out[0][1]<out[1][0] and out[1][1]<out[2][0]
    return out
def ival(A,R):  # interval of A0 + A1 r + A2 r^2 for r in R=(lo,hi) (monotone pieces handled by brute endpoints+vertex)
    lo,hi=R
    pts=[lo,hi]
    if A[2]!=0:
        xv=-A[1]/(2*A[2])
        if lo<xv<hi: pts.append(xv)
    vals=[A[0]+A[1]*x+A[2]*x*x for x in pts]
    return min(vals),max(vals)

def dedekind(h,p):
    import sympy as sp
    from sympy import Poly, symbols
    Y=symbols('y')
    hp=Poly(h,Y,modulus=p); fl=hp.factor_list()[1]
    prod=Poly(1,Y); gb=Poly(1,Y,modulus=p); tb=Poly(1,Y,modulus=p)
    for fac,e in fl:
        prod=prod*Poly([int(c)%p for c in fac.all_coeffs()],Y)**e; gb=gb*fac; tb=tb*fac**(e-1)
    q=Poly(h,Y)-prod
    assert all(int(c)%p==0 for c in q.all_coeffs())
    qb=Poly([int(c)//p for c in q.all_coeffs()],Y,modulus=p)
    return qb.gcd(gb).gcd(tb).degree()==0

def lll(B,delta=mp.mpf('0.99')):
    n=len(B); B=[list(r) for r in B]; U=[[1 if i==j else 0 for j in range(n)] for i in range(n)]
    dot=lambda a,b: mp.fsum(x*y for x,y in zip(a,b))
    def gs():
        Bs=[];mu=[[mp.mpf(0)]*n for _ in range(n)]
        for i in range(n):
            v=list(B[i])
            for j in range(i):
                mu[i][j]=dot(B[i],Bs[j])/dot(Bs[j],Bs[j]); v=[a-mu[i][j]*b for a,b in zip(v,Bs[j])]
            Bs.append(v)
        return Bs,mu
    k=1
    while k<n:
        Bs,mu=gs()
        for j in range(k-1,-1,-1):
            q=int(mp.nint(mu[k][j]))
            if q:
                B[k]=[a-q*b for a,b in zip(B[k],B[j])]; U[k]=[a-q*b for a,b in zip(U[k],U[j])]
                Bs,mu=gs()
        if dot(Bs[k],Bs[k])>=(delta-mu[k][k-1]**2)*dot(Bs[k-1],Bs[k-1]): k+=1
        else:
            B[k],B[k-1]=B[k-1],B[k]; U[k],U[k-1]=U[k-1],U[k]; k=max(k-1,1)
    return B,U

def enum_ball(B,c,r):
    """all integer t with |t B - c| <= r  (B rows, full rank 3)."""
    n=len(B); dot=lambda a,b: mp.fsum(x*y for x,y in zip(a,b))
    Bs=[];mu=[[mp.mpf(0)]*n for _ in range(n)]
    for i in range(n):
        v=list(B[i])
        for j in range(i):
            mu[i][j]=dot(B[i],Bs[j])/dot(Bs[j],Bs[j]); v=[a-mu[i][j]*b for a,b in zip(v,Bs[j])]
        Bs.append(v)
    nb=[dot(b,b) for b in Bs]
    cc=[dot(c,Bs[j])/nb[j] for j in range(n)]   # c = sum cc_j Bs_j (+ orthogonal part, zero: full rank)
    out=[]
    def rec(i,t,rem):
        # coordinate along Bs_i: t_i + sum_{l>i} t_l mu[l][i] - cc_i
        s=sum(t[l]*mu[l][i] for l in range(i+1,n))-cc[i]
        rad=mp.sqrt(max(rem,0)/nb[i])
        for ti in range(int(mp.floor(-s-rad))-1,int(mp.ceil(-s+rad))+2):
            d=(ti+s)**2*nb[i]
            if d<=rem:
                t2=dict(t); t2[i]=ti
                if i==0: out.append([t2[l] for l in range(n)])
                else: rec(i-1,t2,rem-d)
    rec(n-1,{},r*r)
    return out

def certify(m,c1=1,Kmax=None,extra=1):
    T0=time.time()
    F=fib(4*m+20); v,u=F[m],F[m-1]; n1=c1*v-u; n=v*n1; c0=1-c1
    cf=[n,-2*n,c1,n+c0]; K=Field(cf)
    R=isolate(cf,DPS-60); Rw=R
    psi=[0,1,0]; one=[1,0,0]
    pm1=[Fr(-1),Fr(1),Fr(0)]
    g=[-x for x in K.inv(pm1)]
    hco=[1,n-c1,n,-n]
    g2=K.mul(g,g); g3=K.mul(g2,g)
    assert all(g3[i]+hco[1]*g2[i]+hco[2]*g[i]+hco[3]*one[i]==0 for i in range(3)), 'h(g) != 0'
    Zg=[[Fr(1),Fr(0),Fr(0)],g,g2]
    # discriminant of h, exact
    D=int(pari.poldisc(pari(f'y^3+({n-c1})*y^2+({n})*y-({n})')))
    Cn=(n-c1)**2*(5*n-4*c1)-22*n*n+18*c1*n-27*n
    assert D==n*Cn
    zeta=[Fr(u),Fr(v),Fr(0)]
    assert K.norm(zeta)==Fr(-1,n1), 'N(zeta)'
    zp=K.mul(zeta,pm1); gam=K.inv(zp)
    # coordinates of gamma, gamma*psi, gamma*(1+psi) in Z[g]
    Mz=[[Zg[j][i] for j in range(3)] for i in range(3)]
    for el,name in ((gam,'gamma'),(K.mul(gam,psi),'gamma psi'),(K.mul(gam,[1,1,0]),'gamma(1+psi)')):
        co=solve3(Mz,el); assert all(x.denominator==1 for x in co), name+' not in Z[g]'
    # signs: zeta, psi-1 at the three roots; gamma >> 0
    sz=[ival(zeta,Rj) for Rj in R]; sp_=[ival(pm1,Rj) for Rj in R]
    assert sz[1][0]>0 and sz[2][0]>0 and sp_[0][1]<0 and sp_[1][0]>0 and sp_[2][0]>0
    # N(zeta) < 0 => sigma1(zeta) < 0 ; also check directly if decidable
    sig1 = 'neg by norm' if not (sz[0][1]<0) else 'neg (interval)'
    # roots in (lam', lam): q(x)=x^2-x-1 < 0 at interval endpoints of psi1 and psi3 (q<0 exactly on (lam',lam))
    q=lambda x:x*x-x-1
    assert all(q(R[j][0])<0 and q(R[j][1])<0 for j in range(3))
    # (M): proven factorisation of |D| and Dedekind at every p with p^2 | D
    t=time.time(); fa=pari.factor(abs(D)); ps=[(int(fa[0][i]),int(fa[1][i])) for i in range(len(fa[0]))]
    prod=1
    for p,e in ps: prod*=p**e
    assert prod==abs(D) and all(bool(pari.isprime(p)) for p,_ in ps)
    sq=[p for p,e in ps if e>=2]
    M_ok=all(dedekind(hco,p) for p in sq)
    print(f'm={m} c1={c1} v={v} n={n}\n  D=n*C, factorisation proven ({time.time()-t:.1f}s), primes with p^2|D: {sq}, (M) by Dedekind: {M_ok}; sigma1(zeta) {sig1}',flush=True)
    assert M_ok
    # J = zeta(psi-1) Z[g]
    Jb=[K.mul(zp,e) for e in Zg]
    den=1
    for b in Jb:
        for x in b: den=den*x.denominator//math.gcd(den,x.denominator)
    # HNF with pivot order psi^2, psi, 1 (columns) using pari on integer matrix rows->cols
    Mi=pari.matrix(3,3,[int(Jb[j][2-i]*den) for i in range(3) for j in range(3)])  # rows = (psi^2,psi,1) coords
    H=pari.mathnf(Mi)  # upper triangular: col0 in span of first row... pari: H upper triangular, columns
    Hm=[[Fr(int(H[i,j]),den) for j in range(3)] for i in range(3)]
    # PARI mathnf: upper triangular => column 0 = (h00,0,0) means multiple of psi^2 alone?? rows ordered (psi^2,psi,1):
    # upper triangular H has zeros BELOW diagonal: col0=(h00,0,0) is in psi^2 direction. We want plane part: reorder.
    # Do it directly instead: rows order (1,psi,psi^2) => col0 = c*1, col1 = x + y psi; plane = span(col0,col1).
    Mi2=pari.matrix(3,3,[int(Jb[j][i]*den) for i in range(3) for j in range(3)])
    H2=pari.mathnf(Mi2); Hm2=[[Fr(int(H2[i,j]),den) for j in range(3)] for i in range(3)]
    plane=Hm2[0][0]==1 and Hm2[1][1]==1 and Hm2[1][0]==0 and Hm2[2][0]==0 and Hm2[2][1]==0 and Hm2[0][1].denominator==1
    Hcoef=Hm2[2][2]
    print(f'  J cap (Q+Q psi) = Z+Z psi: {plane};  psi^2-coefficient H = {Hcoef}  (v = {v}; H == v: {Hcoef==v})',flush=True)
    Jbasis=[[Hm2[0][j],Hm2[1][j],Hm2[2][j]] for j in range(3)]
    # exact covolume check: det(Jbasis) = det(Zg)*N(zeta(psi-1)) up to sign
    det=lambda A: (A[0][0]*(A[1][1]*A[2][2]-A[1][2]*A[2][1])-A[0][1]*(A[1][0]*A[2][2]-A[1][2]*A[2][0])+A[0][2]*(A[1][0]*A[2][1]-A[1][1]*A[2][0]))
    assert abs(det(Jbasis))==abs(det(Zg)*K.norm(zp))
    # enumeration
    mpsi=[ (mp.mpf(r[0].numerator)/r[0].denominator + mp.mpf(r[1].numerator)/r[1].denominator)/2 for r in R]
    emb=lambda A:[mp.mpf(A[0].numerator)/A[0].denominator+mp.mpf(A[1].numerator)/A[1].denominator*x+mp.mpf(A[2].numerator)/A[2].denominator*x*x for x in mpsi]
    Bemb=[emb(b) for b in Jbasis]
    lam=(1+mp.sqrt(5))/2
    if Kmax is None: Kmax=(m+1)//2
    res={}
    for k in list(range(0,Kmax+1))+list(range(-1,-Kmax-1,-1)):
        x0,y0=F[2*k-1],F[2*k]; P=[Fr(x0),Fr(y0),Fr(0)]
        Pi=[ival(P,Rj) for Rj in R]
        if not all(I[0]>0 for I in Pi): res[k]='not tp'; continue
        pe=emb(P)
        A=[[Bemb[i][j]/pe[j] for j in range(3)] for i in range(3)]
        Bred,U=lll(A)
        cand=enum_ball(Bred,[mp.mpf(1)/2]*3,mp.sqrt(3)/2*(1+mp.mpf(10)**-40))
        genuine=[]
        for tt in cand:
            coef=[sum(tt[i]*U[i][j] for i in range(3)) for j in range(3)]
            a=[sum(coef[j]*Jbasis[j][l] for j in range(3)) for l in range(3)]
            inside=True; dec=True
            for j in range(3):
                I=ival(a,R[j]); D2=ival([P[l]-a[l] for l in range(3)],R[j])
                if I[1]<=0 or D2[1]<=0: inside=False
                elif not (I[0]>0 and D2[0]>0): dec=False
            if not dec: raise RuntimeError(('undecided',k,a))
            if inside: genuine.append(a)
        res[k]=('indec' if not genuine else 'DEC',len(cand),len(genuine))
    run=sorted(k for k in res if res[k]!='not tp' and res[k][0]=='indec')
    # longest consecutive block containing 0
    lo=0
    while lo-1 in run: lo-=1
    hi=0
    while hi+1 in run: hi+=1
    print('  per-k results:',{k:res[k] for k in sorted(res)},flush=True)
    print(f'  indecomposable gamma p_k (complete enumeration) for k in [{lo},{hi}] : {hi-lo+1} values; all indec k: {run}',flush=True)
    # square classes: exact norms N(p_k) as det of multiplication matrix
    ks=list(range(lo,hi+1))
    nr={k:K.norm([Fr(F[2*k-1]),Fr(F[2*k]),Fr(0)]) for k in ks}
    def issq(x):
        x=Fr(x)
        if x<0: return False
        a,b=x.numerator,x.denominator; return math.isqrt(a)**2==a and math.isqrt(b)**2==b
    sqp=[(k,l) for k,l in itertools.combinations(ks,2) if issq(nr[k]*nr[l])]
    print(f'  pairs with square norm product: {sqp}  => distinct square classes >= {len(ks) if not sqp else "needs nfroots"}',flush=True)
    print(f'  time {time.time()-T0:.1f}s',flush=True)
    return lo,hi,sqp
if __name__=='__main__':
    certify(int(sys.argv[1]), int(sys.argv[2]) if len(sys.argv)>2 else 1)
