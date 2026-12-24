"""Independent audit checker for proofs_thomas_13.txt.  Own exact arithmetic; PARI only for qfminim / square test / HNF-free."""
import sys, json, math, itertools
from fractions import Fraction as F
from collections import Counter, defaultdict
import cypari2
pari=cypari2.Pari(); pari.allocatemem(10**9,silent=True)
import mpmath as mp
mp.mp.dps=30

class Fld:
    def __init__(s,a):
        s.a=a; s.b=b=2*a+3
        # structure constants in basis (1,phi,theta) computed from y-basis polynomial arithmetic
        s.one=(1,0,0); s.phi=(0,1,0); s.theta=(0,0,1)
        s.tab=[[None]*3 for _ in range(3)]
        yb=[[F(1),F(0),F(0)],[F(a),F(-1),F(0)],[F(0),F(-a),F(1)]]   # 1, a-y, y^2-ay
        for i in range(3):
            for j in range(3): s.tab[i][j]=s.from_y(s.ymul(yb[i],yb[j]))
        s.rho=s.from_y([F(0),F(1),F(0)]); s.u=s.from_y([F(a*b),F(-(a+b)),F(1)])
        assert s.mul(s.rho,s.u)==(1,0,0)
        r=sorted(mp.polyroots([1,-(a+b),a*b,-1],maxsteps=500,extraprec=300),key=lambda z:z.real); s.roots=[z.real for z in r]
        s.pol=pari(f"y^3-{a+b}*y^2+{a*b}*y-1"); s.nf=pari.nfinit(s.pol)
    def ymul(s,x,y):
        a,b=s.a,s.b; c=[F(0)]*5
        for i in range(3):
            for j in range(3): c[i+j]+=x[i]*y[j]
        for d in (4,3):
            k=c[d]; c[d]=0; c[d-1]+=k*(a+b); c[d-2]-=k*a*b; c[d-3]+=k
        return c[:3]
    def from_y(s,c):
        a=s.a; return (c[0]+(c[1]+a*c[2])*a, -(c[1]+a*c[2]), c[2])
    def to_y(s,x):   # c+m(a-y)+n(y^2-ay)
        a=s.a; return [x[0]+a*x[1], -x[1]-a*x[2], x[2]]
    def mul(s,x,y):
        r=[0,0,0]
        for i in range(3):
            if x[i]==0: continue
            for j in range(3):
                if y[j]==0: continue
                t=s.tab[i][j]; k=x[i]*y[j]
                r[0]+=k*t[0]; r[1]+=k*t[1]; r[2]+=k*t[2]
        return tuple(r)
    def emb(s,x): 
        a=s.a; return [x[0]+x[1]*(a-r)+x[2]*r*(r-a) for r in s.roots]
    def tp(s,x): return all(e>0 for e in s.emb(x))
    def issq(s,x):
        yy=s.to_y(x); el=pari(f"{yy[0]}+({yy[1]})*y+({yy[2]})*y^2")
        return len(pari.nfroots(s.nf, pari('x^2')-el))>0
    def nsqclasses(s,vals):
        reps=[]
        for x in vals:
            if not any(s.issq(s.mul(x,y)) for y in reps): reps.append(x)
        return len(reps)

def add(x,y): return tuple(p+q for p,q in zip(x,y))

def solve_int(rows, v):
    """coords c (Fractions) with sum c_i rows[i]=v ; rows 6 independent vectors of len 6"""
    n=len(rows); A=[[F(rows[s][r]) for s in range(n)]+[F(v[r])] for r in range(n)]
    for col in range(n):
        piv=next(r for r in range(col,n) if A[r][col]!=0); A[col],A[piv]=A[piv],A[col]
        pv=A[col][col]; A[col]=[x/pv for x in A[col]]
        for r in range(n):
            if r!=col and A[r][col]!=0:
                fc=A[r][col]; A[r]=[x-fc*y for x,y in zip(A[r],A[col])]
    return [A[r][n] for r in range(n)]

class Lat:
    """zb: 6 vectors, each a pair of field elements (tuples of 3 Fractions, basis 1,phi,theta); G 2x2 field elements"""
    def __init__(s,K,G,zb):
        s.K=K; s.G=G; s.zb=zb; a=K.a; b=K.b
        def Bf(v,w):
            r=(0,0,0)
            for i in range(2):
                for j in range(2): r=add(r,K.mul(K.mul(v[i],G[i][j]),w[j]))
            return r
        Bm=[[Bf(zb[i],zb[j]) for j in range(6)] for i in range(6)]
        s.classical=all(F(c).denominator==1 for r in Bm for x in r for c in x)
        s.P=[[int(Bm[i][j][0]) for j in range(6)] for i in range(6)] if s.classical else None
        if not s.classical: return
        s.Q=[[int(Bm[i][j][1]) for j in range(6)] for i in range(6)]
        s.R=[[int(Bm[i][j][2]) for j in range(6)] for i in range(6)]
        # module check: rho*z_i in Z-span ; matrix Rho with rho*z_i = sum Rho[i][k] z_k
        flat=lambda v: list(v[0])+list(v[1])
        rows=[flat(z) for z in zb]
        s.Rho=[]; s.module=True
        for z in zb:
            c=solve_int(rows, flat((K.mul(K.rho,z[0]),K.mul(K.rho,z[1]))))
            if any(x.denominator!=1 for x in c): s.module=False
            s.Rho.append([int(x) if x.denominator==1 else x for x in c])
        s.Uinv=[]   # u * z_i
        for z in zb:
            c=solve_int(rows, flat((K.mul(K.u,z[0]),K.mul(K.u,z[1]))))
            if any(x.denominator!=1 for x in c): s.module=False
            s.Uinv.append([int(x) if x.denominator==1 else x for x in c])
    def act(s,Mx,v): return tuple(sum(v[i]*Mx[i][k] for i in range(6)) for k in range(6))

def bil(Mx,v,w): return sum(v[i]*Mx[i][j]*w[j] for i in range(6) for j in range(6) if v[i] and w[j])
def sub(v,w): return tuple(x-y for x,y in zip(v,w))
def addv(v,w): return tuple(x+y for x,y in zip(v,w))
def neg(v): return tuple(-x for x in v)
def scal(k,v): return tuple(k*x for x in v)

def enum(Tg,B):
    Mx=pari.matrix(6,6,[x for r in Tg for x in r])
    V=pari.qfminim(Mx,B)[2]
    return [tuple(int(V[i,t]) for i in range(6)) for t in range(len(V))]

def rank_and_sat(vecs):
    """saturation in Z^6 of span of integer vectors: returns (rank, basis of saturated lattice)"""
    vecs=[v for v in vecs if any(v)]
    if not vecs: return 0,[]
    Mx=pari.matrix(6,len(vecs),[vecs[j][i] for i in range(6) for j in range(len(vecs))])
    # saturated lattice = Z^6 ∩ Q-span : use matrixqz(M,-2)?  do: kernel of kernel
    Kt=pari.matkerint(Mx.mattranspose())   # integer basis of {w: w.v=0 all v}
    if Kt.ncols()==0: return 6,[tuple(1 if i==j else 0 for i in range(6)) for j in range(6)]
    S=pari.matkerint(Kt.mattranspose())    # saturated
    S=pari.qflll(S,0)
    S=pari.matkerint(Kt.mattranspose())*1
    bas=[tuple(int(S[i,j]) for i in range(6)) for j in range(S.ncols())]
    return len(bas),bas

def in_span(bas,v):
    """v in Z-span of saturated basis <=> v in Q-span (saturated)"""
    if not bas: return not any(v)
    Mx=pari.matrix(6,len(bas)+1,[ (bas[j][i] if j<len(bas) else v[i]) for i in range(6) for j in range(len(bas)+1)])
    return int(pari.matrank(Mx))==len(bas)
def coords_in(bas,v):
    n=len(bas); Mx=pari.matrix(6,n,[bas[j][i] for i in range(6) for j in range(n)])
    c=pari.matsolve(Mx.mattranspose()*Mx, Mx.mattranspose()*pari.matrix(6,1,list(v)))
    return [F(int(pari.numerator(c[i])),int(pari.denominator(c[i]))) for i in range(n)]

def signature(Mx):
    """exact inertia via Descartes on the (real-rooted) characteristic polynomial; entries int or Fraction"""
    den=1
    for r in Mx:
        for x in r: den=den*F(x).denominator//math.gcd(den,F(x).denominator)
    cp=pari.charpoly(pari.matrix(6,6,[int(F(x)*den) for r in Mx for x in r]))
    co=[int(pari.polcoef(cp,i)) for i in range(7)]   # low..high
    nz=[c for c in co if c!=0]; zero=next(i for i,c in enumerate(co) if c!=0)
    pos=sum(1 for x,y in zip(nz,nz[1:]) if x*y<0)
    return (pos,6-zero-pos)

def gauss_reduce(h):
    """h=((A,B),(B,C)) pos def -> reduced (A,B,C) with 0<=2B<=A<=C"""
    A,B,C=h[0][0],h[0][1],h[1][1]
    while True:
        if A>C: A,C=C,A
        k=round(F(B,A)); B-=k*A; C=C-2*k*(B+k*A)+k*k*A  # careful
        # recompute properly below
        break
    # simple exhaustive: use pari qfbred on (A,2B,C)
    h0=h; q=pari.qfbred(pari.Qfb(h0[0][0],2*h0[0][1],h0[1][1]))
    A,B2,C=int(q[0]),int(q[1]),int(q[2])
    return (A,abs(B2)//2,C)
TYPES={(1,0,1):'I',(1,0,2):'II',(2,1,2):'hex',(2,1,3):'F5'}

class Cone:
    """cone-0 analysis of the integral triple (P,Q,R) on Z^6"""
    def __init__(s,K,P,Q,R,fail,tag):
        s.K=K; a=K.a; s.P,s.Q,s.R=P,Q,R
        s.T=[[a*P[i][j]+Q[i][j] for j in range(6)] for i in range(6)]
        s.Bd=max(4*a+6, min((2*a*a+a-1)//2, 6*a))
        s.V=enum(s.T,s.Bd)
        s.val={v:(bil(P,v,v),bil(Q,v,v),bil(R,v,v)) for v in s.V}
        def chk(c,name,info=None):
            if not c: fail[name]+=1; fail['_ex_'+name]=(tag,info)
        s.chk=chk
        s.S1=[]; s.iso=[]; s.iso2=[]; s.isoR2=[]; s.S0=[]
        for v in s.V:
            c,m,n=s.val[v]; T=a*c+m
            chk(K.tp((c,m,n)),'value not tp')
            chk(T>=a,'I1')
            chk(c>=0,'F4b',(c,m,n))
            if c==0:
                chk(n>=1 and (T>4*a-1 or (n<=3 and m>=a*n)),'F4c',(c,m,n))
                if T<=2*a-1: s.S0.append(v)
                if T<=4*a-1: s.iso.append(v)
                if T<=4*a+6: s.iso2.append(v)
                if 2*T<2*a*a+a: s.isoR2.append(v)
            if c==1 and T<=2*a-1: s.S1.append(v)
            if c>=1: chk(T>=(a-1)*c+1,'F4a')
        # R1
        n1=len(s.S1); s.Pm=[[bil(P,v,w) for w in s.S1] for v in s.S1]
        for i in range(n1):
            for j in range(i+1,n1):
                p=s.Pm[i][j]; chk(abs(p)<=1,'R1 |P|<=1',(s.val[s.S1[i]],s.val[s.S1[j]],p))
                if abs(p)==1:
                    d=sub(s.S1[i],scal(p,s.S1[j])); Td=bil(s.T,d,d); chk(bil(P,d,d)==0 and a<=Td<=4*a-1,'R1 d')
                # Minkowski mod 2
                chk(any((x-y)%2 for x,y in zip(s.S1[i],s.S1[j])),'Minkowski mod 2')
        # R2 / R2'
        if a>=4:
            for d in s.isoR2:
                for v in s.S1: chk(bil(P,d,v)==0,'R2',(s.val[d],s.val[v]))
        L=s.iso2 if a>=5 else s.iso
        for d in L:
            for e in L: chk(bil(P,d,e)==0,"R2'")
        # classes
        lab=[-1]*n1; k=0
        for i in range(n1):
            if lab[i]<0:
                for j in range(n1):
                    if s.Pm[i][j]!=0: chk(lab[j]<0,'equivalence'); lab[j]=k
                k+=1
        for i in range(n1):
            for j in range(n1): chk((s.Pm[i][j]!=0)==(lab[i]==lab[j]),'equivalence')
        s.lab=lab; s.k=k
        s.classes=[[s.S1[i] for i in range(n1) if lab[i]==c] for c in range(k)]
        # normalise signs within class and collect differences
        diffs=[]; s.ncl=[]
        for C in s.classes:
            v0=C[0]; Cn=[v0]+[w if bil(P,v0,w)==1 else neg(w) for w in C[1:]]
            s.ncl.append(Cn)
            for x,y in itertools.combinations(Cn,2):
                chk(bil(P,x,y)==1,'in-class P=1'); d=sub(x,y); diffs.append(d)
                chk(bil(P,d,d)==0 and bil(s.T,d,d)<=4*a-1,'in-class diff')
        s.r,s.N=rank_and_sat(s.S0+diffs)
        s.re,s.Ne=rank_and_sat(s.iso2 if a>=5 else s.iso)
        chk(s.r<=2 and s.re<=2,'rank N<=2',(s.r,s.re))
        s.sizes=tuple(sorted((len(C) for C in s.classes),reverse=True))
        chk(k<=4-s.r,'k<=4-r',(k,s.r)); chk(k<=4-s.re,'k<=4-r_enl',(k,s.re))
        chk(all(z<=2**s.r for z in s.sizes),'size<=2^r',(s.sizes,s.r))
        chk(n1<=8,'<=8')
        if n1:
            chk(int(pari.matrank(pari.matrix(6,n1,[s.S1[j][i] for i in range(6) for j in range(n1)])))<=k+s.r,'rank span<=k+r')
        # N totally isotropic, orthogonal to S1
        for x in s.Ne:
            for y in s.Ne: chk(bil(P,x,y)==0,'N_enl isotropic')
            for v in s.S1: chk(bil(P,x,v)==0,'N_enl orth S1')
        # targets
        s.targets=[v for v in s.S1 if (s.val[v][1]==0 and 0<=s.val[v][2]<=a+2) or (1<=s.val[v][1]<=a-1 and 1<=s.val[v][2]<=a+3)]
        for v in s.S1:
            c,m,n=s.val[v]; chk(v in s.targets or (m,n)==(0,a+3),'S1 value in list or e_{a+3}',(c,m,n))
        s.edge=[v for v in s.targets if s.val[v][1]==0]
        s.tvals=sorted(set(s.val[v] for v in s.targets))
        s.tau=None
    def tau_(s):
        if s.tau is None: s.tau=s.K.nsqclasses(s.tvals)
        return s.tau

def cross(K,L,X0,X1,fail,stats,tag):
    """X0: Cone for Q, X1: Cone for Q'=uQ.  Lemmas X1..X9, Thm S, T'(a) for (cone 0 of X0 ; N_1 from X1)"""
    a=K.a; b=K.b; P,Q,T=X0.P,X0.Q,X0.T
    def chk(c,name,info=None):
        if not c: fail[name]+=1; fail['_ex_'+name]=(tag,info)
    N1=X1.Ne; r1=X1.re
    for x in N1:
        for y in N1: chk(bil(Q,x,y)==0,'N1 q-isotropic')
        chk(bil(P,x,x)>=1,'H1 posdef'); chk(bil(T,x,x)==a*bil(P,x,x),'T=aH on N1')
        for w in X1.S1: chk(bil(Q,w,x)==0,'cone-1 S1 q-orth N1')
    inN1=lambda v: in_span(N1,v)
    # X1
    for v in X0.edge: chk(inN1(v) and bil(P,v,v)==1,'X1a')
    for v,w in itertools.combinations(X0.edge,2): chk(bil(P,v,w)==0 and bil(Q,v,w)==0,'X1b')
    chk(len(X0.edge)<=2,'X1c')
    if r1<2: 
        stats['rankN1<2']+=1; return None
    d1,d2=N1
    H=((bil(P,d1,d1),bil(P,d1,d2)),(bil(P,d1,d2),bil(P,d2,d2))); det=H[0][0]*H[1][1]-H[0][1]**2
    if det>0:
        Ur=pari.qflllgram(pari.matrix(2,2,[H[0][0],H[0][1],H[1][0],H[1][1]]))
        d1,d2=(addv(scal(int(Ur[0,0]),d1),scal(int(Ur[1,0]),d2)),addv(scal(int(Ur[0,1]),d1),scal(int(Ur[1,1]),d2)))
        H=((bil(P,d1,d1),bil(P,d1,d2)),(bil(P,d1,d2),bil(P,d2,d2))); assert H[0][0]*H[1][1]-H[0][1]**2==det
    chk(det>0,'H1 posdef'); red=gauss_reduce(H); typ=TYPES.get(red,'other%s'%(red,))
    if len(X0.edge)==2: chk(typ=='I','X1c type I')
    Hinv=((F(H[1][1],det),F(-H[0][1],det)),(F(-H[0][1],det),F(H[0][0],det)))
    nrm=lambda x: x[0]*x[0]*Hinv[0][0]+2*x[0]*x[1]*Hinv[0][1]+x[1]*x[1]*Hinv[1][1]
    cs=lambda v: ((bil(P,v,d1),bil(P,v,d2)),(bil(Q,v,d1),bil(Q,v,d2)))
    r1_,r2_=K.roots[0],K.roots[1]
    allv=set(X0.V)|set(X1.V)
    for v in allv:
        c,s=cs(v); pv,qv=bil(P,v,v),bil(Q,v,v)
        if s==(0,0):
            if qv>=0: chk(inN1(v),'X2',(pv,qv))
            if pv<=4: chk(inN1(v),'X8',(pv,qv))
        for lam in (r1_,r2_):
            g=(c[0]+lam*s[0],c[1]+lam*s[1])
            lhs=g[0]*g[0]*Hinv[0][0]+2*g[0]*g[1]*Hinv[0][1]+g[1]*g[1]*Hinv[1][1]
            chk(lhs<=pv+lam*qv+mp.mpf(10)**-15,'X3 (B*)')
    for v in X0.S1:
        c,s=cs(v)
        if a>=5: chk(nrm(s)<F(140,100) and nrm(c)<F(115,100),'N1 bounds',(float(nrm(s)),float(nrm(c))))
    for d in X0.iso:
        c,s=cs(d)
        if a>=5: chk(nrm(c)<F(34,100) and s!=(0,0),'N3/X2ii',(float(nrm(c)),))
    # X5 for cone-1 classes
    for z in X1.sizes:
        if z>=3: chk(typ in ('I','II','hex','F5'),'X5a',(typ,X1.sizes))
        if z==4: chk(typ in ('I','II'),'X5b',(typ,X1.sizes))
    stats['type '+typ]+=1
    if a<5: return typ
    # X7
    if X0.r==2 and X0.k==2 and typ in ('I','II','hex','F5'):
        chk(typ=='I','X7',(typ,X0.sizes,X1.sizes)); stats['X7 applicable']+=1
        for x in X0.N:
            for y in N1: chk(bil(P,x,y)==0,'X7 p(N0,N1)=0')
    tau0,tau1=X0.tau_(),X1.tau_()
    out=[v for v in X0.targets if not inN1(v)]
    # choose reduced basis for types I, II
    if typ in ('I','II'):
        # find basis with Gram diag(1,1) or diag(1,2)
        cand=[]
        for x in range(-3,4):
            for y in range(-3,4):
                w=addv(scal(x,d1),scal(y,d2)); cand.append((bil(P,w,w),w))
        e1=next(w for n,w in cand if n==1)
        e2=next(w for n,w in cand if n==(1 if typ=='I' else 2) and bil(P,w,e1)==0 and w not in (e1,neg(e1)))
        bas=[e1,e2]
        cs2=lambda v: ((bil(P,v,e1),bil(P,v,e2)),(bil(Q,v,e1),bil(Q,v,e2)))
        for v in X0.targets:
            if inN1(v): chk(X0.val[v][1]==0 and bil(P,v,v)==1,'targets in N1 are edge'); 
        E=0; Yv=[]
        for v in out:
            c,s=cs2(v); m=X0.val[v][1]; stats['%s-target outside N1'%typ]+=1
            isE=None
            for k in ((0,1) if typ=='I' else (0,)):
                l=1-k
                if abs(s[k])==1 and s[l]==0 and c[k]==-s[k] and c[l]==0: isE=k
            if isE is not None:
                k=isE; dk=scal(c[k],bas[k]); d=sub(v,dk)
                chk(m in (a-2,a-1),'X4/X6E m',(m,))
                chk((bil(P,d,d),bil(Q,d,d),bil(X0.R,d,d))==(0,m+2,1),'X4 Q(d)')
                if m==a-2:
                    stats['E m=a-2']+=1
                    chk((bil(P,bas[k],bas[k]),bil(Q,bas[k],bas[k]),bil(X0.R,bas[k],bas[k]))==(1,0,0),'X4a Q(d_k)=1')
                    chk(X0.val[v]==(1,a-2,1),'X4a value')
                    # v = (1 ± phi) d_k' : phi = a - rho
                    pd=sub(scal(a,dk),L.act(L.Rho,dk))
                    chk(v in (addv(dk,pd),sub(dk,pd)),'X4a v=(1±phi)dk')
                else:
                    stats['E m=a-1']+=1; E+=1
                    we=L.act(L.Rho,d)
                    wek=we if we in X1.val else neg(we)
                    ok=wek in X1.val and X1.val[wek]==(1,0,a+2)
                    chk(ok,'X4b w_e edge target of cone 1')
                    if ok:
                        ci=X1.lab[X1.S1.index(wek)]; chk(len(X1.classes[ci])<=3,'X4b class<=3')
            elif typ=='II' and s[0]==0 and abs(s[1])==1 and c[0]==0 and abs(c[1])<=1:
                Yv.append(v); stats['Y']+=1
                chk(m>=float(r2_)/2-1-1/(2*float(r2_)),'X6 Y m-bound')
            else:
                chk(False,'X4/X6 classification',(typ,c,s,m))
        if typ=='I':
            stats['typeI E=%d tau=%s sizes=%s'%(E,(tau0,tau1),(X0.sizes,X1.sizes))]+=1
            chk(tau0+tau1<=10,'Thm S',(tau0,tau1)); chk(tau0<=2+E and tau1<=8-E,'Thm S parts',(tau0,tau1,E))
        else:
            chk(len(Yv)<=2,'X9 count',len(Yv)); stats['typeII nY=%d E=%d tau=%s sizes=%s'%(len(Yv),E,(tau0,tau1),(X0.sizes,X1.sizes))]+=1
            if len(Yv)==2:
                z1=sub(Yv[0],Yv[1]); z2=addv(Yv[0],Yv[1])
                chk(bil(P,Yv[0],Yv[1])==0 and (z1 in (e2,neg(e2)) or z2 in (e2,neg(e2))),'X9 diff=±d2')
            chk(tau0+tau1<=11 and tau0<=3+E and tau1<=8-E,"T'(a)",(tau0,tau1,E))
    return typ

def analyze(K,L,fail,stats,tag=None):
    a=K.a; b=K.b
    def chk(c,name,info=None):
        if not c: fail[name]+=1; fail['_ex_'+name]=(tag,info)
    assert L.classical and L.module
    P,Q,R=L.P,L.Q,L.R
    comb=lambda f: [[f(i,j) for j in range(6)] for i in range(6)]
    P1=comb(lambda i,j:-Q[i][j]); Q1=comb(lambda i,j:b*P[i][j]+a*b*Q[i][j]-R[i][j]); R1=comb(lambda i,j:P[i][j]+a*Q[i][j])
    P2=comb(lambda i,j:-Q1[i][j]); Q2=comb(lambda i,j:b*P1[i][j]+a*b*Q1[i][j]-R1[i][j]); R2=comb(lambda i,j:P1[i][j]+a*Q1[i][j])
    chk(signature(P)==(4,2),'sign p',signature(P)); chk(signature(Q)==(2,4),'sign q',signature(Q))
    lam=F(int((K.roots[0]+K.roots[1])/2*10**6),10**6)
    chk(signature([[P[i][j]+lam*Q[i][j] for j in range(6)] for i in range(6)])==(6,0),'F_lam posdef')
    for lam in (F(int(K.roots[0]*10**12),2*10**12), F(int(K.roots[1]*1.0001*10**9),10**9)):
        chk(signature([[P[i][j]+lam*Q[i][j] for j in range(6)] for i in range(6)])!=(6,0),'F_lam indefinite outside')
    X0=Cone(K,P,Q,R,fail,tag); X1=Cone(K,P1,Q1,R1,fail,tag); X2=Cone(K,P2,Q2,R2,fail,tag)
    # X2 cone-0 S1 must be rho * X0's S1 (as sets up to sign)
    s2={v if v>neg(v) else neg(v) for v in X2.S1}; s0={(lambda w: w if w>neg(w) else neg(w))(L.act(L.Rho,v)) for v in X0.S1}
    chk(s2==s0,'cone symmetry rho*S1')
    t01=cross(K,L,X0,X1,fail,stats,tag); t10=cross(K,L,X1,X2,fail,stats,tag)
    tau0,tau1=X0.tau_(),X1.tau_()
    stats[('sizes',X0.sizes,X1.sizes)]+=1
    if a>=5:
        chk(tau0+tau1<=12,'N2<=12',(tau0,tau1))
    chk(tau0+tau1<=16,'N2<=16')
    return dict(tau=(tau0,tau1),nS1=(len(X0.S1),len(X1.S1)),sizes=(X0.sizes,X1.sizes),r=(X0.r,X1.r),re=(X0.re,X1.re),types=(t01,t10),nt=(len(X0.targets),len(X1.targets)))

def lat_from_cert(fn):
    rec=json.loads(open(fn).readline()); a=rec['a']; K=Fld(a)
    i,j,t=rec['i'],rec['j'],rec['t']
    G=[[(1,0,i),(0,0,t)],[(0,0,t),(1,0,j)]]
    zb=[]
    for r in rec['zbasis']:
        c=[F(x) for x in r]; zb.append((K.from_y(c[:3]),K.from_y(c[3:])))
    return K,Lat(K,G,zb),rec

if __name__=='__main__':
    for a in (14,19,26,34,43):
        K,L,rec=lat_from_cert(__import__("os").path.join(__import__("os").path.join(__import__("os").path.dirname(__import__("os").path.abspath(__file__)), "..", "..", ".."), "data", "r11", f"cert{a}.json"))
        fail=Counter(); stats=Counter()
        res=analyze(K,L,fail,stats,a)
        print(a,res,'FAIL' if fail else 'ok',dict(fail),{k:v for k,v in stats.items() if not isinstance(k,tuple)})
