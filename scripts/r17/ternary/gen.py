"""General two-plane gluing: N = L1 + psi(L2), psi isometric embedding of K L2 into V = K L1 + K z,
psi(h1') = h1 (common value), psi(k') = c e + z  (k' ⊥ h1' in KL2, e ⊥ h1 in KL1), gamma = Q(z) = Q(k') - c^2 Q(e)."""
from glue2 import *
from math import gcd
def lcmm(a,b): return a*b//gcd(a,b)
def qco(D,z):  # rational coords in (1, omega)
    w=omega(D); b=z.b/w.b; a=z.a-b*w.a; return (F(a),F(b))
def int_rowreduce(rows):
    """rows: list of integer pairs. returns (basis rows (<=2), transform T with basis_j = sum_k T[j][k] rows_k)."""
    n=len(rows); R=[list(r) for r in rows]; T=[[int(i==j) for j in range(n)] for i in range(n)]
    def sub(i,k,q):
        R[i]=[R[i][0]-q*R[k][0],R[i][1]-q*R[k][1]]; T[i]=[T[i][j]-q*T[k][j] for j in range(n)]
    piv=0
    for col in range(2):
        while True:
            nz=[i for i in range(piv,n) if R[i][col]!=0]
            if len(nz)<=1: break
            im=min(nz,key=lambda i:abs(R[i][col]))
            for i in nz:
                if i!=im: sub(i,im,R[i][col]//R[im][col])
        nz=[i for i in range(piv,n) if R[i][col]!=0]
        if nz:
            i=nz[0]; R[piv],R[i]=R[i],R[piv]; T[piv],T[i]=T[i],T[piv]; piv+=1
    return R[:piv],T[:piv]
def solve_coset(rows,rhs):
    """{c in Q^2 : rows_k . c + rhs_k in Z}. returns (cp, basis (2 vectors)) or None. rows must span Q^2."""
    den=1
    for r in rows:
        for x in r: den=lcmm(den,F(x).denominator)
    irows=[(int(F(r[0])*den),int(F(r[1])*den)) for r in rows]
    B,T=int_rowreduce(irows)
    assert len(B)==2
    # basis of row lattice R: b_j = B[j]/den ; t_j = b_j.c ≡ -sum_k T[j][k] rhs_k
    t=[-sum(T[j][k]*F(rhs[k]) for k in range(len(rows))) for j in range(2)]
    t=[x-(x.numerator//x.denominator) for x in t]
    Bm=[[F(B[j][0],den),F(B[j][1],den)] for j in range(2)]
    det=Bm[0][0]*Bm[1][1]-Bm[0][1]*Bm[1][0]
    def solve(tv):
        return ((tv[0]*Bm[1][1]-tv[1]*Bm[0][1])/det, (Bm[0][0]*tv[1]-Bm[1][0]*tv[0])/det)
    cp=solve(t)
    for r,v in zip(rows,rhs):
        x=F(r[0])*cp[0]+F(r[1])*cp[1]+F(v)
        if x.denominator!=1: return None
    lam=[solve((F(1),F(0))),solve((F(0),F(1)))]
    return cp,lam
def lattice_box(D,cp,lam,rad):
    """all c = cp + n1 lam1 + n2 lam2 (as QF) with |emb_i(c)| < rad_i"""
    w=omega(D)
    toQ=lambda p: QF(D,p[0],0)+w*p[1]
    C=toQ(cp); L1=toQ(lam[0]); L2=toQ(lam[1])
    e0=emb(C); e1=emb(L1); e2=emb(L2)
    # solve for n: M n = target - e0, M=[[e1[0],e2[0]],[e1[1],e2[1]]]
    det=e1[0]*e2[1]-e2[0]*e1[1]
    # n1 = ( e2[1]*(x0-e0[0]) - e2[0]*(x1-e0[1]) )/det ; n2 = ( -e1[1]*(x0-e0[0]) + e1[0]*(x1-e0[1]) )/det
    corners=[(s0*rad[0],s1*rad[1]) for s0 in (-1,1) for s1 in (-1,1)]
    n2s=[(-e1[1]*(x0-e0[0])+e1[0]*(x1-e0[1]))/det for x0,x1 in corners]
    lo2,hi2=int(floor(min(n2s))),int(ceil(max(n2s)))
    if hi2-lo2>10**6: raise ValueError('n2 range %d'%(hi2-lo2))
    out=[]
    for n2 in range(lo2,hi2+1):
        # constraints on n1: |e0_i + n1 e1_i + n2 e2_i| < rad_i
        lo,hi=-mpf(10)**60,mpf(10)**60
        for i in range(2):
            a=e1[i]; b=e0[i]+n2*e2[i]
            if a==0:
                if abs(b)>=rad[i]: lo,hi=1,0
                continue
            l=(-rad[i]-b)/a; h=(rad[i]-b)/a
            if l>h: l,h=h,l
            lo=max(lo,l); hi=min(hi,h)
        if hi<lo: continue
        if hi-lo>10**6: raise ValueError('n1 range')
        for n1 in range(int(ceil(lo)),int(floor(hi))+1):
            c=C+L1*n1+L2*n2
            out.append(c)
    return out
def glue(D,g1,h1,g2,h1p):
    """all classical tp N = L1 + psi(L2) with psi(h1p)=h1; returns list of (Gram over K-basis (f1,f2,z), Z-basis)."""
    Z=QF(D,0,0); one=QF(D,1,0)
    A=bform(g1,h1,h1); assert A==bform(g2,h1p,h1p)
    def perp(g,h):   # vector orthogonal to h in K^2: e = (-(g12 h1 + g22 h2), g11 h1 + g12 h2)
        return (Z-(g[0][1]*h[0]+g[1][1]*h[1]), g[0][0]*h[0]+g[0][1]*h[1])
    e=perp(g1,h1); kp=perp(g2,h1p)
    Qe=bform(g1,e,e); Qk=bform(g2,kp,kp)
    # coordinates of e1'=(1,0), e2'=(0,1) in basis (h1p,kp): solve [h1p kp] [a;b] = e_j
    dt=h1p[0]*kp[1]-h1p[1]*kp[0]
    ab=[((kp[1])/dt, (Z-h1p[1])/dt), ((Z-kp[0])/dt, h1p[0]/dt)]   # (a_j,b_j)
    f=[(one,Z),(Z,one)]
    rows=[];rhs=[]
    for fi in f:
        Bh=bform(g1,fi,h1); Be=bform(g1,fi,e)
        for (a,b) in ab:
            alpha=a*Bh; beta=b*Be   # condition alpha + c*beta in O
            # c*beta in coords: c=c0+c1 w ; (c0 + c1 w)*beta
            w=omega(D)
            x0=qco(D,beta); x1=qco(D,w*beta); al=qco(D,alpha)
            rows.append((x0[0],x1[0])); rhs.append(al[0])
            rows.append((x0[1],x1[1])); rhs.append(al[1])
    sol=solve_coset(rows,rhs)
    if sol is None: return []
    cp,lam=sol
    rad=[msqrt(emb(Qk)[i]/emb(Qe)[i]) for i in range(2)]
    out=[]
    for c in lattice_box(D,cp,lam,rad):
        gam=Qk-c*c*Qe
        if not gam.is_tot_pos(): continue
        # V basis (f1,f2,z): Gram diag(g1, gam) (f's not orthogonal: g1 block)
        G3=[[g1[0][0],g1[0][1],Z],[g1[1][0],g1[1][1],Z],[Z,Z,gam]]
        # psi(e_j') = a_j h1 + b_j (c e + z)
        psi=[]
        for (a,b) in ab:
            psi.append((a*h1[0]+b*c*e[0], a*h1[1]+b*c*e[1], b))
        w=omega(D)
        zb=[(one,Z,Z),(w,Z,Z),(Z,one,Z),(Z,w,Z)]+[p for p in psi]+[tuple(w*x for x in p) for p in psi]
        out.append((G3,zb,c))
    return out

def zbasis(D,gens):
    from sympy import Matrix
    from sympy.matrices.normalforms import hermite_normal_form
    r=len(gens[0]); w=omega(D)
    rows=[]
    for g in gens:
        row=[]
        for x in g: row+=list(qco(D,x))
        rows.append(row)
    den=1
    for rr in rows:
        for x in rr: den=lcmm(den,F(x).denominator)
    M=Matrix([[int(F(x)*den) for x in rr] for rr in rows]).T
    H=hermite_normal_form(M)
    out=[]
    for j in range(H.shape[1]):
        col=[F(int(H[i,j]),den) for i in range(2*r)]
        out.append(tuple(QF(D,col[2*k],0)+w*col[2*k+1] for k in range(r)))
    assert len(out)==2*r
    return out
def evalN(D,G3,gens):
    bas=zbasis(D,gens)
    for u in bas:
        for v in bas:
            if not bform(G3,u,v).is_integral(): return None
    cl,per=classes(D,G3,bas)
    return cl,per,bas
