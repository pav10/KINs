import os as _os
import sys, json, time
sys.path.insert(0,_os.path.join(_os.path.dirname(_os.path.abspath(__file__)), "."))
from kq import *
import cypari2
pari=cypari2.Pari(); pari.allocatemem(2*10**9)

def hnf_rows(rows):
    """integer row HNF basis (rank rows) of Z-span of integer rows (own, Euclid-based)."""
    rows=[list(r) for r in rows]; ncol=len(rows[0]); basis=[]
    for c in range(ncol):
        piv=[r for r in rows if r[c]!=0]
        rest=[r for r in rows if r[c]==0]
        while len(piv)>1:
            piv.sort(key=lambda r: abs(r[c]))
            p=piv[0]; new=[p]
            for r in piv[1:]:
                q=r[c]//p[c]; rr=[x-q*y for x,y in zip(r,p)]
                (new if rr[c]!=0 else rest).append(rr)
            piv=new
        if piv: basis.append(piv[0])
        rows=rest
    return basis

GEN2=True
def certify(U,a,r,i,mX,t,full_enum=True,check_sf=True):
    T0=time.time()
    S=setup(U,a,r,t); F=S['F']; h,g=S['h'],S['g']; eps=S['eps']; al,mu=S['al'],S['mu']
    c1=U*U-a*U-1; J=Fr(c1*t+2*U-a,h); assert J.denominator==1; J=int(J)
    m=isqrt(J); assert m*m==J, "J not square"
    assert t%2==1 and t>U
    D=F.D; assert D%4==1
    res=dict(U=U,a=a,r=r,s=2*r+4,t=t,m=m,D=str(D))
    if check_sf:
        fac=pari.factor(D); ok=all(int(e)==1 for e in fac[1]) and all(bool(pari.isprime(p)) for p in fac[0])
        res['squarefree']=ok
    # Gram
    a1,m1=al(1),mu(1)
    G=[[F.add(a1,F.sc(i,m1)), F.sc(mX,m1)],[F.sc(mX,m1), F.add(a1,F.sc(a-i,m1))]]
    det=F.add(F.mul(G[0][0],G[1][1]), F.sc(-1,F.mul(G[0][1],G[0][1])))
    res['det_eq_Jeps']= det==F.sc(J,eps)
    def B(u,v,GG=G):
        s=(0,0)
        for k in range(2):
            for l in range(2):
                s=F.add(s,F.mul(GG[k][l],F.mul(u[k],v[l])))
        return s
    Q=lambda v: B(v,v)
    # overlattice: M = M_X + O w/m, w = (-G12, G11); need G11 O + m O = O
    res['G11_prime_to_m']= gcd(int(F.N(G[0][0])),m)==1
    w2m=(F.sc(Fr(1,m),G[1][1]), F.sc(Fr(-1,m),G[0][1]))
    wm=(F.sc(Fr(-1,m),G[0][1]), F.sc(Fr(1,m),G[0][0]))
    one,zero,yy=(1,0),(0,0),(0,1)
    gens=[(one,zero),(yy,zero),(zero,one),(zero,yy),wm,(F.mul(yy,wm[0]),F.mul(yy,wm[1]))]+([w2m,(F.mul(yy,w2m[0]),F.mul(yy,w2m[1]))] if GEN2 else [])
    # classical: B on Z-generators (O-closure since gens include y*gen)
    res['classical']=all(F.integral(B(u,v)) for u in gens for v in gens)
    vec=lambda v: [Fr(v[0][0]),Fr(v[0][1]),Fr(v[1][0]),Fr(v[1][1])]
    rows=[[int(x*m) for x in vec(v)] for v in gens]
    Bz=[[Fr(x,m) for x in row] for row in hnf_rows(rows)]
    assert len(Bz)==4
    bas=[((b[0],b[1]),(b[2],b[3])) for b in Bz]
    # index [M:M_X] over Z = m^2 (O/mO has order m^2)
    import fractions
    detB=pari.matdet(pari.matrix(4,4,[x for b in Bz for x in b]))
    res['Zindex']=str(1/detB)
    TG=[[F.Tr(B(u,v)) for v in bas] for u in bas]
    dT=pari.matdet(pari.matrix(4,4,[x for rr in TG for x in rr]))
    res['unimodular']= (dT==D*D)
    # explicit 2s values: frames X^{j-1} e_k in M_X, and eps-images via S1 = adj(G)Jm/m
    Xm=[[i,mX],[mX,a-i]]; Xinv=[[a-i,-mX],[-mX,i]]  # det X = -1 => X^{-1} = -adj ... check
    Xinv=[[-(a-i),mX],[mX,-i]]
    def Xpow(e):
        Mx=[[1,0],[0,1]]; A=Xm if e>=0 else Xinv
        for _ in range(abs(e)): Mx=[[sum(Mx[p][k]*A[k][q] for k in range(2)) for q in range(2)] for p in range(2)]
        return Mx
    adjG=[[G[1][1],F.sc(-1,G[0][1])],[F.sc(-1,G[1][0]),G[0][0]]]
    S1=[[F.sc(Fr(-1,m),adjG[0][1]),F.sc(Fr(1,m),adjG[0][0])],[F.sc(Fr(-1,m),adjG[1][1]),F.sc(Fr(1,m),adjG[1][0])]]
    # membership: solve in Z-basis
    Binv=pari.matrix(4,4,[x for b in Bz for x in b])**-1
    def inM(v):
        c=pari.matrix(1,4,vec(v))*Binv
        return all(pari.denominator(c[0,k])==1 for k in range(4))
    vals=[]
    for j in range(0,r+2):
        Xp=Xpow(j-1)
        for k in range(2):
            v=((Xp[0][k],0),(Xp[1][k],0))
            assert inM(v)
            x=Q(v)
            Sv=(F.add(F.mul(S1[0][0],v[0]),F.mul(S1[0][1],v[1])),F.add(F.mul(S1[1][0],v[0]),F.mul(S1[1][1],v[1])))
            assert inM(Sv), "S1 v not in M"
            ex=Q(Sv); assert ex==F.mul(eps,x), "Q(S1 v) != eps x"
            vals+= [x,ex]
    res['nvals_explicit']=len(vals)
    # edges mod eps^2: E_j and eps E_j
    edges=[]
    for j in range(r+2):
        edges.append((al(j),al(j+1),mu(j)))
    edges+= [(F.mul(eps,A),F.mul(eps,Bv),F.mul(eps,C)) for (A,Bv,C) in edges]
    def delta(A,C):
        # solve Tr(d A)=1, Tr(d C)=0 for d=(d0,d1): Tr(d x) linear in d
        def row(x):
            e0=F.Tr(x); e1=F.Tr(F.mul((0,1),x)); return e0,e1
        a0,a1_=row(A); b0,b1=row(C); dd=a0*b1-a1_*b0
        return (Fr(b1,dd), Fr(-b0,dd))
    # check explicit values: on which edge, interior?
    def locate(x):
        for idx,(A,Bv,C) in enumerate(edges):
            # x = A + q C ?
            diff=F.add(x,F.sc(-1,A))
            if C[1]!=0:
                q=Fr(diff[1])/Fr(C[1])
            else: q=Fr(diff[0])/Fr(C[0])
            if F.sc(q,C)==diff:
                u=Fr(F.add(Bv,F.sc(-1,A))[1])/Fr(C[1])
                if 0<q<u and q.denominator==1: return idx
        return None
    loc=[locate(x) for x in vals]
    res['explicit_on_edges']=all(l is not None for l in loc)
    from collections import Counter
    res['explicit_per_edge']=sorted(Counter(loc).values())
    if full_enum:
        pe=[]; allvals=[]
        for (A,Bv,C) in edges:
            d=delta(A,C)
            assert F.Tr(F.mul(d,Bv))==1
            TE=[[F.Tr(F.mul(d,B(u,v))) for v in bas] for u in bas]
            assert all(Fr(x).denominator==1 for rr in TE for x in rr)
            Mg=pari.matrix(4,4,[int(x) for rr in TE for x in rr])
            sol=pari.qfminim(Mg,1,flag=2)
            ev=set()
            V=sol[2]
            for kk in range(V.ncols()):
                cv=[Fr(int(V[p,kk])) for p in range(4)]
                v=tuple( (sum(cv[p]*bas[p][comp][0] for p in range(4)), sum(cv[p]*bas[p][comp][1] for p in range(4))) for comp in range(2))
                x=Q(v); assert F.Tr(F.mul(d,x))==1
                ev.add((Fr(x[0]),Fr(x[1])))
            pe.append(len(ev)); allvals+=list(ev)
        res['enum_per_edge']=pe
        vals=allvals
    # classes
    reps=[]
    for x in vals:
        if not any(is_square(F,F.mul(x,y)) for y in reps): reps.append(x)
    res['classes']=len(reps); res['nvals']=len(vals)
    res['sec']=round(time.time()-T0,2)
    return res

if __name__=='__main__':
    U,a,r,i,mX,t=map(int,sys.argv[1:7])
    print(json.dumps(certify(U,a,r,i,mX,t)))
