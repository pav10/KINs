from glue import *
def co(D,z):
    w=omega(D); b=z.b/w.b; a=z.a-b*w.a; return (a,b)
def ext_row(D,x,y):
    """u,v in O with x*v - y*u = 1, or None"""
    w=omega(D)
    gens=[QF(D,0,0)-y, (QF(D,0,0)-y)*w, x, x*w]   # images of u=1,u=w,v=1,v=w
    cols=[list(map(int,co(D,g))) if all(F(c).denominator==1 for c in co(D,g)) else None for g in gens]
    if None in cols: return None
    # solve sum z_i cols_i = (1,0) over Z via column HNF with transform
    n=4; M=[[cols[j][i] for j in range(n)] for i in range(2)]; T=[[int(i==j) for j in range(n)] for i in range(n)]
    def colop(j,k,q):  # col j -= q col k
        for i in range(2): M[i][j]-=q*M[i][k]
        for i in range(n): T[i][j]-=q*T[i][k]
    def swap(j,k):
        for i in range(2): M[i][j],M[i][k]=M[i][k],M[i][j]
        for i in range(n): T[i][j],T[i][k]=T[i][k],T[i][j]
    r=0
    for i in range(2):
        while True:
            nz=[j for j in range(r,n) if M[i][j]!=0]
            if len(nz)<=1: break
            jm=min(nz,key=lambda j:abs(M[i][j]))
            for j in nz:
                if j!=jm: colop(j,jm,M[i][j]//M[i][jm])
        nz=[j for j in range(r,n) if M[i][j]!=0]
        if nz: swap(r,nz[0]); r+=1
    # now M lower-triangular in first r cols; solve M z = (1,0)
    a11=M[0][0]; 
    if a11 not in (1,-1): return None
    z0=1//a11  # wait need exact
    z0=F(1,a11)
    rem=0-M[1][0]*z0
    if r<2:
        if rem!=0: return None
        z=[z0,0]
    else:
        if F(rem)%M[1][1]!=0: return None
        z=[z0,F(rem)/M[1][1]]
    zz=[sum(T[i][j]*z[j] for j in range(len(z))) for i in range(n)]
    if any(F(c).denominator!=1 for c in zz): return None
    u=QF(D,int(zz[0]),0)+w*int(zz[1]); v=QF(D,int(zz[2]),0)+w*int(zz[3])
    assert x*v-y*u==QF(D,1,0)
    return u,v
def Bf(g,u,v): return bform(g,u,v)
def build(D,g1,h1,g2,h1p):
    """N = L1 + L2 glued along h1 (in L1=O^2,g1) ~ h1p (in L2=O^2,g2). yields Gram3 over K-basis (f1,f2,h2)."""
    A=Bf(g1,h1,h1); assert A==Bf(g2,h1p,h1p)
    e=ext_row(D,*h1p)
    if e is None: return []
    u,v=e; h2p=(u,v)    # basis (h1p,h2p) of L2
    beta2=Bf(g2,h1p,h2p); c2=Bf(g2,h2p,h2p)
    x,y=h1
    e1=ext_row(D,x,y)
    if e1 is None: return []
    uu,vv=e1   # x*vv - y*uu = 1 ; particular b0: x b1 + y b2 = beta2 -> b0 = beta2*(vv, -uu)
    b0=(beta2*vv, QF(D,0,0)-beta2*uu); w0=(y,QF(D,0,0)-x)
    detG=g1[0][0]*g1[1][1]-g1[0][1]**2 if False else g1[0][0]*g1[1][1]-g1[0][1]*g1[0][1]
    def Ginv(p,q):  # p^T G^{-1} q
        return (g1[1][1]*p[0]*q[0]-g1[0][1]*(p[0]*q[1]+p[1]*q[0])+g1[0][0]*p[1]*q[1])/detG
    a2=Ginv(w0,w0); a1=Ginv(w0,b0); a0=Ginv(b0,b0)
    # f(k)=c2-(a0+2k a1+k^2 a2) >0 both embeddings
    E=[emb(z) for z in (a2,a1,a0,c2)]
    lo=[];hi=[]
    for i in range(2):
        A2,A1,A0,C2=[t[i] for t in E]
        ks=-A1/A2; R=C2-A0+A1*A1/A2
        if R<=0: return []
        rad=msqrt(R/A2); lo.append(ks-rad); hi.append(ks+rad)
    out=[]
    for k in box_points(D,lo[0],hi[0],lo[1],hi[1]):
        b=(b0[0]+k*w0[0], b0[1]+k*w0[1])
        G3=[[g1[0][0],g1[0][1],b[0]],[g1[1][0],g1[1][1],b[1]],[b[0],b[1],c2]]
        out.append(G3)
    return out
