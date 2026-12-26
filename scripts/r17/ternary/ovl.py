"""Integral overlattices of a free O-lattice O^r with Gram G (rank r), via the discriminant module O^r/G O^r."""
from gen import *
from sympy import Matrix
from sympy.matrices.normalforms import hermite_normal_form
def det_r(M):
    n=len(M)
    if n==1: return M[0][0]
    D=M[0][0].D; s=QF(D,0,0)
    for j in range(n):
        minor=[row[:j]+row[j+1:] for row in M[1:]]
        t=M[0][j]*det_r(minor); s=s+t if j%2==0 else s-t
    return s
def inv_r(M):
    n=len(M); D=M[0][0].D; dt=det_r(M)
    adj=[[None]*n for _ in range(n)]
    for i in range(n):
        for j in range(n):
            minor=[row[:j]+row[j+1:] for k,row in enumerate(M) if k!=i]
            c=det_r(minor) if n>1 else QF(D,1,0)
            adj[j][i]=c if (i+j)%2==0 else QF(D,0,0)-c
    return [[adj[i][j]/dt for j in range(n)] for i in range(n)]
class Disc:
    def __init__(s,D,G):
        s.D=D; s.G=G; s.r=len(G); r=s.r; w=omega(D); s.w=w
        s.Gi=inv_r(G)
        # lattice G O^r inside O^r, Z-coords (c0,c1) per coordinate
        cols=[]
        for j in range(r):
            for c in (QF(D,1,0),w):
                v=[G[i][j]*c for i in range(r)]
                row=[]
                for x in v: row+=[int(t) for t in qco(D,x)]
                cols.append(row)
        H=hermite_normal_form(Matrix(cols).T)  # columns basis, upper? use as is
        # get lower-triangular row-style HNF for reduction: rows h_i with leading entry at i
        Hm=[[int(H[i,j]) for i in range(2*r)] for j in range(H.shape[1])]
        # make triangular by our own reduction
        s.H=s._tri(Hm)
        s.N=1
        for i in range(2*r): s.N*=s.H[i][i]
    def _tri(s,rows):
        n=len(rows[0]); R=[list(x) for x in rows]; out=[]
        for col in range(n):
            while True:
                nz=[x for x in R if x[col]!=0]
                if len(nz)<=1: break
                p=min(nz,key=lambda x:abs(x[col]))
                for x in nz:
                    if x is not p:
                        q=x[col]//p[col]
                        for k in range(n): x[k]-=q*p[k]
            nz=[x for x in R if x[col]!=0]
            assert len(nz)==1
            p=nz[0]; R.remove(p)
            if p[col]<0: p=[-t for t in p]
            out.append(p)
        return out
    def red(s,y):
        y=list(y)
        for i in range(len(y)):
            q=y[i]//s.H[i][i]
            if q:
                for k in range(i,len(y)): y[k]-=q*s.H[i][k]
        return tuple(y)
    def toK(s,y):
        D=s.D; return [QF(D,y[2*i],0)+s.w*y[2*i+1] for i in range(s.r)]
    def fromK(s,v):
        out=[]
        for x in v: out+=[int(t) for t in qco(s.D,x)]
        return tuple(out)
    def elements(s):
        return itertools.product(*[range(s.H[i][i]) for i in range(2*s.r)])
    def b(s,y,z):
        Y=s.toK(y); Zv=s.toK(z)
        return sum((Y[i]*s.Gi[i][j]*Zv[j] for i in range(s.r) for j in range(s.r)), QF(s.D,0,0))
    def add(s,y,z): return s.red(tuple(a+c for a,c in zip(y,z)))
    def wmul(s,y): return s.red(s.fromK([s.w*x for x in s.toK(y)]))
    def dualvec(s,y):  # K^r vector G^{-1} y
        Y=s.toK(y); return [sum((s.Gi[i][j]*Y[j] for j in range(s.r)),QF(s.D,0,0)) for i in range(s.r)]
    def span(s,gens):
        zero=tuple([0]*(2*s.r)); S={zero}; fr=[zero]
        g2=[]
        for g in gens: g2+=[g,s.wmul(g)]
        while fr:
            nx=[]
            for e in fr:
                for g in g2:
                    f=s.add(e,g)
                    if f not in S: S.add(f); nx.append(f)
            fr=nx
        return S
def max_isotropic(Dm, target=None, limit=200):
    """all maximal isotropic O-submodules (as sets) by DFS; target: stop at this size."""
    iso=[y for y in Dm.elements() if any(y) and Dm.b(y,y).is_integral()]
    res=[]; seen=set()
    def dfs(S,gens):
        ext=False
        for y in iso:
            if y in S: continue
            if all(Dm.b(y,g).is_integral() for g in gens):
                T=Dm.span(gens+[y])
                if all(Dm.b(a,c).is_integral() for a in T for c in gens+[y]):
                    key=frozenset(T)
                    ext=True
                    if key in seen: continue
                    seen.add(key)
                    dfs(T,gens+[y])
                    if len(res)>=limit: return
        if not ext: res.append((S,gens))
    zero=tuple([0]*(2*Dm.r))
    dfs({zero},[])
    return res
def overlattice_gens(Dm,gens):
    D=Dm.D; r=Dm.r; one=QF(D,1,0); Z=QF(D,0,0); w=omega(D)
    out=[]
    for i in range(r):
        for c in (one,w):
            out.append(tuple(c if k==i else Z for k in range(r)))
    for g in gens:
        v=Dm.dualvec(g); out.append(tuple(v)); out.append(tuple(w*x for x in v))
    return out
