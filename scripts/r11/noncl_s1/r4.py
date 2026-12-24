"""Generic exact evaluator for the unit edge (s=1, Delta=m^2+4, eps=(m+sqrt Delta)/2):
all O-structures X on a fixed even Z-lattice (Lambda, G) of rank 4, i.e. integer X with
G X symmetric, X^2 = m X + 1, diag(G X) even  (<=> non-classical binary O-lattice with
(M, Tr(delta 2B)) = (Lambda, G)).  Requires e0, e1 roots with G[0][1] = -1.
Method (complete): w_i = X e_i satisfies w_i = j_i e_i + u_i, u_i in e_i^perp, G(u_i) = 2 N(1 + j_i eps);
b(w_0, e_1) = b(e_0, w_1) =: n, b(w_0, w_1) = m n - 1; e0,w0,e1,w1 are Q-independent, so X is determined."""
import sys, json, time, itertools
sys.path.insert(0,__import__("os").path.join(__import__("os").path.join(__import__("os").path.dirname(__import__("os").path.abspath(__file__)), "..", "..", ".."), "scripts/r9/matrix")); sys.path.insert(0,__import__("os").path.join(__import__("os").path.join(__import__("os").path.dirname(__import__("os").path.abspath(__file__)), "..", "..", ".."), "src"))
import numpy as np
from fractions import Fraction as F
from math import isqrt, sqrt, ceil
from lattice import lll_gram, enum_short
from fast import class_ids, valid

LAT = {'D4': [[2,-1,0,0],[-1,2,-1,-1],[0,-1,2,0],[0,-1,0,2]],
       'A4': [[2,-1,0,0],[-1,2,-1,0],[0,-1,2,-1],[0,0,-1,2]],
       'A2A2': [[2,-1,0,0],[-1,2,0,0],[0,0,2,-1],[0,0,-1,2]],
       'A2A1A1': [[2,-1,0,0],[-1,2,0,0],[0,0,2,0],[0,0,0,2]],
       'A3A1': [[2,-1,0,0],[-1,2,-1,0],[0,-1,2,0],[0,0,0,2]]}
NROOTS = {'D4':12,'A4':10,'A2A2':6,'A2A1A1':5,'A3A1':7}

def kernel_basis(c):
    """Z-basis (3 vectors) of {x in Z^4 : c.x = 0}."""
    n=len(c); U=[[int(i==j) for j in range(n)] for i in range(n)]; c=list(c)
    # column ops: reduce c to (g,0,..,0); rows of U track: c_orig . U[:,k] = c[k]
    cols=[[U[i][k] for i in range(n)] for k in range(n)]
    while True:
        nz=[k for k in range(n) if c[k]!=0]
        if len(nz)<=1: break
        k0=min(nz,key=lambda k:abs(c[k]))
        for k in nz:
            if k!=k0:
                q=c[k]//c[k0]; c[k]-=q*c[k0]; cols[k]=[cols[k][i]-q*cols[k0][i] for i in range(n)]
    return [cols[k] for k in range(n) if c[k]==0]

def ternary_vectors(G, basis, norms):
    """all u = sum x_i basis_i (both signs, incl. 0 if 0 in norms) with u^T G u in set norms. Returns int array (k,4), norms array."""
    B=np.array(basis,dtype=np.int64); Gn=np.array(G,dtype=np.int64)
    T=B@Gn@B.T
    Tr,U=lll_gram([[int(x) for x in r] for r in T.tolist()])
    Br=np.array(U,dtype=np.int64)@B        # reduced basis rows
    T=Br@Gn@Br.T
    cap=max(norms)
    Ti=np.linalg.inv(T.astype(float))
    bd=[int(sqrt(cap*Ti[i][i])+1e-9)+1 for i in range(3)]
    ok=np.zeros(cap+1,dtype=bool); ok[list(norms)]=True
    out=[]; outn=[]
    ys=np.arange(-bd[1],bd[1]+1,dtype=np.int64); zs=np.arange(-bd[2],bd[2]+1,dtype=np.int64)
    Y,Z=np.meshgrid(ys,zs,indexing='ij'); Y=Y.ravel(); Z=Z.ravel()
    qyz=T[1,1]*Y*Y+2*T[1,2]*Y*Z+T[2,2]*Z*Z
    lyz=2*(T[0,1]*Y+T[0,2]*Z)
    for x in range(-bd[0],bd[0]+1):
        nv=T[0,0]*x*x+x*lyz+qyz
        msk=(nv<=cap); idx=np.nonzero(msk)[0]
        idx=idx[ok[nv[idx]]]
        if len(idx):
            co=np.stack([np.full(len(idx),x,dtype=np.int64),Y[idx],Z[idx]],axis=1)
            out.append(co@Br); outn.append(nv[idx])
    if not out: return np.zeros((0,4),dtype=np.int64),np.zeros(0,dtype=np.int64)
    return np.concatenate(out),np.concatenate(outn)

def w_list(G, i, m):
    """all candidates w = X e_i: (W array, j array)."""
    Nj={}
    for j in range(m+1): Nj.setdefault(2*(1+j*(m-j)),[]).append(j)
    basis=kernel_basis(G[i])
    U,nv=ternary_vectors(G,basis,set(Nj))
    Ws=[];Js=[]
    ei=np.zeros(4,dtype=np.int64); ei[i]=1
    for n,js in Nj.items():
        sel=U[nv==n]
        for j in js:
            if len(sel): Ws.append(sel+j*ei); Js.append(np.full(len(sel),j,dtype=np.int64))
    if not Ws: return np.zeros((0,4),dtype=np.int64),np.zeros(0,dtype=np.int64)
    return np.concatenate(Ws),np.concatenate(Js)

def solveX(G, m, w0, w1):
    M0=[[F(0)]*4 for _ in range(4)]
    e0=[1,0,0,0]; e1=[0,1,0,0]
    src=[e0,list(w0),e1,list(w1)]
    dst=[list(w0),[m*w0[k]+e0[k] for k in range(4)],list(w1),[m*w1[k]+e1[k] for k in range(4)]]
    # X * S = Dm (columns) -> X = Dm S^{-1}
    S=[[F(src[c][r]) for c in range(4)] for r in range(4)]
    Dm=[[F(dst[c][r]) for c in range(4)] for r in range(4)]
    # invert S
    n=4; A=[S[i][:]+[F(int(i==j)) for j in range(4)] for i in range(4)]
    for c in range(n):
        p=next((r for r in range(c,n) if A[r][c]!=0),None)
        if p is None: return None
        A[c],A[p]=A[p],A[c]; pv=A[c][c]; A[c]=[x/pv for x in A[c]]
        for r in range(n):
            if r!=c and A[r][c]!=0:
                f=A[r][c]; A[r]=[A[r][k]-f*A[c][k] for k in range(2*n)]
    Si=[row[4:] for row in A]
    X=[[sum(Dm[i][k]*Si[k][j] for k in range(4)) for j in range(4)] for i in range(4)]
    if any(x.denominator!=1 for r in X for x in r): return None
    X=[[int(x) for x in r] for r in X]
    GX=[[sum(G[i][k]*X[k][j] for k in range(4)) for j in range(4)] for i in range(4)]
    if any(GX[i][j]!=GX[j][i] for i in range(4) for j in range(4)): return None
    if any(GX[i][i]%2 for i in range(4)): return None
    X2=[[sum(X[i][k]*X[k][j] for k in range(4)) for j in range(4)] for i in range(4)]
    if any(X2[i][j]!=m*X[i][j]+(i==j) for i in range(4) for j in range(4)): return None
    return X,GX

def allX(G, m):
    Gn=np.array(G,dtype=np.int64)
    W0,J0=w_list(G,0,m); W1,J1=w_list(G,1,m)
    if len(W0)==0 or len(W1)==0: return []
    GW1=W1@Gn                       # rows: G w1
    key1=GW1[:,0]                   # b(e0, w1)
    order=np.argsort(key1,kind='stable'); key1s=key1[order]
    n0=(W0@Gn)[:,1]                 # b(w0, e1)
    res=[]
    lo=np.searchsorted(key1s,n0,'left'); hi=np.searchsorted(key1s,n0,'right')
    for a in range(len(W0)):
        if lo[a]==hi[a]: continue
        idx=order[lo[a]:hi[a]]
        ip=GW1[idx]@W0[a]
        good=idx[ip==m*n0[a]-1]
        for b in good:
            r=solveX(G,m,[int(x) for x in W0[a]],[int(x) for x in W1[b]])
            if r is not None: res.append(r)
    return res

def roots_of(G):
    return [v for nv,v in enum_short(G,2) if nv==2]

def run(name, m, ids=None, want=None):
    G=LAT[name]; ids=ids or class_ids(m)
    R=roots_of(G); assert len(R)==NROOTS[name]
    best=(0,0,None); hist={}; sols=allX(G,m)
    for X,GX in sols:
        J=[sum(v[i]*GX[i][j]*v[j] for i in range(4) for j in range(4))//2 for v in R]
        assert all(0<=j<=m for j in J)
        nv=len(set(J)); nc=len({ids[j] for j in J})
        hist[(nv,nc)]=hist.get((nv,nc),0)+1
        if (nc,nv)>best[:2]: best=(nc,nv,dict(X=X,J=sorted(J)))
    return dict(lat=name,m=m,nX=len(sols),classes=best[0],values=best[1],w=best[2],hist={str(k):v for k,v in sorted(hist.items())})

if __name__=='__main__':
    name=sys.argv[1]
    for m in range(int(sys.argv[2]),int(sys.argv[3])+1):
        if not valid(m): continue
        t0=time.time(); r=run(name,m); r['sec']=round(time.time()-t0,1); print(json.dumps(r),flush=True)
