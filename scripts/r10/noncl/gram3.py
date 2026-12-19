"""Exact Gram search (non-classical Gram criterion): roots r1,r2,r3 with b-Cartan C on edge (alpha,mu,u):
2B(ri,rj) = C_ij alpha + n_ij mu, n_ii = 2k_i, G = alpha C + mu N totally psd of rank 2 (dim_K V = 2).
Every such G is realized by M = O r1 + O r2 + O r3 (Q(M) in O, 2B in O); conversely any lattice whose
roots on E contain such a configuration gives one. Reports max #distinct values over the positive roots."""
import sys, math, json, itertools
sys.path.insert(0,__import__("os").path.join(__import__("os").path.join(__import__("os").path.dirname(__import__("os").path.abspath(__file__)), "..", "..", ".."), "scripts/r9/noncl")); sys.path.insert(0,__import__("os").path.join(__import__("os").path.join(__import__("os").path.dirname(__import__("os").path.abspath(__file__)), "..", "..", ".."), "src"))
from fractions import Fraction as F
from rqf import QF
from edge_nc import edges
CART={'A3':[[2,-1,0],[-1,2,-1],[0,-1,2]], 'A2A1':[[2,-1,0],[-1,2,0],[0,0,2]], 'A1^3':[[2,0,0],[0,2,0],[0,0,2]]}
def posroots(C):
    out=[]
    for c in itertools.product(range(0,2),repeat=3):
        if c==(0,0,0): continue
        if sum(c[i]*C[i][j]*c[j] for i in range(3) for j in range(3))==2: out.append(c)
    return out
def search(D,nu,mu,u,C):
    R=posroots(C)
    import mpmath; mpmath.mp.dps=60; sq=mpmath.sqrt(D)
    e=lambda x:(mpmath.mpf(x.a.numerator)/x.a.denominator+mpmath.mpf(x.b.numerator)/x.b.denominator*sq, mpmath.mpf(x.a.numerator)/x.a.denominator-mpmath.mpf(x.b.numerator)/x.b.denominator*sq)
    a1,a2=e(nu); m1,m2=e(mu)
    def rng(cij,ki,kj):
        lo,hi=-1e18,1e18
        for a,m in ((a1,m1),(a2,m2)):
            Qi=a+ki*m; Qj=a+kj*m; Bnd=2*mpmath.sqrt(max(Qi*Qj,0))*(1+mpmath.mpf(10)**-30)+mpmath.mpf(10)**-30
            # |cij a + n m| <= Bnd
            l=(-Bnd-cij*a)/m; h=(Bnd-cij*a)/m
            if l>h: l,h=h,l
            lo=max(lo,l); hi=min(hi,h)
        return range(int(mpmath.ceil(lo)),int(mpmath.floor(hi))+1)
    best=(0,None); hist={}
    for k1 in range(u+1):
      for k2 in range(u+1):
        for k3 in range(u+1):
          for n12 in rng(C[0][1],k1,k2):
            for n23 in rng(C[1][2],k2,k3):
              cand=set()
              for (a,m) in ((a1,m1),):
                g11=a*C[0][0]+2*k1*m; g22=a*2+2*k2*m; g33=a*2+2*k3*m
                g12=C[0][1]*a+n12*m; g23=C[1][2]*a+n23*m
                # det = -g22 x^2 + 2 g12 g23 x + (g11g22g33 - g11 g23^2 - g33 g12^2), x=g13
                A=-g22; B=2*g12*g23; Cc=g11*g22*g33-g11*g23**2-g33*g12**2
                disc=B*B-4*A*Cc
                if disc< -mpmath.mpf(10)**-20*abs(B*B+1): continue
                for sgn in (1,-1):
                    x=(-B+sgn*mpmath.sqrt(max(disc,0)))/(2*A)
                    n=(x-C[0][2]*a)/m
                    for nn in (int(mpmath.floor(n)),int(mpmath.ceil(n))): cand.add(nn)
              for n13 in cand:
                N=[[2*k1,n12,n13],[n12,2*k2,n23],[n13,n23,2*k3]]
                G=[[nu*C[i][j]+mu*N[i][j] for j in range(3)] for i in range(3)]
                det=(G[0][0]*(G[1][1]*G[2][2]-G[1][2]*G[2][1])-G[0][1]*(G[1][0]*G[2][2]-G[1][2]*G[2][0])+G[0][2]*(G[1][0]*G[2][1]-G[1][1]*G[2][0]))
                if not (det.a==0 and det.b==0): continue
                # tot psd rank 2: 2x2 principal minors >=0 at both embeddings, diag >0
                ok=True
                for (i,j) in ((0,1),(0,2),(1,2)):
                    mnr=G[i][i]*G[j][j]-G[i][j]*G[i][j]
                    if any(x< 0 for x in e(mnr)): ok=False
                if not ok: continue
                vals=sorted({sum(r[i]*N[i][j]*r[j] for i in range(3) for j in range(3))//2 for r in R})
                nv=len(vals); hist[nv]=hist.get(nv,0)+1
                if nv>best[0]: best=(nv,dict(k=(k1,k2,k3),n=(n12,n23,n13),vals=vals))
    return best,hist
if __name__=='__main__':
    name,Qt=sys.argv[1],int(sys.argv[2]); C=CART[name]
    for D in map(int,sys.argv[3:]):
        es,s=edges(D); seen=set()
        for nu,mu,u in es:
            if abs(int(mu.norm()))!=Qt or u in seen: continue
            seen.add(u)
            b,h=search(D,nu,mu,u,C)
            print(json.dumps(dict(lat=name,D=D,Q=Qt,u=u,nu=str(nu),mu=str(mu),max=b[0],ex=b[1],hist=h)),flush=True)
