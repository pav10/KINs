"""s = 2 model: lattices with two T-orthonormal vectors on E1 <-> (X1, G0, C).
S=4 lattices <-> X1 in Sym2(Z), C in M2(Z): C^T C = N(X1) := I + tau X1 - k X1^2, W = C X1 C^-1 integral."""
import sys; sys.path.insert(0,__import__("os").path.join(__import__("os").path.join(__import__("os").path.dirname(__import__("os").path.abspath(__file__)), "..", "..", ".."), "src"))
from fractions import Fraction as F
from math import isqrt, gcd
from rqf import QF, fundamental_unit, same_square_class, cf_quadratic

def field(D):
    eps, Ne = fundamental_unit(D)
    assert Ne == 1
    P,Q=(1,2) if D%4==1 else (0,1)
    pre,per=cf_quadratic(P,Q,D); assert len(per)==2
    u=per[0]
    mu=QF(D,(eps.a-1)/u,eps.b/u)
    k=-mu.norm(); tau=mu.trace()
    assert k.denominator==1 and tau.denominator==1
    k=int(k); tau=int(tau); assert tau==u*k
    Delta = D if D%4==1 else 4*D
    assert tau*tau+4*k==Delta, (D,tau,k)   # O = Z[mu]
    return dict(D=D,eps=eps,mu=mu,u=u,k=k,tau=tau)

def two_squares(n):
    """all (x,y) in Z^2 with x^2+y^2=n"""
    out=[]
    r=isqrt(n)
    for x in range(-r,r+1):
        y2=n-x*x; y=isqrt(y2)
        if y*y==y2:
            out.append((x,y))
            if y: out.append((x,-y))
    return out

def X1_iter(f):
    """X1=[[x1,a],[a,x2]], 1<=x1<x2<=u-1, a>=0, I+mu X1 totally positive definite."""
    u,mu=f['u'],f['mu']
    m1,m2=[float(t) for t in mu.emb()]
    for x1 in range(1,u):
        for x2 in range(x1+1,u):
            for e in (m1,m2):
                assert (1+x1*e)>0 and (1+x2*e)>0
            # det >0 in both embeddings: (1+x1 e)(1+x2 e) > a^2 e^2
            amax=min(((1+x1*e)*(1+x2*e))**0.5/abs(e) for e in (m1,m2))
            for a in range(0,int(amax)+2):
                one=QF(mu.D,1,0)
                d=(one+x1*mu)*(one+x2*mu)-mu*mu*(a*a)
                if d.trace()>0 and d.norm()>0:
                    yield x1,x2,a

def matmul(A,B): return [[sum(A[i][l]*B[l][j] for l in range(2)) for j in range(2)] for i in range(2)]
def T(A): return [[A[0][0],A[1][0]],[A[0][1],A[1][1]]]

def solutions_C(N1,G0=(1,1)):
    """C (2x2 int) with C^T diag(G0) C = N1, modulo nothing (all)."""
    g1,g2=G0
    def reps(n):
        out=[]
        r=isqrt(n//g2) if g2 else 0
        for y in range(-r,r+1):
            x2=n-g2*y*y
            if x2<0 or x2%g1: continue
            x2//=g1; x=isqrt(x2)
            if x*x==x2:
                out.append((x,y))
                if x: out.append((-x,y))
        return out
    sols=[]
    for c1 in reps(N1[0][0]):
        for c2 in reps(N1[1][1]):
            if g1*c1[0]*c2[0]+g2*c1[1]*c2[1]==N1[0][1]:
                sols.append([[c1[0],c2[0]],[c1[1],c2[1]]])
    return sols

def analyse(D, want_all=False):
    f=field(D); u,k,tau,mu=f['u'],f['k'],f['tau'],f['mu']
    one=QF(D,1,0)
    al=[one+j*mu for j in range(u+1)]
    sal=[t.conj() for t in al]
    res=[]
    best=2 if u>=1 else 1
    for x1,x2,a in X1_iter(f):
        X=[[x1,a],[a,x2]]
        X2=matmul(X,X)
        N1=[[ (1 if i==j else 0)+tau*X[i][j]-k*X2[i][j] for j in range(2)] for i in range(2)]
        dN=N1[0][0]*N1[1][1]-N1[0][1]**2
        r=isqrt(dN)
        if r*r!=dN: continue
        for C in solutions_C(N1):
            dC=C[0][0]*C[1][1]-C[0][1]*C[1][0]
            if dC==0: continue
            adj=[[C[1][1],-C[0][1]],[-C[1][0],C[0][0]]]
            Wn=matmul(matmul(C,X),adj)
            if any(Wn[i][j]%dC for i in range(2) for j in range(2)): continue
            W=[[Wn[i][j]//dC for j in range(2)] for i in range(2)]
            vals=[al[x1],al[x2],sal[W[0][0]] if 0<=W[0][0]<=u else None, sal[W[1][1]] if 0<=W[1][1]<=u else None]
            assert vals[2] is not None and vals[3] is not None, (D,X,C,W)
            cls=[]
            for v in vals:
                if not any(same_square_class(v,c) for c in cls): cls.append(v)
            res.append(dict(X=X,C=C,W=W,ncls=len(cls)))
            if not want_all and len(cls)==4: return f,res
    return f,res

if __name__=='__main__':
    for D in map(int,sys.argv[1:]):
        f,res=analyse(D)
        m=max([r['ncls'] for r in res],default=None)
        print(D,'u',f['u'],'k',f['k'],'max4cls',m, res[-1] if res else None)
