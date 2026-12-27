"""Independent audit of the s=6 window limit model: exact shape enumeration (principal minors, Fractions),
positions via sail-recursion change of basis, norm-1 vectors by exact box enumeration."""
import sys, itertools
from fractions import Fraction as F
from math import isqrt
def cfv(l):
    x=F(l[-1])
    for a in reversed(l[:-1]): x=a+1/x
    return x
def det3(M):
    return (M[0][0]*(M[1][1]*M[2][2]-M[1][2]*M[2][1])-M[0][1]*(M[1][0]*M[2][2]-M[1][2]*M[2][0])
            +M[0][2]*(M[1][0]*M[2][1]-M[1][1]*M[2][0]))
def psd(M):  # exact: all principal minors >= 0
    n=3
    for k in range(1,4):
        for S in itertools.combinations(range(3),k):
            sub=[[M[i][j] for j in S] for i in S]
            d = sub[0][0] if k==1 else (sub[0][0]*sub[1][1]-sub[0][1]**2 if k==2 else det3(sub))
            if d<0: return False
    return True
def specin(Y,lo,hi):
    A=[[Y[i][j]-(lo if i==j else 0) for j in range(3)] for i in range(3)]
    B=[[(hi if i==j else 0)-Y[i][j] for j in range(3)] for i in range(3)]
    return psd(A) and psd(B)
def allshapes(lo,hi):
    dmin=-int(-lo//1) if lo<0 else 0
    import math
    dlo=math.ceil(lo); dhi=math.floor(hi); R=math.floor((hi-lo)/2)
    out=[]
    for d in itertools.combinations_with_replacement(range(dlo,dhi+1),3):
        for a in range(0,R+1):
          for b in range(0,R+1):
            for c in range(-R,R+1):
                Y=[[d[0],a,b],[a,d[1],c],[b,c,d[2]]]
                if specin(Y,lo,hi): out.append(Y)
    return out
def inv3(P):
    d=F(det3(P))
    C=[[0]*3 for _ in range(3)]
    for i in range(3):
        for j in range(3):
            m=[[P[r][c] for c in range(3) if c!=j] for r in range(3) if r!=i]
            C[j][i]=(-1)**(i+j)*(m[0][0]*m[1][1]-m[0][1]*m[1][0])/d
    return C
def norm1(P):
    if not (P[0][0]>0 and P[0][0]*P[1][1]-P[0][1]**2>0 and det3(P)>0): raise ValueError("not pd")
    Pi=inv3(P); bd=[isqrt(int(Pi[i][i]))+1 for i in range(3)]
    out=[]
    for y in itertools.product(*[range(-b,b+1) for b in bd]):
        if sum(y[i]*P[i][j]*y[j] for i in range(3) for j in range(3))==1: out.append(y)
    return out
# window edges E0 (len u1), E1 (u3), E2 (u1); angles u2,u2.  basis change: coords of (alpha_E, mu_E) in (alpha_{E+1}, mu_{E+1})
def step_inv(u,a):
    # alpha' = alpha + u mu ; mu' = a alpha + (1+a u) mu  -> inverse
    # [alpha', mu'] = [alpha, mu] [[1,a],[u,1+au]] ; inverse matrix [[1+au,-a],[-u,1]]
    return ((1+a*u,-u),(-a,1))  # alpha = (1+au) alpha' - u mu' ; mu = -a alpha' + mu'
def coords(u1,u2,u3):
    # returns for each k in 0,1,2: coordinates (A,B) of alpha_E0, mu_E0 and alpha_E1, mu_E1 in basis (alpha_Ek, mu_Ek)
    lens=[u1,u3,u1]; ang=[u2,u2]
    # matrices M_k: (alpha_{k}, mu_k) = (alpha_{k+1},mu_{k+1}) * Minv
    def mul(X,Y): return [[sum(X[i][t]*Y[t][j] for t in range(2)) for j in range(2)] for i in range(2)]
    # represent vector v = x alpha_k + y mu_k as column (x,y). alpha_k in basis k+1: (1+a u, -u); mu_k: (-a, 1)
    T=[]
    for k in range(2):
        u=lens[k]; a=ang[k]
        T.append([[1+a*u,-a],[-u,1]])  # columns: images of alpha_k, mu_k
    I=[[1,0],[0,1]]
    Cto={ (0,0):I,(0,1):T[0],(0,2):mul(T[1],T[0]),(1,1):I,(1,2):T[1]}
    # inverse of T: forward to backward
    def inv2(M): d=M[0][0]*M[1][1]-M[0][1]*M[1][0]; return [[M[1][1]//d,-M[0][1]//d],[-M[1][0]//d,M[0][0]//d]]
    Cto[(1,0)]=inv2(T[0])
    return Cto
def points(u1,u2,u3,case,Y):
    Cto=coords(u1,u2,u3); src=0 if case=='A' else 1
    off=[0,u1,u1+u3]; lens=[u1,u3,u1]; pts=set()
    for k in range(3):
        C=Cto[(src,k)]  # column j = image of basis vector j of src
        # P_k(y) = |y|^2 * C[0][0] + yYy * C[0][1]
        P=[[ (C[0][0] if i==j else 0) + C[0][1]*Y[i][j] for j in range(3)] for i in range(3)]
        for y in norm1(P):
            n=sum(t*t for t in y); q=sum(y[i]*Y[i][j]*y[j] for i in range(3) for j in range(3))
            A=n*C[0][0]+q*C[0][1]; B=n*C[1][0]+q*C[1][1]
            assert A==1
            assert 0<=B<=lens[k], (k,B,y)
            pts.add(off[k]+B)
    return pts
def m(u1,u2,u3):
    hiA=u1+1/cfv([u2,u3,u2,u1]); e=1/cfv([u2,u1])
    best=0; big=[]; nA=nB=0
    for case,(lo,hi) in (('A',(F(0),hiA)),('B',(-e,u3+e))):
        for Y in allshapes(lo,hi):
            if case=='A': nA+=1
            else: nB+=1
            p=points(u1,u2,u3,case,Y); best=max(best,len(p))
            if len(p)>=7: big.append((case,Y,sorted(p)))
    return best,nA,nB,big
if __name__=="__main__":
    for x in sys.argv[1:]:
        u=tuple(map(int,x.split(',')))
        b,nA,nB,big=m(*u)
        split=lambda Y: any(all(Y[i][j]==0 for j in range(3) if j!=i) for i in range(3))
        print(u,"m",b,"shapes",nA,nB,"n7",len(big),"nonsplit",[t for t in big if not split(t[1])][:3],flush=True)
