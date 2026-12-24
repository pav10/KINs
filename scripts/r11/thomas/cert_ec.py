"""Independent exact certificate (pure Python, fractions): reads the JSON produced by extract.py and checks
 (1) Lambda = Z-span(zbasis) is a Z[rho]-module of rank 6 in K^2;   (2) B(Lambda,Lambda) in Z[rho] (classical), G totally positive definite;
 (3) each listed vector lies in Lambda and has Q(v) = rho^k * x_{m,n}, x_{m,n} = 1 + m(a-rho) + n rho(rho-a) in the indecomposable range of Cor. 18.5;
 (4) the values are pairwise in distinct classes of K^x/K^x2: for each pair a prime p and a root r of f mod p with (x_i x_j)(r) a non-residue mod p;
 (5) disc(f) data: Q, R squarefree (=> O_K = Z[rho], as in docs/16_R8 §2)."""
import sys, json
from fractions import Fraction as F
from itertools import combinations
rec=json.loads(open(sys.argv[1]).readline())
a=rec['a']; b=2*a+3
# K = Q[y]/(f), f = y^3 - (a+b) y^2 + ab y - 1 ; elements = lists of 3 Fractions
def mul(x,y):
    c=[F(0)]*5
    for s in range(3):
        for t in range(3): c[s+t]+=x[s]*y[t]
    for d in (4,3):   # y^3 = (a+b) y^2 - ab y + 1
        k=c[d]; c[d]=0; c[d-1]+=k*(a+b); c[d-2]-=k*a*b; c[d-3]+=k
    return c[:3]
def add(x,y): return [x[s]+y[s] for s in range(3)]
def sc(k,x): return [k*t for t in x]
one=[F(1),F(0),F(0)]; rho=[F(0),F(1),F(0)]
phi=[F(a),F(-1),F(0)]; theta=mul(rho,[F(-a),F(1),F(0)])
def X(m,n): return add(one,add(sc(m,phi),sc(n,theta)))
i,j,t=rec['i'],rec['j'],rec['t']
G=[[X(0,i),sc(t,theta)],[sc(t,theta),X(0,j)]]
def Bf(v,w):  # v,w: pairs of field elements
    r=[F(0)]*3
    for s in range(2):
        for u in range(2): r=add(r,mul(mul(v[s],G[s][u]),w[u]))
    return r
def tovec(c): c=[F(x) for x in c]; return [c[:3],c[3:]]
def charpoly_tp(x):  # totally positive iff char poly coefficients alternate: t^3 - s1 t^2 + s2 t - s3, all s_i > 0 (real roots)
    Mx=[mul(x,e) for e in ([F(1),0,0],[0,F(1),0],[0,0,F(1)])]   # rows = images of basis
    tr=sum(Mx[s][s] for s in range(3))
    s2=sum(Mx[s][s]*Mx[u][u]-Mx[s][u]*Mx[u][s] for s in range(3) for u in range(s+1,3))
    det=(Mx[0][0]*(Mx[1][1]*Mx[2][2]-Mx[1][2]*Mx[2][1])-Mx[0][1]*(Mx[1][0]*Mx[2][2]-Mx[1][2]*Mx[2][0])+Mx[0][2]*(Mx[1][0]*Mx[2][1]-Mx[1][1]*Mx[2][0]))
    return tr>0 and s2>0 and det>0, det
zb=[[F(x) for x in r] for r in rec['zbasis']]
def solve(Mrows, v):  # coordinates c with sum c_s Mrows[s] = v  (6x6 exact Gauss)
    n=6; A=[[Mrows[s][r] for s in range(n)]+[v[r]] for r in range(n)]
    for col in range(n):
        piv=next(r for r in range(col,n) if A[r][col]!=0); A[col],A[piv]=A[piv],A[col]
        pv=A[col][col]; A[col]=[x/pv for x in A[col]]
        for r in range(n):
            if r!=col and A[r][col]!=0:
                fct=A[r][col]; A[r]=[x-fct*y for x,y in zip(A[r],A[col])]
    return [A[r][n] for r in range(n)]
def inL(v): return all(c.denominator==1 for c in solve(zb,v))
def flat(v): return v[0]+v[1]
ok1=all(inL(flat([mul(rho,tovec(bv)[0]),mul(rho,tovec(bv)[1])])) for bv in zb)
ok2=all(all(c.denominator==1 for c in Bf(tovec(u),tovec(w))) for u in zb for w in zb)
d=add(mul(G[0][0],G[1][1]),sc(-1,mul(G[0][1],G[1][0])))
ok2b=charpoly_tp(G[0][0])[0] and charpoly_tp(d)[0]
vals=[]; ok3=True
for k,key in ((0,'cone0'),(1,'cone1')):
    for m,n,v in rec[key]:
        v=[F(x) for x in v]; q=Bf(tovec(v),tovec(v)); x=X(m,n); tgt=mul(rho,x) if k else x
        rng=(m==0 and 1<=n<=a+2) or (1<=m<=a-1 and 1<=n<=a+3)
        ok3&=inL(v) and q==tgt and rng
        vals.append((k,m,n,tgt))
# distinct values only
seen={}; 
for k,m,n,x in vals: seen[(k,m,n)]=x
keys=sorted(seen)
def roots_mod(p): return [r for r in range(p) if (r*(r-a)*(r-b)-1)%p==0]
def ev(x,r,p): return sum(int(x[s])*pow(r,s,p) for s in range(3))%p
ok4=True; wit={}
for u,w in combinations(keys,2):
    pr=mul(seen[u],seen[w]); found=None; p=3
    while found is None and p<4000:
        p+=2
        if any(p%q==0 for q in range(3,int(p**.5)+1,2)): continue
        for r in roots_mod(p):
            e=ev(pr,r,p)
            if e and pow(e,(p-1)//2,p)==p-1: found=(p,r); break
    ok4&=found is not None; wit[(u,w)]=found
Q=a*a+3*a+3; R=4*Q-27
sqf=lambda n: all(n%(q*q) for q in range(2,int(n**.5)+1))
print(json.dumps(dict(a=a,seed=(i,j,t),module=ok1,classical=ok2,posdef=ok2b,det_norm=int(charpoly_tp(d)[1]),vectors_ok=ok3,
      n_values=len(keys),values=keys,distinct_square_classes=ok4,Q_R_squarefree=sqf(Q) and sqf(R))))
if '-v' in sys.argv: print(wit)
