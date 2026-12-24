import os as _os, sys as _sys
_HERE = _os.path.dirname(_os.path.abspath(__file__)); _ROOT = _os.path.join(_HERE, "..", "..", "..")
for _p in ("scripts/r11/edges", "scripts/r11/thomas", "scripts/r9/thomas", "scripts/r11/sporadic", "scripts/r12/s34", "scripts/r12/visibility", "src"):
    _sys.path.append(_os.path.join(_ROOT, _p))
# Independent check of the "run lattice" claim (coordinator; shares no code with the agent).
import sys
from math import isqrt
from fractions import Fraction as F
from sympy import factorint
def field(r, member=0):
    P=[2]+[1]*(2*r+1)+[2]
    a,b,c,d=1,0,0,1                      # matrix product of [[p,1],[1,0]]
    for p in P: a,b,c,d=a*p+b,a,c*p+d,c
    # y=[t;P,y]: z=[P1,..,Pn,y]=(a y+b)/(c y+d), y=t+1/z  => c y^2+(d-a-tc)y... solve for integrality
    out=[]
    t=1
    while len(out)<=member:
        # y = t + (c y + d)/(a y + b)  => a y^2 + (b - t a - c) y - (t b + d) = 0
        if (b-t*a-c)%a==0 and (t*b+d)%a==0:
            T=-(b-t*a-c)//a; n0=(t*b+d)//a      # y^2 = T y + n0
            D=T*T+4*n0
            if T==t and D%4==1 and all(e==1 for e in factorint(D).values()): out.append((t,n0,D,P))
        t+=1
    return out[member]
def run(r,member=0):
    t,n0,D,P=field(r,member); s=isqrt(D)
    mul=lambda x,y:(x[0]*y[0]+n0*x[1]*y[1], x[0]*y[1]+x[1]*y[0]+t*x[1]*y[1])
    add=lambda x,y:(x[0]+y[0],x[1]+y[1]); sc=lambda k,x:(k*x[0],k*x[1])
    conj=lambda x:(x[0]+t*x[1],-x[1]); N=lambda x:mul(x,conj(x))[0]; Tr=lambda x:2*x[0]+t*x[1]
    def sgn(x,e):   # sign of embedding e=+1/-1 of x=a+b*y, y=(t+e*sqrtD)/2
        A=2*x[0]+t*x[1]; B=e*x[1]         # (A + B sqrtD)/2
        if B==0: return (A>0)-(A<0)
        if A==0: return (B>0)-(B<0)
        if (A>0)==(B>0): return 1 if A>0 else -1
        return ((A*A>B*B*D)-(A*A<B*B*D))*(1 if A>0 else -1)
    tp=lambda x:sgn(x,1)>0 and sgn(x,-1)>0
    def issq(g):    # square in K?
        n=N(g)
        if n<=0: return False
        m=isqrt(n)
        if m*m!=n: return False
        for e in (1,-1):
            v=Tr(g)+2*e*m
            if v>0 and isqrt(v)**2==v: return True
            if v==0:
                q=F(g[0],D) if g[1]==0 else None
                if q and q>0 and isqrt(q.numerator)**2==q.numerator and isqrt(q.denominator)**2==q.denominator: return True
        return False
    # beta_{-1}=1, beta_0=y, beta_i=P_i beta_{i-1}+beta_{i-2}  (P periodic: P+[t])
    per=P+[t]; beta={-1:(1,0),0:(0,1)}
    for i in range(1,2*r+8): beta[i]=add(sc(per[(i-1)%len(per)],beta[i-1]),beta[i-2])
    # NB the agent's beta use y; total positivity needs the conjugate sign pattern -> test and report
    al={j:beta[2*j-1] for j in range(0,r+4)}; mu={j:beta[2*j] for j in range(0,r+3)}
    G=[[al[1],mu[1]],[mu[1],al[2]]]
    Q=lambda v:add(add(sc(v[0]*v[0],G[0][0]),sc(2*v[0]*v[1],G[0][1])),sc(v[1]*v[1],G[1][1]))
    det=add(mul(G[0][0],G[1][1]),sc(-1,mul(G[0][1],G[0][1])))
    ok_pos=tp(G[0][0]) and tp(det)
    v=[(1,0)]; W=lambda x:(x[1],x[0]+x[1])   # W=[[0,1],[1,1]]: v -> W v
    vs={1:(1,0)}
    for j in range(2,r+3): vs[j]=(vs[j-1][1],vs[j-1][0]+vs[j-1][1])
    vs[0]=(vs[1][1]-vs[1][0],vs[1][0])       # W^{-1}
    vals=[Q(vs[j]) for j in range(0,r+3)]
    ok_vert=all(Q(vs[j])==al[j] for j in range(1,r+2))
    # indecomposability: exists delta tp in codifferent with Tr(delta x)=1: delta = -/+ conj(mu_j)/sqrtD ; check Tr(conj(mu)x/sqrtD)=+-1
    def tr_over_sqrtD(z):  # Tr(z/sqrtD) for z=a+b y : z=(2a+bt)/2 + b sqrtD/2 -> Tr(z/sqrtD)=b
        return z[1]
    ok_ind=True
    for j,x in zip(range(0,r+3),vals):
        e=[k for k in (j-1,j) if 0<=k<=r+2 and abs(tr_over_sqrtD(mul(conj(mu[k]),x)))==1 and N(mu[k])<0]
        ok_ind&=bool(e) and tp(x)
    cls=[]
    for x in vals:
        if not any(issq(mul(x,y)) for y in cls): cls.append(x)
    return dict(r=r,s=len(per),D=D,t=t,pos=ok_pos,vertices=ok_vert,indec=ok_ind,nvals=len(set(vals)),classes=len(cls),Ndet=N(det))
for a in sys.argv[1:]:
    r,m=(a.split(':')+['0'])[:2]; print(run(int(r),int(m)),flush=True)
