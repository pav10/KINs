# A3 = D3 = {x in Z^3, sum even}; for primitive w, M1 = D3 cap w^perp, w0 gen of D3 cap Qw.
import itertools, math
from fractions import Fraction as F
R=[v for v in itertools.product(range(-1,2),repeat=3) if sum(x*x for x in v)==2 and v>tuple(-x for x in v)]
def dot(a,b): return sum(x*y for x,y in zip(a,b))
def snf2(G):
    a,b,c=G[0][0],G[0][1],G[1][1]; g=math.gcd(math.gcd(a,b),c); return (g,(a*c-b*b)//g)
res={}
for w in itertools.product(range(0,8),range(-7,8),range(-7,8)):
    if w==(0,0,0) or math.gcd(*map(abs,w))!=1 or w<=tuple(-x for x in w): continue
    # w0
    w0=w if sum(w)%2==0 else tuple(2*x for x in w)
    # M1 basis: integer kernel of w intersected with D3: brute small
    ker=[v for v in itertools.product(range(-15,16),repeat=3) if dot(v,w)==0 and sum(v)%2==0 and v!=(0,0,0)]
    # find basis by minimal det
    ker.sort(key=lambda v:dot(v,v))
    b1=ker[0]; b2=None
    for v in ker:
        cr=(b1[1]*v[2]-b1[2]*v[1],b1[2]*v[0]-b1[0]*v[2],b1[0]*v[1]-b1[1]*v[0])
        if cr!=(0,0,0): b2=v; break
    # reduce: lattice generated may be not all; compute det via min over pairs
    G=[[dot(b1,b1),dot(b1,b2)],[dot(b1,b2),dot(b2,b2)]]
    det1=G[0][0]*G[1][1]-G[0][1]**2
    detD3=4; g2=F(det1*dot(w0,w0),4)
    n1=sum(1 for r in R if dot(r,w)==0); n2=sum(1 for r in R if dot(r,w)!=0 and all(r[i]*w[(i+1)%3]==r[(i+1)%3]*w[i] for i in range(3)))
    n3=6-n1-n2
    g=math.isqrt(int(g2)) if g2.denominator==1 else None
    inv=snf2(G)
    z4= inv[1]%4==0
    key=(n1,n2,n3,g,z4,inv)
    res.setdefault(key,w)
for k,w in sorted(res.items()): print(k,w)
