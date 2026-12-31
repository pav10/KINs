# (a) Lemma L on random lattices/boxes; (b) Lemma M(a) on ideal lattices (Pareto minima), exact-ish via mpmath
import random, math, itertools
from fractions import Fraction
random.seed(1)
worst=0
for trial in range(4000):
    # random basis
    a=[random.uniform(-3,3) for _ in range(4)]
    V=abs(a[0]*a[3]-a[1]*a[2])
    if V<0.3: continue
    b1=random.uniform(0.1,20); b2=random.uniform(0.1,20)
    # enumerate lattice points in box via bound on coefficients
    det=a[0]*a[3]-a[1]*a[2]
    # inverse
    inv=[a[3]/det,-a[1]/det,-a[2]/det,a[0]/det]
    M=int(abs(inv[0])*b1+abs(inv[1])*b2+abs(inv[2])*b1+abs(inv[3])*b2)+2
    if M>150: continue
    pts=[]
    for m in range(-M,M+1):
        for n in range(-M,M+1):
            if m==0 and n==0: continue
            v1=m*a[0]+n*a[2]; v2=m*a[1]+n*a[3]
            pts.append((v1,v2))
    nrm=lambda v:max(abs(v[0])/b1,abs(v[1])/b2)
    mu=min(pts,key=nrm); lam=nrm(mu)
    inB=sum(1 for v in pts if nrm(v)<=1)
    line=2*math.floor(1/lam+1e-12) if lam<=1 else 0
    bound=12*b1*b2/V+line
    sec=2*math.sqrt(b1*b2/abs(mu[0]*mu[1])) if mu[0]*mu[1]!=0 else 1e99
    if line>sec+1e-9: print('second-term violation',trial)
    worst=max(worst,inB/bound)
print('Lemma L: max count/bound =',round(worst,3))
# Lemma M(a): Pareto minima of ideal lattices in Q(sqrt D)
def minima(D,basis,N):
    s=math.sqrt(D); P=[]
    for x in range(-N,N+1):
        for y in range(0,N+1):
            if x==0 and y==0: continue
            # element x*b0 + y*b1, b = (p+q sqrtD)
            p=x*basis[0][0]+y*basis[1][0]; q=x*basis[0][1]+y*basis[1][1]
            v1=abs(p+q*s); v2=abs(p-q*s)
            P.append((v1,v2,p,q))
    P.sort()
    out=[]; best=1e300
    for v in P:
        if v[1]<best-1e-9: out.append(v); best=v[1]
    return out
bad=0; tot=0; maxw=0
for D in [7,13,19,22,31,43,46,61,67,94,103,127,139,151,166,199,211,214]:
    for basis in [((1,0),(0,1)),((2,0),(1,1)),((3,0),(1,1)),((5,0),(2,1))]:
        mins=minima(D,basis,400)
        # keep only those with v1 in a safe middle range (enumeration complete there)
        mins=[m for m in mins if 1e-1<m[0]<50]
        ph=[math.log(m[0]/m[1]) for m in mins]
        for i in range(len(ph)-2):
            tot+=1
            if ph[i+2]-ph[i]<2*math.log(2)-1e-9: bad+=1; print('M(a) fail',D,basis,i)
        for i in range(len(ph)):
            for l in [1,2,5]:
                c=sum(1 for p in ph if ph[i]<=p<=ph[i]+l)
                maxw=max(maxw,c-(1.5*l+2))
print('Lemma M(a): triples',tot,'violations',bad,'max(window count - (1.5l+2)) =',maxw)
