from glue2 import *
from edgemodel import field
import sys, time
D,d,G=setup(30,29,0,707221,28); eps=d['eps']; m=28
fac=float(sys.argv[1]); i2=int(sys.argv[2])
f=field(D); pts=[]
for e in f['edges']:
    for t in range(e['u']+1): pts.append(e['al']+QF(D,t,0)*e['mu'])
print(len(pts))
g1=G(5); g2=[[eps*x for x in row] for row in G(i2)]
X=m**8
V1={};V2={}; t0=time.time()
for x in pts:
    kap=x.conj(); cap=int(fac*(x.norm()*X)**0.5)+1
    for V,g in ((V1,g1),(V2,g2)):
        for val,vs in tvecs(D,g,kap,cap).items():
            if val.norm()<=X: V.setdefault(val,set()).update(vs)
print(len(V1),len(V2),time.time()-t0)
# normalize by eps^2 powers: canonical rep of val mod eps^2
u=eps*eps
def canon(v):
    best=v
    for k in range(-6,7):
        w=v
        for _ in range(abs(k)): w=w*(u if k>0 else u.inv())
        if w.trace()<best.trace(): best=w
    return best
C1={canon(v) for v in V1}; C2={canon(v) for v in V2}
print(len(C1),len(C2),'common',len(C1&C2))
for A in C1&C2: print(A, A.norm())
