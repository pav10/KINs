import os as _os, sys as _sys
_HERE = _os.path.dirname(_os.path.abspath(__file__)); _ROOT = _os.path.join(_HERE, "..", "..", "..")
for _p in ("scripts/r11/edges", "scripts/r11/thomas", "scripts/r9/thomas", "scripts/r11/sporadic", "scripts/r12/s34", "scripts/r12/visibility", "src"):
    _sys.path.append(_os.path.join(_ROOT, _p))
import sys,json
from fractions import Fraction as F
from kf import KF
rec=json.loads(open(sys.argv[1]).readline()); a=rec['a']; K=KF(a)
i,j,t=rec['i'],rec['j'],rec['t']
one=[F(1),F(0),F(0)]; th=[F(0),F(0),F(1)]
G=[[[F(1),F(0),F(i)],[F(0),F(0),F(t)]],[[F(0),F(0),F(t)],[F(1),F(0),F(j)]]]
rho=K.to_cmn([F(0),F(1),F(0)]); rinv=K.to_cmn([F(a*(2*a+3)),F(-(3*a+3)),F(1)])
def vec(c):
    c=[F(x) for x in c]; return [K.to_cmn(c[:3]),K.to_cmn(c[3:])]
def B(v,w,k):
    r=[F(0)]*3
    for s in range(2):
        for u in range(2):
            z=K.mul(K.mul(v[s],G[s][u]),w[u]); r=[r[e]+z[e] for e in range(3)]
    if k: r=K.mul(r,rinv)
    return r
for k,key in ((0,'cone0'),(1,'cone1')):
    vs=[vec(v) for m,n,v in rec[key]]
    print(key,[(m,n) for m,n,v in rec[key]])
    for x in range(len(vs)):
        print('  ',[tuple(int(c) for c in B(vs[x],vs[y],k)) for y in range(len(vs))])
# cross: cone0 vectors vs cone1 vectors in form Q (k=0) 
v0=[vec(v) for m,n,v in rec['cone0']]; v1=[vec(v) for m,n,v in rec['cone1']]
print('cross B(cone0,cone1) (unscaled):')
for x in v0: print('  ',[tuple(int(c) for c in B(x,y,0)) for y in v1])
print('cone0 vectors in rho^-1 scaling:',[tuple(int(c) for c in B(x,x,1)) for x in v0])
print('cone1 vectors unscaled:',[tuple(int(c) for c in B(x,x,0)) for x in v1])
