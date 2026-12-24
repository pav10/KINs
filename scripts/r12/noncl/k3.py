import os as _os, sys as _sys
_HERE = _os.path.dirname(_os.path.abspath(__file__)); _ROOT = _os.path.join(_HERE, "..", "..", "..")
for _p in ("scripts/r11/edges", "scripts/r11/thomas", "scripts/r9/thomas", "scripts/r11/sporadic", "scripts/r12/s34", "scripts/r12/visibility", "src"):
    _sys.path.append(_os.path.join(_ROOT, _p))
"""k = 3 fields (Delta = 3(3u^2+4)): A2^2 structures X = L_A R_B on O_3; exact rebuild + class count (both edges)."""
import sys, math, json, time
from q3 import *
R=(_ROOT + "/")
sys.path[:0]=[R+'scripts/r9/noncl',R+'src']
from xmodel import certify
from nc_complete import edge_info
from lattice import edge_deltas
from fields import sqfree
ROOTS=[(1,0,0,0),(0,1,0,0),(1,1,0,0),(0,0,1,0),(0,0,0,1),(0,0,1,1)]
def fv(X):
    return tuple(sorted(sum(v[i]*GA[i][j]*sum(X[j][k]*v[k] for k in range(4)) for i in range(4) for j in range(4)) for v in ROOTS))
def run(D,minv=4):
    dls=edge_deltas(D); Qs=edge_info(D); ks=[k for k in range(len(dls)) if Qs[k]==3]
    t=1 if D%4==1 else 0; best=(0,0,None); seen=set(); nX=0
    for n1 in [d for d in range(1,D+1) if D%d==0]:
        As=[(a,z) for a,z in pures(F(n1)) if math.gcd(int(a),int(z[0]),int(z[1]))==1]
        Bs=pures(F(D//n1))
        for A in As:
            for B in Bs:
                X=Xmat(1,pure(*A),pure(*B))
                if X is None: continue
                if t and any((X[i][j]+(i==j))%2 for i in range(4) for j in range(4)): continue
                nX+=1; f=fv(X)
                if f in seen or len(set(f))<minv: continue
                seen.add(f)
                for k in ks:
                    try: er,cl,G,b=certify(D,GA,X,dls[k])
                    except Exception: continue
                    pe=tuple(len(e[0]) for e in er)
                    if (len(cl),sum(pe))>best[:2]: best=(len(cl),sum(pe),dict(A=str(A),B=str(B),per_edge=pe))
                    break
    return dict(D=D,nX=nX,classes=best[0],w=best[2])
if __name__=='__main__':
    for u in range(int(sys.argv[1]),int(sys.argv[2])+1):
        Dl=3*(3*u*u+4); D=Dl//4 if u%2==0 else Dl
        if u%2==0 and Dl%4: continue
        if not sqfree(D) or (u%2==0 and D%4==1): continue
        t0=time.time(); r=run(D); r['u']=u; r['sec']=round(time.time()-t0,1); print(json.dumps(r),flush=True)
