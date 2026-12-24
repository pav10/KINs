import os as _os, sys as _sys
_HERE = _os.path.dirname(_os.path.abspath(__file__)); _ROOT = _os.path.join(_HERE, "..", "..", "..")
for _p in ("scripts/r11/edges", "scripts/r11/thomas", "scripts/r9/thomas", "scripts/r11/sporadic", "scripts/r12/s34", "scripts/r12/visibility", "src"):
    _sys.path.append(_os.path.join(_ROOT, _p))
import sys, math
from q3 import *
R=(_ROOT + "/")
sys.path[:0]=[R+'scripts/r9/noncl',R+'src']
from xmodel import certify
from nc_complete import edge_info
from lattice import edge_deltas
D=int(sys.argv[1]); DEN=int(sys.argv[2]) if len(sys.argv)>2 else 6
dls=edge_deltas(D); Qs=edge_info(D); ks=[k for k in range(len(dls)) if Qs[k]==3]
t=1 if D%4==1 else 0
cnt=0; hist={}
for n1 in range(1,D+1):
    As=[(a,z) for a,z in pures(F(n1)) if math.gcd(int(a),int(z[0]),int(z[1]))==1]
    if not As: continue
    for den in [d for d in range(1,DEN+1) if DEN%d==0]:
        Bs=pures(F(D,n1),den)
        for A in As:
            for B in Bs:
                X=Xmat(1,pure(*A),pure(*B))
                if X is None: continue
                if t and any((X[i][j]+(i==j))%2 for i in range(4) for j in range(4)): continue
                cnt+=1
                for k in ks[:1]:
                    try: er,cl,G,b=certify(D,GA,X,dls[k])
                    except Exception as e: continue
                    key=(n1,den,len(er[k][0]),tuple(len(e[0]) for e in er),len(cl)); hist[key]=hist.get(key,0)+1
print(D,'integral X:',cnt)
for k in sorted(hist): print('  n1,den,values,per_edge,classes:',k,hist[k])
