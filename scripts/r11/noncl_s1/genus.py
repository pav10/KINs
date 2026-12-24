import itertools, sys
sys.path.insert(0,__import__("os").path.join(__import__("os").path.join(__import__("os").path.dirname(__import__("os").path.abspath(__file__)), "..", "..", ".."), "src"))
from lattice import enum_short
import numpy as np
def classes(det, dmax=8):
    seen={}
    for diag in itertools.combinations_with_replacement(range(2,dmax+1,2),4):
        rng=[range(-(min(diag[i],diag[j])//2),min(diag[i],diag[j])//2+1) for i in range(4) for j in range(i+1,4)]
        for off in itertools.product(*rng):
            G=[[0]*4 for _ in range(4)]; k=0
            for i in range(4):
                G[i][i]=diag[i]
                for j in range(i+1,4): G[i][j]=G[j][i]=off[k]; k+=1
            A=np.array(G,dtype=float)
            if abs(round(np.linalg.det(A))-det)>1e-6 or np.linalg.eigvalsh(A)[0]<=1e-9: continue
            if round(np.linalg.det(A))!=det: continue
            th={}
            for nv,v in enum_short(G,10): th[nv]=th.get(nv,0)+1
            key=tuple(th.get(n,0) for n in (2,4,6,8,10))
            seen.setdefault(key,G)
    return seen
for det in map(int,sys.argv[1:]):
    for k,G in classes(det).items(): print(det,k,G)
