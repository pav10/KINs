import os as _os; _R = _os.path.abspath(_os.path.join(_os.path.dirname(_os.path.abspath(__file__)), '../../..'))
"""Complete S3 search chunk (run3.py logic): edge k of D, shapes[i::m]. Prints max and any lattice with >= thr classes."""
import sys, time
sys.path.insert(0,(_R + '/scripts/r18/ternary'))
from en3 import *
from run3 import edges_raw, shapes
D,k,i,m,thr=map(int,sys.argv[1:6])
s,E=edges_raw(D); al,mu,u=E[k]; deltas=edge_deltas(D)
Ys=shapes(al,mu,u)[i::m]
best=0; hist={}; sk=0; t0=time.time(); nl=0
for Y in Ys:
    G=[[QF(D,0,0)+al*(1 if a==b else 0)+mu*Y[a][b] for b in range(3)] for a in range(3)]
    Dm,ovs=all_max_overlattices(D,G)
    if ovs is None: sk+=1; print("SKIP",Y,Dm.N,flush=True); continue
    for gl in ovs:
        B=overlattice_basis(Dm,gl); cl,per=classes(D,G,basis=B,deltas=deltas); nl+=1
        c=len(cl); hist[c]=hist.get(c,0)+1
        if c>=thr: print(c,"Y",Y,"unimod",(len(Dm.ospan(gl))**2 if gl else 1)==Dm.N,[len(v) for v in per],flush=True)
        best=max(best,c)
print("DONE",D,k,i,m,"shapes",len(Ys),"lattices",nl,"best",best,"skipped",sk,"hist",sorted(hist.items()),"%.0fs"%(time.time()-t0),flush=True)
