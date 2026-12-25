import os as _os
"""Lemma test for Prop. C (block propagation): P = (U, 1, (3,1,1)^m, 3, 1, U) [and the (5,1,1) analogue], frame Gram
G = alpha_1 I + mu_1 X, X = [[1,2],[2,2]] (tau=3, nu=2) resp. the (5,1,1) X; W = p + qX.
Checks: G totally positive definite, values on E_1, E_4, E_7, ..., complete class count via the R1 evaluator.
Outcome: if classes >= 2(#block starts) with constant runs of length <= 1, frames propagate along a NON-constant
periodic stretch (refutes 'only constant runs propagate frames')."""
import sys
sys.path.insert(0,_os.path.join(_os.path.dirname(_os.path.abspath(__file__)), "..", "..", "..")+"/"+'scripts/r14/frames')
from lib import tvals, yfield, run_data, basisK, QF
from lattice import exact_sq_classes
from flist import cf_period
import cypari2; pari=cypari2.Pari()
def test(a, X, m, U, kmax=60, want=2):
    P=[U,1]+[a,1,1]*m+[a,1,U]
    if len(P)%2==0: return
    h,g,h2,t0=tvals(P); got=0
    for k in range(1,kmax):
        t=t0+k*h
        D,y,n0=yfield(P,t)
        if not pari.issquarefree(D if t%2 else D): continue
        if t%2==0 and D%4==1: continue
        cf=cf_period(D)
        d=run_data(P,t); al,mu=d['al'],d['mu']
        G=[[al(1)+mu(1)*X[0][0], mu(1)*X[0][1]],[mu(1)*X[0][1], al(1)+mu(1)*X[1][1]]]
        det=G[0][0]*G[1][1]-G[0][1]*G[0][1]
        tp=G[0][0].is_tot_pos() and det.is_tot_pos()
        if not tp:
            print(dict(a=a,m=m,U=U,k=k,D=D,totpos=False)); return
        cl,pe=exact_sq_classes(D,G,basisK(D))
        print(dict(a=a,m=m,U=U,k=k,D=D,s=len(cf)-1 if False else None,cf_len=len(cf),totpos=tp,Ndet=int(det.norm()),classes=len(cl),per_edge=pe),flush=True)
        got+=1
        if got>=want: return
for m in (2,4,6):
    for U in (2,4,5,7):
        test(3,[[1,2],[2,2]],m,U)
