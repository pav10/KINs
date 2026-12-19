# CERTIFY Family II (A=1,n=4): D squarefree => eta=(1+g)/g'^4, kappa=4, explicit M=L+Ox represents 4 classes
import sys, time, json
sys.path.insert(0,__import__("os").path.join(__import__("os").path.join(__import__("os").path.dirname(__import__("os").path.abspath(__file__)), "..", "..", ".."), "src"))
from fractions import Fraction as F
from math import lcm
from rqf import QF
from gram import omega
from scan_sq import cf
from complete import FieldData
from lattice import exact_sq_classes, hnf
from sympy import factorint
sys.path.insert(0,__import__("os").path.join(__import__("os").path.join(__import__("os").path.dirname(__import__("os").path.abspath(__file__)), "..", "..", ".."), "scripts/r9/kappa"))
for q in range(2,int(sys.argv[1])+1):
    t=q**8-q*q-1; D=t*t-4*q*q
    if any(e>1 for e in factorint(D).values()): print(q,'not squarefree',flush=True); continue
    t0=time.time(); fd=FieldData(D)
    g=QF(D,F(t,2),F(1,2)); gc=g.conj(); one=QF(D,1); z=QF(D,0); w=omega(D)
    eta=fd.eps
    ok_eta = fd.Neps==1 and eta*gc*gc*gc*gc==one+g
    al=gc*gc; be=eta*gc*gc; G=[[al,QF(D,-1)],[QF(D,-1),be]]
    x=(gc*F(1,q), gc*gc*gc*F(1,q))
    vecs=[(one,z),(w,z),(z,one),(z,w),x,(w*x[0],w*x[1])]
    rows=[[v[0].a,v[0].b,v[1].a,v[1].b] for v in vecs]
    den=lcm(*[F(c).denominator for r in rows for c in r])
    H=hnf([[int(F(c)*den) for c in r] for r in rows])
    basis=[(QF(D,F(h[0],den),F(h[1],den)),QF(D,F(h[2],den),F(h[3],den))) for h in H]
    cl,pe=exact_sq_classes(D,G,basis)
    us,Qs,Q0=cf(D)
    print(json.dumps(dict(q=q,D=D,s=len(us),eta_ok=ok_eta,kappa=len(fd.class_reps),M_classes=len(cl),per_edge=pe,sec=round(time.time()-t0,1))),flush=True)
