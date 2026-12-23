# CERTIFY Theorem (family D(q)): for q in range, D(q) squarefree => CF shape, kappa_sq=4, witness Gram represents 4 classes
import sys, time, json
sys.path.insert(0,__import__("os").path.join(__import__("os").path.join(__import__("os").path.dirname(__import__("os").path.abspath(__file__)), "..", "..", ".."), "src")); sys.path.insert(0,__import__("os").path.join(__import__("os").path.join(__import__("os").path.dirname(__import__("os").path.abspath(__file__)), "..", "..", ".."), "scripts/r9/kappa"))
from fractions import Fraction as F
from rqf import QF
from gram import omega
from scan_sq import cf
from complete import FieldData
from lattice import exact_sq_classes
from sympy import factorint
def data(q):
    A=q*q-1; c0=A*q**4-1; D=c0*c0-4*q**4; T=A*c0-2
    return A,c0,D,T
def sqf(D,q):
    for f in [q**3-q**2-1,q**3-q**2+1,q**3+q**2-1,q**3+q**2+1]:
        if any(e>1 for e in factorint(f).values()): return False
    from math import gcd
    fs=[q**3-q**2-1,q**3-q**2+1,q**3+q**2-1,q**3+q**2+1]
    return all(gcd(a,b)==1 for i,a in enumerate(fs) for b in fs[i+1:])
qmax=int(sys.argv[1]); full=int(sys.argv[2])
for q in range(2,qmax+1):
    A,c0,D,T=data(q)
    if not sqf(D,q): print(q,'not squarefree'); continue
    us,Qs,Q0=cf(D)
    shape = us==[1,A-2,1,A*q*q-2,1,A*q*q-2,1,A-2,1,c0-2]
    Qn=[x//Q0 for x in Qs]
    rec=dict(q=q,D=D,shape=shape,Q=Qn)
    if q<=full:
        t=time.time()
        fd=FieldData(D)
        g=QF(D,F(T,2),F(A,2)); gc=g.conj()
        eta=fd.eps if fd.Neps>0 else fd.eps*fd.eps
        v1=QF(D,F(c0,2),F(1,2))
        rec['eta_ok']= (eta==v1/(gc*gc)); rec['Neps']=fd.Neps; rec['kappa']=len(fd.class_reps)
        G=[[g*g,eta*gc],[eta*gc,g]]
        one,z,w=QF(D,1),QF(D,0),omega(D)
        cl,pe=exact_sq_classes(D,G,[(one,z),(w,z),(z,one),(z,w)])
        rec['M_classes']=len(cl); rec['per_edge']=pe; rec['sec']=round(time.time()-t,1)
    print(json.dumps(rec),flush=True)
