import sys, json
sys.path.insert(0,__import__("os").path.join(__import__("os").path.join(__import__("os").path.dirname(__import__("os").path.abspath(__file__)), "..", "..", ".."), "src")); sys.path.insert(0,__import__("os").path.join(__import__("os").path.join(__import__("os").path.dirname(__import__("os").path.abspath(__file__)), "..", "..", ".."), "scripts/r9/kappa"))
from complete import FieldData, evaluate, overlattice_basis
from kappa_test import kappa_test
from rqf import QF
from scan_sq import cf
D=int(sys.argv[1])
fd=FieldData(D)
r=kappa_test(D,fd)
print({k:v for k,v in r.items()})
print(cf(D))
if r.get('reason')=='witness':
    def P(s):
        s=s.strip('()'); a,b=s.split('*sqrt')[0].rsplit('+',1); 
        from fractions import Fraction as F
        return QF(D,F(a),F(b))
    al,be,b=[P(x) for x in r['frame']]
    G=[[al,b],[b,be]]
    basis=overlattice_basis(fd,G,[tuple(g) for g in r['gens']])
    print('frame',al,al.norm(),be,be.norm(),b)
    det=al*be-b*b; print('detL',det,det.norm())
    for v in basis: print('basis',v)
    n,cl,pe,_=evaluate(fd,G,[tuple(g) for g in r['gens']])
    print(n,cl,pe)
