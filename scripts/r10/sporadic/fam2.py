import sys,json
sys.path.insert(0,__import__("os").path.join(__import__("os").path.join(__import__("os").path.dirname(__import__("os").path.abspath(__file__)), "..", "..", ".."), "src")); sys.path.insert(0,__import__("os").path.join(__import__("os").path.join(__import__("os").path.dirname(__import__("os").path.abspath(__file__)), "..", "..", ".."), "scripts/r9/kappa"))
from kappa_test import kappa_test
from complete import FieldData, overlattice_basis
from scan_sq import cf
from sympy import factorint
from rqf import QF
from fractions import Fraction as F
def P(D,s):
    s=s.strip('()'); a,b=s.split('*sqrt')[0].rsplit('+',1); return QF(D,F(a),F(b))
for x in sys.argv[1:]:
    q,m=map(int,x.split(','))
    t=q**(2*m+2)-q*q-1; D=t*t-4*q*q
    f=factorint(D); sf=all(e==1 for e in f.values())
    us,Qs,Q0=cf(D)
    print(q,m,D,'sqf',sf,'s',len(us),us[:8],flush=True)
    if not sf: continue
    fd=FieldData(D)
    r=kappa_test(D,fd)
    print('  ',r.get('kappa'),r['eq'],r['reason'],r.get('frame'),r.get('gens'),r.get('sec'),flush=True)
    if r['eq'] and 'frame' in r:
        al,be,b=[P(D,s) for s in r['frame']]
        g=QF(D,F(t,2),F(1,2)); eta=fd.eps
        # identify frame entries as eta^i g^j g'^k
        def ident(z):
            out=[]
            for i in (-1,0,1):
                for j in range(0,m+2):
                  for k in range(0,m+2):
                    w=(eta if i==1 else (eta.conj() if i==-1 else QF(D,1)))
                    for _ in range(j): w=w*g
                    for _ in range(k): w=w*g.conj()
                    if w==z or w==z.conj(): out.append((i,j,k, 'conj' if w!=z else ''))
            return out
        print('   al',ident(al),'be',ident(be),'b',b,'det',(al*be-b*b).norm())
