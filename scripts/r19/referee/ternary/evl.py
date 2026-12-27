import os as _os; _R = _os.path.abspath(_os.path.join(_os.path.dirname(_os.path.abspath(__file__)), '../../../..'))
import sys
for p in ((_R + '/src'),(_R + '/scripts/r18/ternary'),(_R + '/scripts/r15/rank')):
    sys.path.insert(0,p)
from fractions import Fraction as F
from rqf import QF
from en3 import coords, hnf_rows, lcm
from tern import classes, bform, omega, check_classical_tp
from lattice import edge_deltas
def lattice_basis(D, gens, r=3):
    w=omega(D)
    allg=[]
    for g in gens: allg += [g, [w*x for x in g]]
    rows=[]
    for g in allg:
        rr=[]
        for x in g: rr+=list(coords(D,x))
        rows.append(rr)
    den=1
    for rr in rows:
        for x in rr: den=lcm(den,x.denominator)
    H=hnf_rows([[int(x*den) for x in rr] for rr in rows]); assert len(H)==2*r
    return [tuple(QF(D,F(h[2*j],den),0)+w*F(h[2*j+1],den) for j in range(r)) for h in H]
def evalN(D, G, gens, deltas=None):
    B=lattice_basis(D,gens)
    Bm=[[bform(G,x,y) for y in B] for x in B]
    if not all(b.is_integral() for row in Bm for b in row): return None
    cl,per=classes(D,G,basis=B,deltas=deltas)
    return len(cl),[len(p) for p in per]
def E3(D):
    z,o=QF(D,0,0),QF(D,1,0)
    return [[o if j==i else z for j in range(3)] for i in range(3)]
if __name__=="__main__":
    D=int(sys.argv[1]); a0=int(sys.argv[2]); v=eval(sys.argv[3]); pi=eval(sys.argv[4])
    mu=QF(D,a0,1); P=QF(D,pi[0],pi[1])
    z,o=QF(D,0,0),QF(D,1,0)
    G=[[(o if i==j else z)+mu*(v[i]*v[j]) for j in range(3)] for i in range(3)]
    gens=E3(D)+[[P.inv()*x for x in v]]
    print(evalN(D,G,gens))
