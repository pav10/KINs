import sys, itertools
sys.path.insert(0,__import__("os").path.join(__import__("os").path.join(__import__("os").path.dirname(__import__("os").path.abspath(__file__)), "..", "..", ".."), "src")); sys.path.insert(0,__import__("os").path.join(__import__("os").path.join(__import__("os").path.dirname(__import__("os").path.abspath(__file__)), "..", "..", ".."), "scripts/r9/kappa"))
from complete import FieldData, overlattice_basis
from rqf import QF
from fractions import Fraction as F
q=int(sys.argv[1]); A=q*q-1
c0=q**6-q**4-1; D=c0*c0-4*q**4
T=A*A*q**4-q*q-1
al=QF(D,F(c0,2),F(-1,2)); ga=QF(D,F(T,2),F(A,2)); b=QF(D,-1)
fd=FieldData(D)
G=[[al,b],[b,ga]]
gens=[tuple(map(int,sys.argv[2].split(',')))]
B=overlattice_basis(fd,G,gens)
def Bf(x,y): return x[0]*al*y[0]+b*(x[0]*y[1]+x[1]*y[0])+x[1]*ga*y[1]
def det2(x,y): return x[0]*y[1]-x[1]*y[0]
print('D',D,'basis',B)
vs={}
R=range(-3,4)
for c in itertools.product(R,repeat=4):
    if not any(c): continue
    x=(sum((c[i]*B[i][0] for i in range(4)),QF(D,0)), sum((c[i]*B[i][1] for i in range(4)),QF(D,0)))
    Q=Bf(x,x)
    if Q.norm() in (1,q**2,q**4) and Q.is_tot_pos():
        vs.setdefault((Q.a,Q.b),x)
for k,x in vs.items(): print(QF(D,*k), QF(D,*k).norm(), x)
L=list(vs.items())
for (k1,x),(k2,y) in itertools.combinations(L,2):
    d=det2(x,y)
    print('pair',QF(D,*k1).norm(),QF(D,*k2).norm(),'B',Bf(x,y),'det',d,'N(det)',d.norm())
