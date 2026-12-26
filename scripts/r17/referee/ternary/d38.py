from qf import *
from fractions import Fraction as Fr
from itertools import product
D=38; mu=E(D,6,1); one=E(D,1); Z=E(D,0)
Y=[[1,0,1],[0,3,1],[1,1,4]]
G=[[(one if i==j else Z)+mu*Y[i][j] for j in range(3)] for i in range(3)]
d=det(G)
def integral(e): return e.x.denominator==1 and e.y.denominator==1
pis=[E(D,x,y) for x in range(-60,61) for y in range(0,12) if abs(E(D,x,y).norm())==43]
pi=[p for p in pis if integral(d/(p*p))][0]; print('pi',pi,'det/pi^2',d/(pi*pi),(d/(pi*pi)).norm())
# rho with sqrt38 = rho mod pi
rho=[r for r in range(43) if integral((E(D,r,-1))/pi)][0]; print('rho',rho)
red=lambda e: int((e.x+e.y*rho)%43)
Gm=[[red(g) for g in row] for row in G]
ker=[z for z in product(range(43),repeat=3) if any(z) and all(sum(Gm[i][j]*z[j] for j in range(3))%43==0 for i in range(3))]
print('kernel size',len(ker)+1)
z0=ker[0]; z=[E(D,x) for x in z0]
w=[x/pi for x in z]
Gw=[sum((G[i][j]*w[j] for j in range(3)),Z) for i in range(3)]
print('B(w,e_i) integral',all(integral(x) for x in Gw),' Q(w) integral', integral(bf(G,w,w)))
# Z-basis of N = F + O w in Q^6 coordinates
def coords(vec): return [c for e in vec for c in (e.x,e.y)]
gens=[]
for i in range(3):
    for b in (one,E(D,0,1)):
        gens.append(coords([b if k==i else Z for k in range(3)]))
for b in (one,E(D,0,1)): gens.append(coords([b*x for x in w]))
import sympy
M=sympy.Matrix(gens)
# rational HNF: scale to integers
den=sympy.ilcm(*[sympy.Rational(x).q for x in M])
Mi=(M*den).applyfunc(int)
from sympy.matrices.normalforms import hermite_normal_form
H=hermite_normal_form(Mi.T).T  # rows basis?
H=H/den
basis=[ [Fr(int(sympy.Rational(H[i,j]).p),int(sympy.Rational(H[i,j]).q)) for j in range(6)] for i in range(H.rows) if any(H[i,j]!=0 for j in range(6))]
print('rank',len(basis))
vecs=[[E(D,b[2*k],b[2*k+1]) for k in range(3)] for b in basis]
Bm=[[bf(G,x,y) for y in vecs] for x in vecs]
print('classical',all(integral(e) for row in Bm for e in row))
T=sympy.Matrix([[int(e.tr()) for e in row] for row in Bm])
print('det trace form',T.det(),' = Delta^3 * N(vol) with Delta^3 =',(4*D)**3)
import pickle; pickle.dump((basis,),open('d38basis.pkl','wb'))
# enumerate vectors with trace <= 50 (Fincke-Pohst, floats then exact)
import math
Tf=[[float(T[i,j]) for j in range(6)] for i in range(6)]
n=6
# Cholesky-like decomposition q_ij
q=[[0.0]*n for _ in range(n)]
A=[row[:] for row in Tf]
for i in range(n):
    q[i][i]=A[i][i]-sum(q[k][k]*q[k][i]**2 for k in range(i))
    for j in range(i+1,n):
        q[i][j]=(A[i][j]-sum(q[k][k]*q[k][i]*q[k][j] for k in range(i)))/q[i][i]
Bnd=2*50+1e-6  # T = Tr(B) bilinear: x^T T x = Tr(Q(x))*? 
res=[]
def rec(i,x,rem):
    if i<0: res.append(x[:]); return
    c=-sum(q[i][j]*x[j] for j in range(i+1,n))
    r=math.sqrt(max(rem,0)/q[i][i])
    for xi in range(math.ceil(c-r-1e-9),math.floor(c+r+1e-9)+1):
        x[i]=xi; rec(i-1,x,rem-q[i][i]*(xi-c)**2)
    x[i]=0
rec(n-1,[0]*n,Bnd)
targets={E(D,7,1),E(D,7,-1),E(D,19,3),E(D,19,-3),E(D,25,4),E(D,25,-4)}
got={}
for x in res:
    if not any(x): continue
    vec=[sum((vecs[k][i]*x[k] for k in range(6)),Z) for i in range(3)]
    val=bf(G,vec,vec)
    if val in targets: got[val]=vec
print('found targets:',sorted(map(str,got)), len(got))
print('total short vectors',len(res))
vals=list(got)
print('classes among them', nclasses(vals))
# all values with trace<=50: indecomposables among them and classes
pts,edges,_=sail_points(D,3); allp=pts|{p.conj() for p in pts}
allv=set()
for x in res:
    if not any(x): continue
    vec=[sum((vecs[k][i]*x[k] for k in range(6)),Z) for i in range(3)]
    allv.add(bf(G,vec,vec))
ind=[v for v in allv if v in allp]
print('indecomposable values trace<=50:',sorted(map(str,ind)),'classes',nclasses(ind))
