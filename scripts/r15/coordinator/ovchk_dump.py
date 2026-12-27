import os as _os
# Coordinator check of R15 TQ: build G_X on the run edge (repo code), the overlattice M = O^2 + O*w/m
# (w = (-G12, G11) or (G22, -G12)), its Z-basis by HNF, and count classes with the repo's R1 evaluator.
import sys, os
from fractions import Fraction as F
R=_os.path.join(_os.path.dirname(_os.path.abspath(__file__)), "..", "..", "..")
for p in ('scripts/r11/edges','scripts/r13/runs','src'): sys.path.insert(0, os.path.join(R,p))
from edgemodel import field
from lattice import exact_sq_classes
from rqf import QF
from flist import cf_period
from runs import runs
from sympy import Matrix, factorint
D,a,i,mx,m=map(int,sys.argv[1:6])
cf=cf_period(D); s=len(cf); r,aa,bb,st=runs(cf); fld=field(D); assert aa==bb==a
e=fld['edges'][st]; al,mu=e['al'],e['mu']; q=lambda k: QF(D,k,0); th=fld['th']
G=[[al+q(i)*mu, q(mx)*mu],[q(mx)*mu, al+q(a-i)*mu]]
det=G[0][0]*G[1][1]-G[0][1]*G[0][1]
# coordinates in Z-basis (1, th): gamma = c0 + c1*th
def co(g):
    c1=g.b/th.b; c0=g.a-c1*th.a; return [c0,c1]
def vec(v): return co(v[0])+co(v[1])
z=q(0); one=q(1)
w=[-G[0][1], G[0][0]]
gens=[[one,z],[z,one],[th,z],[z,th],[w[0]*F(1,m),w[1]*F(1,m)],[th*w[0]*F(1,m),th*w[1]*F(1,m)]]
if m>1:
    w2=[G[1][1],-G[0][1]]; gens+= [[w2[0]*F(1,m),w2[1]*F(1,m)],[th*w2[0]*F(1,m),th*w2[1]*F(1,m)]]
A=Matrix([vec(g) for g in gens])
den=1
for x in A: den=den*x.q//__import__('math').gcd(den,x.q)
B=(A*den).applyfunc(int)
from sympy.matrices.normalforms import hermite_normal_form
H=hermite_normal_form(B.T).T  # rows span same lattice
rows=[list(H.row(k)) for k in range(H.rows) if any(H.row(k))]
assert len(rows)==4, len(rows)
basis=[]
for rr in rows:
    c=[F(x,den) for x in rr]
    basis.append((q(c[0])+th*c[1], q(c[2])+th*c[3]))
# classical check: B(v,w) integral
def Bf(u,v): return u[0]*G[0][0]*v[0]+u[0]*G[0][1]*v[1]+u[1]*G[1][0]*v[0]+u[1]*G[1][1]*v[1]
def integral(g):
    c=co(g); x=c[0]; y=c[1]; return x.denominator==1 and y.denominator==1
ok=all(integral(Bf(basis[x],basis[y])) for x in range(4) for y in range(4))
cl,pe=exact_sq_classes(D,G,basis)
sqf = all(v==1 for v in factorint(D).values()) if D<10**25 else None
print(dict(D=D,s=s,cf=cf[:6],classical=ok,Ndet=det.norm(),classes=len(cl),edges_with_2=sum(1 for x in pe if x==2),squarefree=sqf))
import pickle
pickle.dump([(c.a,c.b) for c in cl], open(sys.argv[6],'wb'))
