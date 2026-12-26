from fractions import Fraction as Fr
from scanr import Pr, fib
import sympy as sp
U,V=sp.symbols('u v')
mons=[U**i for i in range(7)]+[U**i*V for i in range(6)]
rows=[];rhs=[]
for m in range(5,60,2):
    v=fib(m); u=fib(m-1); W=3*u+2*v
    r=Fr(u+2*v,2*v); p=Pr(r,u,v)
    val=(p[1]-Fr(u,v))*W*W*v*u*u
    rows.append([int(mm.subs({U:u,V:v})) for mm in mons]); rhs.append(val)
M=sp.Matrix(rows); b=sp.Matrix(rhs)
sol=M[:len(mons),:].solve(b[:len(mons),:])
print(sum(c*mm for c,mm in zip(sol,mons)))
print('check', (M*sol-b).norm())
