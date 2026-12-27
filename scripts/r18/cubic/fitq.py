import sympy as sp
from scanr import fib
U,V,j,x=sp.symbols('u v j x')
from famj import poly_f, famj
mons=[U**i for i in range(19)]+[U**i*V for i in range(18)]
data={0:[],1:[],2:[]}
ms=list(range(5,5+2*len(mons)+10,2))
for m in ms:
    v,u,E,kap=famj(m)
    f=poly_f(m)
    D=sp.discriminant(sp.Poly(f,x))
    Qd=sp.cancel(D*v**2/(j*(u**2*(3*u+2*v)**2*j-4)))
    co=sp.Poly(Qd,j).all_coeffs()
    assert len(co)==3
    for i in range(3): data[i].append((u,v,co[i]))
for i in range(3):
    M=sp.Matrix([[int(mm.subs({U:u,V:v})) for mm in mons] for (u,v,c) in data[i]])
    b=sp.Matrix([c for (u,v,c) in data[i]])
    sol=M[:len(mons),:].LUsolve(b[:len(mons),:])
    ok=(M*sol-b).norm()==0
    expr=sp.factor(sum(c*mm for c,mm in zip(sol,mons)))
    print('coef j^%d'%(2-i),ok, expr)
