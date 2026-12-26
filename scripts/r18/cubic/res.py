import sympy as sp
from family import U,V,A_,B_,C_,K_
Cas=V**2-U*V-U**2-1
Ra=sp.resultant(A_,Cas,V); Rk=sp.resultant(K_,Cas,V); Rb=sp.resultant(B_,Cas,V)
N1=sp.resultant(Ra,Rk,U); print('N1=Res(a,kappa)=',sp.factorint(N1))
N1b=sp.resultant(Rb,Rk,U); print('Res(b,kappa)=',sp.factorint(N1b))
print('gcd',sp.factorint(sp.gcd(N1,N1b)))
N2=sp.resultant(A_.subs(V,0),U**2+1,U); print('N2=Res(a(u,0),u^2+1)=',sp.factorint(N2))
