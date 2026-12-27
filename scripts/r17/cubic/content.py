import sympy as sp
v,w,c=sp.symbols('v w c')
E=(v**2-1)/w; Q0=w**2-w*v-v**2
n=(v*E-v**2*c)/Q0
C=lambda n,c:(n-c)**2*(5*n-4*c)-22*n**2+18*c*n-27*n
T=sp.factor(sp.simplify(C(n,c)*Q0**3*w**3))
P=sp.Poly(sp.expand(T),c)
for k,co in enumerate(P.all_coeffs()): print(3-k, sp.factor(co))
