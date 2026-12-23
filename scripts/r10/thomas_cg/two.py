# 2 inert in K_a for all a (f mod 2 irreducible); O_K/4 = Z[rho]/4 (index odd).
# O_E = O_K[sqrt(-rho)] at 2  <=>  -rho not a square mod 4  <=>  rho^8 + rho != 0 mod (4,f)  [t=rho^4 is sqrt of rho mod 2; (t+2s)^2=t^2 mod 4]
from sympy import symbols, Poly, rem, GF
x=symbols('x')
for a in range(4):
    b=2*a+3
    f=Poly(x**3-(a+b)*x**2+a*b*x-1,x)
    print(a,'f mod 2 irreducible:', Poly(f.as_expr(),x,modulus=2).is_irreducible, end=' ')
    r=Poly(x**8+x,x).rem(f)
    c=[int(z)%4 for z in r.all_coeffs()]
    print('rho^8+rho mod (4,f) coeffs', c, 'nonzero' if any(c) else 'ZERO')
