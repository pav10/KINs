# Symbolic check (all a) of the simplest-cubic tiling certificate. O = Z[rho], f = x^3 - a x^2 - (a+3) x - 1.
from sympy import symbols, Poly, rem, Matrix, factor, simplify, expand, div
a, x = symbols('a x')
f = Poly(x**3 - a*x**2 - (a+3)*x - 1, x)
def red(e): return Poly(rem(Poly(expand(e), x), f), x)
def coords(e):
    p = red(e); return [expand(p.coeff_monomial(x**k)) for k in range(3)]
def inv(e):
    # solve e*y = 1 in Z[rho]
    y = symbols('y0:3'); Y = y[0]+y[1]*x+y[2]*x**2
    c = coords(e*Y); from sympy import solve
    s = solve([c[0]-1, c[1], c[2]], y); return expand(s[y[0]]+s[y[1]]*x+s[y[2]]*x**2)
r1 = x+1
r1i = inv(r1); ri = inv(x)
print("1/(rho+1) =", r1i, " 1/rho =", ri)
assert coords(r1*r1i) == [1,0,0]
e1 = x**2; e2 = r1**2
e1i = expand(ri**2); e2i = expand(r1i**2)
def D(*els): return factor(Matrix([coords(e) for e in els]).det())
# vertex sets
Aprime = [1, expand(e1*e2i), e1]          # D_{0,-1}: (0,0),(1,-1),(1,0)
B = [1, e1, e2]                            # U_{00}: (0,0),(1,0),(0,1)
print("coords A':", [coords(e) for e in Aprime])
T1 = lambda e: expand(coords(e)[0] + coords(e)[2])
print("T1 on A' vertices:", [T1(e) for e in Aprime])
print("det A' (ccw order (1,-1),(1,0),(0,0)):", D(expand(e1*e2i), e1, 1))
print("det U00 (ccw (0,0),(1,0),(0,1)):", D(1, e1, e2))
print("det D00 (ccw (1,0),(1,1),(0,1)):", D(e1, expand(e1*e2), e2))
print("B: 2h - sum =", coords(2*(1+x+x**2) - (1+e1+e2)))
# T1 = 1 at h? T1(h)=2 (not needed)
