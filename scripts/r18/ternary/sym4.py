"""Symbolic identities for the s = 4 family (q even, k >= 1): c = kq+1, a = k + q(k^2+kq+1)/2, D = a^2 + c,
mu = a + sqrt D, mu' = a - sqrt D (mu mu' = -c, mu + mu' = 2a).  Elements of Z[sqrt D] as (A, B) = A + B mu."""
from sympy import symbols, expand, simplify, factor, Poly, resultant, gcd
k, q, t = symbols('k q t')
a = k + q*(k**2 + k*q + 1)/2; c = k*q + 1; D = expand(a**2 + c)
def mul(x, y):  # (A + B mu)(C + E mu), mu^2 = 2a mu + c
    A, B = x; C, E = y
    return (expand(A*C + B*E*c), expand(A*E + B*C + 2*a*B*E))
def N(x):
    A, B = x; return expand(A**2 + 2*a*A*B - c*B**2)
mu = (0, 1); mup = (2*a, -1)
assert expand(mul(mu, mup)[0] + c) == 0 and expand(mul(mu, mup)[1]) == 0
print("D =", factor(D))
# 1. N(x_q) = c^2
xq = (1, q); assert expand(N(xq) - c**2) == 0
# 2. sail: beta = x_{k+q}, mu1 = q beta + mu, eps = beta + (k+q) mu1
beta = (1, k + q); mu1 = (q, q*(k + q) + 1); eps = (expand(beta[0] + (k+q)*mu1[0]), expand(beta[1] + (k+q)*mu1[1]))
print("N(eps) =", factor(N(eps)))
# 3. eps mu'^2 = x_q
mp2 = mul(mup, mup); lhs = mul(eps, mp2); assert expand(lhs[0] - 1) == 0 and expand(lhs[1] - q) == 0
# 4. mu1 mu'^2 = mu - k(kq+2) ;  mu^2 = beta + k mu1
l4 = mul(mu1, mp2); assert expand(l4[0] + k*(k*q + 2)) == 0 and expand(l4[1] - 1) == 0
m2 = mul(mu, mu); assert expand(m2[0] - (beta[0] + k*mu1[0])) == 0 and expand(m2[1] - (beta[1] + k*mu1[1])) == 0
# 5. (mu - k)/(eps mu') integral: (mu - k) * mu / (-c) * eps^{-1}; check (mu - k) mu' ... mu - k = mu' * z with z in O:
#    z = (mu - k) mu / (-c) = -(mu^2 - k mu)/c
z = mul((-k, 1), mu)
zz = (expand(-z[0]/c), expand(-z[1]/c)); print("(mu-k)/mu' =", [factor(x) for x in zz])
# 6. phi identity: q (mu - k)^2 = 2 (a - k) x_q
l6 = mul((-k, 1), (-k, 1)); r6 = (2*(a - k)*1, 2*(a - k)*q)
assert expand(q*l6[0] - r6[0]) == 0 and expand(q*l6[1] - r6[1]) == 0
# 7. E1 values: y_t := (c^2 - t k(kq+2) + t mu)/mu'^2 = beta + (k+t) mu1   <=>  c^2 - tk(kq+2) + t mu = (beta + (k+t)mu1) mu'^2
yt = (expand(beta[0] + (k+t)*mu1[0]), expand(beta[1] + (k+t)*mu1[1])); l7 = mul(yt, mp2)
assert expand(l7[0] - (c**2 - t*k*(k*q + 2))) == 0 and expand(l7[1] - t) == 0
# 8. norms X_t, Y_t
Xt = N((1, t)); Yt = N(yt)
print("X_t =", factor(Xt)); print("Y_t =", factor(Yt))
# 9. D mod 4 for q = 4j+2, k = 2m
j, m = symbols('j m', integer=True)
Dk = expand(D.subs({q: 4*j + 2, k: 2*m}))
print("D(q=4j+2,k=2m) - 2 =", factor(Dk - 2), " (divisible by 4?)", Poly(Dk - 2, j, m).coeffs())
print("ALL IDENTITIES OK")
