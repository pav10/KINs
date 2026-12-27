"""CRT data for the s = 4 family with fixed (q, v): the norm polynomials in k
   X_t = N(x_t), Y_t = N(y_t) (t = v_i^2), P = k^2 + qk + 1, R = D/P; checks pairwise coprimality and nonzero
   discriminants, picks primes l_F (one per F in {X_t, Y_t}) with a simple root k_F, lifts to F(k_F) = l_F mod l_F^2,
   and prints the progression k = k0 mod M (k even) on which every member with D squarefree has 4r classes.
Usage: python3 crt4.py q "(v...)" [nmembers]"""
import sys
from sympy import symbols, Poly, resultant, discriminant, isprime, factorint, nextprime, expand
from sympy.ntheory.modular import crt
k = symbols('k')
q = int(sys.argv[1]); v = eval(sys.argv[2]); nm = int(sys.argv[3]) if len(sys.argv) > 3 else 5
assert sum(x*x for x in v) == q and q % 4 == 2
qq = q // 2
P = Poly(k**2 + q*k + 1, k); R = Poly(qq**2*k**2 + 2*qq*(qq**2 + 1)*k + qq**2 + 1, k)
a = k + q*(k**2 + k*q + 1)/2; c = k*q + 1
assert expand(P.as_expr()*R.as_expr() - (a**2 + c)) == 0
T = [x*x for x in v]
Fs = {}
for t in T:
    Fs['X%d' % t] = Poly(q*t*k**2 + (q*q*t - q*t*t + 2*t)*k + (q*t - t*t + 1), k)
    Fs['Y%d' % t] = Poly((q*q - q*t)*k**2 + (q*q*t - q*t*t + 2*q - 2*t)*k + (q*t - t*t + 1), k)
allp = dict(Fs); allp['P'] = P; allp['R'] = R
names = list(allp)
bad = 2*q
for i in range(len(names)):
    for j in range(i):
        r = resultant(allp[names[i]], allp[names[j]])
        assert r != 0, ("common factor", names[i], names[j]); bad *= abs(int(r))
for n, F in Fs.items():
    d = discriminant(F); assert d != 0; bad *= abs(int(d)) * abs(int(F.LC()))
print("pairwise resultants and discriminants nonzero")
mods, rems, used = [4], [2], set()     # k = 2 mod 4 is a choice; any even k works: use k = 0 or 2 mod 4 both fine
mods, rems = [2], [0]
l = 2
for n, F in Fs.items():
    while True:
        l = nextprime(l)
        if bad % l == 0 or l in used: continue
        roots = [x for x in range(l) if F.eval(x) % l == 0 and F.diff(k).eval(x) % l != 0]
        if roots: break
    x0 = roots[0]
    # lift: find x = x0 + l*y with F(x) = l mod l^2
    for y in range(l):
        x = x0 + l*y
        if F.eval(x) % (l*l) == l: break
    else: raise SystemExit("lift failed")
    used.add(l); mods.append(l*l); rems.append(x)
    print(n, "l =", l, "k =", x, "mod", l*l)
k0, M = crt(mods, rems)
print("progression: k = %d mod %d" % (k0, M))
out = []; kk = int(k0)
while len(out) < nm:
    if kk >= 2:
        import cypari2; pari = cypari2.Pari()
        pv, rv = int(P.eval(kk)), int(R.eval(kk))
        from math import gcd
        if gcd(pv, rv) == 1 and pari.issquarefree(pv) and pari.issquarefree(rv): out.append(kk)
    kk += int(M)
print("first members with D squarefree: k =", out)
