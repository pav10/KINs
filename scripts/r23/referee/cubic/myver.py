"""Referee: independent check of RL witnesses (m=5, c1=1). Own construction of G from 25d §0, exact total-positivity
via characteristic-polynomial sign alternation, exhaustive BOX enumeration (not ellipsoid) of b with 0 << b << beta."""
import cypari2, itertools, math
p = cypari2.Pari(); p.allocatemem(4*10**8); p.set_real_precision(200)
def fib(k):
    a, b = 0, 1
    for _ in range(k): a, b = b, a+b
    return a
m, c1 = 5, 1
v, u = fib(m), fib(m-1); n1 = c1*v-u; n = v*n1
print('v,u,n1,n', v, u, n1, n)
# 25d: f(x) = n x^3 - 2n x^2 + c1 x + (n + c0), c0 = 1 - c1; psi root of f; g = -1/(psi-1)
c0 = 1-c1
f = p(f'{n}*t^3-{2*n}*t^2+{c1}*t+{n+c0}')
h = p(f'y^3+({n-c1})*y^2+{n}*y-{n}')
print('h =', h, ' disc h', p.poldisc(h), ' nfdisc', p.nfdisc(h))
nf = p.nfinit(h)
Y = p.Mod(p('y'), h)
psi = 1 - 1/Y
# check psi is a root of f
print('f(psi) == 0:', p.subst(f, 't', psi) == 0)
zeta = u + v*psi; gam = 1/(zeta*(psi-1))
def charpoly(x): return p.charpoly(x)
def tp(x):
    # exact: char poly real-rooted (totally real field); all roots > 0 iff coefficients strictly alternate
    c = [p.polcoef(charpoly(x), i) for i in range(4)]  # c0..c3, c3=1
    return all(c[i] != 0 for i in range(4)) and all((c[i] > 0) == ((3-i) % 2 == 0) for i in range(4))
assert tp(gam)
ZB = [p.Mod(p.lift(p.Mod(1, h)), h), Y+3, Y*Y+7*Y+1]  # sails basis
nb = p.nfbasis(h); print('nfbasis', nb)
G = [[gam, gam*psi], [gam*psi, gam*(1+psi)]]
for e in (gam, gam*psi, gam*(1+psi)):
    assert p.denominator(p.nfalgtobasis(nf, p.lift(e))) == 1
print('G entries integral; gam =', p.lift(gam), ' gam*psi =', p.lift(gam*psi))
# psi_i in (lam', lam)
R = p.polroots(h, precision=2000)
lam = (1+math.sqrt(5))/2
ps = [float(p.subst(p.lift(psi), 'y', r).real()) for r in R]; print('psi embeddings', ps, all(-1/lam < t < lam for t in ps))
def Q(x, y): return gam*(x*x + 2*psi*x*y + (1+psi)*y*y)
def emb(x): return [p.subst(p.lift(x), 'y', r).real() for r in R]
Bint = [p.Mod(p.lift(p.Mod(b, h)), h) for b in [p.subst(e, 'x', p('y')) for e in nb]]
Mb = [[emb(b)[i] for b in Bint] for i in range(3)]  # rows: embeddings
Minv = p.matsolve(p.matrix(3, 3, [Mb[i][j] for i in range(3) for j in range(3)]), p.matid(3))
def indec_box(bt):
    """exhaust all integer coordinate vectors c (in nfbasis) with sigma(b) in [0,beta]^3 bounding box"""
    be = emb(bt)
    # reduce: use LLL basis for weighted form to shrink box
    Tw = p.matrix(3, 3, [sum(Mb[k][i]*Mb[k][j]/be[k]**2 for k in range(3)) for i in range(3) for j in range(3)])
    U = p.qflllgram(Tw)
    Bred = [sum(int(U[i, j])*Bint[i] for i in range(3)) for j in range(3)]
    Mr = p.matrix(3, 3, [emb(b)[i] for i in range(3) for b in Bred])
    Mri = p.matsolve(Mr, p.matid(3))
    lo, hi = [], []
    for j in range(3):
        s_lo = sum(min(0, Mri[j, k]*be[k]) for k in range(3)); s_hi = sum(max(0, Mri[j, k]*be[k]) for k in range(3))
        lo.append(int(p.floor(s_lo)) - 1); hi.append(int(p.ceil(s_hi)) + 1)
    cnt = 0; found = []
    rng = [range(lo[j], hi[j]+1) for j in range(3)]
    for c in itertools.product(*rng):
        cnt += 1
        b = sum(c[j]*Bred[j] for j in range(3))
        if b == 0 or b == bt: continue
        e = emb(b)
        if all(e[i] > -1e-30 for i in range(3)) and all(be[i]-e[i] > -1e-30 for i in range(3)):
            if tp(b) and tp(bt-b): found.append(b)
    return cnt, found
W = [((0, 0, 0), (-1, 1, 0)), ((-30, 13, -2), (12, -3, 1)), ((-179, 66, -13), (48, -23, 3))]
for xc, yc in W:
    x = sum(c*z for c, z in zip(xc, ZB)); y = sum(c*z for c, z in zip(yc, ZB))
    q = Q(x, y)
    nu = x*x + x*y - y*y
    NE = p.norm(nu)
    # also N_{E/K}: E = K(lam); z = x + y lam; N_{E/K}(z) = x^2 + xy - y^2 (lam^2 = lam + 1, lam lam' = -1, lam+lam' = 1)
    content = p.idealadd(nf, p.lift(x), p.lift(y)); Nc = p.idealnorm(nf, content)
    cnt, fd = indec_box(q)
    print('x =', p.lift(x), ' y =', p.lift(y))
    print('   Q =', p.lift(q), ' N(Q) =', p.norm(q), ' tp', tp(q), ' |N_E/Q z| =', abs(NE), ' N(content) =', Nc,
          ' box points', cnt, ' decompositions found', len(fd), ' => INDECOMPOSABLE' if not fd else '')
