import sys, json, cypari2
from fast import class_ids, triple_search
from itertools import combinations
pari = cypari2.Pari()
def analyze(m, maxsol=20):
    D = m*m+4 if m % 2 else (m*m+4)//4
    bnf = pari.bnfinit(pari('x^2-%d*x-1' % m), 1)   # eps = x, O = Z[x]
    ids = class_ids(m)
    sols = triple_search(m, ids, allsol=True)
    out = []
    for s in sols[:maxsol]:
        t = s['t']; a, b, c = s['abc']
        X = [[t[0], a, b], [a, t[1], c], [b, c, t[2]]]
        H = [[pari('%d + %d*x' % (1 if i == j else 0, X[i][j])) for j in range(3)] for i in range(3)]
        gens = []
        for (r1, r2) in combinations(range(3), 2):
            for (c1, c2) in combinations(range(3), 2):
                mn = H[r1][c1]*H[r2][c2] - H[r1][c2]*H[r2][c1]
                gens.append(pari.Mod(mn, pari('x^2-%d*x-1' % m)).lift())
        I = pari.idealhnf(bnf, gens[0])
        for g in gens[1:]:
            I = pari.idealadd(bnf, I, g)
        N = pari.idealnorm(bnf, I)
        cl = pari.bnfisprincipal(bnf, I, 0)
        out.append(dict(t=t, r=s['r'], N=int(N), cls=str(cl)))
    return D, bnf.bnf_get_cyc(), out
for m in map(int, sys.argv[1:]):
    D, cyc, out = analyze(m)
    print(m, D, cyc, len(out))
    for o in out: print('   ', o)
