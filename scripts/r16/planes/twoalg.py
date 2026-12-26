import sys, json
exec(open('classdetail.py').read().split("\ndef main(")[0])
def ops_groups(fld, e, T, Mmu):
    D = fld['D']
    fr, Bf = frames_of(fld, e, T, Mmu)
    fr = [f for f in fr if fld['edges'][f[0]]['Q'] > 1]
    if not fr: return []
    f0 = fr[0]; Gi = inv2(f0[3]); xs = [f0[1], f0[2]]
    res = []
    for g in fr:
        Cm = [[Bf(w, v) for v in xs] for w in [g[1], g[2]]]
        Tm = mul2(Cm, Gi)
        Xk = [[QF(D, z, 0) for z in r] for r in g[4]]
        P = mul2(mul2(inv2(Tm), Xk), Tm)
        h = (P[0][0]+P[1][1])*QF(D, F(1, 2), 0)
        res.append((g[0], [[P[0][0]-h, P[0][1]], [P[1][0], P[1][1]-h]], g[4]))
    return res
for D in map(int, sys.argv[1:]):
    fld = field(D); reps, sig = edge_orbits(fld)
    done = False
    for ei in reps:
        e = fld['edges'][ei]
        for X, C, G0, T, Mmu, c in lattices(e):
            gs = analyse(fld, e, T, Mmu)
            if len(gs) < 2: continue
            res = ops_groups(fld, e, T, Mmu)
            groups = []
            for j, N, Xk in res:
                for gr in groups:
                    M = gr[0][1]
                    if all((N[a][b]*M[c_][d]-N[c_][d]*M[a][b]).is_zero() for a in range(2) for b in range(2) for c_ in range(2) for d in range(2)):
                        gr.append((j, N, Xk)); break
                else: groups.append([(j, N, Xk)])
            N1 = groups[0][0][1]; N2 = groups[1][0][1]
            ip = mul2(N1, N2); ip = ip[0][0]+ip[1][1]
            print(D, 'edge', ei, 'X', X, 'C', C, 'groups', [[(j, Xk) for j, _, Xk in gr] for gr in groups], 'tr(N1N2)=', ip)
            done = True; break
        if done: break
