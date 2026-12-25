"""Per lattice of the edge model: frames on NON-unit edges grouped by frame algebra K[phi].  For each group:
split (disc of X a rational square) or not; number of strict Q-planes up to O^x-scaling; edges; square classes of the
frame values.  Prints per D the worst cases:  max #groups,  max #(strict planes mod units) in a non-split group,
max #classes from a split group (claim: <= 2)."""
import sys, json
from math import isqrt
exec(open(__import__('os').path.join(__import__('os').path.dirname(__file__) or '.', 'algebras.py')).read().split("\ndef main(")[0])
from rqf import same_square_class
def unitlike(c, D):
    from math import gcd
    if D % 4 == 1: x, y = c.a - c.b, 2*c.b
    else: x, y = c.a, c.b
    den = x.denominator*y.denominator//gcd(x.denominator, y.denominator)
    X, Y = int(x*den), int(y*den); g = gcd(X, Y); X //= g; Y //= g
    c0 = QF(D, X + F(Y, 2), F(Y, 2)) if D % 4 == 1 else QF(D, X, Y)
    return abs(c0.norm()) == 1
def nclasses(vals):
    reps = []
    for v in vals:
        if not any(same_square_class(v, r) for r in reps): reps.append(v)
    return len(reps)
def analyse(fld, e, T, Mmu):
    D = fld['D']
    fr, Bf = frames_of(fld, e, T, Mmu)
    fr = [f for f in fr if fld['edges'][f[0]]['Q'] > 1]
    if not fr: return []
    # group indices by algebra
    f0 = fr[0]; Gi = inv2(f0[3]); xs = [f0[1], f0[2]]
    ops = []; Ts = []
    for g in fr:
        Cm = [[Bf(w, v) for v in xs] for w in [g[1], g[2]]]
        Tm = mul2(Cm, Gi); Ts.append(Tm)
        Xk = [[QF(D, z, 0) for z in r] for r in g[4]]
        P = mul2(mul2(inv2(Tm), Xk), Tm)
        h = (P[0][0]+P[1][1])*QF(D, F(1, 2), 0)
        ops.append((P[0][0]-h, P[0][1], P[1][0]))
    groups = []
    for i, N in enumerate(ops):
        for gr in groups:
            M = ops[gr[0]]
            if (N[0]*M[1]-N[1]*M[0]).is_zero() and (N[0]*M[2]-N[2]*M[0]).is_zero() and (N[1]*M[2]-N[2]*M[1]).is_zero():
                gr.append(i); break
        else: groups.append([i])
    out = []
    for gr in groups:
        X = fr[gr[0]][4]; A = X[0][0]+X[1][1]; B = X[0][0]*X[1][1]-X[0][1]**2; dsc = int(A*A-4*B)
        split = isqrt(dsc)**2 == dsc
        # strict planes mod units: T_i T_j^-1 in (unit)*GL2(Q)
        planes = []
        for i in gr:
            for p in planes:
                R = mul2(Ts[i], inv2(Ts[p]))
                ent = [R[0][0], R[0][1], R[1][0], R[1][1]]
                ref = next(z for z in ent if not z.is_zero())
                if all((z/ref).b == 0 for z in ent) and unitlike(ref, D): break
            else: planes.append(i)
        vals = []
        for i in gr: vals += [fr[i][3][0][0], fr[i][3][1][1]]
        diag = all(fr[i][4][0][1] == 0 for i in gr)
        out.append(dict(diag=diag, split=split, disc=dsc, edges=sorted(set(fr[i][0] for i in gr)), planes=len(planes), ncl=nclasses(vals)))
    return out
def main(Ds):
    for D in Ds:
        r = isqrt(D)
        if r*r == D or any(D % (p*p) == 0 for p in range(2, r+1)): continue
        fld = field(D); reps, sig = edge_orbits(fld)
        W = dict(ngroups=0, ns_planes=0, ns_edges=0, sp_ncl=0, sp_edges=0, ns_ncl=0); wit = {}
        for ei in reps:
            e = fld['edges'][ei]
            for X, C, G0, T, Mmu, c in lattices(e):
                gs = analyse(fld, e, T, Mmu)
                if len(gs) > W['ngroups']: W['ngroups'] = len(gs); wit['ngroups'] = dict(X=X, C=C, edge=ei, gs=gs)
                for g in gs:
                    if g['split'] and not g['diag']:
                        W['spnd_planes'] = max(W.get('spnd_planes', 0), g['planes']); W['spnd_ncl'] = max(W.get('spnd_ncl', 0), g['ncl']); W['spnd_edges'] = max(W.get('spnd_edges', 0), len(g['edges']))
                    if g['split'] and g['diag']:
                        W['sp_ncl'] = max(W['sp_ncl'], g['ncl']); W['sp_edges'] = max(W['sp_edges'], len(g['edges']))
                    else:
                        if g['planes'] > W['ns_planes']: W['ns_planes'] = g['planes']; wit['ns'] = dict(X=X, C=C, edge=ei, g=g)
                        W['ns_edges'] = max(W['ns_edges'], len(g['edges'])); W['ns_ncl'] = max(W['ns_ncl'], g['ncl'])
        print(json.dumps(dict(D=D, s=fld['s'], **W, wit=wit)), flush=True)
if __name__ == '__main__':
    a = sys.argv[1:]
    main(range(int(a[1]), int(a[2])+1) if a[0] == 'range' else map(int, a))
