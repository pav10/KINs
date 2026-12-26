"""Frame algebras: for each lattice of the edge model, the frames (T_E'-orthonormal K-independent pairs with distinct
values) and their operators phi' = T^-1 X' T in coordinates of a base frame; frames grouped by the K-algebra K[phi']
(equal iff traceless parts are K-proportional).  Prints per D: s, max m2, max #algebras among lattices, and the
max over lattices of (#frame edges in one algebra)."""
import sys, json
exec(open(__import__('os').path.join(__import__('os').path.dirname(__file__) or '.', 'planes.py')).read().split("\ndef main(")[0])
def frames_of(fld, e, T, Mmu):
    D = fld['D']; TM = mm(T, Mmu); al, mu, t1, t2 = e['al'], e['mu'], e['t1'], e['t2']
    def Bf(x, y):
        y0 = sum(x[i]*T[i][j]*y[j] for i in range(4) for j in range(4))
        m1 = sum(x[i]*TM[i][j]*y[j] for i in range(4) for j in range(4))
        return y0*al + F(m1 - y0*t1, t2)*mu
    fr = []
    for j, e2 in enumerate(fld['edges']):
        lam = e2['dlt']/e['dlt']
        a, b = coords(lam, QF(D, 1, 0), fld['th'])
        Tp = [[int(a*T[i][k]+b*TM[i][k]) for k in range(4)] for i in range(4)]
        sv = norm1(Tp)
        for p in range(len(sv)):
            for q in range(p+1, len(sv)):
                x, y = sv[p], sv[q]; bxy = Bf(x, y)
                if (e2['dlt']*bxy).trace() != 0: continue
                vx, vy = Bf(x, x), Bf(y, y)
                if vx == vy or (vx*vy-bxy*bxy).is_zero(): continue
                G = [[vx, bxy], [bxy, vy]]
                Xe = [[coords(G[i][k]-(e2['al'] if i == k else QF(D, 0, 0)), e2['al'], e2['mu'])[1] for k in range(2)] for i in range(2)]
                fr.append((j, x, y, G, Xe))
    return fr, Bf
def inv2(M):
    d = M[0][0]*M[1][1]-M[0][1]*M[1][0]
    return [[M[1][1]/d, -M[0][1]/d], [-M[1][0]/d, M[0][0]/d]]
def mul2(A, B): return [[A[i][0]*B[0][k]+A[i][1]*B[1][k] for k in range(2)] for i in range(2)]
def group(fr, Bf, D):
    if not fr: return []
    f = fr[0]; Gv = f[3]; Gi = inv2(Gv); xs = [f[1], f[2]]
    ops = []
    for g in fr:
        ws = [g[1], g[2]]
        Cm = [[Bf(w, v) for v in xs] for w in ws]
        Tm = mul2(Cm, Gi)
        Xk = [[QF(D, z, 0) for z in r] for r in g[4]]
        P = mul2(mul2(inv2(Tm), Xk), Tm)
        h = (P[0][0]+P[1][1])*QF(D, F(1, 2), 0)
        N = (P[0][0]-h, P[0][1], P[1][0])
        ops.append(N)
    groups = []
    for idx, N in enumerate(ops):
        for gr in groups:
            M = ops[gr[0]]
            # proportional?
            ok = (N[0]*M[1] - N[1]*M[0]).is_zero() and (N[0]*M[2] - N[2]*M[0]).is_zero() and (N[1]*M[2]-N[2]*M[1]).is_zero()
            if ok: gr.append(idx); break
        else: groups.append([idx])
    return [sorted(set(fr[i][0] for i in gr)) for gr in groups]
def main(Ds):
    for D in Ds:
        r = int(D**.5)
        if r*r == D or any(D % (p*p) == 0 for p in range(2, r+1)): continue
        fld = field(D); reps, sig = edge_orbits(fld)
        best = dict(m2=0, nalg=0, maxper=0); wit = None
        for ei in reps:
            e = fld['edges'][ei]
            for X, C, G0, T, Mmu, c in lattices(e):
                fr, Bf = frames_of(fld, e, T, Mmu); fr = [f for f in fr if fld["edges"][f[0]]["Q"] > 1]
                gs = group(fr, Bf, D)
                m2 = len(set(f[0] for f in fr))
                best['m2'] = max(best['m2'], m2)
                if len(gs) > best['nalg']: best['nalg'] = len(gs); wit = dict(edge=ei, X=X, C=C, groups=gs)
                best['maxper'] = max([best['maxper']]+[len(g) for g in gs])
        print(json.dumps(dict(D=D, s=fld['s'], **best, wit=wit)), flush=True)
if __name__ == '__main__':
    a = sys.argv[1:]
    main(range(int(a[1]), int(a[2])+1) if a[0] == 'range' else map(int, a))
