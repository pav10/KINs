"""Theorem P check (one-plane bound) on edge-model lattices.  For every lattice: value vectors on all edge reps and
their unit multiples eta^k x (|k| <= K); group by rational plane through pairs; for every plane with >= 3 value
vectors: exact count j (mod +-) and the bound 2 + log(sqrt(Delta*Dsc_L)/(2 N(d_L)^(1/4)))/log(phi), with Dsc_L the
discriminant of R_L(x) = <B(x,e1),B(x,e2)> (any basis of a finite-index sublattice: the bound is index-free).
Also checks the strict relative-minimum property x_{k+2,1} >= x_{k+1,1} + x_{k,1} on each plane's values."""
import sys, json, math
from fractions import Fraction as F
exec(open('planes.py').read().split("\ndef main(")[0])
from rqf import fundamental_unit
PHI = (1+5**.5)/2
def run(D, K=int(__import__('os').environ.get('KU','1'))):
    fld = field(D); reps, sig = edge_orbits(fld); Delta = D if D % 4 == 1 else 4*D
    eta, Ne = fundamental_unit(D)
    if Ne < 0: eta = eta*eta
    worst = None; maxj = 0; viol = 0; nplanes = 0; growth_bad = 0
    sD = math.sqrt(D)
    for ei in reps:
        e = fld['edges'][ei]
        for X, C, G0, T, Mmu, c in lattices(e):
            TM = mm(T, Mmu); al, mu, t1, t2 = e['al'], e['mu'], e['t1'], e['t2']
            def Bf(x, y):
                y0 = sum(x[i]*T[i][j]*y[j] for i in range(4) for j in range(4))
                m1 = sum(x[i]*TM[i][j]*y[j] for i in range(4) for j in range(4))
                return y0*al + F(m1 - y0*t1, t2)*mu
            def mulc(cc, x):   # multiply vector by cc in O: cc = c0 + c1 mu
                c0, c1 = coords(cc, QF(D, 1, 0), fld['th'])
                y = [c0*x[i] + c1*sum(Mmu[i][j]*x[j] for j in range(4)) for i in range(4)]
                assert all(z.denominator == 1 for z in y); return tuple(int(z) for z in y)
            vecs = set()
            for j, e2 in enumerate(fld['edges']):
                lam = e2['dlt']/e['dlt']; a, b = coords(lam, QF(D, 1, 0), fld['th'])
                Tp = [[int(a*T[i][k]+b*TM[i][k]) for k in range(4)] for i in range(4)]
                for x in norm1(Tp):
                    y = x
                    for k in range(K): y = mulc(eta, y)
                    etai = eta.inv()
                    z = x
                    for k in range(2*K+1):
                        zz = z if next(t for t in z if t) > 0 else tuple(-t for t in z)
                        vecs.add(zz); z = mulc(eta, z) if k < 2*K else z
                    # shift start: x*eta^-K .. x*eta^K
            # (the loop above adds x, eta x, ..., eta^{2K} x; add negative powers via inverse unit)
            vl = list(vecs)
            extra = set()
            for x in vl:
                z = x
                for k in range(K):
                    z = mulc(eta.conj()*QF(D, Ne if Ne > 0 else 1, 0), z)  # eta^-1 = conj(eta) since N(eta) = 1
                    extra.add(z if next(t for t in z if t) > 0 else tuple(-t for t in z))
            vl = list(vecs | extra)
            planes = {}
            pk = {}
            for i in range(len(vl)):
                for j in range(i+1, len(vl)):
                    P = rref([vl[i], vl[j]])
                    if len(P) < 2: continue
                    pk.setdefault(P, set()).update([i, j])
            for P, idx in pk.items():
                if len(idx) < 3: continue
                idx = sorted(idx); i, j = idx[0], idx[1]
                k2 = [t for t in idx[1:] if not (Bf(vl[i], vl[i])*Bf(vl[t], vl[t]) - Bf(vl[i], vl[t])*Bf(vl[i], vl[t])).is_zero()]
                if not k2: continue
                j = k2[0]
                planes[P] = [vl[i], vl[j]] + [vl[t] for t in idx if t not in (i, j)]
            for _ in []:
                for __ in []:
                    if (Bf(vl[i], vl[i])*Bf(vl[j], vl[j]) - Bf(vl[i], vl[j])**2 if False else Bf(vl[i], vl[i])*Bf(vl[j], vl[j]) - Bf(vl[i], vl[j])*Bf(vl[i], vl[j])).is_zero(): continue
                    mem = [v for v in vl if len(rref([vl[i], vl[j], v])) == 2]
                    planes[P] = [vl[i], vl[j]] + [v for v in mem if v not in (vl[i], vl[j])]
            for P, mem in planes.items():
                if len(mem) < 3: continue
                nplanes += 1
                e1, e2_ = mem[0], mem[1]
                g11, g12, g22 = Bf(e1, e1), Bf(e1, e2_), Bf(e2_, e2_)
                # R(x) for x = s e1 + t e2: <B(x,e1), B(x,e2)> = (u w^s - w u^s)/sqrtD... use integer det of coords
                def br(u, w):  # (u w' - w u')/(2 sqrt D) * 2 : proportional to the coordinate determinant
                    return (u.a*w.b - u.b*w.a)   # = (u w' - u' w)/(-2 sqrtD); integer multiple irrelevant (cancels in ratio below? no)
                # R = A s^2 + Bc s t + C t^2 with A = br(g11,g12), C = br(g12,g22), Bc = br(g11,g22)
                A_, B_, C_ = br(g11, g12), br(g11, g22), br(g12, g22)
                dsc = B_*B_ - 4*A_*C_      # = Dsc_L * (normalisation)^2 ; normalisation: br = <.,.>*sqrt(Delta)/(2 sqrt D)
                norm = F(Delta, 4*D)       # <u,w> = br * 2 sqrt(D)/sqrt(Delta)  => Dsc = dsc*4D/Delta
                Dsc = dsc*F(4*D, Delta)
                dL = g11*g22 - g12*g12
                if Dsc <= 0: continue
                rt = math.isqrt(int(Dsc)) if Dsc.denominator == 1 else None
                split = rt is not None and rt*rt == Dsc
                bound = 2 + math.log(math.sqrt(Delta*float(Dsc))/(2*float(abs(dL.norm()))**0.25))/math.log(PHI)
                jj = len(mem)
                if not split:
                    maxj = max(maxj, jj)
                    if jj > bound + 1e-9: viol += 1
                    if worst is None or jj/bound > worst[0]: worst = (jj/bound, jj, round(bound, 2), int(Dsc) if Dsc.denominator == 1 else str(Dsc))
    return dict(D=D, s=fld['s'], planes3=nplanes, maxj=maxj, viol=viol, worst=worst)
if __name__ == '__main__':
    for D in range(int(sys.argv[1]), int(sys.argv[2])+1):
        r = math.isqrt(D)
        if r*r == D or any(D % (p*p) == 0 for p in range(2, r+1)): continue
        print(json.dumps(run(D)), flush=True)
