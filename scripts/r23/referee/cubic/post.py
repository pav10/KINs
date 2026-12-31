"""Referee post-analysis of allrep.py output: (1) are the reported values pairwise distinct mod U^2?
(2) box-method sanity control; (3) independent partial scan: all z with Tr Q(z) <= T, values reduced mod U^2, any
indecomposable value outside the reported list refutes completeness."""
import sys
TT = int(sys.argv[3]) if len(sys.argv) > 3 else 0
sys.argv = ['allrep.py', sys.argv[1], sys.argv[2]]
src = open('allrep.py').read()
exec(src.replace("print(", "(lambda *a,**k:None)("))
VAL = [M(pari(b)) for b in vals]
def is_unit_square(r):
    lr = pari.lift(r)
    if pari.denominator(pari.nfalgtobasis(nf, lr)) != 1: return False
    if abs(pari.norm(r)) != 1: return False
    return len(pari(f'nfroots(NFH, x^2-Mod({lr},h))')) > 0
dup = [(i, j) for i in range(len(VAL)) for j in range(i+1, len(VAL)) if is_unit_square(VAL[i]/VAL[j])]
print('values', len(VAL), ' pairs equal mod U^2:', dup)
# U^2 check also against plain unit (not square) equivalence, for information
du = [(i, j) for i in range(len(VAL)) for j in range(i+1, len(VAL))
      if pari.denominator(pari.nfalgtobasis(nf, pari.lift(VAL[i]/VAL[j]))) == 1 and abs(pari.norm(VAL[i]/VAL[j])) == 1]
print('pairs equal mod U (not nec. squares):', du)
# per value: on-orbit? class
oncl = set(); offcl = set()
for b, s in vals.items():
    c = sqcl(M(pari(b)))
    (oncl if 1 in s else offcl).add(c)
print('classes met on Ord^x e1:', len(oncl), ' classes met only off:', len(offcl - oncl), ' total', len(oncl | offcl))
# sanity: box/FP indecomposability test must reject a decomposable element
print('control: indec_check(2*gam) =', indec_check(2*gam), ' indec_check(gam+gam*fu2[0]) =', indec_check(gam + gam*fu2[0]))
if TT:
    # independent scan: all integer c in Z^6 with Tr(B(c,c)) <= T (integral trace form T), via qfminim
    qm = pari.qfminim(pari.matrix(6, 6, [int(tr(B(p[0], p[1], q[0], q[1]))) for p in Bas for q in Bas]), TT, flag=2)
    print('scan: vectors with trace <=', TT, ':', qm[0])
    new = {}; nind = 0
    seen = set()
    for col in range(len(qm[2])):
        c = [int(qm[2][col][i]) for i in range(6)]
        x = sum(c[i]*zb[i] for i in range(3)); y = sum(c[3+i]*zb[i] for i in range(3))
        q = B(x, y, x, y)
        key = str(pari.lift(q))
        if key in seen: continue
        seen.add(key)
        if not indec_check(q): continue
        nind += 1
        if not any(is_unit_square(q/w) for w in VAL):
            new[key] = abs(int(pari.norm(x*x+x*y-y*y)))
    print('scan: distinct indecomposable values', nind, ' NOT in reported list mod U^2:', new)
