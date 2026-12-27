# brute force: F_8 = F_2[x]/(x^3+x+1). symmetric bilinear forms B on F_8^2, vectors d, v1, v2, v3 with
# Tr(B(vi,vj)) = delta_ij, Tr(B(vi,d)) = 0, Tr(B(d,d)) = 0, d != 0; vi, vi+d pairwise distinct (Minkowski mod 2).
import itertools
MOD = 0b1011
def mul(x, y):
    r = 0
    while y:
        if y & 1: r ^= x
        y >>= 1; x <<= 1
        if x & 8: x ^= MOD
    return r
def tr(x):
    return (x ^ mul(x, x) ^ mul(mul(x, x), mul(x, x))) & 1  # trace in {0,1}
assert all(tr(x) in (0,1) for x in range(8))
assert tr(mul(1,1)) == 1 and sum(tr(x) for x in range(8)) == 4
V = [(x, y) for x in range(8) for y in range(8)]
cnt = 0; tri = 0; forms_with_path = 0
for b11, b12, b22 in itertools.product(range(8), repeat=3):
    if mul(b11,b22) ^ mul(b12,b12) == 0: continue
    def B(u, v): return mul(mul(u[0], v[0]), b11) ^ mul(mul(u[0], v[1]) ^ mul(u[1], v[0]), b12) ^ mul(mul(u[1], v[1]), b22)
    for d in V[1:]:
        if tr(B(d, d)): continue
        cand = [v for v in V if tr(B(v, v)) == 1 and tr(B(v, d)) == 0]
        for v1, v2, v3 in itertools.combinations(cand, 3):
            if tr(B(v1, v2)) or tr(B(v1, v3)) or tr(B(v2, v3)): continue
            six = {v1, v2, v3, tuple(a ^ b for a, b in zip(v1, d)), tuple(a ^ b for a, b in zip(v2, d)), tuple(a ^ b for a, b in zip(v3, d))}
            if len(six) < 6: continue
            tri += 1
            if tri < 5: print('triangle', (b11, b12, b22), d, v1, v2, v3)
print('triangles', tri)
