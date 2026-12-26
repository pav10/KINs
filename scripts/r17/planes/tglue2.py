import sys, random
sys.path.insert(0, '.')
exec(open('tglue.py').read().split('random.seed')[0])
random.seed(int(sys.argv[1])); cnt = 0; stats = {}
for trial in range(int(sys.argv[2])):
    D = random.choice([d for d in range(2, 120) if isqrt(d)**2 != d and all(d % (p*p) for p in range(2, 12))])
    N = random.choice([2, 3, 4, 5])
    def rtp(B):
        while True:
            x = QF(D, random.randint(1, B), random.randint(-3, 3))
            if x.is_tot_pos(): return x
    l1, l2 = rtp(12), rtp(12); a, b = random.randint(1, N-1), random.randint(1, N-1)
    s = l1*a*a + l2*b*b
    if not (s.a % N == 0 and s.b % N == 0): continue
    out = []; L = run(D, l1*N, l2*N, N, a, b, out)
    if L is None: continue
    cnt += 1
    # values in the plane Q f+ + Q f-: vectors with both coordinates in Q (no unit shift)
    inpl = [v for v in L.V if all((c*v[0]).b == 0 or True for c in [1])]
    for r in out:
        if r[0] == 'DD0': continue
        stats[r[7]] = stats.get(r[7], 0) + 1
        if not r[-1] or r[7] >= 4: print(r, flush=True)
print('lattices', cnt, 'split planes by #values', stats)
