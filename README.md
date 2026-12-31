# indec-binary-pack

Representation of (square classes of) indecomposable integers by binary quadratic lattices over
real quadratic fields — research hand-over pack (Yatsyna + Claude).

Start: `CLAUDE.md`, then `docs/01_problem.md` … `docs/08_history.md`.

```bash
python3 -m pytest -q -m "not slow"      # seconds
python3 -m pytest -q -m slow            # ~4 min (D=31, Gram sizes)
python3 scripts/experiments.py frame57  # Δ=57 certificate
python3 scripts/scan_exact.py 43 43 600 /tmp/o.jsonl   # S(Q(√43),2) ≥ 8, exact
```
Requirements: Python ≥ 3.9, numpy not required, pytest for tests. No Sage/PARI needed
(`legacy/real_quadratic_gram.py` is the corrected Sage original, reference only).

Headline status: **S(K,2) is unbounded** (R13, docs/21_R13.md); **limsup S/s ≥ 1** proved and S(K,2) = 2s certified at 16 periods up to s = 58, S = 116 (R14, docs/22_R14.md); **limsup S/s = 2** proved: S(K,2) = 2s for infinitely many K of every even period, and limsup S(K,r)/s = r for even rank r (R15, docs/23_R15.md); S(K,3) ≤ 2s + 20 when q < L, a Pell obstruction for odd periods, and N₂(K) ≥ 23 for a totally real cubic field (R16, docs/24_R16.md); N₂ unbounded over totally real cubic fields (modulo Hooley 1967) with N₂(K) ≥ 81 certified, and S(K,r) = rs for infinitely many period-2 fields (R17, docs/25_R17.md); N₂ ≫ log d_K for infinitely many cubic fields (effective, unconditional) and N₂ ≪ √d_K log² d_K for all, S(K,r) = rs for infinitely many period-4 fields, Conjecture G for odd periods, and s□ ≤ D^{1/4+o(1)} on the genus of ⟨1, ε⟩ (R18, docs/26_R18.md); N₂ unbounded over totally real quartic fields (≫ log d_K effectively, N₂ ≥ 197 certified), N_r ≤ C(n,r)·R_K in every degree, and the genus bound extended to every Clifford order (R19, docs/27_R19.md); a certified quintic N₂ ≥ 13, N₂ ≤ 7 on simplest cubics, S(K,3) ≤ 2s + 1 on all scanned s = 6 shapes, and s□ ≪ D^{1/3+ε} under GRH (R20, docs/28_R20.md); a certified quintic N₂ ≥ 67 with a proved family (unboundedness conditional on (H5)) and S(K,2) ≪ D^{3/8+o(1)} unconditionally (R21, docs/29_R21.md); S(K,2) ≪ D^{3/8+o(1)} for every real quadratic field, a sharper degree-5 reduction (H5*), and O(log d) bounds for every run (R22, docs/30_R22.md); θ < 3/8 unless the regulator is ≍ √D, S(K,3) ≤ 2s + 1 on six further s = 6 shapes, and off-orbit run-lattice values (R23, docs/31_R23.md); S(K,2) ≤ 2s (+2 for odd s) proved and attained at s ≤ 4 (R8, R11, R12); R1 done: S(K,2) computed exactly
(provably complete search, docs/09_R1_complete.md) for all D ≤ 100 — max 8 (D = 43, 67, 86) —
and long-period fields. R2 (docs/10_R2.md) gives the mechanism behind large s□: for
D ≡ 3 mod 4 the represented indecomposables are norms of ideals in one class of Cl(K(√−2)), so the
best lattice comes from a class-group computation. R3 (docs/11_R3.md) makes this elementary for p prime:
max_c n(c) = max over form classes f of discriminant −8p of #{indecomposable square classes whose norm f
represents} — pure Python, no class group of E. Certified S(K,2) ≥ 64 (p = 814531, complete scan to 10^6)
and **S(K,2) ≥ 76** (p = 7956859), all binary forms of det ε. The mean of max_c n(c) grows like 2.8·ln p.
Growth along a family is NOT proved: it needs class-number-one-type input (long principal Zagier cycles,
ι/√p → ∞) and a twisted-divisor mean value (docs/11_R3.md §5). "≤ 2 classes per edge" refuted (D = 82).
R4 (docs/12_R4.md):
- the imported Thm 22 table was re-run; D = 22 corrected to 4;
- the Ramsey reduction and "no minimum angle" are proved;
- the imported regulator ceiling is replaced by the proved s□ ≤ 12s ≤ 24 + 24.94·Reg (R7: 4s ≤ 8 + 8.32·Reg).

R5 (docs/13_R5.md):
- the genus of ⟨1, ε⟩ has exactly h(−8D)/2 proper classes, the ideal lattices over ker(Cl E → Cl⁺K);
- Σ_gen s□ is explicit;
- the maximum exceeds the genus average by 1–4×.

R6 (docs/14_R6.md):
- sup_K T(K) = ∞ is proved, so the count mod unit squares is not uniform in any rank;
- T(K) ≤ 3s (R7: 2s);
- an exact witness test for indecomposability.

R13 (docs/21_R13.md), follow-ups with independent referees:
- **S(K,2) is unbounded**: a flanked constant run of length r in the continued fraction gives one free classical lattice representing r + 3 indecomposables; S ≥ ⌈(r+1)/2⌉ for infinitely many fields with s = 2r + 4;
- records: S ≥ s at s = 16, …, 88; S = 2s for infinitely many s = 4 fields;
- two-value edges are unbounded (m_2 = s on D = (2^m+1)(2^m+9)); "few frame points" refuted.

R12 (docs/20_R12.md), multi-agent round on the R11 directions:
- S = 2s + 2 = 8 at s = 3 (D = 24701, …); exact S for all 756 period-4 fields with D ≤ 30000;
- Thomas fields: 10 ≤ sup N_2 ≤ 12;
- sporadic scheme settled (S = κ□ = 4 iff B square or A = 1, n ≥ 4);
- non-classical: S_nc ≤ 3s + 17 (s odd); period 2 exact; 3s attained at s = 2.

R11 (docs/19_R11.md), multi-agent round on the R10 directions:
- several edges: conjugate-edge duality and vertex sharing; S = 2s is attained at s = 4 (D = 1393, 1705, …);
- Thomas fields: N_2 ≤ 8 is false (N_2 ≥ 10 at a = 34, 43); proved N_2 ≤ 32;
- the S = κ□ = 4 scheme is proved for general n (B = (q²−1)/A a square, or A = 1 and n ≥ 4); D = 33 explained;
- non-classical: S_nc ≤ 3s + 27 / 3s + 48; exact s = 1 theory (S_nc = 12 at D = 362); S_nc = 24 exactly on D = 100t² + 2.

R10 (docs/18_R10.md), multi-agent round on the R9 directions:
- s = 2: exact model; S decided by the primes ≡ 1 mod 4 dividing the partial quotient u; S = 3 occurs (D = 791);
- Thomas fields b = 2a+3: the sail is two triangles for every a, so N_2 ≤ 134 while the min trace t → ∞; class-group model over K(√−ρ) gives N_2 ≤ 8 for a ≤ 150 (GRH);
- infinitely many fields with S(K,2) = κ□ = 4 (explicit family D_q, s = 10);
- non-classical per-edge maxima 12, 12, 6, 3 (Q_E = 1, 2, 3, ≥ 4), all attained (12 at D = 187).

R9 (docs/17_R9.md), multi-agent round on the R8 directions:
- s = 1: S(K,2) ≤ 2 + [h > 1] + [2 | h] via a quaternion model of edge-saturating lattices, with equality for all 201 fields D ≤ 89405 except 6;
- cubic fields: N_2 ≤ 252·#facets (independent of t(K)); Thomas fields have N_2 ∈ {4, 6, 8} while t grows;
- S = κ□ classified for D ≤ 5000; sporadic fields 33, 2145, 62985, 418285, 1038345;
- non-classical: sharp per-edge bound, S_nc ≤ 3s + O(1); hypothesis (P) weakened, and polynomial families provably cannot give it.

R8 (docs/16_R8.md), multi-agent round:
- S(K,2) ≤ 2s (s even), ≤ 2s + 2 (s odd), by a p-rank lemma; sharp at s ≤ 2;
- t₃ = ∞ proved unconditionally (Thomas's family with b = 2a + 3 is monogenic when Q, R are squarefree);
- S(K,2) unbounded under hypothesis (P) (small primes principal in infinitely many Q(√p)); four constructive routes are capped;
- prior art and attribution fixes (C34).

R7 (docs/15_R7.md):
- sharp per-face lemma for classical lattices: ≤ rd values per functional, equality iff (M, Tr δB) ≅ Z^{rd};
  hence S(K,2) ≤ 4s (3s if N(ε) = +1), attained at D = 82;
- degree d: per-functional counts are uniform in M (packing); the field enters through t(K) = max min trace;
- cubic fields: "t₃ ≤ 3" is false (t = 4 at disc 3137, t = 5 at disc 14229; complete scan to 20000), and
  t(K) ≥ a in Thomas's family x(x−a)(x−b)−1 when Z[ρ] = O_K (proved; certified a ≤ 100, so t₃ ≥ 100);
- Kitaoka: classical universal rank-r ⇒ every edge partial quotient ≤ 2r − 1; indecomposables alone cannot
  decide Kitaoka in degree 2 (D = n² − 1).

```bash
python3 scripts/complete_S.py out.jsonl 43 67          # exact S(K,2), S_free(K,2)
python3 scripts/r2_classes.py 5419                      # class distribution over Cl(K(sqrt-2)) (needs cypari2)
python3 scripts/certify_ideal.py 98179                  # build + certify the best ideal lattice
python3 scripts/r3_tools.py scan out.jsonl 3 100000 0/1  # nu* = max_c n(c) for primes p = 3 mod 4 (pure Python)
python3 scripts/certify_form.py 7956859                 # PARI-free certificate S >= 76 (~20 s)
python3 scripts/r3_analysis.py                          # tables of docs/11_R3.md
SAILS_PATH=../sails python3 scripts/check_sails.py 2 3000   # needs cypari2 + pav10/sails
```
