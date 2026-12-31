# 07 — Data (all reproducible; commands in parentheses)

## A. Ground truth for validation (tests/)
- κ□ (square classes of indecomposables, seeding α, αη): D=2:2, 3:2, 5:1, 6:4, 7:4, 10:5, 11:6,
  13:3, 14:4, 15:2, 17:3, 19:10, 21:2, 22:8, 23:4, 26:9, 29:5, 30:4, 31:12, 43:22, 58:17, 67:34.
- Max rank-2 abstract Gram on class reps (`gram.largest_gram`): D=19:4, 22:4, 31:4, 58:6
  (D = 43: 8 on balanced reps).
- Blomer–Kala ι formula: verified all squarefree D < 300.
- Field table D ≤ 100 (s, ι, κ□, N(ε), Reg): data/fields_D100.txt
  (`scripts/experiments.py fields --Dmax 100`).

## B. Certified extremal lattices (exact, `lattice.exact_sq_classes`)
| K | lattice | s□ | per-edge values | edges touched | lin-irred classes |
|---|---|---|---|---|---|
| Q(√43), s=10 | L in Gp=[[7+√43,−2],[−2,7−√43]] (balanced winner), N(𝔳L)=1 | **8** | 1,1,2,1,1,1,1,2,1,1 | 10/10 | 2 (cap 3000) |
| Q(√19), s=6 | orbit-rep winner, det Gp = 170+39√19 = η | 6 | 1,2,1,1,2,1 | 6/6 | 2 |
| Q(√31), s=8 | balanced winner, Gp = diag(6+√31, 17−3√31) ambient | 6 | 1,2,1,0,1,2,1,0 | 6/8 | 1 ([6+√31]) |
| Q(√57), s=6 | frame α1=10+3ω, α2=23+7ω, b=−(13+4ω), δ=151+20√57=η (imported, re-verified) | 6 | 2,2,2,2,2,2 | 6/6 | 0 |
Q(√43) classes: norm 6: 7−√43, 1541−235√43, 47207−7199√43, 10731517−1636541√43;
norm 17: 105−16√43, 282−43√43, 730938−111467√43, 1963743−299468√43.
Q(√31) value traces: 12, 34, 56, 490, 902, 1314. Q(√57) classes: 8±√57, 68±9√57, (23−3√57)/2,
(53−7√57)/2 (each class met on two edges).

## E. COMPLETE values S(K,2), S_free(K,2), all squarefree D ≤ 100 (R1) — supersedes C
See 09_R1_complete.md §4 (table) and §6 (long-period fields); data/complete_S.jsonl,
data/complete_S_long.jsonl; per-edge maxima over all maximal lattices data/edge_stats.jsonl.
Command: `python3 scripts/complete_S.py out.jsonl --range 2 100`.

## C. Exact scan, lower bounds for S(K,2), D ≤ 66 (`scripts/scan_exact.py 2 66 25 out.jsonl`)
**Caveat (C17): rows with D ≡ 1 (mod 4) were computed on Z[√D]-sublattices (bug in
realized_module, now fixed); they are valid lower bounds but not the values of the O-lattices.
Superseded by E.**
Lattice = winner of `find_winner` on balanced class reps / on orbit reps (25 s limit each), s□
evaluated exactly. LOWER BOUNDS ONLY (fixed reps; e.g. D=57 gives 4 here but 6 by the frame in B).
Raw data with Gram matrices and per-edge counts: data/scan_exact.jsonl.

| D | s | ι | κ□ | N(ε) | s□ (balanced) | s□ (orbit) | edges touched |
|---|---|---|---|---|---|---|---|
| 2 | 1 | 2 | 2 | -1 | 2 | 2 | 1 |
| 3 | 2 | 1 | 2 | +1 | 2 | 1 | - |
| 5 | 1 | 1 | 1 | -1 | 1 | 1 | - |
| 6 | 2 | 2 | 4 | +1 | 2 | 2 | 2 |
| 7 | 4 | 2 | 4 | +1 | 2 | 2 | 3 |
| 10 | 1 | 6 | 5 | -1 | 2 | 2 | 1 |
| 11 | 2 | 3 | 6 | +1 | 2 | 2 | 2 |
| 13 | 1 | 3 | 3 | -1 | 1 | 1 | 1 |
| 14 | 4 | 2 | 4 | +1 | 2 | 2 | 3 |
| 15 | 2 | 1 | 2 | +1 | 2 | 1 | - |
| 17 | 3 | 5 | 3 | -1 | 2 | 2 | 3 |
| 19 | 6 | 7 | 10 | +1 | 4 | 6 | 6 |
| 21 | 2 | 1 | 2 | +1 | 1 | 1 | - |
| 22 | 6 | 6 | 8 | +1 | 4 | 2 | 4 |
| 23 | 4 | 2 | 4 | +1 | 2 | 2 | 3 |
| 26 | 1 | 10 | 9 | -1 | 2 | 2 | 1 |
| 29 | 1 | 5 | 5 | -1 | 1 | 1 | 1 |
| 30 | 2 | 2 | 4 | +1 | 2 | 2 | 2 |
| 31 | 8 | 8 | 12 | +1 | 6 | 2 | 5 |
| 33 | 4 | 4 | 4 | +1 | 2 | 2 | 4 |
| 34 | 4 | 2 | 4 | +1 | 2 | 2 | 3 |
| 35 | 2 | 1 | 2 | +1 | 2 | 1 | - |
| 37 | 3 | 7 | 5 | -1 | 2 | 2 | 3 |
| 38 | 2 | 6 | 12 | +1 | 4 | 2 | 2 |
| 39 | 2 | 4 | 8 | +1 | 2 | 2 | 2 |
| 41 | 5 | 11 | 7 | -1 | 4 | 2 | 5 |
| 42 | 2 | 2 | 4 | +1 | 2 | 2 | 2 |
| 43 | 10 | 13 | 22 | +1 | timeout | 8 | 10 |
| 46 | 12 | 8 | 12 | +1 | 4 | 2 | 5 |
| 47 | 4 | 2 | 4 | +1 | 2 | 2 | 3 |
| 51 | 2 | 7 | 12 | +1 | 4 | 2 | 2 |
| 53 | 1 | 7 | 7 | -1 | 1 | 1 | 1 |
| 55 | 4 | 4 | 6 | +1 | 2 | 2 | 2 |
| 57 | 6 | 7 | 10 | +1 | 4 | 4 | 3 |
| 58 | 7 | 20 | 17 | -1 | timeout | timeout |  |
| 59 | 6 | 9 | 14 | +1 | 4 | 2 | 4 |
| 61 | 3 | 11 | 9 | -1 | 4 | 1 | 3 |
| 62 | 4 | 2 | 4 | +1 | 2 | 2 | 3 |
| 65 | 3 | 9 | 6 | -1 | 2 | 2 | 3 |
| 66 | 2 | 8 | 14 | +1 | 4 | 2 | 2 |

## D. Earlier experiments (superseded but recorded)
- Orbit plateau (winner on orbit reps, capped FP; `experiments.py analyze --reps orbit`):
  orbits represented 2,3,4,4,4 at s = 2,4,6,8,12 (D = 66,33,19,31,46). Classes are the right count:
  e.g. D=19 orbit winner = 6 classes; D=31 orbit winner = 2 classes.
- Period-2 fans (`experiments.py fan 66 146`): best lattice 2 classes for ι = 8, 12.
- Odd convergents jointly rank-2 compatible (`experiments.py convergents 19 31 43 46`):
  2/3, 2/4, 3/5, 2/6.
- Imported (other analysis, Thm 22, unit-determinant frames; RE-RUN in R4: data/r4_unit_frames.jsonl, D = 22 is 4 — C26): complete S: D=26:2, 33:4,
  19:6; others: 57:6, 41:4, 61:4, 31:≥4; 22,34,38,39,47,55,62,65,74,79,83: 2–3;
  35,51,53,66,69,70,77,78,82,85,87: no unit-determinant frame.

## F. R2 class-distribution scans (docs/10_R2.md)
- data/r2_scan.jsonl: all 4055 squarefree D ≡ 3 (mod 4), D ≤ 20000. Fields: max_c n(c), Cl(E), κ□, n̄, and
  model vs exact for det-2 family lattices. Command: `scripts/r2_scan.py out 3 20000 i/4`.
- data/r2_scan_100k.jsonl: all 6040 fields with (H), 20000 < D ≤ 100000. Command:
  `scripts/r2_scan.py out 20001 100000 i/4 sqonly`, 4 shards, ≈ 1.5 h.
- Certificates of the best ideal lattices: data/certificates/D{12511,17539,19231,44851,61051,98179}_ideal.json
  (`scripts/certify_ideal.py D`).

## G. R3 scans (docs/11_R3.md)
- **data/r3_scan_1e6.jsonl.gz**: all 39322 primes p ≡ 3 (mod 4), p ≤ 10^6.
  - Fields per prime: s, ι, κ□, N_E, h(−8p), ν* = nu_max, nu_sum, nu_supp, best_form, h(−p), h(K) (PARI quadclassunit, GRH; informational only), T(p), σ_odd, σ_even.
  - Command: `scripts/r3_tools.py scan out 3 1000000 i/4`, 4 shards, ≈ 1 h.
- **data/r3_top_1e7.jsonl**: exact records for p ∈ (10^6, 10^7]. Field `sample` = top | random.
  - top: the 200 primes with the largest ι/√p, from the CF-only proxy of all 293076 primes ≡ 3 mod 4 in that range (`r3_tools.py proxy`, ≈ 5 min, not stored).
  - random: 400 uniformly random others.
  - Command: `r3_tools.py list out Dfile i/3`.
- **Tables:** `scripts/r3_analysis.py`.
- **Certificates:** data/certificates/D{691,5419,12511,98179,294319,636931,814531}_form.json and D7956859_form.json.gz (`scripts/certify_form.py p`). The others are rebuilt on demand, ≈ 20 s at p ≈ 10^7.

## H. R4 (docs/12_R4.md)
- data/r4_unit_frames.jsonl: for all 60 squarefree D ≤ 100, the unit-determinant frames by determinant class (det ∈ (O^×)² or ε⁺(O^×)²). Fields:
  - number of frames of each class and their maximum s□;
  - the trivial frame ⟨1, ε⟩, counted separately;
  - the complete S(K,2) for comparison.
- Command: `scripts/r4_thm22.py out.jsonl D...`, a few seconds.
- Checks: `scripts/r4_checks.py prop5 154 | reg 5000 | cor213 6001`.

## I. R5 (docs/13_R5.md)
- `scripts/r5_genus.py p1 p2 …`: the genus of ⟨1, ε⟩ for p prime, compared with R1's complete enumeration (all frames, Galois reduction off).
  - Run: all 30 primes ≡ 3 mod 4 below 200, about 5 min in total; all equal.
  - The average/maximum table of docs/13_R5.md §5 comes from data/complete_S.jsonl and data/r2_scan.jsonl.

## J. R6 (docs/14_R6.md)
- `scripts/r6_squares.py T1 2 200000`: records of T₁ over squarefree D ≡ 2, 3 mod 4, ≈ 10 min. Table in docs/14_R6.md §5.
- `scripts/r6_squares.py family 1000`: Theorem 14.2 for all admissible n ≤ 1000, a few seconds.

## K. R7 (docs/15_R7.md)
Both runs need cypari2 and the sails package (read-only; SAILS_PATH, default ../sails).
- **data/r7_cubic_fields.jsonl**: all 832 totally real cubic fields with disc ≤ 20000 (PARI `nflist`).
  - Fields per record: label (= disc), coeffs (ascending), ι (indecomposables mod O^{×,+}), t (max min trace), hist (min trace → count), worst = [N, m, sails coordinates].
  - Facet data: number of facets, max integer distance, number of distance-1 facets, mu1 = most lattice points on a distance-1 facet.
  - Command: `scripts/r7_cubic.py fields 1 20000`, ≈ 10 min.
- **data/r7_thomas.jsonl**: Thomas family, for each 3 ≤ a ≤ 100.
  - Records: the least b ≥ 2a − 1 with Z[ρ] = O_K, its disc, m(α) for α = 1 + (a − 1)(b − ρ) (exact, = a), and a minimising δ·f′(ρ).
  - box_indecomposable for a ≤ 40; t_sails = t(K) via sails for a ≤ 12.
  - Command: `scripts/r7_cubic.py thomas 3 100 12 40`, ≈ 2 min.
- Families, printed only: `scripts/r7_cubic.py simplest -1 40` and `scripts/r7_cubic.py ennola 3 16`. Both give t = 2 throughout.

## L. R8 (docs/16_R8.md), scripts in scripts/r8/
- `t3_thomas_2a3.py sym | index AMAX | mt AMIN AMAX [BOX] [SAILS] | density X`: Theorem 16.6 checks. `mt 3 199 30 12` takes about 7 min; `density 1000000` gives 845228.
- `edge_q.py out.jsonl D…`: per-edge counts against Q_E over all maximal R1 lattices (≈ 6 min for D ≤ 100). `snf_check.py D…`: the invariant-factor check of Cor. 16.2(e).
- `cubic_rho.py data/r7_cubic_fields.jsonl out.jsonl`: ρ per distance-1 facet (needs sails, read-only).
- `routeB_t1.py … routeB_t5.py`: Lemma 16.7 (t1), κ_Q shapes (t2), the Prop. B lower bound (t3), the run/root correspondence (t4), and r_{u²+2x²+4y²}(p) = 2h(−8p) (t5).

## M. R9 (docs/17_R9.md), scripts in scripts/r9/
- **data/r9/s1_exact.jsonl**: exact S(K,2) for all s = 1 fields with m ≤ 300.
  - Command: `scripts/r9/matrix/fast.py 1 300`, ≈ 30 min. Brute-force cross-check: `matrix/model.py`, `matrix/runmodel.py`.
- **data/r9/kappa_5000.jsonl**: decision S = κ□ for squarefree 100 < D ≤ 5000.
  - Command: `scripts/r9/kappa/run_range.py a b out`, ≈ 45 CPU-min.
  - data/r9/kappa_k2_tested.jsonl: the D ≤ 2·10⁶ prefilter survivors (`kappa/scan_k2.py`, `kappa/test_k2hits.py`).
- **data/r9/nc_S.jsonl**: complete non-classical S_nc, D ≤ 66 (`scripts/r9/noncl/nc_complete.py D`). `noncl/a2_check.py N` checks Theorem 17.12; `noncl/run_x.py` is the X-model search.
- `scripts/r9/facets/` (needs sails, read-only):
  - pp.py / ppB.py: off-sail points and levels;
  - fac.py, fana.py: per-facet data;
  - ana.py: the numbers of §2.
- `scripts/r9/thomas/s7.py a workers`: complete N_2 for Thomas b = 2a+3. a = 9 takes ≈ 20 min on 4 workers; use worker recycling, since RSS grows.

## N. R10 (docs/18_R10.md), scripts in scripts/r10/
- **data/r10/s2_model.jsonl**: S(K,2) for all 1966 s = 2 fields with D ≤ 2·10⁵.
  - Command: `s2/model3.py out D…`, ≈ 40 min.
  - `s2/certify.py`: Gram certificates. `s2/compare.py`: comparison against R1 (data/r10/s2_r1.jsonl).
- **data/r10/thomas_facets_2_80.txt**: `thomas_facets/ordchk.py 2..80` (sails with order Z[ρ], read-only), ≈ 1 min. Symbolic proof: `proof_sym.py`, `fine.py`.
- **data/r10/thomas_cg_scan.jsonl**: `thomas_cg/scan.py`, 60–350 s per a (GRH; bnfinit). `thomas_cg/cert.py a`: GRH-free N₂ ≥ 8 certificate. Validation against the complete enumeration: `validate.py`, `val2.py` (needs the R9 pickles from `scripts/r9/thomas/s7.py`).
- **data/r10/sporadic_cert60.jsonl, sporadic_famAn.jsonl**: `sporadic/cert.py 60 30`, `sporadic/famAn.py`. Symbolic proofs: `sym.py`, `sym2.py`.
- **data/r10/noncl_q2_scan.txt**: `noncl/qscan.py`. `noncl/cert187.py 187 1 3,1,1 -4,-1,0 1` gives the D = 187 certificate.

## O. R11 (docs/19_R11.md), scripts in scripts/r11/
- **edges/**
  - `edgemodel.py out D…`: S₂ for any s.
  - `verify.py`: rebuilds witnesses with R1 code.
  - `checkC.py`: visibility lemma.
  - `survey.py`, `ana.py`: duality on R1 lattices.
  - Data: data/r11/edges_s4_scan.jsonl (756 fields, ≈ 2 min), edges_s3_scan.jsonl, edges_s56_scan.jsonl, edges_r1_s34.jsonl (R1 exact).
- **thomas/**
  - `cert_ec.py data/r11/cert{14,19,26,34,43}.json`: pure-integer certificates.
  - `scan_ec.py`, `run_ec.py`: seed scan (log in data/r11/thomas_seed_scan.log).
  - `lemmaA.py`, `symB.py`, `geneq.py`, `certB.py`.
  - `s8.py`: complete enumeration with per-cone statistics; needs `th.py` here.
- **sporadic/**
  - `sym_scheme.py N`: symbolic proof for n ≤ N.
  - `sweep.py`, `verify.py`, `frames.py`, `sym33.py`, `scanD.py`.
  - Data: sporadic_sweep.jsonl, sporadic_inter.jsonl.
- **noncl_s1/**
  - `d4fast.py`, `r4.py`, `a3.py`, `a2a1.py`, `assemble.py`: produce data/r11/noncl_s1_exact.jsonl (A4 and A2² runs ≈ 40 min each).
  - `cert362.py 38`, `part1.py`, `family.py`.
- **noncl_q2/**
  - `cert.py D A B sg full`, `famcheck.py T`, `t1.py`.
  - `crit.py lo hi`: produces data/r11/noncl_q2_crit_140000.txt.

## P. R12 (docs/20_R12.md), scripts in scripts/r12/
- **s34/**: `unimod.py out D…` (unimodular maximum, s = 3), `cert_uni.py` (S = 8 certificates), `s1model.py out D…` (S₁*), `validate.py` (vs R1), `star.py`, `par4.py`, `fam8.py`, `chk_formula.py`.
  - Data: data/r12/s3_unimodular.jsonl (221 fields), s4_exact.jsonl (756 fields), s3_S1.jsonl.
- **visibility/**: `verify12.py 2 150` (Thms 20.7, 20.8, Lemma 20.11; ≈ 3 min), `m2run.py`, `pts.py`. Data: data/r12/m2_101_655.jsonl.
- **thomas/**: `sym1.py`, `sym2.py` (symbolic facts), `scan2.py 1|2 a…`, `scan3.py 2|3 a…` (seed scans with Theorem 20.13 asserted), `check2.py`, `an.py cert.json`. Log: data/r12/thomas_seed_scans.log.
- **sporadic/**: `check_ineq.py` (20 976 criterion cases), `check_frames.py A,q,n…`, `s3.py`, `gramtest.py D…` (exact S = κ□ test), `val5000.py`, `scan.py`, `scan34.py`. Data: data/r12/sporadic_scan_20000.jsonl, sporadic_scan34.jsonl.
- **noncl/**: `s2nc.py D…` (exact S_nc, s = 2), `k2d4.py`, `k3.py`, `verify.py D…`, `d4all.py`, `d4q3.py`. Data: data/r12/noncl_s2.jsonl, noncl_k2.txt, noncl_k3.txt, noncl_d4_3729.txt.

## Q. R13 (docs/21_R13.md), scripts in scripts/r13/
- **runs/**: `runtest2.py U a b r_lo r_hi members out` (run-lattice class counts with R1 code; record: `2 1 1 42 42 1`), `indep_check.py r[:member]…` (coordinator's independent check), `verify_run.py`, `normforms.py`, `construct.py`, `famB_sym.py`, `famB_cert.py`, `uni.py`, `scan.py`.
  - Data: data/r13/run_211.jsonl (56 fields), run_big.jsonl (records), runvar.jsonl, uni_u3.jsonl.
- **referee/**: independent re-derivation: `thmR.py` (4374 cases), `thmU.py`, `thmU2.py` (CRT construction end to end), `thmA*.py`, `cross.py`, `brute.py`.
- **frames/**: `ident.py 2 200` (Thm 21.7), `lemma.py`, `famF2.py m…` (m₂ = s family), `uni.py out 1 D`, `xi.py`, `one.py`. Data: data/r13/frames_unimodular.jsonl, frames_fam2.jsonl.

## R. R14 (docs/22_R14.md), scripts in scripts/r14/
- **frames/**: `search2.py`, `search3.py` (unimodular frame lattices), `indep.py data/r14/unimodular_s2.jsonl data/r14/unimodular_s3.jsonl` (R1-free certificate, ≈ 1 min), `coordinator_check.py D a i m` (R1 evaluator on a field built from D), `t5.py`, `t8.py`, `t11.py`, `t12.py`, `t13.py` (checks of Prop. 22.7, Lemmas 22.1/22.3, family formulas).
- **referee/**: `lem123.py`, `thm4.py`, `thm5.py` (CRT construction end to end), `cor7.py`, `prop10.py`, `senum.py`/`cert.py`/`batch.py` (own enumerator), `fac.py` (proven-prime factorisation of D).
- **thomas/**: `pairs_lat.py A` (domino pairs plus overlattices for Thomas parameter a; about 1 s at a = 5, up to about 15 min at a = 46), `dom.py`, `val_cert.py`, `val_pairs.py`. Log: data/r14/thomas_pairs.log.
- Data: data/r14/unimodular_s2.jsonl, unimodular_s3.jsonl (19 lattices), thm5_check.jsonl.

## S. R15 (docs/23_R15.md), scripts in scripts/r15/ (each agent's data next to its scripts)
- **limsup/**:
  - `cert.py U a r i mX t`: R1-free certificate of the unimodular overlattice;
  - `scan.py`, `big.py U a r N`: members of the family with both checks;
  - `idchk.py`, `chk2.py`: identity checks;
  - data in certs.jsonl.
  - NOTE: ov.py uses w₁ only, which is valid when G₁₁ is prime to m (true for all certificates).
- **odd_c/**:
  - `ovl_cert.py`: the overlattice proof of limsup = 2;
  - `e7.py` and `indep_c.py`: c > 1 certificates (c_gt1_uni*.jsonl, s34.jsonl);
  - `odd_check.py`: odd periods (odd_records.jsonl);
  - `oddpar.py`, `scan_uni.py`.
- **growth/**: `thmA_check.py`, `thmD_check.py`, `block_test.py`, `block_search2.py`, `lemmaB_check.py`, `runs_r3.py`.
- **rank/**:
  - `tern.py`: rank-r exact enumerator;
  - `t_ovsum.py U a r n [one]`: rank-4 and rank-5 overlattice sums;
  - `t_rank4.py`, `t_sum.py`, `search3frame.py`, `t_nb.py`.
- **thomas/**: `pairs_latx.py A` (exact domino pairs, self-pairs included, plus overlattices; about 1 s at a = 5, up to about 15 CPU-min at a = 46), `cmp.py` (exact vs float pair sets), `lemP_check.py`, `lemU_check.py`; logs/plx_A.log.
- **referee/{limsup,odd_c,growth,rank}/**: independent re-derivations and re-certifications.
- **coordinator/**:
  - `ovchk.py D a i mX m`: overlattice via HNF, repo R1 evaluator;
  - `cchk.py D b c i m`: c > 1 frame lattice.

## T. R16 (docs/24_R16.md), scripts in scripts/r16/ (each agent's data next to its scripts)
- **ternary/**: `t2check.py X1 | X1+1 | X1+X2` (Theorem 2.1 Thue identities, D4 field D = 1735874858046);
  `blocks.py D …` (block count of Thm 4.1); `cubtr.py` (Z[g]-stable unimodular ternaries, a dead end, s□ ≤ 1).
- **odd/**:
  - `cmchk.py`, `genchk.py`: CM structure and Cor 1.1;
  - `pellchk.py`: Pell structure of F, 8863 frames;
  - `ovodd.py`, `maxov2.py`: overlattices;
  - `pell*.py`, `pscan*.py`, `k0.py`: Pell points;
  - `scan.py`, `s5scan.py`, `qsamp.py`: odd-period S_uni data (`sc_*.jsonl`, `s5_*.jsonl`, `qs_*.jsonl`).
- **planes/**:
  - `planes.py Dmin Dmax`: Thm 3 frame pairs;
  - `planecheck.py`: Thm 7 bound;
  - `algebras.py`, `twoalg.py`, `classdetail.py`: frame algebras, D = 571;
  - `r3planes.py`: superseded by the referee's complete enumeration.
- **thomas/**:
  - `runall.sh A…`: exact domx enumeration → `pairsx_A.json`;
  - `cls.py A…`: self / family A / repeated value / rest;
  - `restlat.py A`: overlattices of rest pairs, ≤ 2 s;
  - `path2.py`, `pencil_check.py` (Lemma K).
- **cubic/**:
  - `cert2.py a t c1 c0 N0 COUNT`: fast certificate;
  - `cert.py`: explicit G;
  - `verify_beta.py`;
  - `sailschk.py`: read-only sails cross-check, needs SAILS_PATH;
  - frequency of (N): `narrow2.py`, `punit*.py`.
- **referee/**:
  - `ternary/`: duality and sail geometry;
  - `odd/thm22.py SEED N`, `odd/cm*.py`, `odd/chain.py`;
  - `planes/`: `r3full.py`, `r3fast.py`, `t_r3j.py` (complete R3 plane test), `t_frames.py`, `t_runs.py D`, `t_ov.py`;
  - `cubic/aud.py n [Kmax]`: exact interval enumeration;
  - `cubic/mn.py n…`: unconditional (M) and (N);
  - `cubic/big.py`: n = 10⁹ + 6 (`big_1e9.txt`).

## U. R17 (docs/25_R17.md), scripts in scripts/r17/
- **cubic/**:
  - `records.py m`: certifier, proved run m − 4;
  - `cert.py`: certify(n, c1, u, v, K, maximal);
  - `loc23.py`: 2- and 3-maximality;
  - `brute.py`: float cross-check;
  - `content.py`: sympy factorisations.
- **ternary/**:
  - `fam_gen.py a c v1 v2 v3`, `fam_r.py a c v…`: N_v certificates, s = 2;
  - `cert_s2.py 38 1 0 1 3 1 4`: D = 38;
  - `symcheck.py`, `odd1.py`;
  - searches `s2search.py`, `esearch.py` (logs `s2_*`, `s4_*`).
- **odd/**:
  - `gen.py "[P]"`: G2(P);
  - `exh.py`, `hill.py`, `scan*.py`, `per.py`: Conjecture G evidence;
  - `valid.py`: edge-model consistency.
- **planes/**:
  - `tinj.py N`: Lemma G1;
  - `poisson.py`: extreme-value fit on data/r3_scan_1e6.jsonl.gz;
  - `tsplit.py`, `tglue*.py`.
- **thomas/**:
  - `tri2.py A`: (2,2,2) triangle search, PXDIR = data directory;
  - `px/pairsx_A.json`, `px/restlat_A.json`: new exact pair data, a = 37–41, 44, 46–48;
  - `verify_sym.py`, `test_zeta.py`: Lemmas W and Z0;
  - `hist*.py`: 2-path counts.
- **referee/**:
  - `cubic/aud17.py m`: complete enumeration, N₂ ≥ m − 2;
  - `cubic/sym.py`: disc_{c1} C, resultant;
  - `ternary/famcheck.py`, `ternary/d38.py`;
  - `odd/g2ind.py`, `odd/thmA2.py`;
  - `planes/split.py`, `planes/split2.py`, `planes/splitframe.py`: split planes ≤ 2;
  - `planes/g2check.py`: G2 on all p < 10⁶.

## V. R18 (docs/26_R18.md), scripts in scripts/r18/
- **cubic/** (degree 3 line family, degree 4):
  - `cert18.py m s`: cubic certificate, j = (v+1)/2 + v·s (certified (17,4), (23,4), (29,2), (35,4));
  - `family.py`, `res.py`, `checks.py`: symbolic identities, resultants, local densities, Prop C′ monotonicity;
  - `deg4.py m c`, `mirror.py m c`, `d4sym.py`: quartic certificate, mirror pairs, discriminant identities.
- **cbound/**: `vtest.py` + `vtest_all.jsonl` (Euler, vertex norms, V/R over 832 fields; sails read-only), `r17reg.py`.
- **ternary/**: `cert4.py q "(v)" k…` (Theorem E certificates), `sym4.py`, `crt4.py` (CRT member), `en3.py`/`run3.py`/`batch.py`
  (complete rank-3 enumeration, e.g. `run3.py 1393`).
- **odd/**: `gcert.py exh H B` / `gcert.py rnd SEED N` (Theorem G′ certificate), `lem1.py` (Lemma 1.3), `planes.py`.
- **genus/**: `chk.py lo hi step` (Lemmas W/R/E/F), `c0.py N` (Lemma Y0), `pp.py`, `cls.py`, `prin.py` (+ *.jsonl data).
- **referee/**: `cubic/indep.py`, `indep4.py` (independent PARI certificates), `disc_ind.py`, `roots.py`, `propc.py`, `sat.py`;
  `cbound/aud.py SEED N` (independent Euler audit); `ternary/cnt.py`, `res.py`, `exshape.py`, `big.py`;
  `odd/planes_full.py`, `l13b.py`; `genus/lem.py`, `thmb.py`.

## W. R19 (docs/27_R19.md), scripts in scripts/r19/
- **quartic/**: `cert19.py m t [--nf]` (Theorem Q certificate, no enumeration; e.g. `cert19.py 199 1 --nf`, N₂ ≥ 197),
  `hyp.py` (Q1 with controls), `hyplist.py` (which m pass at t = 1), `L.py`.
- **cbound/**: `kappa.py FIELDS START COUNT` (exact κ□; sails read-only) with `kappa_all.jsonl`, `kappa_simplest.jsonl`;
  `ftest.py` (Lemma F(a)) with `ftest_all.jsonl`.
- **ternary/**: `wall4.py`, `wall5.py` (Theorem F window maxima; outputs w4_*.txt, w5_*.txt), `valid.py`, `chkg.py`, `evl.py`
  (Prop M), `chunk.py` (enumeration chunks; c_*.log incomplete runs), searches `srch6.py`, `pot.py`, `pencil.py`, `triple*.py`.
- **odd/**: `hident.py` (mirror identities), `hscan.py "[P]" K TL` (both-halves scan; hs_*.jsonl), `pellpts.py`.
- **genus/**: `fp.py N M` (Lemma F′ integrality), `lc.py` (line counts).
- **referee/**: `quartic/q1.py`, `sym.py`, `ind199.py`; `cbound/deg2.py N`, `kap2.py`, `checks.py`; `ternary/indep.py`
  (independent window maxima, indep_all.txt), b4129882.log, b4314806.log (complete searches via scripts/r18/ternary/batch.py
  10 D); `odd/hpairs.py`; `genus/f1drv.py`, `f1c1.py`, `f1.gp` (Lemma 1.1, run from that directory), `tr.py`.

## X. R20 (docs/28_R20.md), scripts in scripts/r20/
- **quintic/**: `cert5.py m b3 b2 b1 KR` (e.g. `cert5.py 13 27960 -43532 16704 10`, N₂ ≥ 13), searches `q5*.py`.
- **cubic/**: `symcheck.py` (tiling determinants, symbolic in a), `numcheck.py A N` (tiling cross-check), `lowsearch.py a B`.
- **ternary/**: `m8.py U2 U3lo U3` (u1 = ∞ superset model, big.txt), `chains.py` (chain uniqueness / splitness on m = 7 shapes),
  `lemtest.py` (Lemma X random test), `show.py`.
- **odd/**: `inv.py`, `sym.py` (Lemma P1), `lc.py`, `ne.py`, `ps.py`.
- **genus/**: `runs.py`, `runs2.py` (Lemma P check, D < 2·10⁵, ~15 min).
- **referee/**: `quintic/ind5.py m b3 b2 b1 K` (independent exact certificate), `sym.py`; `cubic/lem1.py`, `brute.py`, `lat.py`,
  `ex.py`, `ex6.py`; `ternary/aud.py`, `chains.py`, `lemtest.py`, `m8.py`; `odd/p1.py`, `num.py`; `genus/ac.py` (per-class main term).

## Y. R21 (docs/29_R21.md), scripts in scripts/r21/
- **quintic/**: `rootcert.py 89 43/100 55/100 240` (Lemma 2), `symq5.py` (Lemmas 0, 3), `cert21.py m t` (e.g. `cert21.py 71
  150950145373335`, N₂ ≥ 67), `fast.py`, `search.sh`, logs fast_*.log, s_*.log.
- **cubic/**: `lemc.py` (Lemma C vs stored fields), `vcheck.py A T` (relative units, EMPIRICAL).
- **ternary/**: `evalA.py D u1 u2 u3 A`, `evalB1.py D "M"` (Theorem N), `detchk.py`, `pm2.py`, `minu1.py`, `minu1A.py`, `t232.py`.
- **odd/**: `red.py` (Lemma R solver), `brute.py`, `cert.py t1b.jsonl` (s = 5 overlattice), `loc2.py`, `scanreg.py`, `symA.py`.
- **genus/**: `cs.py` (Lemma CS consistency, GRH-conditional class groups).
- **referee/**: `quintic/myroot.py`, `myc.py`, `roots71.py`; `ternary/indep.py`, `dch.py`; `odd/v1.py` (pellsolve miss), `fix.py`
  (corrected solver), `l2.py`, t3/t4.jsonl; `genus/le.py` (Lemma E/CS test).

## Z. R22 (docs/30_R22.md), scripts in scripts/r22/
- **quintic/**: `certidx.py m t` (e.g. `certidx.py 17 689`, index 3), `idx.py m`, `pairs.py m...` (Δ_kl ≠ 0; log pairs_all.log).
- **cubic/**: `rho.py` (run bounds), `allval.py m s N` (EMPIRICAL value scan; out17_3e5.txt).
- **ternary/**: `cfg.py D u1 u2 u3` then `pairs.py cfg_D.pkl` (S(K,3) ≤ 13 certificates; logs cfg_*.log), `siegel.py`, `sb.py`, `batch.sh`.
- **odd/**: `cfscan.py a b c r Vmax ...`, `fam2.py`, `rdexact.py`, `cyc.py`, `lsq.py`, r2_*.jsonl.
- **genus/**: `d1.py Dmax` (Case A inputs for D ≡ 1 mod 4), `bk.py`.
- **referee/**: `quintic/myidx.py`, ind15/ind17.log; `cubic/chk_rho.py`; `ternary/indep_det.py`, `sbchk.py`, `real1.py`;
  `odd/symT.py` (Lemma T(iv) symbolic), `rd5.py`, `cnt.py`, `ver633.py`; `genus/indep.py` (brute-force indecomposables), `lemS.py`.

## AA. R23 (docs/31_R23.md), scripts in scripts/r23/
- **genus/**: `er.py Ymax D,x0,y0 ...` (Thm E_R consistency, GRH-conditional class groups; er_out.txt), `pick.py`.
- **quintic/**: `mono.py` (Lemma M, odd m ≤ 401), `tstar.py`, `dfac.py 13 17`, `net.py`.
- **cubic/**: `cert_off.py` (off-orbit witnesses, standalone), `allrep.py m c1` (complete values; sails read-only), `anal.py`.
- **ternary/**: `genus2.py u1 u2 u3` (Thm Σ6 per-pair analysis; runs1.log), `epscheck.py`, `obst.py`, `tauG2.py`, `r22_cfg.py` +
  `r22_pairs.py` (D = 2839830423 certificate; logs).
- **odd/**: `t1.py` (Prop A), `t3.py` (G/S/R split), `t6.py`, `t7.py` (Thms C, D).
- **referee/**: `genus/lemL_M.py`, `lemK.py`; `quintic/myM.py`, `one.py`, `ind5.py`; `cubic/myver.py`, `post.py`; `ternary/aud_genus.py`,
  `aud_tau.py`; `odd/indep_propA.py`, `symC.py`, `chkD.py`, `c4all.py`.
