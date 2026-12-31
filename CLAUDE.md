# CLAUDE.md — Indecomposables represented by binary quadratic forms over real quadratic fields

## Mission
Study which (square classes of) indecomposable totally positive integers a single
totally positive definite quadratic lattice can represent.
**Step 1 (this repo): binary lattices over real quadratic fields K = Q(√D).**
Target theorem: decide whether S(K,2) := max_M s□(M) is bounded by an absolute
constant, and if so prove it; if not, identify the governing invariant and growth rate.
**Answer (R13–R15): unbounded, and limsup S/s = 2** (docs/23_R15.md): S = 2s for infinitely many K of every even
period s ≥ 4; S ≤ 2s (+2) always. Lower-bound mechanism: frames along flanked runs or square-transfer stretches
(the longest run does NOT bound S, C60). Open: odd s (limsup ≥ 1/2; fixed shapes give exactly 1/2: ≤ (s+17)/2 off ≪ log T t, both halves need Pell-sparse t, R19),
upper bounds in terms of D (rational det class, any Clifford order: ≤ D^{3/8+o(1)}, det class 1 ≤ D^{1/4+o(1)}; all classes
≤ D^{1/2+o(1)}N(det)^{−1/8}, R19; every class ≪ D^{3/8+o(1)} unconditionally, R21, for ALL squarefree D, R22; GRH ⇒ D^{1/3+ε}, R20; θ < 3/8 PROVED unless R_K ≥ D^{1/2−o(1)}
(h_K ≥ D^η ⇒ θ ≤ max(1/3, 3/8 − η/4), R23); open only for h_K = D^{o(1)}).
Rank r (d = 2): limsup S(K,r)/s = r for even r, r − 1 ≤ limsup ≤ r for odd r; S(K,3) ≤ 2s + 20 (s even), 2s + 24 (s odd) when q < L;
S(K,r) = rs for infinitely many s = 2 (R17) and s = 4 (R18) fields; S(K,3) ≥ 2s + 2 open for s ≥ 6 (s = 6 fixed shapes:
≤ 2s + 2 on every shape, ≤ 2s + 1 on all 232 scanned, R20; non-split 7-windows exist, so ≤ 2s + 1 on every shape is OPEN, C86;
≤ 2s + 1 CERTIFIED at 11 non-split fields; 13 ≤ S ≤ 14 on CRT-generic F1 members, R22; ≤ 2s + 1 a.b.f.m. (ineffective)
on six non-split shapes, R23;
the 2s + 1 lower bound is NOT shape-uniform, C77).
Degree 3: R ≥ log²(d/64)/48; one relative-unit orbit gives O(log d) values (R21); N₂ ≫ log d_K infinitely often (PROVED, effective, R18); N₂ ≤ 504√d_K(1 + ½ log d_K)² always (R18); N₂ ≥ 81 CERTIFIED.
Simplest cubics: N₂ ≤ 7 (PROVED, unconditional, R20; not the Thomas fields).
Degree 4: N₂ ≫ log d_K infinitely often (PROVED, effective, R19); N₂ ≥ 197 CERTIFIED.
Degree 5: N₂ ≥ 67 CERTIFIED (R21); unboundedness PROVED conditional on (H5♮) (index cube-free ≤ v²/g(v) for enough t), open (R23).
Runs (R17–R21, any degree): ≤ (log d + n(log 2 + ½ log 5))/log λ + 1 values each (PROVED, R22); run lattices have
off-orbit values at m = 5 (CERTIFIED, R23), s□(run lattice) = O(log d) OPEN.
Any degree: N_r ≤ C(n,r)·R_K and N_r ≪ √d (log d)^{2n−2} (PROVED, no sail input, R19).
Long-term: rank r, degree d — N_r(K) ≤ c(r,d)? (docs/01_problem.md).

Collaborator: Pavlo Yatsyna (Charles University). Read docs in this order before work:
`docs/01_problem.md` → `docs/02_ledger.md` → `docs/03_corrections.md` → `docs/04_pitfalls.md`
→ `docs/05_roadmap.md` → `docs/09_R1_complete.md` (R1: exact S(K,2), proof + tables)
→ `docs/10_R2.md` (R2: the K(√−2) ideal-class mechanism, S ≥ 52)
→ `docs/11_R3.md` (R3: elementary model over Q(√−2p), S ≥ 76, what a growth proof needs)
→ `docs/12_R4.md` (R4: imported claims re-checked — Thm 22 table, Thm 4, Prop 5, Thm 17)
→ `docs/13_R5.md` (R5: genus of ⟨1, ε⟩ = ideal classes of A; genus sum of s□; average vs maximum)
→ `docs/14_R6.md` (R6: indecomposable squares, exact witness test, T(K) → ∞, s_u not uniform)
→ `docs/15_R7.md` (R7: sharp per-face lemma ⇒ S ≤ 4s, attained; degree d; cubic min traces: t₃ ≥ 100; Kitaoka)
→ `docs/16_R8.md` (R8: S ≤ 2s via p-rank lemma; t₃ = ∞ proved; growth of S under hypothesis (P); obstructions; prior art C34)
→ `docs/17_R9.md` (R9: matrix model, exact S for s = 1; degree-3 facet counts; S = κ□; non-classical bound; Thomas N_2; (P♮))
→ `docs/18_R10.md` (R10: s = 2 model; Thomas two-facet sail, N_2 ≤ 134; class-group model over K(√−ρ); infinitely many S = κ□ = 4; sharp non-classical table)
→ `docs/19_R11.md` (R11: edge duality, S = 2s at s = 4; Thomas 10 ≤ sup N_2 ≤ 32; sporadic scheme proved; non-classical s = 1 exact; S_nc = 24 family)
→ `docs/20_R12.md` (R12: S = 2s + 2 at s = 3, exact s = 4; two-value edges; Thomas sup N_2 ≤ 12; sporadic scheme settled; S_nc ≤ 3s + 17)
→ `docs/21_R13.md` (R13: **S(K,2) unbounded** — run lattices, S ≥ (s − 2)/4; records S ≥ s to s = 88; m_2 unbounded)
→ `docs/22_R14.md` (R14: **limsup S/s ≥ 1**; frame lattices; S = 2s at 16 periods up to 58, S = 116)
→ `docs/23_R15.md` (R15: **limsup S/s = 2**; even rank r gives r·s; odd s ≥ 1/2; S ≥ 0.2597 log D)
→ `docs/24_R16.md` (R16: S(K,3) ≤ 2s + 20; odd-s Pell obstruction; plane bound; Thomas Lemma B; cubic N₂ ≥ 23)
→ `docs/25_R17.md` (R17: cubic N₂ unbounded, N₂ ≥ 81; S(K,r) = rs at s = 2; odd-s fixed shapes; split planes ≤ 2)
→ `docs/26_R18.md` (R18: cubic log growth + √d upper bound; quartic N₂ ≥ 61; S(K,r) = rs at s = 4; Conjecture G; genus ≤ D^{1/4})
→ `docs/27_R19.md` (R19: quartic N₂ unbounded, N₂ ≥ 197; regulator ceiling every degree; s = 6 ternary obstruction; two halves need Pell; any Clifford order)
→ `docs/28_R20.md` (R20: quintic N₂ ≥ 13; simplest cubics N₂ ≤ 7; s = 6 gluing impossible; odd-s conic; GRH ⇒ D^{1/3})
→ `docs/29_R21.md` (R21: quintic N₂ ≥ 67, family + layer lemma; S(K,2) ≪ D^{3/8} unconditionally; cubic orbit bound; non-split s = 6 windows)
→ `docs/30_R22.md` (R22: Thm U* all D; (H5) → (H5*); generalised Theorem V, run bounds; s = 6 gluing criterion; odd-s Lemma T)
→ `docs/31_R23.md` (R23: θ < 3/8 unless R_K ≍ √D; (H5♮); off-orbit run values; Siegel ≤ 2s + 1 on six shapes; class of Q_P).
Data: `docs/07_data.md`. History: `docs/08_history.md`.

## Working standards (non-negotiable)
1. **Proofs over enumeration.** Run a computation only if its outcome changes what we can
   prove (refutes a conjecture, certifies an extremal example, or tests a lemma we are about
   to prove). State beforehand what each possible outcome would establish.
2. **Tag every claim** with exactly one status: `PROVED` (proof written in repo), `IMPORTED`
   (from literature/other analysis, with reference; say whether we re-verified),
   `CERTIFIED` (exact computation, reproducible by a command in this repo), `EMPIRICAL`
   (pattern in data, no proof), `HEURISTIC` (argument with a gap — name the gap),
   `OPEN`, `REFUTED`.
3. **Before restating any result, check `docs/03_corrections.md`.** Several plausible
   statements have already been retracted (some twice). Do not resurrect them.
4. Be concise. No speculative numerology. Distinguish mod (K^×)² from mod (O_K^×)² counts
   at all times (only the former can be uniform).
5. Never call a search "complete" unless it provably covers all lattices (see pitfalls P5).
6. Update `docs/02_ledger.md` and `docs/03_corrections.md` whenever a status changes.

## Code
Pure Python 3, exact arithmetic (`fractions.Fraction`), no Sage/PARI required
(PARI/Sage may be added; keep the pure-Python path as a cross-check).
```
src/rqf.py      Q(√D) arithmetic (√D-basis), CF of quadratic irrationals, fundamental unit (CF), tp unit
src/indec.py    indecomposables (Dress–Scharlau semiconvergents), exact unit-orbit normalization,
                square-class reps (seeds α and αη)
src/gram.py     exact rank over K, admissible off-diagonals, abstract Gram search, realize, SOS
src/lattice.py  balanced reps, find_winner, realized module L=ΣO v_i (HNF), trace lattice,
                exact HNF / membership, Fincke–Pohst, analyze_lattice (classes, orbits,
                Z-linear irreducibility, n*)
src/complete.py R1: provably complete S(K,2) / S_free(K,2): frames mod (O^x)^2 + symmetry, exact
                b-enumeration (trace-form ellipse), discriminant module O^2/GO^2, isotropic
                submodules, exact per-edge evaluation, Steinitz class + principal test (Serret)
scripts/experiments.py   CLI reproducing every number in docs/07_data.md
scripts/complete_S.py    R1 driver (JSONL); scripts/edge_stats.py per-edge maxima
scripts/check_sails.py   cross-check vs github.com/pav10/sails (needs cypari2; SAILS_PATH)
scripts/r2_classes.py    R2 (docs/10_R2.md): indecomposables over Cl(K(sqrt-2)) (PARI), ideal lattices,
                         classical sublattices; r2_scan.py / r2_prefilter.py scans; certify_ideal.py
scripts/r3_tools.py      R3 (docs/11_R3.md), pure Python: CF norms, exact square classes, N_E (x^2+2y^2),
                         forms of disc -8p, nu(f) = n(c) (p prime); scans `scan` / `proxy` / `list`
scripts/certify_form.py  PARI-free certificate: lattice (b O_E, N/a) from a form class, delta witnesses;
                         scripts/r3_analysis.py tables of docs/11_R3.md
scripts/r4_thm22.py      R4: unit-determinant frame table (imported Thm 22) via R1's frame enumeration;
                         scripts/r4_checks.py Prop 5 family, regulator inequality, Cor 21.3 proportions
scripts/r5_genus.py      R5: genus of <1,eps> (p prime) vs R1's complete enumeration (represented-class sets)
scripts/r6_squares.py    R6: witness test for indecomposability, T1 (class of 1) in O(s), D = n^2+3 family
scripts/r7_cubic.py      R7: exact min traces m(alpha) over the codifferent (any order), cubic scans (nflist),
                         Thomas/Ennola/simplest families; needs cypari2 + sails (read-only, SAILS_PATH)
scripts/r8/              R8 checks: t3_thomas_2a3.py (t_3 = infinity), edge_q.py / snf_check.py (per-edge p-rank),
                         cubic_rho.py, routeB_t1..t5.py (Lemma 16.7, runs vs ternary counts), sign_check.py
scripts/r9/              R9: matrix/ (s=1 exact S), facets/ (cubic sails), kappa/ (S = kappa), noncl/ (S_nc, R1 for
                         B ⊆ ½O), thomas/ (complete N_2 for Thomas fields); data in data/r9/
scripts/r10/             R10: s2/ (s = 2 model), thomas_facets/ (two-facet proof, sympy), thomas_cg/ (K(√−ρ)
                         class-group model), sporadic/ (S = κ□ = 4 families, sympy), noncl/ (Q_E = 2 D4 model); data/r10/
scripts/r11/             R11: edges/ (general edge model, any s), thomas/ (N_2 certificates, rectangle identity),
                         sporadic/ (general-n scheme), noncl_s1/ (exact S_nc, s = 1), noncl_q2/ (D4 families); data/r11/
scripts/r12/             R12: s34/ (unimodular + one-value models, s = 3, 4), visibility/ (two-value edges), thomas/ (N_2 ≤ 12
                         checks), sporadic/ (frame classification, gramtest.py), noncl/ (s = 2 exact); data/r12/
scripts/r13/             R13: runs/ (run lattice, unboundedness, records), referee/ (independent re-derivation),
                         frames/ (frame points, m_2 families); data/r13/
scripts/r14/             R14: frames/ (frame lattices, unimodular S = 2s certificates), referee/, thomas/ (domino pairs, N_2 ≤ 10 for a ≤ 46); data/r14/
scripts/r15/             R15: limsup/ (unimodular overlattices), odd_c/ (odd s, c > 1), growth/ (S vs D), rank/ (rank r),
                         referee/, coordinator/ (ovchk.py, cchk.py), thomas/ (exact domino pairs, N_2 ≤ 10 for a ≤ 46);
                         data next to the scripts
scripts/r16/             R16: ternary/ (Thue lemma, block bound), odd/ (CM structure, Pell obstruction), planes/ (frame
                         transfer, plane chains), thomas/ (rest pairs, Lemma B), cubic/ (cubic run lattices), referee/
                         (incl. referee/cubic/aud.py, mn.py: unconditional cubic certificates)
scripts/r17/             R17: cubic/ (twisted run lattice), ternary/ (odd s, s = 2 family N_v), odd/ (G2(P), gen.py),
                         planes/ (split planes, genus G1/G2), thomas/ (tri2.py, new pair data px/), referee/
                         (incl. referee/cubic/aud17.py: complete enumeration, N_2 >= 81)
scripts/r18/             R18: cubic/ (line family cert18.py, quartic deg4.py), cbound/ (Euler/vertex audit, sails read-only),
                         ternary/ (s = 4 family cert4.py, complete rank-3 run3.py), odd/ (gcert.py, Thm G'), genus/
                         (Lemmas W/E/Y0), referee/ (independent certificates)
scripts/r19/             R19: quartic/ (cert19.py, Thm Q), cbound/ (kappa.py, Pareto ceiling data), ternary/ (wall4/wall5 window
                         maxima, chkg.py), odd/ (hident.py, hscan.py), genus/ (fp.py, Lemma F'), referee/ (independent checks)
scripts/r20/             R20: quintic/ (cert5.py), cubic/ (symcheck.py, tiling), ternary/ (m8.py, chains.py), odd/ (sym.py, Lemma P1),
                         genus/ (runs2.py, Lemma P), referee/ (incl. quintic/ind5.py exact certificate)
scripts/r21/             R21: quintic/ (rootcert.py, cert21.py), cubic/ (lemc.py), ternary/ (evalA.py, evalB1.py, non-split windows),
                         odd/ (red.py, cert.py), genus/ (cs.py), referee/ (incl. quintic/myc.py, odd/fix.py corrected Pell solver)
scripts/r22/             R22: quintic/ (certidx.py), cubic/ (rho.py, allval.py), ternary/ (cfg.py + pairs.py, S(K,3) ≤ 13 certificates),
                         odd/ (cfscan.py), genus/ (d1.py), referee/ (incl. odd/symT.py, genus/indep.py, ternary/indep_det.py)
scripts/r23/             R23: genus/ (er.py), quintic/ (mono.py, dfac.py), cubic/ (cert_off.py, allrep.py), ternary/ (genus2.py,
                         Thm Σ6), odd/ (t1.py, t7.py), referee/ (incl. ternary/aud_tau.py, odd/symC.py, cubic/myver.py)
legacy/real_quadratic_gram.py   Sage version (corrected) — reference only
```
Tests: `python3 -m pytest -q -m "not slow"` (~30 s); `python3 -m pytest -q -m slow` (~15 min).
Optional: `pip install cypari2==2.2.4 numpy mpmath sympy` enables the PARI/sails tests (2.2.9 double-frees, P19).
Conventions: ω = √D (D ≡ 2,3 mod 4) or (1+√D)/2 (D ≡ 1 mod 4); Δ = 4D or D;
η = generator > 1 of totally positive units (η = ε if N(ε)=+1 else ε²).
Dress–Scharlau: indecomposables have N(α) ≤ Δ/4.
Per-face (R7/R8, classical M): ≤ r(d − ρ(δ𝔡)) represented α with Tr(δα) = 1; S(K,2) ≤ 2s (s even), 2s+2 (s odd).
Run lattice (R13): Gram [[α_1, cμ_1],[cμ_1, α_2]] on a flanked run (a = bc², b)^r represents r + 3 indecomposables.
Frame lattice (R14/R15): G_X = α₁I + μ₁X, X ∈ Sym₂(Z), tr X = a, det X = −1; det G_X = Jε; if J = m², the
overlattice M_X + O w₁/m + O w₂/m (w₁ = (−G₁₂, G₁₁), w₂ = (G₂₂, −G₁₂)) is unimodular and has 2s values.
PARI via cypari2: `nf[6]` is NOT nf.zk when the index is > 1 (it is scaled); use `nfbasis(pol)`.
`qfminim(G, B, 0, 2)` returns no vectors (m = 0); pass `flag=2` by keyword.
Blomer–Kala count (verified D<300 in tests): #indecomposables mod O^{×,+} =
u1+u3+…+u_{s−1} (s even) or u1+…+u_s (s odd), [u0; u1..us] the CF of ω.

## Known performance limits
`find_winner` is exponential in the number of reps (fine to ~20 reps); `largest_gram(58)`
is slow. Fincke–Pohst on the rank-4 trace lattice is fine to ~5·10^5 short vectors.
For S(K,2) use `complete.complete_S` (R1), not subset search: D ≤ 100 in ~6 min total,
D = 958 (s = 36) ~15 min; cost ~ #frames × s × LLL. Never use embedding-coordinate boxes when
the fundamental unit is large (pitfall P13).
