# 03 — Corrections, retractions, dead ends (read before restating anything)

C1. **"3×3 principal minors = 0 (plus 2×2 minors ≥ 0, diagonal ≻ 0) certifies rank ≤ 2 / totally
PSD."** FALSE at size ≥ 4: (3/2)I − (1/2)J passes and is rank 4, indefinite. Correct test:
exact rank over K ≤ 2 (sufficient given the 2×2 conditions). [tests: test_rank_pitfall_matrix]

C2. **Square-class coverage.** One rep per O^{×,+}-orbit undercounts when N(ε) = +1: each orbit
can carry two classes [α], [αη]. Seed α and αη, then dedup by class. [test_square_class_counts]

C3. **"Sum of two squares / diagonal forms are good witnesses."** Tautological: diagonal lattices
represent ≤ r classes (L0.5).

C4. **"The spectral/Ramsey spherical-code writeup gives a uniform bound."** Spectral part vacuous
for all totally real fields; Ramsey constant blows up with Δ. Abstract-Gram bounds also ignore
realizability.

C5. **First "D = 31 counterexample" (2 of 4 classes missing).** Artifact: trace lattice was built on
the pivot sublattice Ov_p + Ov_q instead of L = ΣOv_i. Fixed; the corrected computation still
refutes linear irreducibility (L3.1), with different numbers.

C6. **"N_r grows with D" / "parametrize by D".** Wrong parameter (D = m²+1 has period 1). Then
**"parametrize by ι = Σu_odd"** — also wrong (L3.6). The bound parameter is the period s (L1.5).

C7. **"The best form hugs Θ(s) faces (D = 31 touches 3/4 faces)."** Over-read of one
non-certified example; corrected enumeration gives a plateau (2,3,4,4,4 orbits for
s = 2,4,6,8,12). Lean reversed: data favour boundedness. Lower-bound construction via convergents
failed (L5.2).

C8. **"Every indecomposable in a square class is a unit multiple of one balanced rep (norm ceiling
kills non-unit square factors)."** Unproved and contradicted by data: κ□ < 2ι for D = 19, 31
(N(ε) = +1) means some classes contain several unit orbits (αξ², ξ non-unit).

C9. **WRONG RETRACTION (now reversed).** It was claimed that "totally positive units need not be
indecomposable (Maass, Q(√5))" and Cor "units ≤ rank" was withdrawn. This was wrong:
Q(√5) has no totally positive non-square unit (N(ε) = −1), "sum of squares" ≠ "decomposable",
and every totally positive unit IS indecomposable (L0.4, 3-line proof). L1.3 stands.

C10. **"For extremal (δ = ε⁺) lattices the wall moves from Siegel–Linnik to a finite 2-adic
ray-class problem."** Overclaim. Unramified-outside-2 makes the LOCAL (genus/solvability)
conditions 2-adic congruences, but the class condition is in Cl(E) with h⁻(E) = Δ^{1/2+o(1)}
(Brauer–Siegel). Both layers remain (L2.4).

C11. **"Σ_{genus} s□(M') ≤ κ□(K)."** Wrong: a class can be represented by several genus classes;
correct bound carries a divisor-type factor (L5.5).

C12. **"Per-face bound ⇒ s□ ≤ 12·f_K with f_K = faces mod O^{×,+}."** Off by the index
[O^{×,+} : (O^×)²]; correct statement s□ ≤ 12 s (L1.5). Similarly "s = 2 ⇒ ≤ 12" → ≤ 24.

C13. **Statuses downgraded.** "Pareto orbits = Θ(s)" is HEURISTIC (L3.5). "Linear-irreducibility
failure is explained by η-twins of large class-trace" is HEURISTIC. Imported Thm 17 (regulator
ceiling), Thm 22 table, Prop 5, Thm 4 were IMPORTED and (except the Δ = 57 certificate) not
re-verified. [Superseded by R4 (docs/12_R4.md): Thm 4, Prop 5 PROVED; Thm 22 re-run (C26); Thm 17 unusable as stated (C28).]

C14. **Search completeness.** `find_winner` / `largest_gram` on fixed class reps give LOWER bounds
for S(K,2), not S(K,2): classes reachable only through reps αξ² with ξ a non-unit are not explored
(rescaling a vector by a unit is harmless). E.g. our D = 33 search finds 2, imported complete
search finds 4; D = 19 ours 4 (winner on balanced reps), imported 6.

C15. **"At most 2 values per edge in every lattice computed"** (stated at hand-over). False in
general: ⟨1, γ⟩ in odd-period fields gives 3–4 values on one edge (D = 2, 10, 17, 26, 37, 41, 65).
True so far only for the extremal (s□ ≥ 4) lattices, and the right quantity is classes per edge.

C16. **"Stall at 6" (other analysis, 40 fields, Δ ≤ 348).** Their search was restricted to
unit-determinant frames and did not include D = 43, where S ≥ 8 (L6.2).

C17. **`lattice.realized_module` spanned Z[√D]·v_i, not O·v_i** (generators v_i, √D·v_i). For
D ≡ 1 (mod 4) that is an index-4 sublattice which is not an O-module. Fixed (generators v_i, ω v_i).
Affected (all lower bounds, but wrong as values): 07_data table C rows D = 5, 13, 17, 21, 29, 33,
37, 41, 53, 57, 61, 65 (e.g. D = 13, 21, 29, 53: 1 → 2; D = 57 orbit winner 4 → 6); C15's ⟨1, γ⟩
edge counts (D = 65: 4 values, not 3); the D = 33 orbit-plateau entry. Not affected: L3.1 (D = 19,
31; D = 57 used an explicit O-basis), L6.2, frame57, D ≢ 1 data. [test_realized_module_is_OK_module]

C18. **`lattice.edge_deltas` used a fixed 254-term continued fraction** — failed for period s > 60
(first at D > 300). Fixed (length from s). Found by the sails cross-check.

C19. **"Per-edge class count ≤ 2" (R3 working hypothesis, "would give s□ ≤ 2s") and "≤ 2 values per
edge in every lattice with s□ ≥ 4" (L6.3/C15).** Both REFUTED (L7.4): D = 82 has s = 1 and S = 4.

C20. **Do not compute S_free from maximal lattices only.** A free lattice may lie only in non-free
maximal lattices; R1 evaluates lattices maximal among FREE overlattices (L7.1). (Caught before
any value was recorded.)

C21. **"The det-2 family plateaus at 28, so 28 may be a ceiling" (L7.8 discussion).** The plateau is a
property of the Galois-symmetric slice only. The full det-class-2 maximum max_c n(c) (L8.3) exceeds it:
S ≥ 36 at D = 12511, 17539 (CERTIFIED), and it keeps growing for larger D (L8.5, L8.7).

C22. **C7's "lean toward boundedness" (already weakened by L7.8) is not supported.** Under (H),
S(K,2) ≥ max_c n(c) ≥ n̄ (L8.3), and both grow in the data. The dichotomy (L5.2) is still OPEN, but
the evidence now points to unbounded, slow growth.

C23. **Upper bounds from non-classical hulls are not attained.** For E = K(i), the bound 10 at D = 43
exceeds the complete value S = 8, and classical sublattices lose most classes (L8.6). Always state
which E and which integrality the bound refers to.

C24. **"S(K,2) ≥ N_E(K)/h(E), and growth needs N_E/h(E) → ∞" (L8.3, L8.7, roadmap R3) is the wrong normalisation.**
- n(c) lives on a subgroup of order h(−8D)/2, so the bound is 2Σ_c n(c)/h(−8D): h(K) drops out (L9.1).
- The N_E pigeonhole is a poor proxy (corr 0.60 with the truth). The multiplicity Σ_{m|N}χ_{−8}(m) matters, and its mean ∝ L(1, χ_{−8p}) largely cancels h(−8p).
- The governing quantity is ι/√p (L9.6), not "ι against h(−8D)". The L8.7 heuristic "n̄ ≍ (norm-indecomposables)/h(−8D)" is superseded.

C25. **Theorem 11.3 is for D prime only.**
- For composite D ≡ 3 mod 4, h(K) is even, N_{E/k2} is not injective on A, and ν(f) only bounds n(c) from above (12/12 sampled composite fields differ).
- Do not use the form model there; use the PARI scan (r2_scan.py).

C26. **Imported Thm 22 table, D = 22 ("2–3").** Wrong: a unit-determinant frame represents 4 classes, which equals S(Q(√22),2) (R4, L10.1). The table's "no unit-determinant frame" means no frame other than the trivial ⟨1, ε⟩, which exists whenever N(ε) = +1.

C27. **"(a)∩(b) is the irreducible core of question 1, by the Ramsey reduction" (01_problem).** Overstated.
- The Ramsey reduction (L3.4) holds for any set of distinct indecomposables and is empty for d = 2.
- The staircase it produces in degree d is not a real quadratic sail.
- No implication from the real quadratic binary case to degree d follows. The real quadratic binary case remains the natural first case, not a proven core.

C28. **Imported Thm 17 (regulator ceiling) as a usable bound.** Its error term E is unspecified, so as stated it is not a theorem. Use the PROVED s□ ≤ 12s ≤ 24 + 24.94·(Reg − log(√D − 1)) instead (L1.6).

C29. **"Isometry classes in the genus of a free lattice ↔ Shyr's H" (L2.2) without qualification.**
- Shyr's count is for lattices whose Clifford order is the maximal order O_E. A classical lattice has Tr C₀(M) ⊆ 2O_K (Proposition 13.4).
- So for E = K(i), D ≡ 3 mod 4 (det class 1), no classical lattice has Clifford order O_E; Picard groups of non-maximal orders are needed there.
- In det class 2 under (H) the count is h(−8D)/2 (Theorem 13.1).


C30. **"L1.4 (≤ 12 per edge) is the only per-edge bound known" (L7.4) and the constant 12 in s□ ≤ 12s (L1.5, L1.6, 01_problem).** Not sharp for the lattices of this repo.
- They are classical (B(M, M) ⊆ O), so T_δ is an integral lattice and its norm-1 vectors are orthonormal.
- Hence ≤ rd values per functional, so S(K,2) ≤ 4s, and S(K,2) ≤ 3s when N(ε) = +1 (Theorem 15.1, Corollary 15.2). Equality holds at D = 82.
- The kissing-number bound ½τ_{rd} applies only to non-classical lattices (Q(M) ⊆ O, B(M, M) ⊆ ½O).
- Likewise T(K) ≤ 3s (R6) becomes T(K) ≤ 2s.

C31. **"#{v : T_δ(v) ≤ t_d} is not uniform in the lattice" (L5.6).** Wrong. For any integral lattice of rank n, #{v : T(v) ≤ t} ≤ (2√t + 1)^n, by packing (Lemma 15.4). In degree d the field enters only through t(K) and the number of functionals Φ_t(K) (Theorem 15.5).

C32. **"t₃ ≤ 3 (IMPORTED Kala–Tinková)" (L5.6, docs/06_references.md).** Misattributed and false.
- Kala–Tinková treat simplest cubic fields, where min traces are 1 or 2. Tinková (2105.04204) shows min traces are unbounded in families of cubic orders.
- For maximal orders: t(K) = 4 at disc 3137 and t(K) = 5 at disc 14229 (complete scan to disc 20000).
- t(K) ≥ a in Thomas's family whenever Z[ρ] = O_K (Theorem 15.6). CERTIFIED for a ≤ 100, so sup t(K) ≥ 100.
- Whether t₃ = ∞ over maximal orders is HEURISTIC; the gap is infinitely many monogenic parameters.

C33. **"S(K,2) ≤ 3s when N(ε) = +1", "≤ 2r − 1 values per edge unless N(μ_E) = −1" (Cor. 15.2, L13.2), and "T(K) ≤ 2s".** Not sharp.
- A non-unit edge carries ≤ r values (Theorem 16.1, p-rank lemma). So S(K,2) ≤ 2s (s even) and ≤ 2s + 2 (s odd), and equality holds at s = 2. Also T(K) ≤ s + [s odd].
- Universal classical rank r: u_E ≤ r − 1 on non-unit edges (was 2r − 2).

C34. **Attributions in docs/15_R7.md.**
- "Not checked whether her family is this one" (§3.1) is wrong: Tinková 2105.04204 §5 treats exactly Thomas's family. Theorem 15.6(i),(iii) are special cases of her Prop. 5.3 / Cor. 5.5.
- "The orthonormal-frame form … above are ours" (§4) is overstated: the inequality of Theorem 15.1(a)/(c) is Kala–Tinková 2005.12312 Prop. 7.2.
- Ours: the equality case 15.1(b), the per-lattice s□ application, Theorem 16.1, and t₃ = ∞ for maximal orders (Theorem 16.6).
- L13.3's counts: see Kala–Yatsyna–Żmija 2302.12080 Thm 3.1 for the sharp C(r, 1) and C(r, 2).

C35. **"Indecomposables lie on the sail" in degree ≥ 3** (R8 §6.2 sketch).
- False. Kala–Man prove only sail ⇒ indecomposable; the converse holds only for d = 2.
- In degree 3 there are Σ_F (r_F − 1)A_F off-sail indecomposables (Lemma 17.5).
- Also REFUTED: the per-facet "m(α) ≤ r_F".

C36. **"S = κ□ only for the families n²−1, n²−4 and finitely many sporadic D (2, 33)"** (R8 §6.3).
- Incomplete. D = 2 belongs to κ□ ≤ 2, not to the sporadic list.
- Sporadic S = κ□ = 4 also occurs at D = 2145, 62985, 418285, 1038345, so finiteness is OPEN.

C37. **"½τ₄ = 12 values per edge" for non-classical lattices** (L1.4). Sharp only when Q_E ≤ 2. In general the bound is min(u_E + 1, p(Q_E)), with p = 3 on generic edges (Theorem 17.11).

C38. **R8 §3, "composite D fails because Φ is not injective (C25)".** Mis-stated. The lower bound does not need injectivity and extends to D = m·p. The real obstruction is that no small ramified prime is principal (Prop. 17.19), together with Theorem 17.18.

C39. **"Finiteness of sporadic S = κ□ = 4 is OPEN, data lean against it" (C36 / R9 §3).** Settled. There are infinitely many such fields, D_q = ((q−1)²q⁴−1)((q+1)²q⁴−1) (Theorem 18.7; PROVED modulo the IMPORTED Erdős–Hooley result).

C40. **The non-classical table p(4) = 6, p(6) = 4 (Thm 17.11) and "at most 7 values seen at Q_E = 2" (R9 §4).** Neither is sharp. The true maxima are 3 at Q_E = 4 and Q_E = 6, and 12 at Q_E = 2, attained at D = 187 (Theorem 18.9–18.10).

C41. **"Equality S = 2s only at s ≤ 2" (Cor. 16.2(c), C33).** False. S = 8 = 2s at s = 4 for D = 1393, 1705, 6285, 9430, 21073, 25955 (Theorem 19.2 data).

C42. **"N₂ ≤ 8 for Thomas fields" (R10 §6 item 1) and "other det classes never exceed det ρ" (R10 §3).** REFUTED beyond a ≤ 9. N₂(K₁₄) ≥ 9 and N₂(K₃₄) ≥ 10, from unimodular non-free lattices of det class outside {1, ρ}. The proved bound is N₂ ≤ 32 (Theorem 19.4), replacing 134.

C43. **The sporadic scheme "A ∈ {1, q² − 1}" (R10 §4).** Too narrow, and the conjecture was mis-stated. The proved condition is: B = (q² − 1)/A is a perfect square, or A = 1 and n ≥ 4 (Theorem 19.7). "D = 33 unexplained" is settled by Prop. 19.8.

C44. **S_nc ≤ 3s + 43 / 3s + 68 (Cor. 17.13).** Not sharp. The bounds are 3s + 27 / 3s + 48 (Theorem 19.9).

C45. **"S_nc ≤ 11 at s = 1; the edge symmetry forces 11 classes" (R9 §4).** False. S_nc = 12 at D = 362.

C46. **Theorem 18.10's "c ∈ {1, ½}" and "half-unit condition" at Q_E = 2.** c = ½ never occurs, and validity is a pure congruence on (A, B) (Theorem 19.11).

C47. **"Is S(K,2) bounded?" / "growth only under hypothesis (P)" (L5.2, L14.4, C22).** Settled: S(K,2) is unbounded unconditionally, S ≥ (s − 2)/4 on run families (Theorem 21.3). The invariant is the longest flanked constant run of the continued fraction. "S grows at most like log" readings of the R3 data are not supported: S ≥ s is certified up to s = 88.

C48. **"The sail vertices of one period are not jointly representable" (side remark in L5.2).** True for the small fields tested there, false in general: r + 1 consecutive vertices of a constant run are represented by one lattice (Theorem 21.1).

C49. **"S = 2s + 2 is not attained at s = 3 (maximum 6)" (R11 data).** False: S = 8 at D = 24701, 35113, 44581, 58145 (Theorem 20.2).

C50. **Thomas fields "N₂(K_a) ≤ 32" (Thm 19.4) and "rank ≤ 4 EMPIRICAL".** Superseded: rank ≤ 4 and ≤ 8 targets per cone are PROVED, N₂ ≤ 12 (Theorems 20.13–20.15). Do not use Hadamard/volume arguments here; the structure is the signature (4, 2) of the coefficient form p.

C51. **"S_nc ≤ 3s + 27 for odd s" (Thm 19.9).** Not sharp: 3s + 17 (Theorem 20.23). Also: do not state μ_EM = rad_Q(L_E) without gcd(n, Q_E) = 1.

C52. **"Few two-value edges" (R11/R12 data: m₂ ≤ 10) and the bound m₂ ≤ 2log₂Δ + 2 − log₂n without primitivity.** False: m₂ = s on D = (2^m + 1)(2^m + 9), and m₂ = 28 > 27.58 at D = 7081. "Frame points Ξ are nearly constant" is an artefact of the ε-symmetry.

C53. **"√d(v, w) lies below the sail for vectors on different edges."** False (half of all pairs fail); only the normalised form μ_E′μ_{E′}′d holds and it is vacuous.

C54. **Sporadic scheme "S = κ□ = 4 iff B square or (A = 1, n ≥ 4)" was EMPIRICAL in R11 §3.** Now PROVED (Theorem 20.18). The frame-level route via determinant classes is unnecessary: three classes force m² = B.

C55. **Theorem 21.5's certificates.** D = 160881, 811921 are instances of the conclusion (class conditions hold) but not of the squarefree hypothesis; and the import is Hooley-type density for cubic factors, not Erdős 1953.

C56. **"S = 2s not found for any s ≥ 5" and the "best S per period" table (docs/21_R13.md §5).** Superseded: S(K,2) = 2s at sixteen periods from 6 to 58 (docs/22_R14.md §5). The R13 table recorded lower bounds from incomplete scans.

C57. **"Mirror vertices have equal norms, so norm arguments give only ⌈(r+1)/2⌉ classes" (Theorem 21.3 remark).** The limitation is removed by ε ≡ ht + 2g + 2 mod squares (Lemma 22.2): all r + 3 run values are in distinct classes generically (Cor. 22.6), and limsup S/s ≥ 1 (Theorem 22.5).

C58. **R13 EMPIRICAL items "N(det M) is a square", "unimodular first member iff 3 | r except r ≡ 3 mod 12", "frames on all edges".** Now PROVED (Prop. 22.7).

C59. **"Infinitely many S = 2s needs squarefree values on the sparse J = 1 family" (docs/22_R14.md §7, end of docs/22a_limsup_proofs.txt; L20).** REFUTED: limsup S/s = 2 via unimodular overlattices of M_X whenever J = m² (Theorem 23.3). The 22a sentence "a unimodular ideal-type lattice forces J = 1" (tagged PROVED) is retracted: the overlattice M is Z[X]-stable with det ≡ ε. What remains true: M_X itself is unimodular iff J = 1 (Prop. 22.7).

C60. **"The governing invariant is the longest flanked constant run" (docs/21_R13.md §6, CLAUDE.md).** REFUTED as an upper-bound statement: Theorem 23.9 gives S ≥ s/3 with no flanked constant run. Runs, and more generally square-transfer stretches, remain the lower-bound mechanism. The R3 records show a single lattice collecting values from many unrelated short pieces (S/ln Δ = 4.4).

C61. **Author claims corrected by the R15 referees.**
- Growth: the ceiling "0.71 ln Δ for run constructions" is wrong; the correct ceiling is ≈ 1.04 ln Δ + O(1), and the R13 records reach 1.035. The constant is "every c < 0.2597", not "c = 0.2598".
- c > 1 certificates: 87 lattices with S = 2s, not 93; six give 2s − 2.
- Rank r: two "collision" examples were script artefacts (non-unimodular sublattices); on the true overlattices they give 4s.

C62. **R14 §6 certificate "N₂(K_a) ≤ 10 for a ≤ 46" (L20.6).** GAP: `scripts/r14/thomas/dom.py` never paired a domino with itself, so it omitted the "self-pairs" (w = −s_d(v)). It also used a floating-point prefilter. Both are fixed by the exact rerun `scripts/r15/thomas/domx.py`, which gives the same conclusion and maxima (docs/23_R15.md §6). In docs/22b, Cor. Q′ needs the witness ρd₀ for d₀.

C63. **R16 rank-3 author claims (docs/24a).**
- "Theorem 4.1 / Cor. 4.2 hold for s odd as well": GAP, odd s OPEN.
- The lower bound 2s + 1 cites F1/D4 only (not D3 or Thm 22.5).
- "s□ ≥ 2s + 2 forces orthogonally indecomposable" holds for s even; for s odd the threshold is 2s + 4.
- The hypothesis u_max = Δ^{o(1)} in Cor. 4.2(c) is unnecessary (referee).

C64. **R16 odd-period author claims (docs/24b).**
- Cor. 2.3 needs Z[y] = O_K (not "D squarefree") and covers classical lattices only. Its constant depends on P, so
  it does NOT give limsup_{s odd} S/s ≤ 3/2.
- Prop. 4.1: an extra hypothesis is needed, and the count is a lower bound "≥ #distinct classes", not "≤ 4r + 8".
- Lemma 3.1: "exactly 1/2" is proved only for O(1) blocks.
- Lemma 4.2 is EMPIRICAL/HEURISTIC beyond Thm 2.2.

C65. **R16 planes author claims (docs/24c).**
- Thm 3: "TᵀT = ζ(X)" is wrong; it is TᵀT = ζ(X)⁻¹.
- The R3 "pairwise generic" certificate (r3planes.py) tested one representative per class and only 5 of the 8 fields.
  It is replaced by the referee's complete enumeration, which gives the same conclusion.
- Cor. 8(b) overstates the Δ coefficient by a factor 2.
- "Every 3-value plane is constant-shape propagation" overstates: the chain is periodic and the values need not be
  consecutive.
- The k-plane bound holds for non-split planes only.

C66. **R15 Thomas wording "(2,2,2) configurations: 0" (docs/23_R15.md §6).** Read "no (2,2,2) configuration with
three distinct domino data": `domx.triples()` never links a domino to itself. Such configurations have a repeated
value, so N₂ is unaffected.

C67. **R16 cubic author claims (docs/24e).**
- The certificates for n ≥ 10⁶ were stated as certified, but rested on unexpanded PARI output, and "h = 1" is
  GRH-conditional. Now unconditional (referee mn.py); h = 1 is not used.
- Lemma 9 holds only for det X = −1.
- Lemma 10's consequence is HEURISTIC.
- The row "n = 202..210" is not certified.

C68. **"(M) is a quartic squarefree sieve, not provable" (docs/24e Cor. 8 status, docs/24_R16.md §5).**
Misdiagnosis: disc F_n = n·C(n), linear × cubic. Hooley (1967) handles it at odd p, and Dedekind at p = 2. (H) of
R16 stays conditional because of (N). Unboundedness of cubic N₂ no longer needs (H) (Theorem D of R17, L23.1).
"(M) ⟺ D squarefree" is false: (M) can hold with 4 | D.

C69. **C63 (R16: "Thm 4.1 / Cor. 4.2 for s odd" GAP).** Resolved by R17 Theorem A (half-windows cut at the unit
edge), with constant 2s + 24, not 2s + 20.

C70. **R17 author claim "S(K,3) = S(K,2) + 2" (s = 2 family).** WRONG in general. At s = 2, S(K,2) ∈ {2, 3, 4}, and
S(K,2) = 2 at D = 1835296275894, 137694, 164894, 188418. The correct statement is S(K,3) = 2s + 2 = 6 (≥ S(K,2) + 3
for almost all members). Also "2s + 1 is the maximum" (24a Cor. 1.3) refers to decomposable lattices only.

C71. **C65 "the k-plane bound holds for non-split planes only".** Lifted: split planes carry ≤ 2 classes (R17,
L23.5). Also, in R17 Prop. G2 the average constant is 4/h, not 8/h; in Prop. G4 the divisor bound is over n ≤ D;
the G3 empirical range is [0.109, 2.152].

C72. **R16 "2-paths of rest pairs force p(v_y, v_z) = ±1" (docs/24d).** This holds only when γ_yz is integral. At
a = 19 there are 8 non-integral 2-paths with c = ±4/7 (δ = (0,25,1)). C66 is closed for every a with pair data:
tri2.py handles repeated domino data.

C73. **R17 odd-shape author claims.**
- The exceptional set is ≪ T/log T (proved); "~T^{1/2}" is HEURISTIC.
- G2 counts values.
- The Conjecture G corollary is (s+11)/2.
- Do not quote "fixed shapes ≤ 3s/2" (24b Cor. 2.3) as sharp on generic t.

C74. **R17 "orthogonally indecomposable ternaries above 2s + 1 exist only at s ≤ 2" (25_R17.md §2, 25c referee line,
ledger L23.3 "(s ≤ 2 only)").** REFUTED by R18 Theorem E: S(K,3) = 12 = 2s + 4 at s = 4 for infinitely many K. L23.3's
"OPEN: > 2s + 1 for s ≥ 4" and 25c Lemma D's OPEN item now read "for s ≥ 6". Theorem E needs 2vᵢ² ≠ q, and its r = 2 case
is R15 Thm 23.3 (the separation lemma never applies at r = 2).

C75. **R17 Conjecture G (EMPIRICAL, 25b) and C73's "(s+11)/2 under Conjecture G".** Now PROVED (R18 Thm G′) and
unconditional (Thm C′); 25b Thm C's max(G2, c) simplifies to c + 1. The mechanism is integrality of det g_{iw} plus the right
angle (Lemma 1.3), not cone size. The "mirror equality type (q = c − 1)" in the R18 draft cannot occur.

C76. **R17 open items superseded by R18.**
- "N₂ ≫ log d_K needs (M) at c₁ = 1 or uniform Hooley; c₁ ineffective" (25d, 25_R17.md §1/§6): closed by the line family
  (Thm 4.1), effective and unconditional. R17 Theorem D stays correct. Lemma S's p-maximality hypotheses can be replaced
  by "p² ∤ disc" (Lemma 2.1).
- "No upper bound on cubic N₂ in terms of d_K": superseded by R18 Thm B. Do not state "N₂ ≪ log d per plane" as proved;
  Thm C has no log d factor.
- 25a §3 "(PN) would give max_G ≪ D^{1/4}": the bound holds unconditionally (R18 Cor B1). State (PN) with PP*
  (class-sharing pairs), not the raw PP.

C77. **L22.1 (second bullet) and docs/24_R16.md Cor 4.2(b): "2s + 1 ≤ S(K,3) on all but finitely many members of each
fixed-shape even-s family".** Too broad (extends C63): 24a Cor 4.2(b) proves it only for the CRT-generic F1/D4 shape
families. REFUTED for other shapes: S(K,3) ≤ 2s for all but finitely many members of the (4,1,2,1,4) family (R19 Thm F +
Cor F1; the family is infinite), CERTIFIED at D = 4129882, 4314806. The upper bound 2s + 20 is unaffected.

C78. **26e §6(a) / 26_R18.md §5: "non-maximal Clifford orders: Lemma F loses powers of N(𝔣)".** Retracted: Lemma F′ holds
with 𝔞 = N_{E/k}(𝔄O_E) and r ∈ Z≥1. Also wrong: "unimodular lattices / R15 overlattices lie outside Thm B" (they are rational
class, Lemma Q). The OPEN item is now "irrational det classes with N(det) = D^{o(1)} and large orthogonal defect".

C79. **R18 degree 4 (26a Part II, 26_R18.md §1): "the forced index from Q(√(AB)) must be shown not to shorten the
projection".** Misdiagnosis: A²B² = d_k² is discriminant, not index; under squarefree AB, tC the index is 1 (R19 Thm Q1).
The quartic record 61 is superseded by 197.

C80. **26d Cor 2.2(c)/(d), Part 3, 25b §4.4(b): "ratio > 1/2 needs t ∈ E_P; on E_P ∖ E_P′ up to s + 5 is not excluded".**
Superseded by R19 Thm H: off E_P′ ∪ Z_P (≪ √T), l ≥ 2 ⇒ r ≤ 1; values on both halves need Pell-sparse t.

C81. **R19 draft (27b §4): "whether S(K,2) ≪ R^θ (θ < 1) is OPEN".** False: S ≍ R on the R14/R15 bounded-quotient frame
fields (s = 58 record S/R = 0.49). Also: do not state "N₂ ≪ R requires I1" or "degree ≥ 4 has no upper bound" (Thm P).

C82. **27b Cor K(iii) / L25.2: "N₂ ≪ log² d on monogenic simplest cubics".** Superseded: N₂ ≤ 7 (classical), ≤ 37
(non-classical), unconditionally (R20 Thm S). Do not read this as a statement about the ledger's Thomas fields (C42), and do not
state "Theorem P is sharp in degree 3" or "unlike degree 2" (period-1 quadratic fields also have bounded S with R → ∞).

C83. **27_R19.md §3, 27c Cor F2, L25.3: "S(K,3) ≤ 14 = 2s + 2 on the m = 7 shapes; equality needs two split windows glued
(OPEN)".** Equality is impossible (R20 Thm G: the two orthogonal values share a square class): ≤ 13 = 2s + 1. Also "m ≤ 7 on 232
scanned shapes" is now PROVED for every shape (Thm X). The R19 draft line "G = I₂" analogue: in R20 Lemma X the restrictions are
only unimodular (≅ I₂, tr G = w), not equal to I₂.

C84. **R20 drafts (28e): "S(K,2) ≪ D^{1/3+ε} under GRH for every K"** holds only for D squarefree ≡ 2, 3 mod 4; and "every
existing lower-bound mechanism is O(log D)" is wrong: the R2/R3 class-group lattices are non-periodic (S ≥ 76, C60). Only
the PROVED mechanisms (runs, frames, square-transfer stretches) are O(log D) per stretch. Side note: 24b Lemma 4.2's
e(V) = V(V − a) is the c = 1 case of ℓ_P = V² − aV + 1 − c².

C85. **27a §7 (degree ≥ 5 plan): "normalise F(−u,v) = −v², F(0,1) = −1 for degree d".** Impossible for odd d
(F(−u,v) ≡ v^d f(0) mod u, v mod u = F_{m−2} ≠ ±1 for m ≥ 5); valid for even d only. Odd degree uses F(−u,v) = v·f(0),
f(0) = +1 (R20 Lemma 2). A y²-type perturbation cannot give the odd-degree sign pattern.

C86. **28c Cor G2 / 28_R20.md §3 / L26.3: "S(K,3) ≤ 2s + 1 on every s = 6 shape, conditional only on the splitness of
(3,2,2), (2,3,2), (3,3,1)".** The conditional is true but its hypothesis is false: non-split (3,2,2) and (3,3,1) windows exist
(R21 Thm N, CERTIFIED at D = 7431443, 78642363). Do not state "S(K,3) ≤ 2s + 1 on every s = 6 shape" or that 2s + 2 is excluded;
Thm X (≤ 2s + 2) and Cor G1 (≤ 2s + 1 on the 232 scanned shapes) stand. "m = 7 only for (6,1,5), (8,1,5), (10,1,5), (9,2,8),
(10,2,8)" (27c, 28c) holds for the scanned range u1 ≤ 10 only. Window counts are counts of values, not norm-1 vectors.

C87. **L25.5, L26.5, 28e Remark (b), CLAUDE.md: "unconditional θ < 1/2 OPEN; needs base-field-aspect equidistribution".**
Superseded: unconditionally S(K,2) ≪ D^{3/8+o(1)} (R21 Thm U, Cauchy–Schwarz on ideal pairs + extended-class count). L-function
input is needed only below 3/8.

C88. **24b Part 4 / 24_R16.md §2: "pscan/pscan2 … t ≤ 10^40 found admissible Pell points only for non-interior shapes and one
interior one".** WRONG (EMPIRICAL claim withdrawn): `scripts/r16/odd/pellsolve.py` never visits the orbits −b·U^j, b·U^{−j}
(j > 0), misses e.g. t = 3563049 for P = (9,10,10,9), and a corrected rerun finds further interior points at s = 11. No PROVED
result used pellsolve. 28d H1's "explains the R16 negative searches" is weakened: existence is common, small points are rare.

C89. **R21 drafts (29b): "Theorem V proves the 26b §4 per-pencil-plane bound" and "the R17/R18 run lattices are single
orbits in Theorem V's sense".** Both wrong as stated (bound is per relative-unit orbit; the runs use Θ ∈ K(√5)); "every existing
cubic construction is O(log d)" is HEURISTIC until the generalised Theorem V is written.

C90. **28a §1 HEURISTIC ("the sign of ζ₁ is a second-order effect") and 28a §3(a)–(b) / L26.1 ("no proved subfamily; no
subfield to absorb square factors of d_K").** Superseded: the root pattern is PROVED for the R21 family for all odd m ≥ 11
(ζ₁ < 0 forced exactly), and J = ζψR_F with disc f free of forced squares (misdiagnosis, cf. C79). The quintic record 13 is
superseded by 67. Do not claim unconditional unboundedness in degree 5 ((H5) OPEN).

C91. **29a Theorem 4 / L27.1 / Cor 5: "R_F = O_K" as a hypothesis of the layer lemma, and (H5) including irreducibility and a
norm test with no proved control.** Superseded (R22 Theorem 4′, Lemma I, Lemma N): index cube-free and ≤ v/37 suffices;
irreducibility is PROVED for m ≥ 31; the norm test fails for only v^{o(1)} values of t (given Δ_kl ≠ 0). The open hypothesis is now
(H5*). Do not state HNF(J) = (1, 1, v, v², v²/index) as a theorem (CERTIFIED on examples), nor "squarefree index makes the z3 step
automatic" without gcd(index, v) = 1.

C92. **C89 update / 29b Remark (ii): the run mechanism.** "The R17–R21 run values are O(log d)" is now PROVED (R22 Cor R1, single
λ^Z-orbits). "Every existing cubic construction has s□ ≪ log d" stays HEURISTIC (values off Ord^×e₁ uncontrolled). 30b Cor 5's
clause "N(vol M) > d²N(δ²) ⇒ no indecomposables" is WRONG for split E (Q(e₁) = 1 counterexample); valid for E a field.

C93. **C84, 26e/27e/28e scope notes (F6, "SCOPE FIX"): "upper bounds proved only for D ≡ 2, 3 mod 4".** Lifted (R22 Thm U*):
Theorem U, Thm B′, Cor B′1/B′2 and Thm G (GRH) hold for every squarefree D. 29e's "det(𝔞O_E) = 𝔞²𝔡_{E/K}/4" is a typo for 𝔞⁴𝔡/4.

C94. **29c / L27.3 "the m = 7 shape list (5 shapes)" and R21 referee "13 ≤ S ≤ 14 on F1 needs Thm F/X for D ≡ 1 mod 4".** For D ≡ 1 mod 4
all seven m = 7 shapes occur ((7,1,5), (9,1,5) added); Thm F/X is now PROVED there, and the F1 statement holds for CRT-generic members
only (C77). Do not state "non-split windows allow 14" (no candidate; det/Hasse fails at all 11 certified fields) nor "Siegel on norms
settles each shape" (odd part of degree 2).

C95. **29d Remark R3 / R21 referee next step: "two-parameter shapes of Richaud–Degert form give small t".** Qualify: uniform-in-r RD
structure forces |l| ≤ (e−1)/2 (Cor T1), and small regulator means large class number; points also need [Q_P] in one of ≲ τ(el)
target classes (HEURISTIC). The c = 4 family has no admissible points at all (CERTIFIED r ≤ 36).

C96. **30e §3 / L28.5 / CLAUDE.md: "θ < 3/8 OPEN in general; needs a per-class count with error ≈ √y".** Superseded (R23 Thm E_R,
U_R, Cor R): the per-class error is √(R·y) (not √y) and suffices; θ < 3/8 unless R_K ≥ D^{1/2−o(1)}, and h_K ≥ D^η ⇒
θ ≤ max(1/3, 3/8 − η/4) effectively. Only h_K = D^{o(1)} remains OPEN. Do not state "√(Ry) is optimal" (HEURISTIC).

C97. **30a / L28.1 / CLAUDE.md: "(H5*) (index ≤ v/37) and Δ_kl ≠ 0 HEURISTIC in general".** Superseded (R23 Lemma M, Thm 4″):
Δ_kl ≠ 0 PROVED on {−1} ∪ [1, K] for all odd m ≥ 11 (N₂ ≥ (m − 3)/2); the open hypothesis is (H5♮) (index cube-free ≤ v²/g(v)).
The bound m − 5 still needs the negative side (CERTIFIED m ≤ 401). "Factorisation route REFUTED" is too strong: unavailable at
m = 13, 17 (CERTIFIED), general m OPEN.

C98. **Do not use "run lattices have indecomposable values only on Ord^×e₁" (30b; allval.py EMPIRICAL at m = 17) as evidence for
s□ = O(log d).** It fails for R17-family members at m = 5 (R23 Thm RL2, CERTIFIED: 10 of 16 classes only off-orbit). The statement
is not shape-uniform; m ≥ m₀ OPEN; C92's HEURISTIC stays.

C99. **30c / C94 / R22 §3: "284 of 592 pairs not excluded at (14,1,5)" and "non-split windows fail (G1)".** The 284 reflected testing
N(F) only; with F(ε) ∈ K² all non-τ pairs are finite or impossible (R23 Thm Σ6). (G1) can hold for a non-split pair (CERTIFIED,
D = 2839830423); it is (G2) that excludes it. The 2-adic obstruction does not exclude (16,1,5)/X3. The genus formula of the R23 draft
of Prop Σ omitted +m/2.

C100. **30d / C95: "the c = 4 obstruction" (cause unspecified) and R23 draft claims.** The obstruction is not a genus obstruction for
the (G)+(S)-passing n ∈ {8, 40} (also −8, −40 at r = 1, 21): it is the ambiguous class of the Aurifeuillian factor d₁ in
Cl⁺[2] ∩ Cl⁺² (CERTIFIED, RD r ≤ 26). Do not state "same with f₋₈" at r = 6, 11, 16, 26 (genus fails there), an integer
factorisation A_r = C·U_r·V_r for general RD families, or A_r = 5d₁d₂ for r ≢ 1 mod 5. √A(1 + ε^k) is not narrowly principal.
