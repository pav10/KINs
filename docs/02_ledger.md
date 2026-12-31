# 02 — Results ledger (status-tagged)

Tags: PROVED (proof here) · IMPORTED (source given; "re-verified" if we checked) ·
CERTIFIED (exact computation, command given) · EMPIRICAL · HEURISTIC (gap named) · OPEN · REFUTED.
Notation as in 01_problem.md. Throughout M is integral: Q(M) ⊆ O, B(M,M) ⊆ O unless noted.

---------------------------------------------------------------------------------------------
## L0 Foundations

**L0.1 PROVED.** N_r(Q) = 1: the only indecomposable of Z_{>0} is 1 (n = 1+(n−1)).
The phenomenon is a degree ≥ 2 (units / partial order) effect.

**L0.2 PROVED (value-minimality; the primitive).** If α = Q(v) ∈ I(K), there is no
y ∈ M∖0 with Q(y) ⪯ α, Q(y) ≠ α.
*Proof.* Q(y) ≻ 0. α − Q(y) is a nonzero totally nonnegative element of K, hence totally
positive (a nonzero element of K has no zero conjugate), and lies in O. So
α = Q(y) + (α − Q(y)) is a decomposition. ∎
Also: distinct indecomposables are ⪯-incomparable.

**L0.3 PROVED (acute irreducibility).** If Q(v) ∈ I(K) then v ∉ {y+z : y,z ≠ 0, B(y,z) ⪰ 0}.
*Proof.* Q(v) = Q(y) + (Q(z) + 2B(y,z)) with both summands in O⁺. ∎
(So representing vectors lie in O'Meara's A(M); L0.2 is strictly stronger.)

**L0.4 PROVED (totally positive units are indecomposable).** If ε ∈ O^{×,+} and ε = β+γ,
β,γ ∈ O⁺, then βε⁻¹ + γε⁻¹ = 1 with βε⁻¹, γε⁻¹ ∈ O⁺; each has all conjugates in (0,1), so
norm in (0,1), impossible for a nonzero algebraic integer. ∎
(Supersedes a WRONG retraction issued during the project — see 03_corrections C9.)

**L0.5 PROVED (diagonal forms).** If M = ⊥ O v_i (or any orthogonal sum of rank-1 lattices
𝔞_i v_i), then Q(x) ∈ I(K) forces x in a single summand; hence s□(M) ≤ r.
*Proof.* Q(Σx_i) = ΣQ(x_i), a sum of ≥ 2 elements of O⁺ if two components are nonzero;
on one summand Q(ξ v_i) ∈ Q(v_i)(K^×)². ∎ Consequence: sums of squares are useless
witnesses; all content is in off-diagonal (non-split) lattices.

**L0.6 PROVED (per-field finiteness).** s□(M) ≤ κ□(K) < ∞ (κ□ finite: I(K) is finite modulo
O^{×,+}). Only uniformity is at issue.

**L0.7 PROVED (realizability for h = 1).** If an abstract Gram matrix G = (g_ij) over O of
rank ≤ 2, totally PSD, is realized by v_i ∈ K² (G = Gram(v_i)), then L = Σ O v_i is an
integral O-lattice of rank 2 whose values include all g_ii. If h(K) = 1, L is free.
(No pivot-integrality is needed; see pitfall P2.)

---------------------------------------------------------------------------------------------
## L1 Uniform partial bounds

**L1.1 PROVED (representation numbers; O'Meara 3.7 transplanted).** For α ∈ I(K):
r(α,M) := #{v : Q(v) = α} ≤ 2(2^{rd} − 1).
*Proof.* No representing v lies in 2M (Q(2u) = 4Q(u) = Q(u) + 3Q(u)). Let v, w represent α
with w ≡ v mod 2M, w = v − 2u, u ∉ {0, v}. Then Q(w) − Q(v) = −4B(v−u, u). Since v is
acutely irreducible (L0.3) and v = (v−u) + u with both parts nonzero, B(v−u,u) ⋡ 0, so
σ(B(v−u,u)) < 0 at some σ, giving σ(Q(w)) > σ(Q(v)) — contradicting Q(w) = Q(v). Hence each
nonzero coset of M/2M (2^{rd} − 1 of them) holds at most the pair ±v. ∎
**Scope:** bounds one value; does NOT bound s□ (L3.2).

**L1.2 PROVED (pincer).** v, w independent, α = Q(v), β = Q(w), b = B(v,w). If
N(α)N(β) ≤ N(𝔞)² then b = 0.
*Proof.* Strict Cauchy–Schwarz at each place on the definite plane: σ(b)² < σ(α)σ(β).
Multiply: N(b)² < N(α)N(β) ≤ N(𝔞)². If b ≠ 0, (b) ⊆ 𝔞 gives |N(b)| ≥ N(𝔞). ∎
**Corollary (norm window).** #{α(K^×)² : α ∈ Q(M)∩I(K), N(α) ≤ N(𝔞)} ≤ r, uniformly in K, d.
(Distinct classes ⇒ non-collinear representatives ⇒ pairwise orthogonal ⇒ ≤ r lines;
one class per line.)

**L1.3 PROVED (units).** At most r classes mod (K^×)² of totally positive units are
represented by an integral rank-r M. (L0.4 + L1.2 with N(α)N(β) = 1 ≤ N(𝔞)², 𝔞 ⊆ O.)
IMPORTED source of the regime: arXiv 2409.11082 (recovered mechanism).

**L1.4 PROVED (per-face lemma).** Let δ ∈ O^∨ (codifferent), δ ≻ 0, and
T_δ(v) := Tr_{K/Q}(δ Q(v)) on M (a Z-lattice of rank rd). T_δ is Z-valued (δ ∈ O^∨,
Q(v) ∈ O) and positive definite (δQ totally positive definite), so T_δ ≥ 1 on M∖0.
If Q(v) ∈ I(K) with Tr(δQ(v)) = 1 then v is a minimal vector of T_δ. Hence
#{α ∈ I(K) ∩ Q(M) : Tr(δα) = 1} ≤ ½ τ_{rd}  (τ_n = max kissing number of n-dim lattices;
τ_4 = 24, so ≤ 12 for binary/real quadratic). ∎
**Sharpened in R7 (L13.1, C30):** for CLASSICAL M (this repo's convention) T_δ is an integral lattice, its
norm-1 vectors are orthonormal, and the bound is rd (= 4 for binary/real quadratic), with equality only if
(M, T_δ) ≅ Z^{rd}, M unimodular and δO = O^∨. ½τ_{rd} is the bound for non-classical M only.

**L1.5 PROVED modulo IMPORTED structure (sail bound, real quadratic); sharpened in R7.** For K = Q(√D):
  s□(M) ≤ ½ τ_{2r} · s       (binary: s□(M) ≤ 12 s),  s = CF period of ω.
  R7 (L13.2): for classical M, s□(M) ≤ 2r·s, so S(K,2) ≤ 4s (≤ 3s if N(ε) = +1), attained at D = 82.
*Proof.* IMPORTED (Kala–Tinková 2005.12312 Prop 3.1; Blomer–Kala 1705.03671): indecomposables
lie on the edges of the sail; each edge E has δ_E ≻ 0 in O^∨ with Tr(δ_E α) = 1 for all α ∈ E;
edges modulo O^{×,+} number f = s/2 (s even) or s (s odd) — matching the verified count
ι = Σ_{edges} u_i (tests/test_rqf_indec.py). Since Q(εv) = ε²Q(v), every represented class has
a represented indecomposable on an edge from a fixed set of representatives modulo (O^×)²;
there are f·[O^{×,+} : (O^×)²] = s such edges (N(ε) = (−1)^s: index 2 iff s even). Apply L1.4
per edge. ∎
Note: independent of the partial quotients u_i, hence of ι = #indecomposables.
**Corollary.** Bounded period ⇒ bounded s□ (e.g. s = 2 ⇒ s□ ≤ 24).

**L1.6 UNUSABLE as stated (R4, docs/12_R4.md §4); clean version PROVED.** PROVED: s□(M) ≤ 12s ≤
24 + 24.94·(Reg − log(√D − 1)) [R7: S ≤ 4s ≤ 8 + 8.32·(Reg − log(√D − 1)), L13.2], via log ε ≥ (s − 2) log φ + log(√D − 1) (q_{s−1} ≥ F_s). The imported
volume form below has an unspecified error E, so it has no content; its 1/√N(𝔳M) main term is OPEN
and irrelevant to boundedness. Its "Cor 21.3" holds in lattice form, trivially (s = 1 ⇒ S ≤ 12 and
κ□ → ∞); the norm-proportion form is EMPIRICAL (≈ 1.35/√log D).
Original entry — IMPORTED, NOT re-verified (regulator ceiling; other analysis "Thm 17").
s□(M) ≤ V_2^d 2^{d−1} Reg(K) / √N(𝔳M) + E (volume count of vectors with N(Q(u)) ≤ Δ modulo
units). Consequence claimed there ("Cor 21.3"): the proportion of indecomposable classes γ with
αγ a norm from E = K(√−ε⁺) tends to 0 along D = t²+1. Verify before use (task R4).

---------------------------------------------------------------------------------------------
## L2 Exact reformulations (binary)

**L2.1 PROVED (frame criterion).** Let v, w ∈ M, α = Q(v) ≠ 0, b = B(v,w), β = Q(w),
δ = αβ − b² (≻ 0). For γ ∈ K:
  γ ∈ Q(Ov + Ow) ⟺ ∃ X, Y ∈ O: αγ = X² + δY² and X ≡ bY (mod αO).
*Proof.* αQ(xv+yw) = (αx + by)² + δy²; put X = αx+by, Y = y; conversely x = (X − bY)/α ∈ O
iff the congruence holds. ∎ (Applies to the sublattice Ov+Ow; M may be larger.)

**L2.2 IMPORTED (standard; Gauss/Dedekind/Clifford composition; Shyr 1977).** Binary M with
det class δ ↔ an ideal class [𝔞_M] of an order 𝒪 ⊆ E = K(√−δ) (CM, E/K cyclic); Q(M) = values
N_{E/K}(z)/N(𝔞_M), z ∈ 𝔞_M. Isometry classes in the genus of a free lattice ↔ classes counted by
Shyr's H = (h_E/h_K)·2^{1−t}/[U_E^0 : U_K^0] (t = # primes of K ramified in E).
[R5: valid when the Clifford order is O_E. For D ≡ 3 mod 4 with (H), the genus of ⟨1, ε⟩ has exactly h(−8D)/2 proper classes (Theorem 13.1, PROVED; consistent with H for t = 1, unit index 2). Classical det-class-1 lattices never have Clifford order O_E (Proposition 13.4, C29).] Care needed with
non-maximal orders, proper vs improper equivalence and Steinitz class (h(K) > 1).

**L2.3 PROVED given L2.2 (one fibre).** With Φ : I(K) → Cl(𝒪), α ↦ class of an ideal of
relative norm (α) (where solvable),  s□(M) = #{classes [α] with Φ-fibre meeting [𝔞_M]}:
the represented indecomposables of a binary lattice form one fibre of Φ.
⇒ **Uniform bound ⟺ sup over (K, δ, class) of fibre sizes (mod squares) is finite.**

**L2.4 PROVED (unit determinant).** If δ ∈ O^{×,+}, disc(O[√−δ]/O) = (−4δ) = (4), so E/K is
unramified outside 2·∞; local norm conditions away from 2 are automatic/congruence conditions
mod a power of 2. **But** the ideal-class condition lives in Cl(E), with h⁻(E) = Δ_K^{1/2+o(1)}
(Brauer–Siegel, since Δ_E/Δ_K = Δ_K·N(𝔡_{E/K}) and N(𝔡_{E/K}) | 16). So the class-placement
problem is NOT reduced to a finite 2-adic group (see corrections C10).

**L2.5 EMPIRICAL (IMPORTED data, re-verified for Δ=57); scope corrected by R4.** Among the 10 fields
D ≤ 100 with S ≥ 6, a unit-determinant frame attains S at D = 19, 43, 57, 67, but not at D = 31, 58,
86, 91, 94, 97 (data/r4_unit_frames.jsonl). Under (H) the R2/R3 record lattices do have det ∈ ε·K^{×2}
(docs/11_R3.md §6). Original entry: In every certified extremal example
(Δ = 33, 57, 76) the frame determinant is exactly δ = ε⁺ (the totally positive fundamental
unit). Re-verified: Δ=57, α1 = 10+3ω, α2 = 23+7ω, b = −(13+4ω): δ = 151+20√57 = η. Also
N(α1) = N(α2) in all three (4,4 / 4,4 / 9,9). No mechanism known.

---------------------------------------------------------------------------------------------
## L3 Closed routes

**L3.1 REFUTED — linear-irreducibility route. CERTIFIED.**
Hypothesis: every represented indecomposable class has a representative that is Z-linearly
irreducible in the trace lattice (M, Tr∘Q) (v not in the Z-span of trace-shorter vectors).
It would give s□ ≤ 2(2^{rd}−1) via O'Meara 3.18 (linear irreducibility descends to Z).
Counterexamples (h = 1; realized module L = ΣOv_i; exact HNF; `pytest -m slow`,
`scripts/experiments.py analyze 19:600 31:1400`, `frame57`):
- Q(√31): s□ ≥ 6 (value traces 12,34,56,490,902,1314), only [6+√31] linearly irreducible; n* = 20.
- Q(√19): 4 classes, 2 linearly irreducible; n* = 20.
- Q(√57), frame of L2.5: 6 classes, **none** linearly irreducible; n* = 11.
(n* = trace at which shorter vectors already Z-span the lattice.)

**L3.2 PROVED (mod-2M route cannot count classes).** A(M) is closed under multiplication by
units, hence infinite for d ≥ 2 (O'Meara 3.17 analogue fails); some coset of M/2M contains
infinitely many acutely irreducible vectors. L1.1 survives only for fixed values.

**L3.3 REFUTED — metric / spherical-code routes.**
(a) PROVED: the spectral route needs root discriminant < √2 — impossible (min is √5).
(b) PROVED in R4 (docs/12_R4.md §3, explicit family D = n² + 2, 1 − cos ≤ 2/(n − 2)); was IMPORTED (other analysis "Prop 5"): for every δ > 0 there are real
quadratic K, binary M, v, w representing indecomposables in distinct classes with trace-angle
cosine > 1−δ. Separation exists only at a pair-dependent place. Certified extremal vectors
have trace-angle cosines ≈ −0.98 (consistent).

**L3.4 PROVED in R4 (Ramsey reduction; was IMPORTED "Thm 4"; docs/12_R4.md §2).** If s□(M) ≥ R_{d(d−1)}(k), there
are k represented indecomposables forming a two-place staircase. Reduction only.
- The proof uses only that distinct indecomposables are incomparable (α − β is never ≫ 0); M plays no role.
- It is empty for d = 2.
- It does NOT reduce question 1 to real quadratic fields (C27).

**L3.5 HEURISTIC (Pareto / value-sail counts are Θ(s)).** Pareto-minimal vectors of the
conjugate pencil, modulo units, ↔ ∪_λ Min(Q_λ) over a torus of covolume Reg; breakpoints
hyperbolically O(1)-spaced ⇒ Θ(s) per period. Gap: the spacing claim is not proved. Moral
(robust): geometry-of-numbers counts of extremal value-vectors ignore the constraint that values
land on the FIELD sail; they cannot beat Θ(s).

**L3.6 CERTIFIED (growth is not governed by D or ι).** Period-2 fields, fan 1 + rα0
(α0 = u0+√D), traces in arithmetic progression, one shared δ: best found lattice represents
exactly 2 classes for ι = 8 (D=66) and ι = 12 (D=146). Consistent with L1.5.

---------------------------------------------------------------------------------------------
## L4 Data
See 07_data.md and 09_R1_complete.md. Headline (R1, CERTIFIED, complete): S(K,2) exactly for all
squarefree D ≤ 100; max 8, attained at D = 43, 67, 86 (s = 10). The IMPORTED complete values
D = 26 (S=2), 33 (S=4=κ□), 19 (S=6) are re-verified. The claim "S ≤ 6 for 40 fields up to
Δ = 348" (restricted to unit-determinant frames) is REFUTED (L6.2; also D = 67, 86 with
Δ = 268, 344).

---------------------------------------------------------------------------------------------
## L5 Open

**L5.1 RESOLVED in R6 (docs/14_R6.md): sup_K T(K) = ∞ PROVED (Theorem 14.2, D = n² + 3: T ≥ 1 + 2⌊log₉ 2n⌋), and T(K) ≤ 3s; so s_u is not uniform in any rank.** Original: L5.1 OPEN (rank-1 / unit-orbit core; IMPORTED "A7"). T(K) = sup_γ #{ξO : γξ² ∈ I(K)}.
Each line contributes 1 class mod (K^×)² but up to T(K) mod (O^×)². Prescribed-CF (Friesen-type)
constructions suggest sup_K T(K) = ∞, which would make s_u non-uniform already in rank 1.
EMPIRICAL support that square classes contain several unit orbits: κ□ < 2ι for D = 19 (10 < 14),
D = 31 (12 < 16) with N(ε) = +1.

**L5.2 SETTLED (R13, L19.1): S(K,2) is UNBOUNDED — PROVED unconditionally (Theorem 21.3: S ≥ (s − 2)/4 on explicit families; S ≤ 2s (+2) by R8). R14 (L20): limsup S/s ≥ 1 PROVED and S = 2s CERTIFIED at 16 periods up to s = 58. R15 (L21): **limsup S/s = 2 PROVED** (S = 2s infinitely often for every even s ≥ 4); S ≥ c log D infinitely often (c < 0.2597). OPEN: odd s (limsup ∈ [1/2, 2]) and upper bounds in terms of D. Original entry — central dichotomy [R8: S ≤ 2s (+2) PROVED; growth PROVED under (P), L14.4] (reformulated after L6.3; sub-question (i) settled by L7.4).**
Is S(K,2) bounded, or ≍ s? (Exact values: L7.2, 09_R1_complete.md.)
The earlier "faces-touched lemma" (one lattice meets O(1) edges) is contradicted by data:
extremal lattices meet all or almost all edges of a period (L6.3). What stays small is the number
of values per edge (≤ 2 in all data) and the collapse of values into classes.
Sub-questions: (i) per-edge CLASS count ≤ 2 (would give s□ ≤ 2s) — REFUTED, L7.4 (D = 82: 4 classes
on one edge orbit, S = 4 > 2s); (ii) collapse mechanism (L6.4);
(iii) a family with s□ → ∞. Side data: the odd convergents (sail VERTICES) of one period are not
jointly representable (max 2/3, 2/4, 3/5, 2/6 for D = 19, 31, 43, 46; lower-bound searches) —
represented indecomposables are mostly interior edge points, not vertices.

**L5.3 OPEN — bounded fibres of Φ (L2.3)** in the range N(α) ≤ Δ/4 ≪ h(E)^{1+ε}: below
effective Duke / Linnik / Duke–Schulze-Pillot; generic analytic input stops at Siegel.
HEURISTIC caution: κ□(K) can be ≍ Δ^{1/2+o(1)} and #classes in the genus ≍ Δ^{1/2+o(1)};
a *random* placement would give max fibre ≍ log H/log log H → ∞ slowly. So a uniform bound
needs STRUCTURE (sail geometry, L1.4), not just equidistribution. Data (max 6) suggests strong
structure.

**L5.4 RESOLVED for s = 1 (L15.2: h(K) parity and h > 1, plus square-norm accidents); OPEN for s ≥ 2.** Original: **L5.4 OPEN.** Which invariant separates Q(√26) (S = 2) from Q(√19) (S = 6)? Same h = 1,
h⁺ = 2, 2 ramified. (IMPORTED data.)

**L5.5 PROVED for the genus of ⟨1, ε⟩ (D ≡ 3 mod 4, (H); docs/13_R5.md Theorem 13.3); OPEN for other genera.** Original: Genus average: Σ_{M' ∈ gen(M)} s□(M') ≤ κ□(K)·max_α #{ideals of E of norm (α)}
(each class may be hit by several genus classes) — divisor-type factor Δ^{o(1)}. Make precise
with Shyr's H (L2.2) and compare with computed maxima.

**L5.6 RESOLVED in R7 (docs/15_R7.md, L13): the per-functional count IS uniform (C31); "t₃ ≤ 3" REFUTED (C32);
t₃ ≥ 100 CERTIFIED; t₃ = ∞ HEURISTIC.** Original (retracted parts struck): L5.6 OPEN (higher degree).
t_d := sup of min_{δ ∈ O^{∨,+}} Tr(δα) over indecomposables of degree-d fields (t_2 = 1; ~~t_3 ≤ 3 IMPORTED
Kala–Tinková~~). If t_d < ∞ then L1.4 generalizes with ½τ_{rd} replaced by #{v : T_δ(v) ≤ t_d} — ~~but that
count is not uniform in the lattice~~ (it is: ≤ (2√t + 1)^{rd}, Lemma 15.4).

---------------------------------------------------------------------------------------------
## L6 Findings of the hand-over session (exact method)

**L6.1 PROVED (exact, cap-free evaluation of s□(M), real quadratic).** For each sail edge E (reps
modulo (O^×)², s of them) with functional δ_E ∈ O^{∨,+}, Tr(δ_E·E) = 1:
  {indecomposables represented by M} ∩ (edge E) = {Q(v) : v ∈ M, T_{δ_E}(v) = 1}.
⊆ by L1.4. ⊇: if T_δ(v) = 1 and Q(v) = β+γ with β, γ ∈ O⁺ then Tr(δβ), Tr(δγ) ∈ Z_{≥1}
(δ ∈ O^{∨,+}), sum ≥ 2 — contradiction; so Q(v) is indecomposable (and lies on E).
Hence s□(M) = #classes of ∪_E {Q(v) : T_{δ_E}(v) = 1}: finitely many norm-1 vectors of s
positive-definite rank-4 Z-lattices. Implemented: `lattice.edge_deltas` (computes δ_E from
Tr(δα_i)=1, Tr(δα_{i+1})=0 and ASSERTS δ_E ≻ 0, δ_E ∈ O^∨ — a computational check of the
imported KT Prop 3.1 for every D run), `lattice.exact_sq_classes` (exact LLL + Fincke–Pohst
with cap 1). Agrees with capped enumeration where the cap suffices; exposes cap failures (D = 43:
cap 3000 finds 6 classes, exact finds 8).

**L6.2 CERTIFIED (S(Q(√43),2) ≥ 8; = 8 exactly by R1, L7.2).** Winner on balanced class reps (`find_winner`), realized
L = ΣOv_i in the ambient form Gp = [[7+√43, −2], [−2, 7−√43]] (det Gp = 2). L is integral,
positive definite, Z-trace-Gram determinant 29584 = 172², i.e. N(𝔳L) = 1. Represented classes
(exact): 7−√43, 1541−235√43, 47207−7199√43, 10731517−1636541√43 (norm 6);
105−16√43, 282−43√43, 730938−111467√43, 1963743−299468√43 (norm 17); pairwise inequivalent mod
(K^×)². Values touch 10/10 edges (per-edge counts 1,1,2,1,1,1,1,2,1,1).
Command: `python3 scripts/scan_exact.py 43 43 600 /tmp/o.jsonl` or see tests (slow).

**L6.3 CERTIFIED (edges touched; per-edge counts).** Exact per-edge value counts:
D = 19 (orbit-rep winner): [1,2,1,1,2,1] → 6 classes, 6/6 edges; D = 31 (balanced):
[1,2,1,0,1,2,1,0] → 6 classes; D = 43: 10/10 edges, 8 classes; D = 57 frame (L2.5):
[2,2,2,2,2,2] → 6 classes, 6/6 edges; D = 46 best found: 8/12 edges, 4 classes.
EMPIRICAL claim "≤ 2 values per edge in every lattice with s□ ≥ 4" — REFUTED by L7.4 (D = 82, D = 58).
Diagonal lattices ⟨1, γ⟩ in odd-period fields carry up to 4 values on one edge (all in ≤ 2
classes): D = 2, 10, 26 (s = 1) give 3–4, D = 17, 37, 41 give 3, D = 65 gives 4 (recomputed after
C17; the stored data/scan_exact.jsonl rows for D ≡ 1 mod 4 are on Z[√D]-sublattices).
These extra values are indecomposable SQUARES ξ² (ξ non-unit) — the rank-1 core L5.1 in action.

**L6.4 EMPIRICAL (shape of extremal lattices).** Two patterns: (i) det = η (tp fundamental
unit): D = 19 winner (det 170+39√19), imported Δ = 33, 57, 76; (ii) Galois-self-conjugate
ambient frames [[α, b], [b, α']], b ∈ Z, det = N(α) − b² = 2 (D = 22, D = 43). In D = 57 the 12
values form 6 classes: values from different edges coincide mod (K^×)² (ratio ξ², ξ ∉ O^×,
equal norms) — the collapse mechanism behind small s□ is "value pairs across edges", not
"few edges".

**L6.5 PROVED (no realizability gap for lattices).** If G = (g_ij) ∈ M_k(O) is totally PSD of
rank 2 with a positive-definite principal 2×2 block, then v_i := coordinates of row i w.r.t. that
block realize G in (K², block form), and L = ΣOv_i is an integral positive-definite binary
O-lattice with Q(v_i) = g_ii. (Rank 2 ⇒ g_ij = g_{i,P} G_P^{-1} g_{P,j}.) Freeness (h(K) = 1) is only
needed if one insists on free lattices / binary FORMS.

---------------------------------------------------------------------------------------------
## L7 R1 — complete computation (docs/09_R1_complete.md, src/complete.py)

**L7.1 PROVED (R1 theorem).** S(K,2) = max over frames f = (α, β, b) (α, β indecomposables mod
(O^×)² in distinct classes, b ∈ O, αβ − b² ≻ 0) of max s□(M) over the maximal integral overlattices
M of L_f; S_free(K,2) (free lattices = binary forms) likewise over lattices maximal among FREE
integral overlattices. Overlattices = isotropic O-submodules of O²/G_fO² (p-primary parts
orthogonal). Proof: 09 §1. Uses L6.1 (hence KT Prop 3.1, IMPORTED; re-verified computationally
for all squarefree D ≤ 3000 against the independent `sails` package, 09 §3.7).

**L7.2 CERTIFIED (exact values).** S(K,2) and S_free(K,2) for all 60 squarefree D ≤ 100 (09 §4,
data/complete_S.jsonl; `python3 scripts/complete_S.py out.jsonl --range 2 100`). max = 8, exactly at
D = 43, 67, 86 (s = 10). Re-verifies the IMPORTED D = 26 → 2, 33 → 4, 19 → 6.

**L7.3 CERTIFIED (lattices ≠ forms).** S_free < S for D = 51 (2 < 4), 58 (4 < 6), 66 (2 < 4),
82 (2 < 4), 85 (2 < 3), 91 (4 < 6); h(K) = 2, 2, 2, 4, 2, 2. For h(K) = 1 they coincide.

**L7.4 CERTIFIED (REFUTES "≤ 2 classes per edge", R3, and L6.3's "≤ 2 values per edge if s□ ≥ 4").**
Q(√82) (s = 1): a maximal integral, non-free lattice (frame [[10−√82, −4], [−4, 10+√82]] glued with
x = (7+√82/2, 7−√82/2); values 10−√82, 154−17√82, 46−5√82, 118−13√82) represents 4 classes, all on
the single edge orbit; S = 4 > 2s. Q(√85) (s = 1): S = 3. Q(√58): an
s□ = 6 lattice with 4 values on one edge. Also for binary FORMS: 3 classes on one edge occur for D = 73, 89, 97 (h = 1, all lattices free).
Hence s□ ≤ 2s is false; the per-face bound L1.4 (≤ 12 per
edge) is the only per-edge bound known [superseded in R7: ≤ 4 per edge for classical M, attained at D = 10, 26, 58, 65, 74, 82, 85
(L13.1); ≤ 3 when s is even, and the data show ≤ 2 there]. Over every maximal lattice, D ≤ 100: classes on one edge reach 3 (D = 73, 74, 85, 89, 97)
and 4 (D = 58, 82); never more. Per-edge maxima over every maximal lattice:
data/edge_stats.jsonl (`scripts/edge_stats.py`).

**L7.5 EMPIRICAL.** S(K,2) is not monotone in s (s = 2 fields reach 4; s = 12: 4; s = 16: 6) and
S ≥ s occurs only for s ≤ 6 (D ≤ 100). Long periods: 09 §6.

**L7.6 EMPIRICAL (shape of extremal lattices).** In 20 of the 25 fields D ≤ 100 with S ≥ 4 the first
extremal frame found is Galois-self-conjugate [[α, b], [b, α′]] with b ∈ Z (including D = 43, 67, 86,
det = 2, 8, 8); among these first extremal frames, unit determinant (L2.5) occurs only for
D = 33, 41, 61, 71. Supports R2.

**L7.7 CERTIFIED (Galois-symmetric frames, exact over that class).** S_sym(K) := max s□ over the
maximal integral overlattices of frames [[α, b], [b, α′]], α ∈ I(K), b ∈ Z (complete.symmetric_S;
data/symmetric_S.jsonl). D ≤ 100: S_sym = S in 21 of the 25 fields with S ≥ 4 (all of D = 43, 67,
86, 82, 58, 91, 19, 57); S_sym < S for D = 31 (4 < 6), 89 (4 < 5), 94 (4 < 6), 97 (4 < 6). So the
symmetric case (R2) is the typical extremal shape but not the only one.

**L7.8 CERTIFIED (lower bounds well above 8).** The det-2 Galois-symmetric frames
G_{a,b} = [[a − √D, b], [b, a + √D]], D = a² − b² − 2 (the extremal shape for D = 19, 22, 38, 43, 46, 58,
73, 82, 862), glued to their maximal integral overlattices, give
  S(Q(√3931),2) ≥ 24 (a = 63, b = 6, s = 130, free),
  S(Q(√691),2) ≥ 20 (a = 27, b = 6, s = 38),  S(Q(√823),2) ≥ 20 (a = 35, b = 20, s = 44),
  also 20 for D = 1303 (s = 52), 1579 (s = 70); 16 for D = 739; 14 for D = 331; 12 for D = 862.
The D = 691, 823 witnesses are FREE (binary forms). Certificates: data/certificates/*.json
(vectors, values; `scripts/certify_lattice.py D a b`; re-verified by test_stored_certificates and,
independently, indecomposability by `sails` and square classes by PARI nfroots).
Scan: `scripts/family_det2.py out.jsonl 5000` (data/family_det2.jsonl). For D ≡ 2, 3 (mod 4) 2 ramifies
and the index-2 glue makes M unimodular (𝔳M = O) — the unit-determinant pattern L2.5.
Family records (D ≤ 20000, 5354 lattices in 3766 fields): 6, 8, 10, 14, 20, 24, 28 at D = 19, 43, 271,
331, 691, 3931, 5419; **S(Q(√5419),2) ≥ 28** (a = 89, b = 50, s = 122, free; certificate
D5419_det2.json). After D = 5419 no family lattice exceeds 28 (28 recurs at D = 12919, 17431, 17491;
max per D-block of 2500: 20, 24, 28, 22, 24, 28, 28, 20; per s-block of 50: 20, 20, 28, 28, 28, 12, 20)
— EMPIRICAL plateau of the det-2 family at 28 for D ≤ 20000. Says nothing about S(K,2) beyond the family. Complete runs (R1): S = 8 for D = 478, 958 (s = 36), 718 (s = 40); S = 12 for D = 862 (s = 40),
attained by the family lattice — the family gives the exact maximum there.
Consequence for L5.2: the D ≤ 100 maximum 8 is not a ceiling; the "lean toward boundedness" (C7)
is not supported. Within the family the growth in s is irregular (several s ≥ 40 fields give ≤ 8).

---------------------------------------------------------------------------------------------
## L8 R2 — the mechanism: indecomposables as norms from E = K(√−2)  (docs/10_R2.md)

Setting: D ≡ 3 (mod 4), E = K(√−2); hypothesis (H): 2ε ∈ (K^×)² (true for all primes D ≡ 3 mod 4,
CERTIFIED for the 1136 primes ≤ 20000).

**L8.1 PROVED (Lemma 10.1).** O_E = O_K ⊕ 𝔭^{-1}√−2, so Tr_{E/K}(O_E) = 2O_K. Under (H), O_E = O_K[√−ε] = the
Clifford order of a unimodular det-ε lattice. (PARI integral bases agree for all 609 squarefree
D ≡ 3 mod 4 ≤ 3000.)

**L8.2 PROVED (Theorem 10.2).**
- (a) Ideal lattices (𝔄, N_{E/K}/n) are classically integral, in det class 2.
- (b) Every integral M with det M ∈ 2(K^×)² embeds via ψ(v) = B(e,v) + √−d·(e∧v) into its integral hull (ψ(M)O_E, N/Q(e)).
- (c) Under (H), s□(𝔄, N/n) = n([𝔄]^{-1}) := #{[γ] : some integral 𝔅 in that class has 𝔅𝔅̄ = γO_E}.

**L8.3 PROVED (Cor. 10.3).** Let S_E(K) = max s□ over det class 2.
- S_E(K) ≤ max over (𝔫₀, c) of n_{𝔫₀}(c), where 𝔫₀ is the inert part (no hypothesis needed).
- Under (H): S(K,2) ≥ S_E(K) ≥ max_c n(c) ≥ n̄ := Σ_c n(c)/h(E) ≥ N_E(K)/h(E).
- S_E(K) = max_c n(c) is CERTIFIED for D = 43, 691, 5419, 12511, 17539, 19231.

**L8.4 CERTIFIED (validation).**
- n(c_M) = exact s□ for all 742 det-2 family lattices with (H) (D ≤ 20000).
- exact ≤ model for all 727 without (H).
- Exact = n(c) for 10 ideal lattices (10 classes) at D = 5419.
- Every s□ is even under (H) (multiplication by θ = √−ε pairs [γ] and [γε]).

**L8.5 CERTIFIED (new records, binary forms).**
- S(Q(√12511),2) ≥ 36, S(Q(√17539),2) ≥ 36, S(Q(√19231),2) ≥ 34.
- S(Q(√44851),2) ≥ 40, S(Q(√61051),2) ≥ 48, **S(Q(√98179),2) ≥ 52** (scan of all 6040 fields with (H), 20000 < D ≤ 100000).
- Certificates: data/certificates/D*_ideal.json. These exceed the det-2-family plateau 28 (L7.8): the family is the Galois-symmetric slice and attains max_c n(c) in only 204 of 583 fields.

**L8.6 CERTIFIED (det class 1 is weak for classical lattices).**
- E = K(i) has non-classical ideal lattices, since (1+√−D)/2 ∈ O_E has trace 1.
- Their hull bounds are 44 (D = 5419) and 56 (D = 17539), but the classical sublattices represent at most 10 (D = 5419).
- For D = 43 the K(i) bound 10 exceeds the complete value S = 8.

**L8.7 EMPIRICAL / HEURISTIC (growth).**
- Records of max_c n(c) rise: 8, 12, 20, 24, 28, 36 (D ≤ 20000), 38 (30871), 40 (44851), 48 (61051), 52 (98179).
- n̄ grows like about 9 → 12 for D ≈ 10^4 → 10^5.
- Heuristic: n̄ ≍ (norm-indecomposables)/h(−8D) grows like a power of log D on suitable D. That would make S(K,2) unbounded by L8.3.
- Gap: an unconditional lower bound for N_E(K)/h(E) along an infinite family.

**L8.8 EMPIRICAL (shape).**
- All 146 fields D ≤ 10^5 with max_c n(c) ≥ 36 have D prime ≡ 3 (mod 4).
- Every record field has cyclic Cl(E).
- Every certified witness is a free ideal lattice of det ε·(K^×)².
- So "S ≥ C" examples have one shape: the best ideal class of K(√−2) over a prime D ≡ 3 (mod 4).

---------------------------------------------------------------------------------------------
## L9 R3 — elementary model over Q(√−2p), records to 10^7, growth status  (docs/11_R3.md)

**L9.1 PROVED (Theorem 11.1; Herglotz and class field theory IMPORTED).**
- Under (H): h(E) = h(K)·h(−8D) (unit index 2 via θ).
- n(c) is supported on A = ker(Cl(E) → Cl⁺(K)), with |A| = h(−8D)/2.
- Hence S(K,2) ≥ max_c n(c) ≥ 2Σ_c n(c)/h(−8D) ≥ 2N_E/h(−8D). This replaces N_E/h(E) of L8.3: h(K) drops out.
- Herglotz checked against PARI for 4055 + 4808 fields.

**L9.2 PROVED (Lemma 11.2).**
- #{𝔅 : 𝔅𝔅̄ = γO_E} = Σ_{m|N(γ)} χ_{−8}(m) for indecomposable (hence primitive) γ.
- So γ counts in N_E ⇔ N(γ) is represented by x² + 2y².
- Also PROVED: (H) ⇔ some Q_k = 2 in the CF of √D; N(β_{j,t})·Q_{j+1} = D − u² (Lemma 11.0).

**L9.3 PROVED (Theorem 11.3; genus theory IMPORTED).** For D = p ≡ 3 (mod 4) prime:
- N_{E/k2}: A → Cl(−8p)² is a bijection with n(c) = ν(N_{E/k2}c);
- ν(f) := #{[γ] : f represents the norm of a member γ₁ ∈ N_E}.
- So max_c n(c) = ν*(p) is computable with binary forms of discriminant −8p, with no class group of E (no GRH).
- CERTIFIED: equal to the PARI value for all 4808 primes ≤ 10^5, and multiset-equal in 50 sampled fields.
- For composite D (h(K) even) ν is only an upper bound.

**L9.4 PROVED (Cor. 11.4).** For f ∈ Cl(−8p)² with g² = f and 𝔟 ∈ g, the lattice (𝔟O_E, N/N𝔟) is integral with s□ = ν(f).
- Certificates (`scripts/certify_form.py`, pure Python) carry edge-functional witnesses δ (δ ≫ 0, Tr(δO) ⊆ Z, Tr(δγ) = 1), which prove indecomposability directly.
- Cost: 4 s at p = 98179, 36 s at p = 814531.

**L9.5 CERTIFIED (records, free binary lattices of det ε, data/certificates/D*_form.json).**
- S(Q(√294319),2) ≥ 56, S(Q(√636931),2) ≥ 60, **S(Q(√814531),2) ≥ 64**.
- These are the maxima of max_c n(c) over all primes p ≡ 3 mod 4 up to 10^6.
- Results for (10^6, 10^7]: L9.8.

**L9.6 EMPIRICAL (growth, 39322 primes ≤ 10^6).**
- Mean ν* rises linearly in ln p, by ≈ 2.8 per unit: 10.5 at ln p ≈ 7, 18.0 at 10, 28.2 at 13.5.
- avg_A n(c) = (3.34 ± 0.55)·ι/√p, with corr 0.97. log avg = 1.40 + 0.85 log(ι/√p) − 0.18 log L(1, χ_{−8p}), R² = 0.976.
- Every record field has h(Q(√p)) = 1.
- Zagier (Σa_i = T/2) and Hirzebruch (Σa_even − Σa_odd = 3h(−p)) hold for all 30606 h = 1 primes ≤ 10^6, and h(Q(√p)) is odd for all 39322.

**L9.7 OPEN (R3 target).** Growth along an explicit family is NOT proved. Proposition 11.5:
- ν* ≤ 12s, so growth needs s → ∞;
- ν* ≥ 2πN_E/(√(8p)(log 8p + 2)) unconditionally;
- for h(Q(√p)) = 1, ι = T(p)/4 − (3/2)h(−p).

A proof needs two inputs, neither available:
- (G1) infinitely many p with ι/√p → ∞. For h = 1 primes this is Gauss's class-number-one problem, and no explicit family has ι/√D → ∞.
- (G2) a mean-value lower bound for Σ_{m|N}χ_{−8}(m) over the norms of the principal cycle.

The governing invariant is ι/√p, not s and not h(E).

**L9.8 CERTIFIED (10^6 < p ≤ 10^7, sample).**
- Exact ν* for the 200 primes with the largest ι/√p (from a CF-only pass over all 293076 primes ≡ 3 mod 4 in the range) and for 400 random ones.
- **S(Q(√7956859),2) ≥ 76** (certificate D7956859_form.json.gz) and S(Q(√9414211),2) ≥ 76. ν* = 76 also at p = 9659731, 9716851, 9855871.
- Top-200 mean 66.1; random mean 34.3, consistent with L9.6. All top-200 fields have h(Q(√p)) = 1.
- Not a complete search of the range.

---------------------------------------------------------------------------------------------
## L10 R4 — the imported claims re-checked  (docs/12_R4.md)
- **L10.1 CERTIFIED (Thm 22 table).**
  - Non-trivial unit-determinant frames (excluding ⟨1, ε⟩) reproduce the imported table, except D = 22: the frame (5 − √22, 61 − 13√22, b = −14 + 3√22) with det ε^{−1} represents 4 classes (C26).
  - The restriction attains the complete S in 37 of the 60 fields D ≤ 100.
  - `scripts/r4_thm22.py`, data/r4_unit_frames.jsonl.
- **L10.2 PROVED.** Thm 4 (L3.4), with a 3-line proof. Prop 5 (L3.3(b)), via an explicit family.
- **L10.3 PROVED / UNUSABLE.** Thm 17 (L1.6): the clean regulator ceiling is proved; the stated volume form is unusable.
- **L10.4 PROVED / EMPIRICAL.** Cor 21.3 is proved in lattice form and empirical in norm-proportion form.

---------------------------------------------------------------------------------------------
## L11 R5 — the genus of ⟨1, ε⟩  (docs/13_R5.md)
Setting: D ≡ 3 (mod 4) with (H), E = K(√−2), A = ker(Cl(E) → Cl⁺(K)).
- **L11.1 PROVED (Theorem 13.1).**
  - gen⟨1, ε⟩ = {M_𝔄 : [𝔄] ∈ A}, with proper classes ↔ A, so h(−8D)/2 of them.
  - O⁺(M) = {±1} for every M in the genus, so Siegel weights are uniform.
  - Isometry classes = (|A| + |A[2]|)/2.
  - Inputs IMPORTED: the module structure of lattices over their Clifford order, and local class field theory.
- **L11.2 PROVED (Theorem 13.3).**
  - Σ_gen s□ = Σ_c n(c) = Σ_{[γ]} r(γ) ∈ [N_E, Σ_γ Σ_{m|Nγ} χ₋₈(m)], and avg_gen s□ = 2Σ/h(−8D).
  - For p prime this is the R3 quantity "avg" (≈ 3.3·ι/√p, EMPIRICAL).
- **L11.3 PROVED (Proposition 13.4).**
  - The Clifford order of a classical M lies in {Tr ∈ 2O_K}.
  - In det class 1 (E = K(i), D ≡ 3 mod 4) the Clifford order is never O_E, so the classical genera there are governed by non-maximal orders.
  - In det class 2 there is no obstruction.
- **L11.4 CERTIFIED (`scripts/r5_genus.py`).**
  - For all 30 primes p ≡ 3 mod 4 below 200, the represented-class sets of the unimodular det-class-2 lattices found by R1's complete enumeration equal the form-model sets S(f).
  - Some genus classes have s□ = 0 (e.g. at p = 47, 79, 167).
- **L11.5 CERTIFIED / EMPIRICAL (average vs maximum).**
  - For D ≤ 100 with (H), the genus max equals S(K,2) in 11 of 14 fields. It misses at D = 31, 51, 71, whose extremal lattices have det class 9+√31, 3, 1.
  - max/avg is 1.0–1.8 for D ≤ 100, and its mean grows 2.6 → 3.7 over primes ≤ 10^6.

---------------------------------------------------------------------------------------------
## L12 R6 — indecomposable squares; T(K) → ∞  (docs/14_R6.md)
Setting: D ≡ 2, 3 (mod 4) squarefree, O = Z[√D].
- **L12.1 PROVED (Lemma 14.1; converse IMPORTED via t₂ = 1).** Exact witness test.
  - For α = x + y√D ≫ 0 primitive with y > 0, take m ∈ [1, x] with my ≡ −1 (mod x). Then α is indecomposable iff m·σ₂(α) < √D, and δ = (b√D − m)/(2√D) is the witness.
  - Corollary: primitive α ≫ 0 with N(α) < 2√D is indecomposable.
- **L12.2 PROVED (Lemma 14.3).** ξ² is primitive iff gcd(N ξ, 2D) = 1.
- **L12.3 PROVED (Proposition 14.4).** T₁(K) := #{ξO : ξ² ∈ I} is computed in O(s) from the CF.
  - 1 + #{small principal ideals of norm² < 2√D} ≤ T₁ ≤ s.
  - T(K) ≤ 3s, via the rank-1 per-face lemma on (𝔟₀⁻¹, γ₀x²). [R7: T(K) ≤ 2s, the lattice is classical (L13.2).]
  - CERTIFIED: T₁ agrees with FieldData for all 612 fields D < 1500.
- **L12.4 PROVED (Theorem 14.2; squarefree values IMPORTED).** D = n² + 3 (n even, 3 ∤ n): T ≥ 1 + 2⌊log₉(2n)⌋ → ∞.
  - Corollary 14.5: sup over K and integral rank-r M of s_u(M) = ∞ for every r ≥ 1.
- **L12.5 CERTIFIED / EMPIRICAL.**
  - Records of T₁ for D ≤ 2·10⁵: 3, 7, 13, …, 67 (D = 156979, s = 958).
  - All record fields have h(K) = 1, and T₁ ≈ 3.3·D^{1/4}.
  - Polynomial growth is HEURISTIC (it needs infinitely many h = 1 fields).

---------------------------------------------------------------------------------------------
## L13 R7 — sharp per-face bound, degree d, cubic min traces, Kitaoka  (docs/15_R7.md)
- **L13.1 PROVED (Theorem 15.1).** M classical of rank r over K of degree d, δ ∈ O^{∨,+}.
  - The norm-1 vectors of the integral lattice (M, T_δ) are an orthonormal ±e₁..±e_k, which split off as Z^k, and k ≤ rd.
  - det(M, T_δ) = N(δ𝔡)^r N(𝔳M). So k = rd forces (M, T_δ) ≅ Z^{rd}, M unimodular and δO = 𝔡⁻¹.
  - Hence ≤ rd represented α with Tr(δα) = 1. CERTIFIED equality: D = 82, (M, T_δ) ≅ Z⁴.
- **L13.2 PROVED (Corollary 15.2; sail structure IMPORTED as in L1.5).** Real quadratic.
  - N(δ_E𝔡) = |N(μ_E)|, with μ_E the intermediate convergent of edge E.
  - Each edge carries ≤ 2r represented elements, and ≤ 2r − 1 unless N(μ_E) = −1 and M is unimodular.
  - N_r(K) ≤ 2r·s; S(K,2) ≤ 4s, and S(K,2) ≤ 3s if N(ε) = +1. T(K) ≤ 2s.
  - CERTIFIED: every record in the repo satisfies S ≤ 4s; max S/s = 4 (D = 82).
  - EMPIRICAL: ≤ 2 per edge when s is even (D ≤ 100, all maximal lattices). OPEN as a statement.
- **L13.3 PROVED (Lemma 15.4, Theorem 15.5).** #{v : T(v) ≤ t} ≤ (2√t + 1)^n on any integral lattice of rank n. Hence s□(M) ≤ Φ_t(K)·½c(rd, t) for t ≥ t(K), where:
  - t(K) := max over I(K) of min_δ Tr(δα);
  - Φ_t(K) := the fewest functionals covering I(K) mod (O^×)² at level t;
  - c(n, 1) = 2n, c(6, 2) = 72.
- **L13.4 PROVED (Theorem 15.6).** Thomas family f = x(x − a)(x − b) − 1, a ≥ 3, b ≥ 2a − 1, α = 1 + (a − 1)(b − ρ).
  - α is indecomposable in Z[ρ], and m_O(α) ≥ a for every order O ⊇ Z[ρ], with equality for Z[ρ].
  - So Z[ρ] = O_K ⇒ t(K) ≥ a.
- **L13.5 CERTIFIED.**
  - Index 1 is found at some b ∈ {2a − 1, 2a, 2a + 1} for every 3 ≤ a ≤ 100, so sup over cubic K of t(K) ≥ 100. sails gives t(K) = a for a ≤ 12.
  - All 832 cubic fields with disc ≤ 20000: t ∈ {2, 3, 4, 5}, with counts 62/426/338/6. The first t = 4 is at disc 3137 and the first t = 5 at disc 14229.
  - Simplest cubics: t = 2. Ennola's family: t = 2, while the facet integer distance is a.
- **L13.6 HEURISTIC.** t₃ = ∞ over maximal orders. The gap is infinitely many a with an index-1 b ≥ 2a − 1; e.g. disc(a, 2a − 1) = (a² − a − 1)(4a⁴ − 8a³ + 9a² − 5a + 23).
  - Unboundedness for cubic orders is IMPORTED (Tinková 2105.04204, abstract only).
  - EMPIRICAL: t(K) ≤ max facet integer distance in all 832 fields.
- **L13.7 PROVED (Corollary 15.8, Proposition 15.9).** A classical universal rank-r lattice forces #{α ∈ O⁺ : Tr(δα) = 1} ≤ rd for every δ.
  - Real quadratic: u_E ≤ 2r − 1 on every edge; ternary: u_E ≤ 5.
  - Cubic: 721 of the 832 fields have μ₁ > 9, so no classical universal ternary (CERTIFIED facet data).
  - The indecomposables cannot decide Kitaoka in degree 2: for D = n² − 1, I(K) = {η^k}, while CKR (IMPORTED) leaves only D = 2, 3, 5.

---------------------------------------------------------------------------------------------
## L14 R8 — multi-agent round  (docs/16_R8.md)
- **L14.1 PROVED (Theorem 16.1, p-rank lemma).** For classical M and any δ: ≤ r(d − ρ(δ𝔡)) represented α with Tr(δα) = 1.
  - Real quadratic: a non-unit edge carries ≤ r values.
  - S(K,2) ≤ 2s (s even), ≤ 2s + 2 (s odd). Equality is CERTIFIED at D = 38, 51, 66, 82, 83, 93.
  - T(K) ≤ s + [s odd]. Universal classical rank r forces u_E ≤ r − 1 on non-unit edges.
  - Per-edge methods are exhausted (Remark 16.3): an o(s) bound needs the fibre problem L5.3.
- **L14.2 PROVED (Theorem 16.6).** t₃ = ∞ unconditionally, via b = 2a + 3: f(y + a + 1) = y³ − Qy − Q, and Q, R squarefree ⇒ Z[ρ] = O_K, which holds for ≥ 0.635X values a ≤ X. Moreover t(K) > (d_K/4)^{1/6} − 2 infinitely often.
- **L14.3 PROVED (Lemma 16.7).** No collisions: for p prime, an indecomposable γ hits exactly ρ₂(Nγ) classes of A.
- **L14.4 PROVED modulo IMPORTED (Theorem 16.9).** (P) ⇒ sup S(K,2) = ∞, where (P) says: for every y, infinitely many p ≡ 3 (mod 8) have all odd q ≤ y split into principal ideals. This removes (G2); (G1) becomes (G1′). (P) itself is HEURISTIC/OPEN.
- **L14.5 PROVED (Theorems 16.10–16.12).** Diagonal norm forms, principal-class biquadratic constructions, rational classes and finite generator sets are capped by 2, 2^{ω(Δ)+1}, 2^{ω(Δ)} and 2^{|G|+1}.
  - CERTIFIED/EMPIRICAL: ν* = 8 along D = (3^n ∓ 1)² + 3 for s = 10..46.
- **L14.6 IMPORTED (prior art, C34).** Tinková 2105.04204 §5; Kala–Tinková Prop. 7.2; Kala–Yatsyna–Żmija Thm 3.1; Kala–Kominers–Oller–Yatsyna 2611.37744 (classical Kitaoka for real quadratic fields); Kominers 2606.29321.

---------------------------------------------------------------------------------------------
## L15 R9 — the R8 §6 directions  (docs/17_R9.md)
- **L15.1 PROVED (Thms 17.1–17.3).**
  - Self-adjoint matrix model for classical lattices with a fixed edge functional, plus the Gram criterion for jointly represented edge values.
  - s = 1: 4 values on the edge ⟺ unimodular ⟺ quaternion pair (A, B) with |A|²|B|² = D.
- **L15.2 PROVED modulo Biró (IMPORTED) (Cor. 17.4).** For s = 1: S(K,2) ≤ 2 + [h > 1] + [2 | h]; S_free ≤ 3.
  - CERTIFIED: equality for all 201 fields with D ≤ 89405 except D = 5, 10, 26, 85, 365, 5333. This answers L5.4 for s = 1.
- **L15.3 PROVED (Lemma 17.5, Thms 17.6–17.7).**
  - Degree-3 off-sail indecomposables are described explicitly.
  - t(K) ≤ 2·max r_F − 1, so facet distances are unbounded on cubic fields.
  - N_r(K) ≤ (2^{3r} − 1)·#(facets mod O^{×2}), and N_2 ≤ 252·#(facets mod U⁺): independent of t(K).
  - t(K) ≤ max r_F stays EMPIRICAL.
- **L15.4 PROVED / CERTIFIED (Thms 17.8–17.10).**
  - A classical lattice representing a unit splits it off.
  - r_I ≤ 2 ⟺ κ□ ≤ 2 ⟺ D ∈ {2, 5} ∪ {n²−1, n even} ∪ {n²−4, n odd}; the case s ≡ 2 mod 4, s ≥ 6 is OPEN (CERTIFIED for D ≤ 2·10⁶).
  - S = κ□ for D ≤ 5000 ⟺ families ∪ {2, 33, 2145}.
  - Sporadic S = κ□ = 4 also at 62985, 418285, 1038345. Finiteness OPEN.
- **L15.5 PROVED (Thms 17.11–17.13).**
  - Non-classical per-edge bound min(u_E + 1, p(Q_E)), with p = 12, 12, 6, 6, 4, 3 for Q_E = 1, 2, 3, 4, 6, other. 3 values are attained on long generic edges.
  - S_nc ≤ 3s + 68.
  - CERTIFIED: complete S_nc for D ≤ 66, e.g. S_nc(38) = 12 against S = 4.
- **L15.6 [R10: boundedness PROVED, N₂ ≤ 134 (L16.2)] CERTIFIED / EMPIRICAL.** Thomas b = 2a+3: N_2 = 4, 6, 6, 6, 8, 6, 6 for a = 3..9 while t = a. Bounded along the family if it has 2 facets mod U⁺ for every a (EMPIRICAL; CERTIFIED for a ≤ 12).
- **L15.7 PROVED (Lemma 17.15, Thms 17.16–17.18, Prop. 17.19).**
  - (P) weakens to (P♮): unbounded Σ 1/q over principal split q ≡ 3 (mod 4).
  - (P♮) ⇒ (G1).
  - Polynomial families cannot give (P_y) for y ≥ 7.
  - Composite D gives nothing.
  - Unconditional (P♮) is OPEN.

---------------------------------------------------------------------------------------------
## L16 R10 — the R9 §7 directions  (docs/18_R10.md)
- **L16.1 PROVED (Thms 18.1–18.3).** Two T_E-orthonormal vectors give (M, T_E) = I₂ ⊥ Q_E·G₀ for any edge; Cor. 16.2(e) is now PROVED.
  - s = 2: exact (u, k) matrix model.
  - u ≤ 2 or u = 4 ⇒ S = 2; u = 3 criterion.
  - Density dichotomy: u has a prime factor ≡ 1 mod 4 ⇒ S = 4 generically; otherwise S = 4 is rare.
  - CERTIFIED for all 1966 s = 2 fields with D ≤ 2·10⁵. S = 3 occurs (D = 791, 9823).
- **L16.2 [R11: bound improved to 32; N₂ ≤ 8 refuted, L17.3] PROVED (Thm 18.4, Cor. 18.5, Thm 18.5′).** Thomas b = 2a+3: the sail of Z[ρ] is two V-orbits of triangles at distances 1 and a, for every a ≥ 2.
  - The indecomposable list follows independently.
  - N₂(K_a) ≤ 134 uniformly, while t(K_a) → ∞.
- **L16.3 PROVED / CERTIFIED / GRH (Thm 18.6).** Exact det-ρ ideal-class model over E = K(√−ρ), with O_E = O_K[√−ρ].
  - N₂^{det ρ} ∈ {4, 6, 8} for good a ≤ 150 (GRH).
  - N₂ ≥ 8 CERTIFIED at a = 7, 10, 15, 49, 100.
- **L16.4 PROVED (Thms 18.7–18.8).** Infinitely many S = κ□ = 4 fields via D_q (s = 10), modulo Erdős–Hooley; E_q family (s = 14) for each squarefree q. D = 33 unexplained.
- **L16.5 PROVED (Thms 18.9–18.10).** Sharp non-classical table 12, 12, 6, 3 (Q_E = 1, 2, 3, ≥ 4).
  - The Q_E = 2 D4 quaternion structure and the reflection criterion.
  - 12 values attained at D = 187.

---------------------------------------------------------------------------------------------
## L17 R11 — the R10 §6 directions  (docs/19_R11.md)
- **L17.1 PROVED (Thm 19.1).**
  - Conjugate-edge duality T_{σE} = T_E(μ·, μ·)/Q_E; non-unimodular ⇒ s□ ≤ 3s/2; S = 2s forces unimodular.
  - Vertex sharing: S ≤ s + ½Σ min(u_E − 1, 2).
  - Visibility lemma: primitive edges number ≤ 2log₂Δ + 2 − log₂N(d_M).
- **L17.2 PROVED / CERTIFIED (Thm 19.2).** General edge model (any s), with evaluator S₂.
  - S = 2s = 8 at s = 4 for six fields.
  - REFUTED: bounded number of edges with two orthonormal vectors.
  - OPEN: non-primitive frames.
- **L17.3 PROVED (Lemma 19.3, Thm 19.4).** Thomas fields: N₂(K_a) ≤ 32.
  - CERTIFIED (Thm 19.5): N₂ ≥ 9 at a = 14, 19, 26 and N₂ ≥ 10 at a = 34, 43.
  - PROVED (Thm 19.6): rectangle identity; N₂ ≥ 8 without GRH at 13 values of a.
- **L17.4 PROVED (Thm 19.7, Prop. 19.8).** Sporadic scheme for general n: κ□ = 4 for every divisor A; S = 4 when B is a square, or A = 1 and n ≥ 4.
  - D = 33 explained.
  - The converse is OPEN.
- **L17.5 PROVED / CERTIFIED (Thms 19.9–19.10).** S_nc ≤ 3s + 27 / 3s + 48.
  - Exact s = 1 theory: m even ≤ 12, m odd ≤ 10, and ≤ 6 unless 5 | D.
  - Exact S_nc for 201 fields. S_nc = 12 at D = 362.
- **L17.6 PROVED (Thms 19.11–19.13).** Complete D4 parametrisation at Q_E = 2.
  - Unconditional family D = 100t² + 2 with 12 values per edge and S_nc = 24 exactly.
  - Criterion C(D) for 12 values (modulo Siegel).

## L18 R12 — the R11 §6 directions  (docs/20_R12.md)
- **L18.1 PROVED (Thm 20.1).** Unit-edge quaternion theorem for all fields with N(ε) = −1; value formula on non-unit edges.
- **L18.2 PROVED / CERTIFIED (Thms 20.2–20.6).** s = 3: S ≤ 8, non-unimodular ≤ 6; **S = 2s + 2 = 8 at D = 24701, 35113, 44581, 58145** (only these for D < 60000).
  - S = max(2, S₂, S₁*); exact S for all 756 fields with s = 4, D ≤ 30000 (2/3/4/6/8 at 577/33/114/26/6).
  - s = 4, u = 1 ⇒ S = 2; criterion (★); family b = n = 1 with S = 8 (infinitude HEURISTIC; superseded by L19.3).
- **L18.3 PROVED (Thms 20.7–20.9, Prop. 20.10, Lemma 20.11, Prop. 20.12).** Two-value edges: norm formula H = GG′, tensor rigidity d_E ≡ α_E² mod μ_E, frame points in one fixed triangle; visibility alone cannot give o(s); packing bound s□(M) ≪ √(Δ log Δ)·n^{−1/4}.
  - REFUTED: "√d(v, w) below the sail for v, w on different edges".
  - CERTIFIED: m₂ ≤ 10 for 101 ≤ D ≤ 655. No sublinear bound (and none exists: L19.1).
- **L18.4 PROVED (Thms 20.13–20.15; proofs docs/20a_thomas_proofs.txt).** Thomas fields: ≤ 8 targets per cone, Z-rank ≤ 4; type I ⇒ total ≤ 10; **N₂(K_a) ≤ 12**, so 10 ≤ sup N₂ ≤ 12. Independently refereed (docs/20_R12.md §3): no gap; ≈ 190 000 lattices as consistency check.
  - HEURISTIC: sup = 10 (gap: Diophantine rank condition in the surviving patterns).
- **L18.5 PROVED (Thms 20.17–20.19).** Sporadic scheme settled: S = κ□ = 4 ⟺ B square or (A = 1, n ≥ 4); S = 2 for A ≥ 2, B non-square; S = 3 for A = 1, n = 3.
  - Gram-configuration criterion and exact test; CERTIFIED: for D < 20000, S = κ□ ⟺ κ□ ≤ 2 or D ∈ {33, 2145}; κ□ ∈ {3, 4}, D < 466000: only 33, 2145, 62985, 418285.
  - OPEN: the converse (S = κ□ ≥ 3 ⇒ κ□ = 4, N(ε) = +1); existence of S = κ□ ≥ 5.
- **L18.6 PROVED / CERTIFIED (Thms 20.20–20.23).** Non-classical duality (Q-partial dual), orthogonality for Q_E ≥ 5; coefficient 3 only for n ∈ {1, 9}; **S_nc ≤ 3s + 17 for odd s**.
  - s = 2 exact: k = 2 ≤ 24 (first at D = 678), k = 3 ≤ 12 (attained, D = 903, …), k ≥ 5 ≤ 6 (attained, D = 230, …).
  - REFUTED: "D4 at Q = 2 excludes A2² at Q = 3" (D = 2641). OPEN: attainment of 3s + 48 / 3s + 17.

## L19 R13 — follow-ups: S(K,2) is unbounded  (docs/21_R13.md)
- **L19.1 PROVED (Thms 21.1, 21.3; Lemmas 21.0, 21.2). sup_K S(K,2) = ∞.**
  - Run lattice: a flanked constant run (a, b)^r, a = bc², gives a free classical lattice representing r + 3 indecomposables (r + 1 consecutive vertices and two flank points).
  - For every r ≢ 0 (mod 3): infinitely many squarefree D with s = 2r + 4 and S ≥ ⌈(r+1)/2⌉ ≥ (s − 2)/4. No imported input (D = L₁L₂, elementary sieve).
  - Re-derived by an independent referee agent; construction re-checked by the coordinator with separate code.
- **L19.2 CERTIFIED.** r + 3 classes on 56 run fields; S ≥ s at s = 16, 22, 28, 40, 46, 52, 64, 70, 76, 88; **record S ≥ 88** at D = 8294787044090984307694187102091365409.
  - EMPIRICAL: all r + 3 run values are in distinct classes; unimodular first members when 3 | r. OPEN: limsup S/s ≥ 1.
- **L19.3 PROVED modulo IMPORTED (Thm 21.5).** S = 8 = 2s for infinitely many s = 4 fields (import: positive density of squarefree values for polynomials with irreducible factors of degree ≤ 3, Hooley).
- **L19.4 PROVED (Prop. 21.6).** Self-similarities have unit multipliers; symmetry orbits on edges have size ≤ 4. EMPIRICAL: S = 2s not found for s ≥ 5 (best 10 at s = 6).
- **L19.5 PROVED (Thm 21.7, Lemma 21.8, Prop. 21.9).** Frame-point identity 4d_Eμ_E′² = (T_E ± √Δ)² − 𝔇_EQ_E²; common-divisor mechanism; ≤ 2log₂Δ + 2 − log₂n − 2log₂N𝔣 edges per index ideal.
  - REFUTED: "few frame points per lattice"; "m₂ ≤ 2log₂Δ + 2 − log₂n" (D = 7081: m₂ = 28).
  - CERTIFIED: m₂ = s = 2m + 2 for D = (2^m + 1)(2^m + 9), 13 values of m ≤ 47. OPEN: m₂ ≪ Δ^ε.

## L20 R14 — limsup S/s  (docs/22_R14.md; proofs docs/22a_limsup_proofs.txt)
- **L20.1 PROVED (Lemmas 22.1–22.3).** Mirror lemma β_{n−1−i} = ±εσ(β_i); ε ≡ ht + 2g + 2 mod K^{×2}; norm forms of all sail points have a common root iff mirrors.
- **L20.2 PROVED (Thm 22.4).** Frame lattices G_X = α₁I + μ₁X (tr X = a, det X = −1) on a run (a, a)^r with flanks U > a: frames on all r + 2 edges; interior X gives two interior values per edge.
- **L20.3 PROVED (Thm 22.5, Cor. 22.6). limsup S/s ≥ 1**, unconditionally (S ≥ s for infinitely many K of each even period s ≥ 6). R13 run lattices: r + 3 distinct classes generically.
- **L20.4 PROVED (Prop. 22.7).** N(det G_X) = J²; J = 1 ⇒ det = ε, ε-self-similar, two values on all s edges. Explains the R13 unimodular pattern.
- **L20.5 CERTIFIED.** S(K,2) = 2s at s = 6, 8, 12, 14, 18, 20, 22, 28, 30, 32, 36, 42, 46, 52, 54, 58; record S = 116. Squarefree by proven-prime factorisation (referee).
- Independently refereed (no gap; one overclaim downgraded: "> 3s/2 impossible for CRT families" is PROVED only for frame lattices, HEURISTIC beyond).
- [Superseded by L21.1: limsup S/s = 2 PROVED; the J = 1 obstruction applies only to M_X itself.] OPEN items moved to L21.
- **L20.6 (Thomas, docs/22_R14.md §6).** Lemma P (N₂ ≥ 11 ⇒ a cone-0 domino pair exists) and Lemma Q: PROVED, not refereed. N₂(K_a) ≤ 10 for all good a ∈ [5, 46]: CERTIFIED, with a floating-point prefilter followed by exact verification. sup N₂ = 10: EMPIRICAL; the bound 10 ≤ sup N₂ ≤ 12 still stands for general a.

## L21 R15 (docs/23_R15.md; proofs docs/23a–23d; all items independently refereed)
- **L21.1 PROVED (Thm 23.3). limsup S(K,2)/s = 2.** For every even s ≥ 4 there are infinitely many K with S(K,2) = 2s. The lower bound imports nothing; S ≤ 2s carries the L1.5 sail-structure import. The construction: det G_X = Jε; J = m² on a quadratic progression; a unimodular overlattice of M_X (Lemmas 23.1–23.2). CERTIFIED at every even s from 4 to 34 and at s = 40. Found independently by two agents.
- **L21.2 PROVED (Thm 23.6). Rank r:** limsup S(K,r)/s = r for even r; r − 1 ≤ limsup ≤ r for odd r. A non-unimodular M has s□ ≤ (2r−1)s/2. CERTIFIED: S(K,4) = 4s at s = 4, 6, 8, 10.
- **L21.3 PROVED (Thm 23.4). limsup over odd s of S/s ≥ 1/2.** S is unbounded along odd periods. Frame lattices need a conic condition to exceed 3(s+1)/2 (PROVED); "not reachable along CRT families" is HEURISTIC. OPEN: 2s + 2 at odd s > 3.
- **L21.4 PROVED.** Frame lattices for runs with c > 1, with det = Jε. CERTIFIED: 87 unimodular examples with S = 2s, s ≤ 48.
- **L21.5 PROVED (Thm 23.7, Lemma 23.8, Thm 23.9).**
  - S ≥ c log D infinitely often, for every c < 1/(8 log φ).
  - A run has length r ≤ 1 + log(6Δ)/(4 log φ), so one stretch gives at most ≈ 1.04 ln Δ + O(1) values.
  - Frames also propagate along square-transfer blocks, giving S ≥ s/3 with no flanked constant run, so S is not bounded by any function of the longest flanked constant run.
  - HEURISTIC: S = (log Δ)^{O(1)}. OPEN: any upper bound better than 2s + 2 in terms of D.
- **L21.6 (Thomas, docs/23_R15.md §6).**
  - Lemmas P, Q, U: PROVED and refereed. Cor. Q′: PROVED, with the witness fix.
  - N₂(K_a) ≤ 10 for good a ∈ [5, 46]: CERTIFIED exactly. This supersedes the L20.6 certificate, which omitted self-pairs.
  - Lemmas S, A, A′ and Cor. A″: PROVED.
  - sup N₂ = 10: EMPIRICAL. OPEN for a > 46.

## L22 R16 (docs/24_R16.md; proofs docs/24a–24e; headline items independently refereed)
- **L22.1 PROVED for s even (Thm 4.1, Cor. 4.2; c(3) = 10 IMPORTED from Bennett, not re-verified).**
  - S(K,3) ≤ 2s + 20 whenever q < L.
  - 2s + 1 ≤ S(K,3) ≤ 2s + 20 on all but finitely many members of each fixed-shape even-s family.
  - limsup S(K,r)/s ≤ r − 1 for odd r along Reg = o(s log Δ); odd r ≥ 5 rests on Evertse / Bombieri–Schmidt.
  - Decomposable ternary lattices: s□ ≤ S(K,2) + 1 (PROVED).
  - OPEN: odd s (C63); a construction above 2s + 20.
- **L22.2 PROVED (Thm 2.2, Cor. 2.3).** Fixed palindrome shape P (odd s, Z[y] = O_K): S(K_t,2) ≤ max(⌊3(s+1)/2⌋, s + 5)
  outside O_P(log T) admissible t ≤ T. This is not a limsup bound.
  - PROVED: CM structure of unimodular lattices (Thm 1: det ≡ d₁, never free for 1 < d₁ < D); Cor. 1.1; Prop. 4.3
    (mod-8 obstruction).
  - EMPIRICAL: s□ ≤ s + 5 at odd s ≥ 5 in all data.
  - HEURISTIC/OPEN: limsup_{s odd} S/s ≥ 1.
- **L22.3 PROVED (Thm 3 with TᵀT = ζ(X)⁻¹, Cor. 4, Thm 7, Cor. 8).** A non-split rational plane holds
  ≤ 1.04 ln Δ + 1.04 ln 𝔇_L + O(1) values, in sail order on a periodic chain of relative minima; for frame planes
  ≤ 2.08 ln Δ.
  - CERTIFIED (complete enumeration by the referee): the 8 R3 records have ≤ 2 classes per rational plane.
  - REFUTED: ≤ 2 frame algebras per lattice (D = 571 has 3).
  - OPEN: split planes; (F), (F′); any upper bound in D.
- **L22.4 (Thomas).** Lemma B / Cor. B′: PROVED and refereed (family A and self-pairs drop out). Lemmas K, Z: PROVED,
  not refereed. CERTIFIED (consistency): rest-pair overlattices reproduce the R15 maxima for good a ≤ 43.
  OPEN: (S1) ⇒ N₂ ≤ 11; (S2) ⇒ N₂ ≤ 10.
- **L22.5 CERTIFIED, unconditional: sup over totally real cubic K of N₂(K) ≥ 23** (n = 10⁹ + 6,
  d_K ≈ 5.0·10³⁶; also 19, 16, 14, 11 at smaller n).
  - Thm 6 (cubic run lattice): PROVED.
  - N₂ unbounded in degree 3, N₂ ≫ log d_K: PROVED conditional on (H). (H) is EMPIRICAL and contains a
    C55-type squarefree input.
  - OPEN: any upper bound in terms of d_K.

## L23 R17 (docs/25_R17.md; proofs docs/25a–25e; headline items independently refereed)
- **L23.1 PROVED modulo IMPORTED Hooley 1967 (Theorem D, twisted run lattice): sup over totally real cubic K of
  N₂(K) = ∞.** For every odd m ≥ m₀, some c₁ gives N₂ ≥ m/5 − O(1). No (H), (M), (N) or GRH is needed.
  - c₁ is ineffective, so there is no bound in d_K. N₂ ≫ log d_K is OPEN; it holds conditional on (M) at c₁ = 1 for
    infinitely many m.
  - CERTIFIED (complete enumeration, unconditional): **N₂(K) ≥ 81** for f = n x³ − 2n x² + x + n, n = F₈₃F₈₁; also
    27–69 at smaller m.
  - Supersedes the "(H)" condition of L22.5 for unboundedness.
- **L23.2 PROVED (c(r) IMPORTED). Odd s:** s□ ≤ (r−1)s + (r+1) + 2c(r)(1 + ⌊log q/log L⌋), so S(K,3) ≤ 2s + 24 when q < L,
  and limsup S(K,r)/s ≤ r − 1 along Reg = o(s log Δ). This closes C63.
- **L23.3 PROVED. S(K,r) = rs for infinitely many K with s = 2, every r ≥ 3** (N_v = (O^r, I + μvvᵀ)).
  - S(K,3) = 6 = 2s + 2, from orthogonally indecomposable unimodular lattices: the first above 2s + 1 (s ≤ 2 only).
  - CERTIFIED: s = 1, the unit edge attains 2r (D = 170, 226, 442; D = 1090 for r = 5).
  - PROVED: Lemma D.
  - OPEN: > 2s + 1 for s ≥ 4.
- **L23.4 PROVED. Odd s, fixed shape P, all admissible t outside ≪ T/log T:**
  - two-halves Theorem A; one-plane Theorem B; mirror values vanish;
  - S ≤ max(G2(P), c) + 5, and S ≥ G2(P) on positive density.
  - EMPIRICAL: Conjecture G, G2 ≤ c + 1 (so fixed shapes would be capped at (s+11)/2).
- **L23.5 PROVED (referee; coordinator-checked). A split rational plane carries ≤ 2 classes.** So the plane bound
  (L22.3) holds for all rational planes.
  - PROVED: Lemma G1, Prop. G2 (avg_G s□ ≤ 4Σd₃/h(−8D); ≪ D^ε via Siegel, IMPORTED), Prop. G4 (second moment).
  - OPEN: (PN) ⇒ max_G ≪ D^{1/4+o(1)}.
  - EMPIRICAL: Poisson extreme-value fit. HEURISTIC: max_G = O(log D (log log D)^{O(1)}).
- **L23.6 (Thomas).**
  - CERTIFIED: (S1) for every a with pair data up to 48; N₂(K_a) ≤ 10 for good a ≤ 48 (via Lemma B).
  - Lemmas W, Z0: PROVED, not refereed.
  - (S1), (S2) in general: OPEN. Size inequalities alone cannot give an a₀ (HEURISTIC).

## L24 R18 (docs/26_R18.md; proofs docs/26a–26e; every headline independently refereed)
- **L24.1 PROVED (effective, unconditional). N₂(K) ≥ c·log d_K for infinitely many totally real cubic K** (line family,
  Thm 4.1; no Hooley, GRH, (M)). Closes the L23.1 OPEN item. CERTIFIED: N₂ ≥ 16, 22, 28, 34 (m = 17, 23, 29, 35).
  EMPIRICAL: N₂/log d_K ≈ 0.1 on this family.
- **L24.2 PROVED given IMPORTED I1 (sail structure; Euler consequence CERTIFIED on 832 fields): N₂(K) ≤ 504·√d_K·(1 + ½ log d_K)²
  for every totally real cubic K**; N_r ≤ 8(2^{3r} − 1)·√d_K(1 + ½ log d_K)²; N₂ < 4.7·10⁵·R_K; F ≤ 2V on the sail torus.
  - PROVED: sail vertices have N(v) ≤ √d_K; pencil planes carry ≤ 2 values per planar edge.
  - HEURISTIC: generic-plane bound; Thomas small-regulator remark. EMPIRICAL: V_{U⁺} ≤ 1.91 R (d ≤ 20000).
  - OPEN: θ < 1/2; (log d)^k; facets ≪ vertices in degree ≥ 4.
- **L24.3 Degree 4.** PROVED: quartic twisted run lattice (integrality, positivity, disc = v²tA²B²C). CERTIFIED: N₂ ≥ 61 for a
  totally real quartic field. OPEN: sup N₂ = ∞ in degree 4 (layer lemma).
- **L24.4 PROVED (r = 2: R15). S(K,r) = rs for infinitely many K with s = 4, every r ≥ 2**; S(K,3) = 12 = 2s + 4.
  CERTIFIED: S(K,3) = 9 = 2s + 1 at D = 1393, 1705, 6285 (complete). OPEN: S(K,3) ≥ 2s + 2 for some s ≥ 6.
- **L24.5 PROVED. Conjecture G (Thm G′).** Fixed shape P: S ≤ (s+11)/2 for t ∉ E_P (density one among admissible t),
  S ≤ s + 5 for t ∉ E_P′ (≪ √T), every classical M. Fixed-shape ratio exactly 1/2. OPEN: beating 1/2 for odd s.
- **L24.6 PROVED (unconditional). Genus maximum: s□ ≤ D^{1/4+O(1/log log D)}** for every lattice in the genus of ⟨1, ε⟩ and
  every lattice with Clifford order O_{K(√−2)}; ≪ D^{3/8+o(1)} for rational det classes with maximal Clifford order.
  - PROVED: PP* ≪ D^{5/6+o(1)}, ≪ h(K)D^{3/4+o(1)}; s□(⟨1, ε⟩) ≤ 2|Cl(K)[2]|.
  - OPEN: (PN); infinitely many K with s ≥ D^{1/4+δ}; irrational det classes; non-maximal Clifford orders.

## L25 R19 (docs/27_R19.md; proofs docs/27a–27e; every headline independently refereed)
- **L25.1 PROVED (effective, unconditional). sup N₂ = ∞ over totally real quartic fields; N₂ ≥ (1/(46 log λ) − ε) log d_K
  for infinitely many** (non-primitive). CERTIFIED: N₂ ≥ 197 (m = 199, t = 1). Closes L24.3 OPEN. EMPIRICAL: ratio ≈ 0.207 at t = 1.
- **L25.2 PROVED. Regulator ceiling, every degree:** N_r ≤ (3^{nr} − 1)2^{n−2}(ln 2)^{1−n}·R_K for integral lattices (no I1);
  R_K ≤ √d(1 + ½ log d)^{n−1}(½ log d)^{n−1}, so N_r ≪ √d log^{2n−2} d unconditionally. Supersedes the I1-dependent
  N₂ < 4.7·10⁵R of L24.2. PROVED given I1: R/log²(6d) ≤ F_Γ < 7460R (degree 3). PROVED (KT IMPORTED): κ□ ≫ √d/log² d on
  monogenic simplest cubics while N₂ ≪ log² d. Degree 2: S ≍ R on frame fields (s = 58 record CERTIFIED).
- **L25.3 Rank 3, s = 6.** PROVED: Lemma W; R18 twists carry exactly 2s. PROVED + CERTIFIED: S(K,3) ≤ 2·max(6, m) on s = 6
  fixed shapes (all but finitely many members); m ≤ 7 on 232 scanned shapes (7 only split). CERTIFIED: S(K,3) ≤ 12 at
  D = 4129882, 4314806. OPEN: 2s + 2 at s ≥ 6.
- **L25.4 PROVED (Siegel IMPORTED). Odd s, fixed shape:** S ≤ (s+17)/2 off ≪ log T; S ≤ (s+11)/2 off ≪ √T; values on both
  halves need Pell-sparse t.
- **L25.5 PROVED. Any Clifford order:** rational det class ⇒ s□ ≪ D^{3/8+o(1)}; det class 1 (free) ⇒ D^{1/4+o(1)}; all
  classes ⇒ D^{1/2+o(1)}N(det)^{−1/8}. OPEN: irrational classes with small N(det); Conjecture L (⇒ S(K,2) ≪ D^{1/3+o(1)}).

## L26 R20 (docs/28_R20.md; proofs docs/28a–28e; every headline independently refereed)
- **L26.1 Degree 5.** PROVED: quintic twisted run lattice (Lemma 1), odd-degree normalisation (Lemma 2). CERTIFIED (two independent
  exact certificates): N₂ ≥ 13 for a totally real quintic field (m = 13), N₂ ≥ 10 (m = 11). OPEN: sup N₂ = ∞ in degree 5.
- **L26.2 PROVED (unconditional, no I1). Monogenic simplest cubics x³ − ax² − (a+3)x − 1: N_r ≤ 3r + 1 for classical M (N₂ ≤ 7),
  non-classical N₂ ≤ 37**, via an explicit unit tiling of the totally positive cone and a trace form with T1 = 1 on all
  indecomposables off [1], [h]. So N₂ = o(R) on this family (Cusick IMPORTED). CERTIFIED: N₂ ≥ 3 at a = 4, 6. Not the Thomas
  fields (C42). OPEN: limsup N₂/R > 0 over cubic fields.
- **L26.3 Rank 3, s = 6.** PROVED: m ≤ 7 on every s = 6 shape (Thm X), so S(K,3) ≤ 2s + 2 on every s = 6 shape; two split windows
  share a square class (Thm G). PROVED + CERTIFIED: S(K,3) ≤ 2s + 1 on all 232 scanned s = 6 shapes (all but finitely many members,
  D ≡ 2, 3 mod 4). Conditional on three split types: ≤ 2s + 1 on every s = 6 shape. Supersedes L25.3's OPEN gluing case (C83).
- **L26.4 Odd s.** PROVED: Lemma P1 (Pell conic of every run shape has a rational point; disc independent of r): no Q- or Q_v-level
  uniform obstruction. limsup_{s odd} S/s > 1/2 OPEN.
- **L26.5 PROVED given GRH (Perron IMPORTED): s□(M) ≪ D^{1/3+ε} for every binary M over Q(√D), D squarefree ≡ 2, 3 mod 4.**
  PROVED: Lemma N (defect forced: m_id/N(det) ≤ ν ≤ m_id), Lemma I (lines ↔ ideals in one class of K(√−δ), fibres ≤ 12),
  Lemma P (periodic stretches ≤ 4.7 ln D + 13; generalises R15 Lemma B′). Unconditional θ < 1/2 OPEN.

## L27 R21 (docs/29_R21.md; proofs docs/29a–29e; every headline independently refereed)
- **L27.1 Degree 5.** PROVED: explicit family with root pattern for all odd m ≥ 11 (exact intervals), index lemma, layer lemma:
  N₂ ≥ m − 4 when R_F = O_K and the norm test passes; (H5) ⇒ sup N₂ = ∞ in degree 5 (N₂ ≫ log d_K). (H5) OPEN.
  CERTIFIED: N₂ ≥ 67 (m = 71), two independent certificates. Supersedes L26.1's 13.
- **L27.2 Cubic.** PROVED: R ≥ log²(d/64)/48 (every totally real cubic); one relative-unit orbit gives O(log d) indecomposables
  (N(vol) ≤ d^{O(1)}); ≤ 4 unimodular facet forms (given I1). limsup N₂/R OPEN; needs ≫ log d orbits.
- **L27.3 Rank 3, s = 6.** CERTIFIED: non-split 7-point windows (3,2,2) at D = 7431443, (3,3,1) at D = 78642363. S(K,3) ≤ 2s + 1 on
  every s = 6 shape OPEN again (C86); ≤ 2s + 2 (every shape) and ≤ 2s + 1 (232 scanned) stand. PROVED: split criterion, Lemma T.
- **L27.4 Odd s.** PROVED: Lemma R (Pell points = primitive representations by Q_P, finitely many orbits), 2-adic Lemma L2.
  CERTIFIED: R16 pellsolve incomplete (C88); s = 5 Prop 4.1 overlattice with 8 classes. limsup_{s odd} S/s > 1/2 OPEN.
- **L27.5 PROVED (unconditional): S(K,2) ≪ D^{3/8+o(1)}** for D squarefree ≡ 2, 3 mod 4, all det classes and orders; refined
  D^{o(1)}(D^{1/3} + D^{3/8}N(𝔡_{E/K})^{−1/8}); D^{1/3+o(1)} for extended Clifford classes. Supersedes L25.5/L26.5's "θ < 1/2
  OPEN" (C87). OPEN: θ < 3/8; S(K,2) ≥ D^δ infinitely often.

## L28 R22 (docs/30_R22.md; proofs docs/30a–30e; every result independently refereed)
- **L28.1 Degree 5.** PROVED: layer lemma under index cube-free ≤ v/37 (Thm 4′), irreducibility for m ≥ 31 (Lemma I), norm test off a
  v^{o(1)} set (Lemma N, given Δ_kl ≠ 0: CERTIFIED m ≤ 201, HEURISTIC in general). (H5*) ⇒ sup N₂ = ∞. (H5*) OPEN. CERTIFIED: three
  members with index > 1. Record N₂ ≥ 67 unchanged.
- **L28.2 Cubic / any degree.** PROVED: generalised Theorem V (any self-adjoint quadratic algebra); Prop R; all R17–R21 runs have
  ≤ (log d + n(log 2 + ½ log 5))/log λ + 1 values. OPEN: s□ of the run lattices; limsup N₂/R.
- **L28.3 Rank 3, s = 6.** PROVED: gluing criterion (G1)/(G2); Thm F/X for D ≡ 1 mod 4; 13 ≤ S(K,3) ≤ 14 on CRT-generic F1 members
  (a.b.f.m.); Lemma T congruence supplement. CERTIFIED: S(K,3) ≤ 13 at 11 fields with non-split windows. OPEN: ≤ 13 on every shape.
- **L28.4 Odd s.** PROVED: Lemma T (incl. closed form of A_r), Cor T1. CERTIFIED: c = 4 RD family has no admissible points (r ≤ 36).
  limsup_{s odd} S/s > 1/2 OPEN.
- **L28.5 PROVED: S(K,2) ≪ D^{3/8+o(1)} for every real quadratic K** (Thm U*; also Thm B′, Cor B′1/B′2, GRH Thm G for D ≡ 1 mod 4).
  Lemma S: θ < 3/8 if the class meets an ideal of norm ≤ D^{1/8−ε}. OPEN: θ < 3/8 in general.

## L29 R23 (docs/31_R23.md; proofs docs/31a–31e; every result independently refereed)
- **L29.1 PROVED: θ < 3/8 unless R_K ≥ D^{1/2−o(1)}.** Thm E_R (regulator-sensitive extended-class count), Thm U_R:
  s□ ≪ D^{o(1)}(D^{1/3} + R_K^{1/4}D^{1/4}N𝔡^{−1/8}) for every real quadratic K; effectively h_K ≥ D^η ⇒ θ ≤ max(1/3, 3/8 − η/4);
  θ ≤ 1/3 for h_K ≥ D^{1/6}. Lower bounds S ≥ D^λ need R_K ≥ D^{λ−o(1)}. OPEN: θ < 3/8 when h_K = D^{o(1)}.
- **L29.2 Degree 5.** PROVED: Lemma M (Δ_kl ≠ 0 for all m on the pairs used; N₂ ≥ (m−3)/2), Thm 4″ ((H5*) → (H5♮)). (H5♮) OPEN.
- **L29.3 Run lattices.** PROVED: Lemma RL1. CERTIFIED: off-orbit indecomposable values at m = 5 (R17 family; s□ = 16, 10 classes
  only off-orbit). s□ of run lattices for m ≥ m₀ OPEN; limsup N₂/R OPEN.
- **L29.4 Rank 3, s = 6.** PROVED (ineffective): S(K,3) ≤ 13 a.b.f.m. on (13|14|15|16,1,5), (18,1,7), (24,1,10), D ≡ 2,3 mod 4
  (Lemma E, Prop Σ, Lemma τ, Thm Σ6). CERTIFIED: D = 2839830423 (K-isometric non-split pair, 12 classes). OPEN: every shape; D ≡ 1 mod 4.
- **L29.5 Odd s.** PROVED: Prop A ([Q_P]² = [f_D]), Cor B ((G)+(S)+(R)), Thm C (Aurifeuillian identity). CERTIFIED: Thm D at RD
  r ≤ 26 (c = 4 obstruction = ambiguous class of d₁). limsup_{s odd} S/s > 1/2 OPEN.
