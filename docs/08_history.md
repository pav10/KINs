# 08 — How we got here (short)

1. Code review of Sage modules: rank certification bug (C1), square-class coverage bug (C2).
   Pure-Python reimplementation validated against the Sage outputs.
2. Spherical-code/Ramsey writeup assessed: no uniform bound (C4). O'Meara framework: acute lemma,
   per-field finiteness, mod-2M route dies for class counts (L3.2). Yamamoto assessed.
3. Plan: Tier 0/1 done; Tier 2 = linear-irreducibility hinge; Tier 3 = Gauss/Shyr.
4. Tier 2: after fixing the pivot-sublattice artifact (C5), linear irreducibility REFUTED (L3.1).
5. Parametrization corrected twice: not D, not ι (C6); period s via Kala–Tinková faces.
   Per-face lemma (L1.4) ⇒ s□ ≤ 12s (L1.5).
6. Lower-bound attempt (hug Θ(s) faces via convergents) failed; plateau data led to a lean toward
   boundedness (later weakened, C7, L6).
7. Pareto route: Θ(s), cannot decide (L3.5). Uniformity ⇔ bounded fibres of indecomposable ↦
   ideal class of E (L2.3); analytic wall below Duke/Linnik.
8. Two external registry write-ups merged: value-minimality, representation-number bound, pincer,
   rank-1 core, frame criterion, unit-determinant pattern, "stall at 6".
9. Hand-over session: exact cap-free s□ via per-edge minimal vectors (L6.1); S(Q(√43),2) ≥ 8
   (L6.2) refutes the stall; extremal lattices meet ~all edges (L6.3); my two retractions corrected
   (C9 units ARE indecomposable; C10 ray-class relocation overclaim); C15.
10. R1 session: complete search (frames → maximal integral overlattices = maximal isotropic
   submodules of O²/GO² → exact per-edge evaluation), proof in 09. Exact S(K,2) for D ≤ 100
   (max 8 at D = 43, 67, 86) and long-period fields; S_free differs when h > 1; "≤ 2 classes per
   edge" refuted (D = 82). Bugs fixed: realized_module used Z[√D] (C17), edge_deltas s > 60 (C18).
   Independent cross-check of indecomposables/facets against github.com/pav10/sails (D ≤ 3000).
11. R2 session: the det-2 family lattices are ideal lattices of E = K(√−2). For D ≡ 3 mod 4,
   Tr O_E = 2O_K, so every det-class-2 lattice lies in an integral ideal lattice. Under (H), s□ equals
   the number of indecomposables whose norm-ideals meet one class of Cl(E) (Theorem 10.2), so the best
   lattice comes from a PARI class-group computation instead of a search. Scans: all D ≡ 3 mod 4,
   D ≤ 20000, and all (H)-fields up to 10^5. Certified records 36 → 40 → 48 → 52 (D = 98179), all free and
   all D prime. det class 1 (K(i)) is weak for classical lattices.
12. R3 session.
   - The R2 class distribution is elementary for p prime: n(c) on Cl(K(√−2)) equals ν(f) on the form classes of discriminant −8p (Theorem 11.3). Checked against PARI for all 4808 primes ≤ 10^5.
   - This gives a pure-Python scan of all primes ≤ 10^6 (≈ 1 h; the PARI route took hours to 10^5), class-group-free certificates, and records 56, 60, 64 below 10^6, then 76 at p = 7956859 (top-200 sample of (10^6, 10^7]).
   - Mean ν* grows like 2.8·ln p, and the average over A is ∝ ι/√p.
   - The requested proof of growth along a family was not achieved. It reduces to (G1) a class-number-one-type input and (G2) a twisted-divisor mean value (Proposition 11.5).
13. R4 session. The imported claims were re-checked from their ledger summaries; the source analyses are not in the pack.
   - Thm 22 table: reproduced with R1's complete frame enumeration, except D = 22 (4, not 2–3).
   - Thm 4 and Prop 5 are now PROVED (Prop 5 via an explicit family over Q(√(n²+2))).
   - Thm 17 is unusable as stated; replaced by the proved ceiling s□ ≤ 12s ≤ 24 + 24.94·Reg.
   - The "irreducible core" claim of 01_problem is withdrawn (C27).
14. R5 session.
   - The genus of ⟨1, ε⟩ (D ≡ 3 mod 4, (H)) is the set of ideal lattices over A = ker(Cl E → Cl⁺K): h(−8D)/2 proper classes, all with O⁺ = {±1}.
   - The genus sum of s□ is Σ_c n(c), so the genus average is R3's "avg".
   - The model is checked against R1's complete enumeration for the 30 primes below 200.
   - The Clifford order is never maximal for classical det-class-1 lattices (C29).
   - The maximum exceeds the average by 1–4×.
15. R6 session. Resolved L5.1.
   - An exact witness test for indecomposability (one modular inverse) shows that primitive α ≫ 0 with N(α) < 2√D is indecomposable.
   - So squares of elements of small norm are indecomposable, and in Q(√(n²+3)) the powers (n + √D)^{2j} give T ≫ log D: s_u is not uniform in any rank.
   - T(K) ≤ 3s.
   - Record T₁ = 67 at D = 156979. All records have h(K) = 1, and T₁ ≈ 3.3·D^{1/4}.
16. R7 session. Resolved L5.6.
   - The per-face lemma was not sharp for classical lattices: norm-1 vectors of the integral lattice (M, Tr δB) are orthonormal, so ≤ rd values per functional. Hence S(K,2) ≤ 4s, attained at D = 82, where (M, T_δ) ≅ Z⁴.
   - Packing makes the degree-d per-functional count uniform in M (C31).
   - Cubic min traces: "t₃ ≤ 3" was misattributed and is false (t = 4 at disc 3137). In Thomas's family t(K) ≥ a whenever Z[ρ] = O_K, proved by an interlacing description of the totally positive codifferent; certified to a = 100.
   - Kitaoka: the trace test gives u_E ≤ 2r − 1, and cannot decide finiteness by itself (D = n² − 1).
17. R8: multi-agent round (5 parallel agents).
   - Upper bound: S ≤ 2s via the p-rank lemma (sharp at s ≤ 2); per-edge methods are now exhausted.
   - t₃ = ∞ is PROVED through b = 2a + 3 of Thomas's family, where the cubic becomes y³ − Qy − Q and is Eisenstein at primes exactly dividing Q.
   - Growth of S is PROVED under a principal-small-primes hypothesis (P); (G2) is gone.
   - Four constructive routes are capped.
   - Literature check: Theorem 15.6(i),(iii) are Tinková's and Theorem 15.1(a) is Kala–Tinková's (C34). Classical Kitaoka for real quadratic fields is KKOY 2611.37744.
18. R9: multi-agent round on R8 §6 (6 agents).
   - Matrix model, giving exact S for s = 1 (governed by h(K)).
   - Degree-3 off-sail structure and a per-facet count independent of t.
   - S = κ□ classification: the element version is done; the class version has more sporadic fields.
   - Non-classical per-edge bound p(Q_E) and S_nc ≤ 3s + O(1).
   - Thomas fields: N_2 flat while t grows.
   - (P) weakened to (P♮), with polynomial families ruled out.
19. R10: multi-agent round on R9 §7 (5 agents).
   - s = 2 model: u's primes ≡ 1 mod 4 decide S.
   - Thomas sail = two triangles, so N₂ ≤ 134 while t → ∞.
   - Exact class-group model over K(√−ρ): N₂ stays ≤ 8 (GRH, a ≤ 150).
   - Infinitely many S = κ□ = 4 fields.
   - Sharp non-classical per-edge table, with 12 values at Q_E = 2 (D = 187).
20. R11: multi-agent round on R10 §6 (5 agents).
   - Edge duality and vertex sharing; S = 2s at s = 4.
   - Thomas N₂ ≤ 8 refuted (≥ 10), and the bound proved down to 32.
   - Sporadic scheme proved for general n; D = 33 explained.
   - Non-classical: exact s = 1 theory; S_nc = 12 at D = 362; S_nc = 24 on D = 100t² + 2.
21. R12: multi-agent round on R11 §6 (6 agents).
   - S = 2s + 2 = 8 at s = 3; exact S for all s = 4 fields to 30000.
   - Thomas sup N₂ ∈ [10, 12]; sporadic scheme settled; non-classical S_nc ≤ 3s + 17 (s odd).
22. R13: follow-up agents and two referee agents.
   - **S(K,2) is unbounded** (run lattices; S ≥ (s − 2)/4); record S ≥ 88; S = 2s infinitely often at s = 4.
   - Two-value edges unbounded; "few frame points" refuted.
23. R14: one agent + referee + coordinator check.
   - limsup S/s ≥ 1 proved (frame lattices of a run, mirror lemma).
   - S(K,2) = 2s certified at 16 periods up to s = 58; record S = 116.
   - Thomas fields: domino-pair reduction gives N₂ ≤ 10 for a ≤ 46.
24. R15: five agents, four referees, coordinator checks.
   - limsup S/s = 2 proved (unimodular overlattices; found twice independently).
   - Rank r: limsup S(K,r)/s = r for even r.
   - Odd s: limsup ≥ 1/2.
   - S ≥ 0.2597 log D infinitely often.
   - The longest-run invariant is refuted as an upper bound.
25. R16: five agents, four referees.
   - Rank 3: S(K,3) ≤ 2s + 20 when q < L (s even).
   - Odd s: fixed shapes are capped at 3(s+1)/2 off a Pell-sparse set; CM structure of unimodular lattices.
   - Planes: ≤ 1.04 ln Δ + O(log 𝔇) values per non-split plane; the R3 records are pairwise generic.
   - Thomas: Lemma B.
   - Degree 3: N₂ ≥ 23 for one totally real cubic field, unconditional (beyond the Thomas bound 12); unbounded under (H).
26. R17: five agents, four referees.
   - Cubic N₂ is unbounded (twisted run lattice, modulo Hooley); N₂ ≥ 81 certified.
   - Rank 3: odd s, 2s + 24; S(K,r) = rs for infinitely many s = 2 fields.
   - Odd s: fixed shapes give ≤ max(G2, c) + 5 on generic t.
   - Split planes carry ≤ 2 classes; genus average ≪ D^ε.
   - Thomas: N₂ ≤ 10 for good a ≤ 48.
27. R18: five agents, five referees (all headlines confirmed).
   - Cubic: N₂ ≫ log d_K infinitely often (effective, unconditional) and N₂ ≪ √d_K log² d_K always.
   - Quartic run lattice, N₂ ≥ 61.
   - S(K,r) = rs for infinitely many s = 4 fields; S(K,3) = 2s + 4.
   - Conjecture G proved: fixed odd shapes give ratio exactly 1/2.
   - Genus of ⟨1, ε⟩: s□ ≤ D^{1/4+o(1)} unconditionally.
28. R19: five agents, five referees (all headlines confirmed).
   - Degree 4: N₂ unbounded, ≫ log d_K effectively; N₂ ≥ 197.
   - Every degree: N_r ≤ C(n,r)·R_K without sail input.
   - Rank 3 at s = 6: ≤ 2s on most fixed shapes; R16's broad 2s + 1 claim refuted.
   - Odd s: both halves need Pell-sparse t.
   - Genus bound extended to every Clifford order and to all det classes.
29. R20: five agents, five referees.
   - Degree 5: quintic twisted run lattice, N₂ ≥ 13 certified.
   - Simplest cubics: N₂ ≤ 7 unconditionally.
   - Rank 3, s = 6: gluing impossible; S(K,3) ≤ 2s + 1 on all scanned shapes.
   - Odd s: no Q-level obstruction (still open).
   - GRH ⇒ s□ ≪ D^{1/3+ε}.
30. R21: five agents, five referees.
   - Degree 5: proved family and layer lemma, N₂ ≥ 67.
   - Unconditionally S(K,2) ≪ D^{3/8+o(1)}.
   - Cubic: one orbit gives O(log d).
   - Rank 3: non-split s = 6 windows exist (R20 conditional route fails).
   - Odd s: Pell points reduced to binary forms; R16 solver bug found.
31. R22: five agents, five referees.
   - S(K,2) ≪ D^{3/8+o(1)} for every real quadratic field.
   - Degree 5: (H5) reduced to (H5*).
   - Generalised Theorem V: all runs O(log d).
   - Rank 3: gluing criterion, ≤ 13 at 11 non-split fields, D ≡ 1 mod 4.
   - Odd s: Lemma T; the Richaud–Degert route closed.
32. R23: five agents, five referees.
   - θ < 3/8 unless R_K ≥ D^{1/2−o(1)}.
   - Degree 5: (H5♮).
   - Run lattices: off-orbit values at m = 5.
   - Rank 3: Siegel-based ≤ 13 on six shapes.
   - Odd s: the class of Q_P and the c = 4 obstruction.
