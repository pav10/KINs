# 04 — Pitfalls (mathematical and computational)

P1. **Rank/PSD certification.** Never accept a Gram matrix from principal-minor tests alone (C1).
Use `gram.rank_over_K` (exact) after the 2×2 total-nonnegativity filter.

P2. **Which lattice?** For an abstract Gram realized by v_1..v_k ∈ K², the honest lattice is
L = Σ O v_i (Z-basis via `lattice.hnf` on generators v_i, √D·v_i). The pivot block
O v_p + O v_q is a sublattice and gives spurious "missing" classes (C5). Pivot coordinates of
other v_i may be non-integral — that is fine.

P3. **Square classes vs unit orbits vs elements.** Three different counts:
elements mod O^{×,+} (ι, Blomer–Kala), classes mod (O^×)² (s_u), classes mod (K^×)² (s□, κ□).
In N(ε) = +1 fields an O^{×,+}-orbit holds 2 classes mod (O^×)²; a class mod (K^×)² may hold
several orbits (C8). Report which one you count.

P4. **Representative choice in searches.** Changing a diagonal rep by a unit square is harmless
(rescales a basis vector by a unit). Changing it by ξ² with ξ a non-unit changes the lattice.
Hence fixed-rep subset searches are lower bounds (C14); complete searches must use the frame
model + overlattice enumeration (roadmap R1).

P5. **"Complete".** Only call a result complete with a written completeness argument.

P6. **Indecomposability test.** `lattice.indecomposable_test(D)`: totally positive, N(α) ≤ Δ/4
(Δ/4 = D for D ≢ 1, D/4 for D ≡ 1 mod 4), and unit-normalized form in the orbit set of
`indec.indecomposables(D)` (exact; no floats). Do not test indecomposability by small searches.

P7. **Floats.** Only allowed for (i) search-box bounds with exact re-check, (ii) diagnostics.
`QF.emb()` is float — never use it for a decision. `normalize_unit` is exact (sign tests);
the earlier float version underflowed.

P8. **Fincke–Pohst caps.** `analyze_lattice` is exhaustive only up to the trace cap; a class with
minimal representing trace above the cap is missed. Always print the cap; increase until the
class list stabilizes AND argue a bound where possible (e.g. via L1.5 the classes on a given edge
appear among minimal vectors of T_δ — a finite, cap-free check per edge; use it).

P9. **Fundamental units.** `rqf.fundamental_unit` is CF-based (fast); `fundamental_unit_bruteforce`
is only a cross-check (fails for D = 94, 151, …). D = 5 is the only purely periodic ω.

P10. **Bilinear normalization.** Q(v) = B(v,v); integral = B(M,M) ⊆ O (classical). Off-diagonal
entries in Gram matrices are B-values (not 2B).

P11. **Container hygiene (if working in ephemeral sandboxes).** Save to the repo immediately;
an earlier session lost fp.py/t2.py to a reset.

P12. **O_K = Z + Zω, not Z + Z√D.** Any Z-basis of an O-lattice built from generators must use
v and ωv (C17). For D ≡ 1 (mod 4) Z[√D] has index 2 in O.

P13. **Huge fundamental units.** Balanced representatives can still be lopsided by a factor up to ε₁
(ε ≈ 3.4·10^16 for D = 958). Never search boxes in embedding coordinates; use exact trace forms
(complete.admissible_b: Tr(b²/αβ) < 2) and exact norm/CF tests (is_principal via Serret). Float
embeddings a − b√D cancel catastrophically for lopsided elements (use N(x)/σ_large).

P14. **Shell hygiene for background runs.** `cmd1 && VAR=... && nohup job &` backgrounds the whole
chain, so VAR is unset afterwards; and `pkill -f pattern` kills the shell whose command line
contains the pattern (use an anchored `^python3 ...`).

P15. **Huge units break float code elsewhere too.** rqf.fundamental_unit used float embeddings and
overflowed past 10^308 (D = 96391; fixed with QF.emb1_gt). The sails package has the same limit:
field.signs raises OverflowError at D = 98179, and sail.py raises RecursionError at D = 61051. Treat a
sails cross-check as unavailable there; the exact CF indecomposability test still applies.
Per-edge LLL is ~3x faster with balanced edge functionals (lattice.edge_deltas now returns them).

P16. **Square classes have several members with different norms.** γ and γξ² (ξ ∉ O^×) are both indecomposable with N(γξ²) = N(γ)N(ξ)². A count over one representative per class undercounts n(c)/ν(f): the first R3 implementation did, and the PARI comparison caught it. Take the union over all members.

P17. **Balance edge functionals by ε, not ε², when θ (N θ = ε) acts on the lattice.**
- With ε² only, δ stays lopsided by a factor ε, and exact LLL on the trace form slows by 10×+ (141 s → 12 s at p = 294319).
- Map found vectors by θ to switch the parity of the square class.
- Also: two background runs "died silently" because they were OOM-killed (cgroup limit; see `dmesg`). `cat a.txt b.txt` of files without a trailing newline glued two primes into one 14-digit number, and the sieve tried to allocate up to it. Validate input lists (max, count) before a long run.

P18. **cypari2 pitfalls (R7).**
- `nf[6]` (GP's nf[7]) is the integral basis times its denominator, so it equals nf.zk only when the index is 1. Use `nfbasis(pol)` (or the member `.zk` via GP).
- `qfminim(G, B, 0, 2)` returns the count but NO vectors (m = 0 means "return none"). Pass `flag=2` by keyword.
- Integer `qfminim` fails with "precision too low" once the scaled Gram entries reach about 10^15 (cubic codifferent lattices at disc ≳ 10^8). LLL-reduce first, then fall back to flag = 2 at 200 digits and re-check every candidate exactly.
- Before quoting a classical-lattice bound, check whether it used kissing numbers (non-classical) or orthonormality (classical): the factor-3 slack in L1.5 survived six rounds (C30).

P19. **cypari2 2.2.9 (Python 3.13) double-frees** (`free(): double free detected`, SIGABRT from `gunclone`) during ordinary `scripts/r7_cubic.py` min-trace loops, e.g. on disc 14229.
- Use `pip install cypari2==2.2.4` (binary wheel); 2.2.0 does not build on Python 3.13.
- Do not call `pari.allocatemem` at import time: moving the PARI stack under live Gens is unsafe. r7_cubic now does it only when run as a script.
- Float Gram matrices in `qflllgram` can fail with "precision too low": LLL the exact integer Gram instead.
