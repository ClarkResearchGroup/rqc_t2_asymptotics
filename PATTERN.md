# PATTERN — guessing the large-n formula for a convergence time

*A recipe for one summary-table cell (family, notion). It produces a best guess at
T(n, ε), not a bound. The target is `C ln(n^p/ε) + O(1)` gates per site, with
exact ln n and ln(1/ε) coefficients; some cells are linear in n. Definitions:
`theory/convergence_notions.tex`, `theory/convergence_reductions.tex`. Cite steps as
`PATTERN S5`.*

**S1. Set up.** Build the second-moment kernel in both sectors. Read every spectrum inside
one closed class, against the starting label's own Haar row. Fix gates per depth unit
(`LAYER_RULE`), and list which assumptions hold.

**S2. Exact data.** Run the unreduced solver, then lump by symmetry (`lem:equivariance`).
Given A6, lumping the even class by the automorphism group gives λ_1 (`cor:glconseq`).
Lumping by a label's stabiliser gives that label's curve. Say whether lumped numbers are
orbit totals or per member. Propagate the deviation from Haar, and re-project it every
step (`sec:reproject`).
*Test:* compute the local rate `(ε(T+p)/ε(T))^{1/p}`, where p is the schedule period.
- Flat → S3.
- Drifting → expect a cluster or band (S6), and do not fit the early drop.
- Plateau near 1e-16 → the re-projection is missing.

**S3. Worst sector and label.** For each notion, find the label a* that is worst at late
depth, since truncation comes before the label choice (`prop:order`). For strong notions,
also find the worse sector (so far it has always been mixed). There are three ways to get
a*:
- measure it;
- read it off coefficient signs, if the top eigenvector is affine in a coordinate mapping
  the class onto a product set (`eq:argmaxsign`; otherwise this gives only an upper bound);
- for relative notions under A1'' and A7, take the diagonal maximum (`lem:gramcollapse`;
  global, not per row).

In the same-sign sector, check both parity classes. Odd labels decay no slower
(`thm:glperron`), but they can win on amplitude.
*Out:* a*, the tie count, and whether a* is measured (to which n), derived or assumed.
*Test:*
- Stable in n → S4.
- Shifting, or a close runner-up → carry all contenders to S7.

**S4. Eigenmodes.** A ratio readout is `Σ_k c_k(a*) λ_k^T`. Use the first structure that
applies:
- (a) free fermions (lines, rings): closed forms;
- (b) exchangeable (the layer law is invariant under site permutations, possibly fixing a
  hub): the weight fraction follows a 1D map F, and the top eigenvector is F's Koenigs
  linearizer;
- (c) positivity: in the subset-parity basis, λ_1 is a Perron root (`prop:gltri`);
- (d) none of these: numerics.

**S5. Gap, then amplitude.** Get the rate `r = lim (n/g) ln(1/λ_1)`:
- (a, b): closed form or 1/n perturbation;
- (c): positive test functions (`prop:glcw`); the limit needs growing degree
  (`thm:gluniv`);
- (d): extrapolation.

The amplitude c_1(a*) sets the ln n coefficient. It needs the eigenvector at one label,
often an extreme one, and L2 accuracy does not give that (`sec:pointwise`).
- In (b), a label near F's repelling fixed point gains a power of n
  (`lem:koenigsboundary`). It grows early as a branching process (`lem:pgfconjugacy`). At
  resonance its amplitude becomes affine in depth (`sec:koenigsresonance`).
- In (c), c_1(0) comes from a voter model's quasi-stationary law (`thm:glamp`). This covers
  label 0 only.

*Test:*
- `c_1 ~ n^p` → S6.
- `c_1 ~ base^n` with a ratio readout → `T = (ln(base)/r) n + O(ln n)`; go to S7.
- `c_1 ~ base^n` with an additive readout → eigenmodes cover only ln(1/ε) ≫ n; take the S7
  front branch.

**S6. How many modes.** The kept modes must dominate at the target depth: the residual
`(c_next/c_1)(ε/c_1)^D` must be small, where `D = ln(λ_1/λ_next)/ln(1/λ_1)`
(`lem:truncexp`).
*Test:*
- c_next/c_1 bounded and D bounded away from 0 → rank 1.
- c_next/c_1 growing → use the whole residual. With `c_next ~ c_1²/2` (complete graph),
  rank 1 needs `D ≥ 1 − O(1/ln c_1)`. Resum the tower if it follows a pattern (perfect
  matching: `ε = e^{c_1 λ_1^T} − 1`).
- Multiplet or near-degenerate pair → keep the cluster whole (`lem:cutbasis`). A pair split
  by δ gives `λ^T(a + bT)` for T ≪ 1/δ. The pair can be exact (complete graph, star). It
  can also be the even and odd parity tops, which share the mixed spectrum
  (`prop:mixedparity`; hypercube tunnelling).
- Continuum, where no rank has D bounded away from 0 (lines, rings, tree) → drop single
  modes (`rem:trichotomy`). Sum the band, or read the needed rank off the data.
- Nothing dominates at the target depth (tree) → take the S7 front branch.

**S7. Assemble T.** Solve readout(T) = ε along a named working order of limits, usually
n → ∞ at fixed ε, then small ε. This order is a nonrigorous route to the guess, and S9
checks it over a range of ε. The target keeps both exact coefficients. The two orders can
give different forms (perfect-matching strong additive, `epsilon_scaling.tex`
`prop:order`). Then take one of three branches:
- **Rank 1:** `T = ln(A/ε)/ln(1/λ_1)`, with `A = c_1` for a ratio readout or
  `A = √c_1 · E_π|u_1|` for an additive one. The Gaussian value `E_π|u_1| ≈ √(2/π)` is a
  separate approximation, and it fails on the cycle.
- **Amplitude affine in depth:** solve the implicit equation exactly
  (`lem:resonantdepth`). Substituting the leading-order T leaves a residual that does not
  depend on n but moves with ε.
- **Front:** at fixed ε the deviation must first cross a distance L(n), so `T ≈ L/v`.
  - Lines and rings: a domain wall drifts with bias q²/(q²+1), giving T ∝ n.
  - Tree: the deviation spreads as a branching random walk. Quote T along
    ε = n^(−y/ln 2), at y → 0.

**S8. Finite-size corrections.** Derive what you can of the O(1) and 1/n terms. Fit the
rest, and say what each fit absorbs. Tag each constant: [D] derived, formal (always spelled
out), numerical, [F] fitted, or conditional (name the condition).

**S9. Compare** with exact T over S2's (n, depth, ε) range. Before any fit, switch off one
approximation at a time.
*Test:*
- Residual decaying geometrically in depth → S6.
- Flat in depth → S3 or S5.
- Flat in n but moving with ε → S7.

An unresolved cluster can mimic any of these, so check S2's local rate first. If the
residuals shrink with n, deliver.
*Out:* one formula per cell, with no brackets or bounds. Attach its working order of
limits, the range compared, the tags, the assumptions, and what is open. Star unsettled
regimes.

*Earlier numberings: `_agents/planner/PATTERN-archive-2026-11-07.md` (25 bullets, e.g.
`PATTERN 15`) and `_agents/planner/PATTERN-archive-2026-09-01.md` (sections). Each opens
with a map to these steps.*
