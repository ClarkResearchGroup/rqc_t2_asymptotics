# mu_gap: μ(q) to accuracy ε

**Verdict.** The criterion is met, with one caveat. `mu_gap.py` (353 lines, numpy/scipy) returns an estimate and a rigorous upper bound, at a cost that is a power of 1/ε for each q > 1. The caveat: the ε guarantee rests on a measured decay rate and a heuristic stopping rule.

**Construction.** The wall operator A (diagonal |S|, off-diagonal −p·deg_S(v) per vertex flip) acts on wall sets of the infinite binary tree reached from the root wall, lumped by tree automorphisms. A hop into state T costs log(|T|/p). The truncation keeps states with path cost ≤ τ (Dijkstra). μ_τ is its lowest eigenvalue (ARPACK), extrapolated geometrically over checkpoints where the orbit count doubles.

**Proven.**
- μ ≤ μ_τ: −A has nonnegative off-diagonal entries, so principal submatrices and lumping cannot push the Perron eigenvalue below the finite-n one. Each run checks this with a Collatz–Wielandt certificate.
- At most 8^(τ/ln2+3) states have cost ≤ τ.
- A is not diagonally symmetrizable (removing an isolated flipped vertex has no reverse move). So Lanczos and Kato–Temple do not apply, and there is no rigorous lower bound.

**Empirical.**
- μ_τ − μ decays geometrically: ratio per unit τ is 0.88, 0.80, 0.72, 0.64 at q = 1.5, 2, 3, 4. Orbit counts grow ×1.3 per unit.
- The root-sector eigenvalue equals lim μ_n: agreement with independent values is 2e-8 (q = 2), 1e-12 (q = 8).
- Every completed validation run had |error| ≤ 0.35ε.

**Complexity.** Time ∝ ε^(−α), with α ≈ 3.5, 1.9, 1.0, 0.5, ≲0.2 at q = 1.25, 1.5, 2, 3, 4; α = ln 1.3 / ln(1/ratio) ≈ 1/(q−1) as q → 1. In 600 s: ε = 1e-8 for q ≥ 3, 1e-6 at q = 2, 1e-4 at q = 1.5.

**Why not r-flip/depth truncation.** Depth must grow with r, with about D^(2r−2) orbits, so cost is ε^(−O(log log 1/ε)). At q = 2, error 1.4e-4 takes 3.5e5 orbits there, 10^3 here.

**Revision.** A proven error bar needs a positive supersolution of the infinite operator (a lower bound). Until then, read the criterion as: rigorous upper bound plus validated estimate.

Word count: 363 by wc for the whole file; about 340 of prose
