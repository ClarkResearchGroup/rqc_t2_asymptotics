# stage_model.py extension — running notes

## Setup

Reused `weight_profile.build_M_sector_q` (full 2^n label operator, not
Aut-lumped) and `shape_lumped.build_tree` for the vertex/children structure.
Symmetry test: for a chosen internal vertex v, `swap_perm` builds the vertex
permutation that mirrors v's two child subtrees onto each other (recursive,
exploits both children being isomorphic complete subtrees); `bit_permute_labels`
turns that into a permutation of the 2^n label integers; `mode_symmetry_overlap`
computes <y, P_v y> for a normalized eigenvector y. Since P_v commutes with M
(the tree/gate structure is v-swap-invariant), a non-degenerate eigenvector of
M is automatically a pure +1/-1 eigenvector of P_v — checked, held to
1e-10 or better for every isolated eigenvalue tested.

## First surprise: n=7 spectrum

Diagonalized the full same-sign operator (dim 64) restricted to the parity-0
block, all 40-ish nontrivial eigenpairs, classified overlap under swap-at-root
(depth 0) and swap-at-depth-1. Gap 0.3443 — the number used as `mu` in the
ORIGINAL stage_model.py, and the number matching the exact rank-1 decay rate
(n-1)(1-lam1) everywhere else in this project — has overlap **+1 under both**
swaps. It is fully symmetric. The genuinely root-swap-antisymmetric mode sits
at gap 0.6733, roughly double. This immediately says the informal "mu = the
root-edge wall gap" language in the task brief is not literally true: mu is
the slowest mode of the FULLY Aut-symmetric sector (which is exactly what
`same_slowmode.py`/`mn_exact.py` compute and call lam1), not a swap-broken
"wall" mode located at the root edge specifically.

Checked n=15 (dim 16384, sparse eigsh top 80) the same way: same pattern.
mu=0.3331 (Aut-symmetric, +1 under root- and depth-1-swap alike). The next
same-band gap 0.4354 — used as the hand-guessed sub-root stage rate `.435`
in the original code — is ALSO +1 under both tested swaps: it's the SECOND
member of the symmetric-sector band, not nu_1.

## Multiplicity check

For n=7, the antisymmetric-at-depth-1 gap 1.305 appeared with `n_candidates=2`
in `assign_detail` — i.e. exactly two distinct eigenvectors both satisfy "odd
under swap at the depth-1 node, even under swap at root", matching the
expected 2^1=2 multiplicity (2 nodes at depth 1). Consistency check passed.
The depth-0 assignment's `n_candidates=9` is inflated by the loose >0.99
threshold picking up higher, non-canonical modes too; only the SMALLEST-gap
candidate is kept (that's what nu_0 reports), so this doesn't corrupt nu_0
itself, just the diagnostic count.

## n=15, depth-2 mode not found

`level_gaps(15, q, ktop=80)`'s `assign_detail['2']` came back empty (no mode
in the top-80 window satisfies the pure-single-depth-2-antisymmetric filter).
The depth-2 swap (at nodes 3..6, whose children are leaves 7..14) is the
deepest possible internal swap for n=15 and evidently sits further down the
spectrum than 80 Lanczos vectors reach. Did not raise ktop further (time
budget) — task 2's root-probe test therefore only uses nu_1 as the single
sub-root stage rate for n=15 too, same as n=7, rather than the "one stage
per level" construction the task originally envisioned.

## n=31: symmetric sector only

Built via the EXISTING `same_band.py` (Aut(tree)-lumped, dim 6,523,272,
194s wall, single run, within the 590s cap). This gives the symmetric-sector
band (mu=0.3377, then 0.404 x2, 0.454 x2, 0.701, 0.703, 0.761, 0.780 x2 —
note the DOUBLING pattern here, 2 near-equal copies per gap: that doubling is
itself Aut(tree)-orbit multiplicity within the symmetric sector, unrelated to
the 2^d antisymmetric-sector multiplicity of task 1). Did NOT attempt the
antisymmetric sector at n=31: the natural construction (pairwise-orbit lumping
of the two subtrees hanging off a chosen node, antisymmetrized) needs new
machinery pairing `shape_lumped`'s per-subtree orbit spaces, estimated
dimension ~(900)^2/2 ~ 4e5 for a depth-1 node — plausibly Lanczos-able but a
non-trivial rewrite, and the task's own fallback ("Lanczos in the root-lumped
space... else the symmetry-sector trick") suggested this might not be
required; given the task-1/2 finding below, extending the (already falsified)
antisymmetric hypothesis to n=31 would not have added information, so time
went to tasks 2/4 instead.

## Task 2: the antisymmetric-nu_1 root prediction is wrong by 2-5x

Plugging nu_1 (rigorous, antisymmetric) into `ln_A_root([nu_1], mu)` gives
0.448 vs exact 0.869 at n=7 q=2 (should be an OVER-estimate if wall crossings
were rate-limiting the way the model assumes; instead it's an under-estimate,
because nu_1=1.305 is much FASTER than the 0.78 the fit actually needed — a
faster sub-stage means the "fill" finishes faster, shrinking the tail that
the mu-reweighted integral picks up). The symmetric-band heuristic (same
numbers as `same_band.md`, just now correctly labeled as symmetric-sector
gaps rather than wall gaps) reproduces exact ln A1(root) to a few percent at
every (n, q) tried. Concretely: **the recursion structure in stage_model.py
(hypoexponential-max cascade, `ln_A_root`) is a reasonable EMPIRICAL fit to
the symmetric-sector spectrum, but its physical narrative ("nu_k = wall gap at
level k, antisymmetric under child swap") does not survive a rigorous
symmetry check.** What actually reproduces the exact numbers is closer to:
"treat the first few gaps of the SAME slow-mode sector that governs mu itself
as if they were independent per-level stage rates" — a within-sector
approximation, not a cross-sector (symmetric vs antisymmetric) decomposition.

## Task 3: leaf probe structurally cannot match n=7

Scanned `ln_A_leaf([x, mu], [], mu)` over x in [0.05, 20]: monotonically
decreasing from >70 (x=0.05) to an asymptote near 4.4-4.5 as x -> infinity
(values at x=8,12,20: 4.510, 4.496, 4.484). The exact target is 1.735 —
below the x->infinity floor of this construction, so NO climb rate
reproduces it: the sequential-climb-then-cross-root-edge model is missing a
mechanism that would let the leaf-anchored process reach smaller amplitudes
than "climb is instant, only the final mu-crossing matters" allows. Likely
culprit: the model never lets the climbing leaf's OWN early history discount
against sibling subtrees it never has to wait for (a leaf-anchored process
should, if anything, decorrelate MORE partial structure than the root probe,
not less) — but diagnosing the correct mechanism is out of this budget.
Reported as a rejected construction, not tuned further. The n=15 numeric
near-match (4.24 vs exact 4.4227) found while poking at this is very likely
coincidental given n=7's clean failure, and is not used for anything.

## Files

- `stage_model.py`: `level_gaps`/`run_task1` (symmetry classification),
  `run_task2` (root comparison), `ln_A_leaf` (task 3, rejected), `run_task4`
  (extrapolation).
- `results/stage_model/level_gaps_n{7,15}_q{2,3,4}.json`: full per-mode
  overlap tables.
- `results/stage_model/same_band_n31_q2.json`: symmetric-sector band at
  n=31 (from `same_band.py`, not new code).
- `results/stage_model/task2_root_comparison.json`,
  `task4_extrapolation.json`.

Total new wall time: ~4s (n=7,15 level_gaps) + 194s (n=31 same_band,
background) + negligible (task2/task4 arithmetic). All single runs, all
under the 590s cap.
