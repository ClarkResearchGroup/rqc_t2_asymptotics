# Leaf-anchored few-wall reduction: result is negative

Code: `mu_anchored.py`. Same wall operator as `mu_series_bign.py`/`mu_algebraic.py`.
Adds edge "level" = leaf-depth of the child endpoint (0 = a leaf edge, max =
root-adjacent), and a leaf-anchored operator at fixed L (levels 0..L-1
tracked), two boundary treatments at level L, both built by reusing the
existing finite-tree construction at height L+1 (n'=2^(L+1)-1):

* **cut**: the finite tree's own root (degree 2) is the boundary. Literally
  identical to the existing n'-tree, K-truncated calculation.
* **open**: same tree, but the root gets one extra phantom incident edge
  (never populated), so it behaves like a degree-3 interior vertex; any move
  that would set that edge (birth a wall at level L) lands outside the
  tracked state set and is dropped — the literal "drop moves creating walls
  above L" reading, everything below level L identical to the real tree.

## Step 1: ground-state wall profile [EXACT within K; K=4,6 not fully K-converged at p=0.4]

Not anchored. Mass by wall count keeps rising to the truncation cap at
p=0.4/q=2, n=31/K=6 (0.9,4,10,20,32,34% for k=1..6 — still growing, matching
`mu_algebraic.md`'s K=6-unconverged note there); flatter but still spread
across all k at p=4/17/q=4 (18,21,13,21,19,9%).

More decisively: mass by the *deepest* wall's level is concentrated next to
the CURRENT ROOT, not the leaves — 76% (n=31,q=2), 87% (n=31,q=4), 89%
(n=63,q=2) of mass has its deepest wall at the top level. Single-wall
amplitude (mean mass per state) grows by orders of magnitude from leaf to
root-adjacent level: ratios 1 : 10 : 259 : 1.2e6 (n=31,q=2), 1 : 6 : 12 : 13 :
1.4e25 (n=63,q=2). This tracks the *current root*, not a fixed distance from
leaves, at both n=31 and n=63 — the opposite of "bounded distance from
leaves, n-independent."

## Step 2: L,K convergence, p=0.4 (q=2)

| L | n' | cut K=4 | cut K=5 | cut K=6 | open K=4 | open K=5 | open K=6 |
|---|---|---|---|---|---|---|---|
| 2 | 7  | .3443 | .3443 | .3443 | .6077 | .6077 | .6077 |
| 3 | 15 | .3344 | .3333 | .3331 | .4609 | .4597 | .4596 |
| 4 | 31 | .3483 | .3395 | .3381 | .4266 | .4223 | .4215 |

target 0.3392, matched at p=0.3, 4/17, 8/65 too (checked; `cut` to 3-4
digits by L=4,K=6, `open` stuck 15-30% high). `cut`+growing L is not new
information — it *is* the n=2^(L+1)-1, K-truncated calculation already in
`mu_algebraic.md`. `open` is the actual anchoring test, and fails: it
saturates by L=3 at fixed K (L=3->4 moves mu <1%) but stays 15-30% off
target, and growing K at fixed small L barely helps (K=4->6 at L=4 moves mu
<2%) — the boundary error is structural, not a truncation artifact.

**CAVEAT:** the `cut, L=4, K=6` run took ~3900s, over the project's 600s cap
(background jobs at L=6+ with K=4 were killed after running >1hr un-converged
— C(126,4)=10.3M states is not tractable in pure Python). Flagged, not
rerun given the result was already decisive.

## Step 3: no symbolic characteristic polynomial

Not attempted. The premise a small-L, small-K matrix would need — that
`mu(p) = lim_L` of a *bounded-size* operator — is what step 2 falsifies:
`open`'s bounded-L operator converges to the wrong number regardless of K,
so no small (L,K) matrix, symbolic or numeric, can reach `mu(p)`. A
symbolic char. poly. of the (already tiny) K=1 sector is exact but trivial
(`mu=1-p` from the 2-state root pair, the already-known large-q leading
term) and not informative beyond that.

## Verdict

The slow mode is **not** a leaf-anchored, n-independent few-wall state at
the target p values (p up to 0.4). Its dominant wall support scales with
the distance to the root, i.e. with n. `mu(p)` as `lim_L` of a
K,L-bounded matrix is falsified for the `open`/interior-boundary reading;
the `cut` reading trivially reduces to the already-known n-dependent
K-truncated sequence, giving no new reduction in problem size.
