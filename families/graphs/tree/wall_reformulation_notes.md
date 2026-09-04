# Tree: the wall reformulation (session notes, 2026-09-03)

Stream-of-consciousness working notes, not a tight document.

## The reformulation  [VERIFIED numerically, 1e-14]

Same-sign t=2 label chain, restated: pick an edge uniformly from the `E = n-1`
edges; if its endpoints agree do nothing; if they disagree collapse both to 0
or both to 1, each with weight `p = q/(q^2+1)` (= 2/5 at q=2). So

    K = I - A/E .

On a **tree** the map `b -> S(b) = {disagreeing edges}` is exactly 2-to-1 onto
*all* of `2^E` — no cycles, so no constraint on which edge subsets occur. The
two collapse moves are "flip endpoint i" and "flip endpoint j", and flipping a
vertex `v` toggles exactly the edges incident to `v`. Hence, writing `d(v)` for
the incident-edge set and `deg_S(v) = |S ∩ d(v)|`:

    (A u)(S) = |S| u(S)  -  p * sum_v deg_S(v) * u(S XOR d(v))

with `S = ∅` the stationary mode (delete that row and column). Equivalently, in
vertex-spin form, `A = sum_{e=(i,j)} P_e (1 - p(X_i + X_j))` with
`P_e = (1 - Z_i Z_j)/2` — a 2-local non-symmetric spin Hamiltonian on the graph.

`gap = mu_1 / (n-1)`, `mu_1` the smallest eigenvalue of A on `S != ∅`.

Checks run (`scratchpad/wall.py`): b-space `2^n` build vs wall-space `2^E` build
agree to 1e-14 at n=8,10,12.

**Which sector is this?  BOTH -- the rate is sector-independent.**  Built the
chain directly from the repo's own `shared.kernels.edge_kernel(2, sector)` at
n=8,10,12 and split the same-sign sector by label parity (n=12):

    same-sign, parity 0 (even):  lambda_1 = 0.9706015486241981
    same-sign, parity 1 (odd):   lambda_1 = 0.9705737652979789
    mixed sector:                lambda_1 = 0.9706015486241950
    this wall chain:             lambda_1 = 0.9706015486241923

So the wall chain reproduces the dominant rate shared by the mixed sector AND
the even-parity same-sign block; the value recorded as "same" in
`results/rank8_maxsite_n*.json` (0.9705737652979867 at n=12) is the ODD-parity
block, which is strictly smaller -- odd-weight labels decay faster, per
PATTERN 7.  An earlier draft of these notes claimed the wall chain "is the
mixed sector"; that was wrong, and matching `lambda_1` cannot identify a sector
here because the two coincide.

CONSEQUENCE: every rate result in this file (path, cycle, the tree `mu_1`
tables, the complete-tree sequence, the large-q expansions) is
sector-independent.  It also means the wall picture does NOT settle the
`additive_strong` sector question, which is about AMPLITUDES at each sector's
argmax, not about rates.

Note this makes the notes' `n(1-lambda_1) -> 0.35` the slightly wrong
normalisation: `(n-1)(1-lambda_1) = mu_1` is the natural constant, and
recomputing from the recorded lambda_1 gives `mu_1 = 0.3329 .. 0.3351` over
n=16..21, not 0.35.

## Complete trees, q=2  [VERIFIED]

    n=3   mu_1 = 0.600000000
    n=7   mu_1 = 0.344261289
    n=15  mu_1 = 0.333061087

Differences -0.2557, -0.0112. Suspiciously near 1/3, but per PATTERN that is
closeness, not flatness — needs n=31 and the q-dependence before it is a claim.
n=31 (E=30) is reachable by automorphism-orbit lumping: orbit counts by height
are 3, 21, 903, 1631721. n=63 is not (~1.3e12 orbits).

## Eigenvector: what it is NOT  [VERIFIED]

* **Not a product over walls.** Fitting `log u(S)` additively in the wall
  indicators gives R^2 = 0.26 at n=15, `max|resid| = 2.19`, and the ratios
  `u(S+e)/u(S)` range over 0.012 .. 30.6. Ising/BP-style product ansatz is dead.
* **Not localized near the root.** 95% of the L2 weight at n=15 has a wall at
  the deepest level; `E|S| = 5.37` of 14 edges (n=7: 2.57 of 6; n=3: 1.14 of 2).
  So the "wall bound near the root" story is wrong, and the two candidate
  bottleneck mechanisms already rejected in `theory_rate_attempt.tex` were
  rejected for the right reason.
* Strictly **positive** on every nonempty S (Perron), so single-signed — the
  argmax-by-sign route of PATTERN 14 will not discriminate here.

## Eigenvector: what it IS  [VERIFIED]

Hierarchically compressible. Singular values of `u` reshaped across a subtree
edge cut, normalised, at n=15 (cut at subtree(1), 6 inside edges):

    right: 1.00  3.99e-1  2.14e-2  9.52e-3  3.51e-4  9.33e-5  1.31e-5  2.33e-6
    left:  1.00  2.52e-1  1.81e-2  1.25e-3  7.28e-4  5.99e-5  1.93e-5  1.25e-5

Bond dimension 2 to ~2%, bond 4 to ~3e-4. This is a tree tensor network with
small bond dimension — i.e. the closed form to look for is a **cavity recursion
with a 2- or 3-component message**, not a scalar per edge. That is the concrete
next ansatz.

Single-wall amplitudes depend only on edge depth (as Aut-invariance requires),
normalised to depth 1: n=15 gives 1.000, 0.206, 0.064; n=7 gives 1.000, 0.323.

## Gauge  [DERIVED, algebra not yet checked in code]

`K G = G K^T` verified numerically at n=4,5,6 to 1e-13, with
`G = ⊗_v [[q^2, q],[q, q^2]]` the Gram of the permutation-operator basis. So K
is self-adjoint in the **`G^{-1}`** inner product (not `G`), and the symmetric
gauge is `w = G^{-1/2} u_R`.

`G^{-1/2} = ⊗_v (I + t X_v)` up to scale, with

    t = (sqrt(q-1) - sqrt(q+1)) / (sqrt(q-1) + sqrt(q+1))     [= -(2 - sqrt 3) at q=2]

and in wall coordinates `X_v` is exactly `S -> S XOR d(v)`, so the gauge change
is an O(n)-pass local smoothing on the same state space. NOT YET VERIFIED in
code — derived by hand from `g = q(qI + X)`.

Why this matters: in the stochastic gauge `mu_1 = 0.333` sits against a
diagonal expectation `E|S| = 5.37`, i.e. a 15x cancellation against the
off-diagonal. Any variational/mean-field reading of the eigenvector has to
happen in the symmetric gauge, and PATTERN 19's amplitude ratio wants `w`
anyway.

## The wall-number grading  [VERIFIED]

Flipping a vertex `v` of degree `D` carrying `k` incident walls sends
`|S| -> |S| + D - 2k`, with amplitude proportional to `k`:

| vertex        | k=1 | k=2 | k=3 |
|---------------|-----|-----|-----|
| leaf     D=1  | -1  |     |     |
| root     D=2  |  0  | -2  |     |
| internal D=3  | +1  | -1  | -3  |

Measured state-level-change histograms confirm it: `d=1` (path) has jumps
`{0, -1, -2}` only, `d=2` has `{+1, 0, -1, -2, -3}` and nothing above `+1`.

So **on a path `A` never raises the wall count** — it is exactly triangular in
`|S|`, its spectrum is the union of the diagonal blocks, and the one-wall block
is `1 - p(shift+ + shift-)` with Dirichlet ends. Hence

    path:  mu_1 = 1 - 2 p cos(pi/n)     [VERIFIED exact, 1e-16, n=5,7,9,11,13]

and the **left** eigenvector is exactly zero on `|S| >= 2` (machine zero at
n=5..11), while the right eigenvector is dressed across every level
(`P(|S|=1)` = 0.52, 0.30, 0.18, 0.11, 0.066 at n=5,7,9,11,13). Textbook
`rem:baredressed`.

On a binary tree the only wall-raising move is an **internal (degree-3) vertex
with exactly one incident wall, raising by exactly one, amplitude `p`**. That is
the whole difference between path and tree: a wall cannot move without
branching, except at the root. This is the object `theory_rate_attempt.tex`
was reaching for when it said the dynamics must live on the line graph.

## Large-q (small-p) expansion  [DERIVED + numerically consistent]

`p = q/(q^2+1) -> 0` as `q -> inf`. At `p = 0`, `A = diag|S|`, ground energy 1,
degenerate over all `E` single-wall states.

*First order.* `PVP` is nonzero only where a move preserves `|S| = 1`, i.e. only
at a degree-2 vertex. In a binary tree that is **the root and nothing else** —
leaves send the wall to `∅`, internal vertices branch. So `PVP` is the root-edge
swap `[[0,1],[1,0]]`, giving

    mu_1 = 1 - p,   eigenvector (e_L + e_R)/sqrt(2)

which is *exactly* the height-1 answer (n=3), verified at q=2,3,4,5,8,16 — at
height 1 the root is all there is, so first order is the whole answer.

*Second order.* `Q V psi = (|c(1)> + |c(2)>)/sqrt2` with `c(i)` the two child
edges of root-child `i`, and `<e_L|V|c(1)> = deg_{c(1)}(1) = 2`, so `E_2 = -2p^2`:

    mu_1 = 1 - p - 2 p^2 + O(p^3)

Measured `(mu_1 - (1-p))/p^2` at q=16 is -1.98 (n=7) and -1.89 (n=15).

At q=2 (`p=0.4`) the truncated series gives 0.28 against the true 0.337, so the
series needs resummation there — but it fixes the *shape* of the eigenvector:
the leading term is the symmetric root pair and the corrections are the
descendant cascade, which is exactly the observed top-amplitude ordering at
n=15 (`{(0,1)}`, then `{(1,3),(1,4)}`, then `{(0,1),(0,2),(2,5),(2,6)}`, ...).

## mu_1 data  [VERIFIED exact]

Complete trees (n = 2^h - 1); h=4 by automorphism-orbit lumping
(orbit counts 3, 21, 903, 1631721), validated against brute force at h=1,2,3:

| h | n  | q=2          | q=3          | q=4          |
|---|----|--------------|--------------|--------------|
| 1 | 3  | 0.600000000  | 0.700000000  | 0.7647058824 |
| 2 | 7  | 0.3442612887 | 0.5448137004 | 0.6645273480 |
| 3 | 15 | 0.3330610874 | 0.5516741281 | 0.6716127119 |
| 4 | 31 | 0.3376793825 | 0.5523039526 | 0.6717303916 |

q=2 is **non-monotone** (down then up), so `1/3` is dead; Aitken on the last
three gives `mu_1(h->inf) ~ 0.3363`. q=3 and q=4 converge monotonically and much
faster (Aitken 0.55237, 0.67173) — q=2 sits near whatever changes that.

Incomplete BFS trees, q=2, exact from the wall route (`scratchpad/bign.py`,
`bign.json`) — n=17..22 were previously only rank-8 in this family, and n=22
took 212 s here against a 27-minute over-cap failure before:

    n :  4      5      6      7      8      9     10     11     12
   mu : .43431 .42840 .34821 .34426 .32774 .32670 .33461 .33848 .32338
    n : 13     14     15     16     17     18     19     20     21     22
   mu : .32224 .32976 .33306 .33281 .33291 .33368 .33394 .33479 .33505 .33523

These `lambda_1 = 1 - mu/(n-1)` agree with the recorded rank-8 values to 1e-13
at n=12,16,17,18,19,20,21 — and they match the **mixed** column every time, so
the chain in these notes is the mixed (1,1) sector. The same-sign sector is a
different chain and is not yet reformulated. FLAG.

## Status of the eigenvector hunt

Ruled out: product over walls; localization near the root at q=2. Established:
bond dimension 2-4 across subtree cuts; leading large-q form is the root pair
plus descendant cascade. The shape to chase is a **cavity/tree-tensor recursion
with a 2-3 component message per edge**, whose large-q limit must reproduce
`1 - p - 2p^2` and whose `d=1` specialisation must reproduce
`1 - 2p cos(pi/n)`. Those are two hard constraints on any candidate.


## Trivalent (Cayley-3) trees — the large-q laboratory  [DERIVED + VERIFIED]

A tree with every vertex of degree 3 or 1 is a *trivalent* (cubic) tree; the
symmetric one, three complete binary subtrees on a central vertex, is the ball
of radius h in the 3-regular tree, i.e. a **Cayley tree of degree 3** (the
infinite version is the Bethe lattice). Complete sizes are n = 4, 10, 22, 46.
BFS-filling gives a *pure* trivalent tree only at even n; odd n always leaves
one degree-2 vertex.

**Why it is the cleaner object.** `PVP` is nonzero only at a degree-2 vertex.
Delete the degree-2 root and `PVP == 0` identically: the first-order term
vanishes, the `1 - p` root bound state is gone, and

    mu_1 = 1 - C p^2 + O(p^3).

Verified by direct diagonalisation of A: `(1-mu_1)/p` at q=512 is 1.0039 for the
rooted binary tree (-> 1) and 0.0092 for the trivalent one (-> 0).

**The second-order object.** With the first order gone, the leading term is the
degenerate-PT effective matrix on the E single-wall states — an `E x E` matrix,
`O(E^2)` instead of `2^E`, with purely local rules. From `e=(i,j)`,
`V|e> = |d(i)\e> + |d(j)\e>` (a leaf endpoint gives the excluded empty set).
Returning from `m = {f,g}`: flip the shared vertex, amplitude `deg_m(v) = 2`,
back to `e`; or flip a *leaf* far-endpoint of `f`, amplitude 1, landing on `g`.
Nothing else returns to a single wall (an internal far-endpoint `w` gives
`|m XOR d(w)| = 2+3-2 = 3`). So

    N[e,e] += 2  per internal endpoint
    N[e,g] += 1  when e,g share v and the third edge at v ends in a leaf

and `mu_1 = 1 - p^2 * lambda_max(N) + O(p^3)`. This N is the wall-hopping
operator on the line graph that `theory_rate_attempt.tex` identified as the
right object; the trivalent tree delivers it as the *leading* term rather than
a correction. Code: `scratchpad/neff.py::N_matrix`.

**Closed form.** N has bulk diagonal 4 and hops only next to leaves, so the top
mode localises on one leaf-adjacent 3-star, `[[4,1,1],[1,2,0],[1,0,2]]`, whose
top eigenvalue solves `lambda^2 - 6 lambda + 6 = 0`:

    C = 3 + sqrt(3) = 4.7320508...      mu_1 = 1 - (3+sqrt3) p^2 + O(p^3)

**exactly independent of n** — checked at every complete Cayley tree from n=10
to n=6142, and against direct diagonalisation of A at n=10 (measured 4.7320 at
q=512). The mode's weight is 0.7887 on the stem edge and 0.2113 on its two leaf
edges, identical at n=22 and n=46. At large q the slow mode sits at the
**boundary**, not the root and not the bulk (bulk diagonal 4 < 4.732) — the
opposite of the rooted binary tree, whose large-q mode sits at the root.

**This explains the sawtooth** (open item 4 of `theory_rate_attempt.tex`, which
guessed "BFS height jumps at n=2^k, unconfirmed"). `lambda_max(N)` takes exactly
two values, alternating with the BFS fill:

    C = 4.73205081  at n = 10,14,18,22,26,30,34,38,46,70,94,190,...
    C = 5.34292308  at n = 12,16,20,24,28,32,36,40,100,...

and they line up with the measured q=2 sawtooth, larger C giving smaller mu_1:

    n    10     12     14     16     18     20      (q=2, exact)
    mu  .3986  .3749  .3966  .3766  .3961  .3803
    C   4.732  5.343  4.732  5.343  4.732  5.343

So the sawtooth is **local leaf-cluster geometry**, not tree height. CAVEAT:
demonstrated for the trivalent family only. The rooted-binary sawtooth is
presumably the same mechanism but has NOT been checked there — first order does
not vanish for that family, so the analysis is different. Open.

**q=2 exact, complete Cayley trees:** n=4: 0.5566018868, n=10: 0.3986253102,
n=22: 0.4048400136. Still non-monotone (down then up), same as the rooted binary
family; Aitken on the three gives ~0.4046. So making the root regular does NOT
smooth the finite-size sequence — it explains it instead.


## Framework validation on other families  [VERIFIED]

The wall picture is not tree-specific; it applies to any graph, with the caveat
that on a graph with cycles the image of `b -> S(b)` is only the **even** edge
subsets (a cycle constrains the parity), not all of `2^E`. Two checks:

* **path** — reproduces the board's `1-lambda_1 = 1/(5(n-1))` as the large-n
  limit of the exact `mu_1 = 1 - 2p cos(pi/n)`.
* **cycle** — the board has `1-lambda_1 = 2(1-2c)/n`. The wall picture says a
  cycle has no one-wall sector (parity), so the slowest mode carries **two**
  walls; and two walls annihilate on contact (both edges at a vertex being walls
  means flipping it lands in the absorbing empty set), so the relative
  coordinate is one particle on `n-1` sites with Dirichlet ends. That predicts

      cycle:  1 - lambda_1 = 2(1 - 2 p cos(pi/n)) / n        p = q/(q^2+1)

  verified to 1e-14 at q = 2, 3, 5 and n = 6, 8, 10, 12, 14. This is the board's
  formula plus its finite-n correction; `2(1-2c)/n` is its `n -> inf` limit.
  SUGGESTION (not done, another family's file): `graphs/cycle` could take the
  sharper form.

## Next steps

1. Cavity/TTN recursion for the eigenvector (see constraints above).
2. Third order of the large-q series; check whether a Pade/resummation reaches
   p=0.4.
3. The same-sign ODD-parity block is the one the wall chain does not give;
   reformulate it if the odd block ever matters (it decays faster, so it does
   not set the rate).
4. Push the exact route past n=22 (memory-bound at 2^E).
5. Redo the diagnostics in the symmetric gauge (`G^{-1/2}`, still unverified).
6. Check whether the rooted-binary sawtooth has the same leaf-cluster cause.
7. Third order of `N` — does the leaf-localised mode survive to p=0.4, or does
   it delocalise? That crossover is the likeliest cause of the non-monotone
   h-sequences in both families.
