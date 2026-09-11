# Exact characteristic polynomials, height 2 and height 3

Exact characteristic polynomials of the orbit-lumped wall operator
`diag(D) - p*Wmat` (`mu_series.py`'s `build_orbit_lumped_n7`, generalized
to any height via a recursively-generated wreath Aut(tree)). Code:
`mu_height2.py`. Faddeev-LeVerrier with exact `Fraction` arithmetic
replaces symbolic sympy determinants, far too slow past N~20.

**Convention:** matched against the raw smallest eigenvalue of the
operator itself, not `(n-1)(1-lambda_1)` — `mu_series.py` route2's own
validated convention (its `true7` check compares `min(eigvals(...))`
directly to these numbers), reproducing them to ~1e-11.

## Height 2 (n=7, E=6), full orbit sector, N=20

N=20 nonempty-subset orbits (+1 for S=0 -> 21, matching the docstring).
Fast enough (~0.03s/p) to reconstruct the exact bivariate P_2(lambda,p):
22 rational-p samples, Faddeev-LeVerrier each, Lagrange-interpolate each
lambda-power's p-dependence exactly (max degree 17 in p) — validated
exact at an unsampled p. Degree 20 in lambda.

**P_2 = (lambda-6)*Q_2(lambda,p) exactly** (zero remainder; lambda=6 =
max(D) is a p-independent root always). Q_2 has degree **19**, above the
<=6 threshold for printing coefficients — no further reduction beyond
this one trivial root.

Root check (smallest root of Q_2) at p=2/5, 3/10, 4/17 (q=2,3,4): target
0.3442612887 / 0.5448137004 / 0.6645273480, computed matches to 8e-12,
2e-11, -3e-11.

Small-p series (lambda = 1-p-2p^2+c3 p^3+c4 p^4 into Q_2, solved order by
order): **c3=0, c4=4** exactly — reproduces `mu_series.py` route2's
independently-derived perturbative result verbatim.

## Height 3 (n=15, E=14)

Full orbit sector: **N=902** (+1 -> 903, matching the docstring), Aut
order 2^7=128 (7 internal vertices). Out of budget for exact
Faddeev-LeVerrier (N=115 already ~17s per polynomial; worse than linear
in N). Fell back to the **<=4-wall truncation** (mu_algebraic.py style,
dropping transitions leaving the tracked set): **N=115** orbits.

One exact degree-115 char. poly at p=2/5, factored: (deg94,mult1) +
(1,mult15) + (1,mult3) + (1,mult3) — small rational-root clusters plus
one irreducible degree-94 factor holding the physical root; not reduced
to closed form at this size. Cross-checked by evaluating the exact
polynomial at numpy's dense-eigenvalue root: 1.4e-17 relative to local
coefficient scale, i.e. a genuine root.

Root check against the true n=15 target (truncation is approximate, not
exact — matches `mu_anchored.md`'s L=3,K=4 "cut" row 0.3344 at p=0.4):
targets 0.3331/0.5517/0.6716 (q=2,3,4) vs. truncated 0.334420/0.551765/
0.671627 — diffs +0.40%, +0.01%, +0.00%. Error shrinks fast with q, as
expected.

Small-p series: exact extraction skipped as moot given the truncation is
already approximate; route-1-style numeric fit instead
((mu-1+p+2p^2)/p^3 vs p, 8 points in [0.01,0.08]): **c3=1.998,
c4=-2.872**.

## Series comparison, p^0..p^4 (lambda = 1 - p - 2p^2 + c3 p^3 + c4 p^4)

- large-n (known): c3=2, c4=-2.91
- n=7 exact: **c3=0, c4=4**
- n=15, K<=4 truncated: **c3=1.998, c4=-2.872**

p^0,p^1,p^2 (1,-1,-2) are n-independent already at height 2 (exact),
matching the known large-q leading order. p^3,p^4 are **not**
n-independent at n=7 (0 and 4 — wrong sign/magnitude vs. 2 and -2.91),
but the n=15 truncated estimate is already close to both large-n values:
n-independence of p^3,p^4 sets in between height 2 and height 3, not at
height 2. Caveat: the height-3 numbers use a K<=4-truncated operator, so
"close to large-n" is suggestive, not proof.
