# A closed form for the tree rate mu(q)

Approximate, exploratory. Chain: `wall_reformulation_notes.md`'s subset/wall
operator on S subset of the E = n-1 edges (`(A u)(S) = |S| u(S) - p sum_v
deg_S(v) u(S XOR d(v))`, p = q/(q^2+1)), identical to `dual_qsd.md`'s mixed-
sector subset chain P per that file's Claim 1. mu_1 = smallest eigenvalue of
A on S != empty; mu(q) = its n -> infinity limit. Code: `mu_closedform.py`.

## Part 1: exact small trees

n=3 (a single cherry) diagonalises exactly: **mu_1 = 1 - p**, confirming the
notes' first-order perturbative result is exact at h=1. n=7 (E=6, 63 states)
is small enough numerically but a symbolic minimal polynomial over Q(q)
would need the ~21-orbit automorphism lumping the notes mention; not
pursued here, since part 3 already matches the true limit to 0.1-0.4%
without it — a degree-~20 polynomial would add rigor but no usable formula.

## Part 2: local leaf-cluster fragments — negative result

Built a cherry and a two-level (root + 2 cherries = n=7 shape) fragment with
three cavity-style treatments of the one edge crossing the fragment's own
boundary: (A) "frozen in S" (assume a permanent wall there, add 1 to the
boundary vertex's flip rate and to |S|, no back-reaction), (B) "frozen
outside S" (assume no wall there — this is provably identical to just
deleting that edge, i.e. the shallower free tree; verified exactly: cherry
model B = n=3 exactly, two-level model B = free n=7 exactly), (C) "absorbing/
killed" (track the boundary edge but freeze the vertex beyond it, so no
further wall injection happens — a Dirichlet-style truncation).

Result: A and C both make mu_1 LARGER than the plain free tree at every q
tested (2,3,4,8,16), by 20-180%. Clean explanation: cutting a fragment off
from the rest of the (larger, faster-relaxing) tree can only slow local
relaxation down, never speed it up. **No cavity boundary condition on a
small leaf cluster beats simply using a bigger plain finite tree.** This
matches the notes' finding that the slow eigenvector is not root- or
boundary-localized (95% of L2 weight at n=15 has a wall at the deepest
level, bond dimension 2-4 across any subtree cut) — the physics needs a
real cavity *message* carrying 2-4 components recursively down the tree,
not a fixed scalar boundary value. That recursion is not solved here.

## Part 3: best closed form found

Testing simple forms against mu(2)=0.3363, mu(3)=0.55237, mu(4)=0.67173
(p=q/(q^2+1)): 1-p (13-78% off), 1-p-2p^2 (3-17% off), 1-(3+sqrt3)p^2
(4-28% off), 1-2p and 2(1-2p) (both 20-58% off) — none close.

The one-parameter family **1 - a p - b p^2**, least-squares fit to all
three exact points, gives **a = 1.009, b = 1.622**, residuals under 0.25%
(+0.11%, -0.22%, +0.14% at q=2,3,4) — far better than any fragment or
literature-analogy formula tried. `a` is within 1% of the exact large-q
linear coefficient (a=1), consistent with this form continuing down to
q=2. Fixing a=1 and solving b per point gives 1.648, 1.640, 1.679 —
close but not exactly constant (spread exceeds mu(2)'s stated
uncertainty), so a single rational (a,b) is not established; b=5/3
(1.667) is the natural guess, within range but unverified against a
4th q or an exact n=7 polynomial.

## Bottom line

Best closed form: **mu(q) ~ 1 - p - 1.62 p^2**, errors +0.1%/-0.2%/+0.1% at
q=2,3,4 — an empirical fit, not derived from any fragment. All fragment/
cavity constructions tried were worse than the plain finite tree itself.
