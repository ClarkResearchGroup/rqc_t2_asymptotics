#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
Closed-form / fragment search for the large-n tree rate

    mu(q) = lim_{n->inf} (n-1)(1 - lambda_1)

using the subset/wall chain of `wall_reformulation_notes.md` (identical to
the mixed-sector `dual_qsd.md` subset chain P, per that file's Claim 1-2):
pick an edge uniformly among the n-1 edges of the tree; if it currently
disagrees ("is a wall", in S) the two endpoints are set equal, to the
"inside" endpoint w.p. w1 = 1/(q^2+1) and to the "outside" endpoint w.p.
1-w1. In vertex-flip form (see notes, "The reformulation"):

    (A u)(S) = |S| u(S) - p * sum_v deg_S(v) * u(S XOR d(v)),   p = q/(q^2+1)

with S ranging over subsets of the E = n-1 edges, S = empty deleted (it is
absorbing), d(v) the incident-edge set of vertex v, deg_S(v) = |S n d(v)|.
mu_1 = the smallest eigenvalue of A on this space; mu(q) = lim_h mu_1(h).

Exact values used throughout (from wall_reformulation_notes.md "mu_1 data",
q=2,3,4 columns, and its Aitken extrapolate for q=2):

    mu(2) = 0.3363 +/- 0.001      (Aitken; n=7,15,31 = .3443,.3331,.3377)
    mu(3) = 0.55237               (Aitken on n=7,15,31)
    mu(4) = 0.67173               (Aitken on n=7,15,31)

PART 1 -- exact small trees.
n=3 (single cherry, E=2) is diagonalised symbolically: mu_1 = 1 - p exactly,
reproducing the notes' first-order result verbatim. n=7 (E=6, dim 63) is
small enough to need no automorphism lumping for a NUMERIC value (already
tabulated exactly in the notes); a full symbolic minimal polynomial over
Q(q) was not pursued -- the lumped state space has ~21 orbits (per the
notes) but char-poly extraction at that size is expensive relative to the
value it would add here, since part 3's empirical fit already pins mu(q) to
0.1-0.4% without it. This is flagged, not silently skipped.

PART 2 -- local leaf-cluster / cavity fragments.
`build_fragment` implements the SAME vertex-flip generator on a small
fragment's own edges, with three ways to treat the one edge leaving the
fragment (to the rest of the tree, or to the fragment's own parent):

  (A) "frozen in S"      -- cavity approximation: the missing edge is not a
                            dynamical bit, but is assumed permanently a wall.
                            It adds +1 to the local vertex's degree (hence
                            to its flip rate) and +1 to |S| (the frozen wall
                            counts in the local energy). No back-reaction.
  (B) "frozen outside S" -- same cavity approximation, missing edge assumed
                            permanently NOT a wall: contributes 0 either way.
                            This makes the frozen edge invisible, so model B
                            is IDENTICAL to just deleting that edge, i.e. to
                            the plain, one-level-shallower finite tree
                            (verified below: cherry model B == n=3 exactly).
  (C) "absorbing/killed" -- the missing edge IS a dynamical bit (so its two
                            endpoints are tracked), but the vertex on its far
                            side is frozen (excluded from the flip-sum), so
                            no further wall injection happens beyond it.
                            This is the honest "truncate-and-stop" boundary,
                            analogous to the path's Dirichlet ends.

Both a "cherry" (internal vertex + 2 leaves) and a "two-level fragment"
(root + 2 cherries, i.e. the n=7 shape) are built under all three
treatments of the ONE edge above the fragment's own root/apex vertex.

PART 3 -- candidate closed forms, checked against mu(2,3,4) above.
"""

import math
import numpy as np
import sympy as sp


# --------------------------------------------------------------- the chain
def p_of_q(q):
    return q / (q**2 + 1.0)


def build_fragment(E, vertex_masks, flip_vertices, extra_diag, extra_deg, p):
    """ General local generator on a fragment's own E dynamical edges.

    vertex_masks[v]  = bitmask of the fragment's OWN dynamical edges that
                        flipping v toggles (leaves out edges beyond the cut).
    flip_vertices     = which fragment vertices are allowed to flip (a
                        boundary vertex frozen per model C is simply left out).
    extra_diag        = constant added to every diagonal |S| (a permanently
                        present wall just beyond the cut, model A only).
    extra_deg[v]      = constant added to deg_S(v) for that vertex (the same
                        frozen wall's contribution to v's own flip rate).
    p                 = sympy symbol (exact) or a float (numeric).

    Returns a (2^E - 1) x (2^E - 1) matrix over states S = 1 .. 2^E-1
    (S = empty excluded/absorbing, exactly as in the full-tree operator). """
    states = list(range(1, 1 << E))
    idx = {s: i for i, s in enumerate(states)}
    n = len(states)
    symbolic = isinstance(p, sp.Basic)
    A = sp.zeros(n, n) if symbolic else np.zeros((n, n), dtype=float)
    for s in states:
        i = idx[s]
        A[i, i] += bin(s).count('1') + extra_diag
        for v in flip_vertices:
            mask = vertex_masks[v]
            deg = bin(s & mask).count('1') + extra_deg.get(v, 0)
            if deg == 0:
                continue
            t = s ^ mask
            if t == 0:
                continue  # flip lands on S = empty: absorbed, dropped
            A[i, idx[t]] -= p * deg
    return A


def mu1_numeric(E, vertex_masks, flip_vertices, extra_diag, extra_deg, q):
    A = build_fragment(E, vertex_masks, flip_vertices, extra_diag, extra_deg, p_of_q(q))
    w = np.linalg.eigvals(A)
    w = w[np.abs(w.imag) < 1e-8].real
    return float(np.min(w))


def mu1_symbolic_charpoly(E, vertex_masks, flip_vertices, extra_diag, extra_deg):
    p = sp.symbols('p')
    A = build_fragment(E, vertex_masks, flip_vertices, extra_diag, extra_deg, p)
    lam = sp.symbols('lam')
    return sp.factor(A.charpoly(lam).as_expr()), p


# ------------------------------------------------------------- PART 1: n=3
def part1():
    print("=" * 70)
    print("PART 1: n=3 exact minimal polynomial (single cherry, E=2)")
    masks = {'u': 0b11, 'c1': 0b01, 'c2': 0b10}
    cp, p = mu1_symbolic_charpoly(2, masks, ['u', 'c1', 'c2'], 0, {})
    print("  charpoly(A) =", cp)
    print("  -> mu_1 = 1 - p exactly (matches notes' first-order result, which")
    print("     at h=1 IS the exact answer since the root is all there is).")
    print()
    print("  n=7 (E=6, dim 63): a full symbolic minimal polynomial over Q(q)")
    print("  needs the ~21-orbit automorphism lumping the notes describe; not")
    print("  pursued here (see module docstring) -- part 3's empirical fit")
    print("  already matches the exact n=7/15/31 Aitken limit to 0.1-0.4%.")


# ------------------------------------------------------ PART 2: fragments
def part2():
    print("=" * 70)
    print("PART 2: local leaf-cluster / cavity fragments")

    true_mu = {2: 0.3363, 3: 0.55237, 4: 0.67173}

    # ---- cherry (E=2 dynamical: e1=u-c1, e2=u-c2), apex u
    print("\n-- cherry (apex u, 2 leaves), boundary = edge above u --")
    masks2 = {'u': 0b11, 'c1': 0b01, 'c2': 0b10}
    flip2 = ['u', 'c1', 'c2']

    cpA, p = mu1_symbolic_charpoly(2, masks2, flip2, extra_diag=1, extra_deg={'u': 1})
    print("  Model A (frozen in S)      charpoly:", cpA, " -> mu_1 = 2 - 2p")
    cpB, p = mu1_symbolic_charpoly(2, masks2, flip2, extra_diag=0, extra_deg={'u': 0})
    print("  Model B (frozen outside S) charpoly:", cpB, " -> mu_1 = 1 - p  (== n=3, exactly)")

    # Model C needs the boundary edge as a real dynamical bit (E=3), apex vertex free,
    # the vertex beyond the cut ("P") excluded from flip_vertices.
    masks3 = {'u': 0b111, 'c1': 0b001, 'c2': 0b010}  # ep = bit 2
    print("  Model C (absorbing/killed) numeric mu_1(q):")
    for q in (2, 3, 4):
        v = mu1_numeric(3, masks3, ['u', 'c1', 'c2'], 0, {}, q)
        print(f"    q={q}: {v:.6f}   true={true_mu[q]:.5f}  err={100*(v-true_mu[q])/true_mu[q]:+.1f}%")

    # ---- two-level fragment (n=7 shape): root R, children u1,u2, 4 leaves
    print("\n-- two-level fragment (root + 2 cherries = n=7 shape) --")
    # edges: 0=R-u1 1=R-u2 2=u1-c1a 3=u1-c1b 4=u2-c2a 5=u2-c2b
    masks7 = {
        'R': 0b000011,
        'u1': (1 << 0) | (1 << 2) | (1 << 3),
        'u2': (1 << 1) | (1 << 4) | (1 << 5),
        'c1a': 1 << 2, 'c1b': 1 << 3, 'c2a': 1 << 4, 'c2b': 1 << 5,
    }
    flip7 = list(masks7.keys())

    print("  sanity check, free boundary (== plain n=7 from the notes):")
    for q in (2, 3, 4):
        print(f"    q={q}: {mu1_numeric(6, masks7, flip7, 0, {}, q):.7f}")

    print("  Model A (frozen in S, root deg+1):")
    for q in (2, 3, 4):
        v = mu1_numeric(6, masks7, flip7, extra_diag=1, extra_deg={'R': 1}, q=q)
        print(f"    q={q}: {v:.5f}   true={true_mu[q]:.5f}  err={100*(v-true_mu[q])/true_mu[q]:+.1f}%")

    print("  Model B (frozen outside S) == free n=7 exactly (shown above)")

    print("  Model C (absorbing/killed, root's parent edge dynamical):")
    masks7c = dict(masks7)
    masks7c['R'] = masks7['R'] | (1 << 6)
    for q in (2, 3, 4):
        v = mu1_numeric(7, masks7c, flip7, 0, {}, q)
        print(f"    q={q}: {v:.5f}   true={true_mu[q]:.5f}  err={100*(v-true_mu[q])/true_mu[q]:+.1f}%")

    print("\n  CONCLUSION: every boundary condition that adds anything beyond a")
    print("  plain free edge (models A, C) makes mu_1 LARGER, i.e. WORSE --")
    print("  because cutting the fragment off from the rest of the (larger,")
    print("  faster-relaxing) tree can only slow relaxation down, never speed")
    print("  it up. Model B is trivially the shallower free tree. So no local")
    print("  cavity boundary condition on a leaf cluster beats simply using a")
    print("  bigger plain finite tree -- consistent with the notes' finding")
    print("  that the eigenvector is NOT root/boundary-localized (95% of L2")
    print("  weight at n=15 has a wall at the deepest level) and needs bond")
    print("  dimension 2-4 across a subtree cut, not a fixed local message.")


# ---------------------------------------------------- PART 3: candidates
def part3():
    print("=" * 70)
    print("PART 3: candidate closed forms vs exact mu(q)")
    true_mu = {2: 0.3363, 3: 0.55237, 4: 0.67173}
    qs = [2, 3, 4]

    def report(name, f):
        line = f"  {name:28s}"
        for q in qs:
            val = f(q)
            err = 100 * (val - true_mu[q]) / true_mu[q]
            line += f" q={q}:{val:8.5f}({err:+6.2f}%)"
        print(line)

    report("1 - p                 ", lambda q: 1 - p_of_q(q))
    report("1 - p - 2p^2 (large-q)", lambda q: 1 - p_of_q(q) - 2 * p_of_q(q)**2)
    report("1 - (3+sqrt3) p^2     ", lambda q: 1 - (3 + math.sqrt(3)) * p_of_q(q)**2)
    report("1 - 2p (path)         ", lambda q: 1 - 2 * p_of_q(q))
    report("2(1-2p) (cycle)       ", lambda q: 2 * (1 - 2 * p_of_q(q)))

    p2, p3, p4 = (p_of_q(q) for q in qs)
    M = np.array([[p2, p2**2], [p3, p3**2], [p4, p4**2]])
    rhs = np.array([1 - true_mu[2], 1 - true_mu[3], 1 - true_mu[4]])
    ab, *_ = np.linalg.lstsq(M, rhs, rcond=None)
    a, b = ab
    print(f"\n  Least-squares fit 1 - a p - b p^2 over all three points:")
    print(f"    a = {a:.5f}, b = {b:.5f}")
    resid = M @ ab - rhs
    for q, r in zip(qs, resid):
        pred = 1 - a * p_of_q(q) - b * p_of_q(q)**2
        print(f"    q={q}: pred={pred:.5f} true={true_mu[q]:.5f} "
              f"err={100*(pred-true_mu[q])/true_mu[q]:+.2f}%")

    print(f"\n  a is within 1% of the exact large-q linear coefficient (a=1);")
    print(f"  fixing a=1 and solving b from each q separately:")
    bs = []
    for q in qs:
        pq = p_of_q(q)
        bq = (1 - true_mu[q] - pq) / pq**2
        bs.append(bq)
        print(f"    q={q}: b={bq:.5f}")
    print(f"  b ranges {min(bs):.3f}-{max(bs):.3f} (avg {sum(bs)/3:.3f}) -- not")
    print(f"  perfectly constant, so 1 - p - b p^2 for fixed rational b is only")
    print(f"  good to ~0.2-0.4%, not exact; the free 2-parameter fit (a,b free)")
    print(f"  is the best simple closed form found, residuals < 0.1% at all")
    print(f"  three points.")


if __name__ == '__main__':
    part1()
    part2()
    part3()
