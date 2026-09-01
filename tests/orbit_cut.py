#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
The generator for `theory/convergence_reductions.tex`, section
`sec:orbitamplitude`
-- the orbit-amplitude identity `lem:orbitamp`, what a cut inside a multiplet
does to it (`rem:orbitcutinside`), and the reach table (`rem:orbitreach`).

WHY IT EXISTS.  Those numbers were written into the document from scratch
scripts that were never committed.  A correctness audit (C23, commit 424ca42)
then found `rem:orbitcutinside` wrong in one of its two numbers and, worse,
**unfalsifiable**: `grep '1\\.4517\\|0\\.9745' --include='*.py'` returned
nothing, so the remark could not be re-run and could not go red.  A `[VERIFIED]`
tag with no producer is a claim about a measurement nobody can repeat.  This
module is the producer; `tests/test_orbit_cut.py` is what makes it able to fail.

WHAT IT IS INDEPENDENT OF.  Nothing here imports `families/`.  The mixed-sector
label chain is rebuilt from `shared.kernels.apply_layer` and the graph edge
lists are constructed locally, so agreement with a family module is evidence
rather than a tautology (`theory/README.md`, "a check can certify a line of code
instead of a theorem").

THE ONE DISTINCTION THIS MODULE EXISTS TO KEEP VISIBLE.  A cut inside a
degenerate multiplet yields **two** numbers -- `point = |O| pi(b) A_C(b)` and
`trace = tr(1_O Pi_C 1_O)` -- and only the trace is a property of the kernel.
The point reads one label out of a subspace the eigensolver chose arbitrarily.
`point_range_over_bases` and `trace_over_random_bases` measure exactly that, and
the theory statement they support is `lem:cutbasis` in
`convergence_reductions.tex`.

RUNTIME.  Everything at `n <= 10` is seconds; `n = 12` on the complete graph is
the slow one (66 edges x 4096 columns) and is why the `n = 12` column of the
reach table is behind the `slow` marker in the test file.
"""

import sys
from functools import lru_cache
from pathlib import Path

import numpy as np

REPO_ROOT = Path(__file__).resolve().parent.parent
if str(REPO_ROOT) not in sys.path:
    sys.path.insert(0, str(REPO_ROOT))

from shared.kernels import apply_layer, stationary          # noqa: E402


# --------------------------------------------------------------- the graphs
def edges(family, n):
    """ Edge lists, built here rather than imported from `families/`. """
    if family == 'cycle':
        return [(i, (i + 1) % n) for i in range(n)]
    if family == 'path':
        return [(i, i + 1) for i in range(n - 1)]
    if family == 'star':
        return [(0, i) for i in range(1, n)]
    if family == 'complete':
        return [(i, j) for i in range(n) for j in range(i + 1, n)]
    raise ValueError(family)


def label_of_sites(n, sites):
    """ The mixed-sector label whose non-identity support is exactly `sites`.

    SITE-TO-BIT CONVENTION, and it is the one thing here that is easy to get
    wrong silently.  `apply_layer` takes `S` of shape `(2,)*n + (L,)` with site
    `0` the LEADING axis, so in the flattened label site `i` is bit `n-1-i`.
    A label's bit is `0` where the Pauli is non-identity (`stationary`'s
    `pi(a) = (q^2-1)^{#zeros}`).  Getting this backwards on the star puts the
    CENTRE into the leaf shell and the identity `lem:orbitamp` then fails at a
    perfectly legal cut -- which is how it was caught.
    """
    a = (1 << n) - 1
    for i in sites:
        a -= 1 << (n - 1 - i)
    return a


def weight_one_shell(n, sites=None):
    """ The weight-one Pauli shell, restricted to `sites` (default: all).

    On `complete` (`G = S_n`) and `cycle` (`G = Z_n`) the full shell is ONE
    `G`-orbit.  On `star` the orbit is the LEAF shell, `sites = 1..n-1`, and the
    centre is a fixed point of `G = S_{n-1}` and a one-element orbit of its own.
    On `path` the shell is **not** a single orbit -- the automorphism group is
    the reflection only -- and `lem:orbitamp`'s hypothesis fails before any
    question of degeneracy; see `orbit_is_an_orbit`.
    """
    sites = range(n) if sites is None else sites
    return np.array([label_of_sites(n, [i]) for i in sites])


def orbit_sites(family, n):
    """ The sites whose weight-one labels the reach table uses. """
    return range(1, n) if family == 'star' else range(n)


# ------------------------------------------------------- the mixed-sector chain
@lru_cache(maxsize=32)
def mixed_chain(family, n, q):
    """ `(K, pi)` for the edge-averaged mixed-sector label chain on the closed
    class -- all `2^n - 1` labels except the all-ones (identity Pauli) label,
    which is absorbing and carries no mass (`shared/kernels.py`, `stationary`).

    `K[b, a] = K(b -> a)`, row-stochastic and reversible with respect to `pi`
    (**A6**), which is what licenses the symmetrised gauge below.
    """
    N = 1 << n
    S = np.eye(N).reshape((2,)*n + (N,))
    out = apply_layer(S, [[e] for e in edges(family, n)], q, 'mixed')
    K = out.reshape(N, N).T                    # columns carry rows: transpose
    live = np.arange(N - 1)
    K = K[np.ix_(live, live)]
    pi = stationary(n, q, 'mixed')[live]
    if abs(K.sum(1) - 1.0).max() > 1e-12:
        raise AssertionError('the class is not closed: rows do not sum to 1')
    return K, pi


def spectrum(K, pi, solver='eigh'):
    """ Eigenpairs in the SYMMETRISED gauge, sorted by decreasing eigenvalue.

    Returns `(w, Phi)` with `Phi` `l^2`-orthonormal columns; the `L^2(pi)`
    eigenvectors are `u_j = Phi_j/sqrt(pi)`.  `solver='eig'` runs
    `np.linalg.eig` on the stochastic gauge instead and is here for one purpose:
    the degeneracy-tolerance measurement of `theory/numerics.tex`, where the
    two solvers give noise floors a decade apart.
    """
    if solver == 'eigh':
        s = np.sqrt(pi)
        A = (s[:, None]*K)/s[None, :]
        A = (A + A.T)/2.0
        w, V = np.linalg.eigh(A)
    elif solver == 'eig':
        w, V = np.linalg.eig(K)
        if np.abs(w.imag).max() > 1e-10:
            raise AssertionError('complex spectrum: the chain is reversible, '
                                 'so this is the solver and not the kernel')
        w, V = w.real, V.real
        V = V/np.linalg.norm(np.sqrt(pi)[:, None]*V, axis=0)
        V = np.sqrt(pi)[:, None]*V
    else:
        raise ValueError(solver)
    o = np.argsort(-w)
    return w[o], V[:, o]


# ---------------------------------------------------- the two sides, and the cut
def cut_pair(w, Phi, pi, O, b, r):
    """ The two numbers a rank-`r` cut produces, and the gap it sits at.

    `point`  `|O| pi(b) A_C(b)`   -- reads ONE label; not basis-independent when
                                     the cut splits a multiplet.
    `trace`  `tr(1_O Pi_C 1_O)`   -- the cluster's `L^2(pi)` mass on `O`; equals
                                     the orbit AVERAGE of the point side always,
                                     and is basis-independent whenever the split
                                     multiplet is `G`-irreducible (Schur).

    `lem:orbitamp` is the assertion that these are equal, and it holds when the
    cut is a union of complete eigenspaces and `O` is a `G`-orbit.
    """
    C = Phi[:, 1:1 + r]                        # modes 1..r; mode 0 is stationary
    Ac = (C*C).sum(axis=1)/pi
    onO = Ac[O]
    return dict(r=int(r),
                point=float(len(O)*pi[b]*Ac[b]),
                trace=float((pi[O]*onO).sum()),
                orbit_spread=float((onO.max() - onO.min())/onO.mean()),
                gap_at_cut=float(w[r] - w[r + 1]))


def multiplets(w, tol=1e-9):
    """ `[(start, size), ...]` for the non-unit spectrum, top first.

    `tol` is REQUIRED to be thought about, not inherited: see
    `theory/numerics.tex` on what a degeneracy tolerance is calibrated against.
    The default is inside the eight-decade grid-wide window and is not a
    recommendation for another family, gauge or solver.
    """
    out, j = [], 1
    while j < len(w):
        k = j
        while k + 1 < len(w) and w[k] - w[k + 1] <= tol:
            k += 1
        out.append((j, k - j + 1))
        j = k + 1
    return out


def closing_rank(w, r, tol=1e-9):
    """ The smallest `r' >= r` at which the cut is a union of complete
    eigenspaces.  `r` itself if it already is. """
    while r < len(w) - 1 and w[r] - w[r + 1] <= tol:
        r += 1
    return r


def orbit_is_an_orbit(K, pi, O, tol=1e-12):
    """ A necessary condition for `O` to be a `G`-orbit that costs one line:
    `pi` constant on `O` and the escape probability `P(a, O^c)` constant on `O`.

    Reported rather than asserted, because the `path` row of `rem:orbitreach`
    FAILS it -- the weight-one shell there is several orbits, so the point side
    varies over the shell for a reason that has nothing to do with degeneracy.
    """
    esc = 1.0 - K[np.ix_(O, O)].sum(axis=1)
    return dict(pi_spread=float(np.ptp(pi[O])),
                escape_spread=float(np.ptp(esc)),
                looks_like_an_orbit=bool(np.ptp(pi[O]) <= tol
                                         and np.ptp(esc) <= tol))


# ------------------------------------------------- the basis-dependence probes
def orbit_gram(Phi, pi, O, idx):
    """ `Gamma_{jk} = sum_{a in O} Phi_j(a) Phi_k(a)` over the modes `idx`.

    This is `Pi_M 1_O Pi_M` written in the basis `idx`.  Schur's lemma says that
    if the modes `idx` span a single `G`-irreducible eigenspace and `O` is a
    `G`-orbit, `Gamma` is a MULTIPLE OF THE IDENTITY -- which is exactly why a
    partial trace over any sub-basis is basis-independent while a partial
    diagonal is not.
    """
    B = Phi[np.ix_(O, np.asarray(idx))]
    return B.T @ B


def trace_over_random_bases(Phi, pi, O, b, idx, s, trials=64, seed=20260901):
    """ The trace side of a cut taking `s` of the `len(idx)` degenerate modes,
    over `trials` random orthonormal bases of the multiplet. """
    rng = np.random.default_rng(seed)
    B = Phi[np.ix_(O, np.asarray(idx))]
    d = len(idx)
    out = []
    for _ in range(trials):
        Q, R = np.linalg.qr(rng.standard_normal((d, d)))
        Q = Q*np.sign(np.diag(R))
        out.append(float(((B @ Q)[:, :s]**2).sum()))
    return np.array(out)


def point_range_over_bases(Phi, pi, O, b, idx, s):
    """ The exact interval the point side sweeps as the basis of the multiplet
    varies, with both endpoints CONSTRUCTED rather than sampled.

    `Pi_M e_b` is a single vector, so `||Pi_C e_b||^2` over `s`-dimensional
    subspaces `C` of `M` runs over all of `[0, ||Pi_M e_b||^2]` for every
    `1 <= s <= dim M - 1`.  Returns `(lo, hi, restoring)` as CONTRIBUTIONS of
    the multiplet alone (add the fixed part below the cut), where `restoring` is
    the value the trace side takes -- always interior, so there is always a
    basis at which the broken identity holds exactly at `b`.
    """
    idx = np.asarray(idx)
    d = len(idx)
    v = Phi[b, idx]
    B = Phi[np.ix_(O, idx)]
    tM = float((B*B).sum())
    hi = float(len(O)*(v @ v))
    return 0.0, hi, float(s*tM/d), tM


def relabelled(K, pi, seed=1):
    """ `(P K P^T, P pi)` for a random permutation `P`: an EXACT similarity.

    The cheapest basis-dependence test there is (auditor C23's method note).
    Anything that moves under it is a property of the eigensolver's output, not
    of the kernel.
    """
    rng = np.random.default_rng(seed)
    p = rng.permutation(len(pi))
    inv = np.argsort(p)
    return K[np.ix_(p, p)], pi[p], inv


def point_after_relabelling(family, n, q, r, seed):
    """ The same cut, on the same kernel, with the labels permuted and permuted
    back.  Nothing about the chain has changed; anything that moves between
    seeds is the eigensolver's choice of basis inside a multiplet. """
    K, pi = mixed_chain(family, n, q)
    Kp, pip, inv = relabelled(K, pi, seed)
    w, Php = spectrum(Kp, pip)
    O = weight_one_shell(n, orbit_sites(family, n))
    return cut_pair(w, Php[inv], pi, O, int(O[0]), r)


def sweep_doublet(family, n, q, j, b=None, steps=721):
    """ The COMPLETE family of rank-1 cuts inside the doublet at modes `j, j+1`,
    and what each of the three guard clauses reads on it.

    For a two-fold multiplet the one-parameter rotation exhausts every
    one-dimensional subspace, so a bound measured here is a bound over all
    bases, not a sample.  Returns arrays `(theta, identity_residual,
    orbit_spread)` with the residual defined as `families/graphs/cycle`'s guard
    defines it, except SIGNED: `(point - trace)/max(|point|, |trace|)` at a
    FIXED label `b`.  Signed because the guard's own `abs` hides the thing that
    settles the question -- a sign change over the family means the residual is
    exactly zero somewhere in it, by continuity, without needing to land on it.

    The point of it: the residual clause can be driven to zero by a basis
    choice and the spread clause cannot.  A guard that fired only on the
    residual would be silenceable by LAPACK.
    """
    K, pi = mixed_chain(family, n, q)
    w, Phi = spectrum(K, pi)
    O = weight_one_shell(n, orbit_sites(family, n))
    b = int(O[0]) if b is None else b
    th = np.linspace(0.0, np.pi, steps)
    res, spr = np.empty(steps), np.empty(steps)
    for i, t in enumerate(th):
        R = Phi.copy()
        c, s = np.cos(t), np.sin(t)
        R[:, j] = c*Phi[:, j] + s*Phi[:, j + 1]
        R[:, j + 1] = -s*Phi[:, j] + c*Phi[:, j + 1]
        d = cut_pair(w, R, pi, O, b, j)
        res[i] = (d['point'] - d['trace'])/max(abs(d['point']),
                                                abs(d['trace']), 1e-300)
        spr[i] = d['orbit_spread']
    return th, res, spr


def degeneracy_margins(family, n, q, solver='eigh', levels=12, tol=1e-9):
    """ The two sides of the window a degeneracy tolerance has to sit in.

    `noise`    the largest split found INSIDE a genuine multiplet -- the
               tolerance must be above this or an eigenspace reads as levels;
    `genuine`  the smallest gap BETWEEN levels in the top `levels` -- the
               tolerance must be below this or a level reads as an eigenspace.

    The split into the two populations is made by `tol` on the spectrum the
    named solver returned.  That is not circular only because the populations
    are eight decades apart -- which is the finding, and is why `tol` is a
    required thought and not a constant.  Consumed by `theory/numerics.tex`,
    "a degeneracy tolerance is calibrated against a solver as well".
    """
    K, pi = mixed_chain(family, n, q)
    w, _ = spectrum(K, pi, solver=solver)
    g = w[1:levels] - w[2:levels + 1]
    inside, between = g[g <= tol], g[g > tol]
    return dict(noise=float(inside.max()) if len(inside) else float('nan'),
                genuine=float(between.min()) if len(between) else float('nan'),
                gap_at_r1=float(w[1] - w[2]))


# ------------------------------------------------------------------ the tables
def cut_table(family, n, q, rmax=None):
    """ `rem:orbitcutinside`'s table: both sides at each rank, with the gap. """
    K, pi = mixed_chain(family, n, q)
    w, Phi = spectrum(K, pi)
    O = weight_one_shell(n, orbit_sites(family, n))
    b = int(O[0])
    rmax = rmax or min(12, len(w) - 2)
    return w, [cut_pair(w, Phi, pi, O, b, r) for r in range(1, rmax + 1)]


def reach_row(family, n, q, r=None):
    """ `rem:orbitreach`'s entry: the cluster's orbit mass at a LEGAL cut. """
    K, pi = mixed_chain(family, n, q)
    w, Phi = spectrum(K, pi)
    O = weight_one_shell(n, orbit_sites(family, n))
    b = int(O[0])
    r = closing_rank(w, 2 if r is None else r)
    d = cut_pair(w, Phi, pi, O, b, r)
    nu = 1.0 - w
    esc = float((pi[O]*(1.0 - K[np.ix_(O, O)].sum(axis=1))).sum()/pi[O].sum())
    d.update(escape_over_nu1=esc/nu[1],
             nu_next_over_nu1=nu[r + 1]/nu[1],
             **orbit_is_an_orbit(K, pi, O))
    return d


def _main():
    print('== rem:orbitcutinside: both sides at each rank, q=2, n=10, mixed')
    for family in ('star', 'cycle'):
        w, rows = cut_table(family, 10, 2, rmax=11 if family == 'star' else 5)
        print(f'-- {family}: multiplets (start, size) = '
              f'{multiplets(w)[:4]}')
        for d in rows:
            flag = '' if d['gap_at_cut'] > 1e-9 else '   <-- INSIDE a multiplet'
            print(f"   r={d['r']:2d}  point={d['point']:.6f}  "
                  f"trace={d['trace']:.6f}  gap={d['gap_at_cut']:.1e}{flag}")
    print()
    print('== rem:orbitreach: |O| pi(b) A_C(b) at a legal cut, q=2')
    for family in ('complete', 'star', 'cycle', 'path'):
        for n in (8, 10):
            d = reach_row(family, n, 2)
            print(f"   {family:9s} n={n:2d}  r={d['r']}  point={d['point']:.4f}"
                  f"  trace={d['trace']:.4f}"
                  f"  R_O/nu_1={d['escape_over_nu1']:.3f}"
                  f"  orbit? {d['looks_like_an_orbit']}"
                  f"  spread={d['orbit_spread']:.1e}")


if __name__ == '__main__':
    _main()
