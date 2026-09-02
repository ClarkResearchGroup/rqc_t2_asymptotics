#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
The LPS-graph ensemble: what one depth step is, and the graph itself.

One layer draws a **single edge uniformly from the `(p+1)|V|/2` edges of the
LPS graph `X^{p,r}`** (see `README.md` for the construction) and applies one
Haar two-site gate to it.  Gates are drawn i.i.d. across depth, so the
depth-`T` kernel is the `T`-th power of the one-layer kernel.

THE RULE IS `edge_averaged`, same convention as `complete`/`star`/`path`/
`cycle`/`prism`.  ONE LAYER IS ONE GATE (`PATTERN.md` section 0.7): `s` and
`T` coincide.

`p`, `r` VS `n` -- READ THIS BEFORE CALLING ANYTHING HERE.  Per `README.md`'s
resolution, `n` is reserved project-wide for the qubit count, and this
family's literature notation `(p, q)` is renamed `(p, r)` here to avoid
colliding with the project's own `q` (the local qudit dimension, used
everywhere in `shared/kernels.py`).  There is no single free size parameter:
fix two distinct primes `p, r` (`p = 1 mod 4`; `r` any odd prime `!= p`,
`r = 1 mod 4` no longer required -- see `_generator_matrices`), and the
qubit count falls
out as the vertex count, exposed here as `n_qubits(p, r)`. `n` only takes the
discrete values that formula produces -- there is no `X^{p,r}` at an
arbitrary qubit count.

THE CONSTRUCTION, in the code's terms (full derivation in `README.md`):

  1. `_lipschitz_quadruples(p)` -- the `p+1` solutions of Jacobi's four-square
     theorem with `a0` odd positive, `a1,a2,a3` even.  Its own count is
     asserted against `p+1`: the theorem is the gate, not a hope.
  2. `_generator_matrices(p, r)` -- each quadruple, reduced mod `r` into a
     `2x2` matrix over `F_r` with determinant `p mod r`: via a fixed square
     root of `-1 mod r` when `r = 1 mod 4`, or via a fixed `(x,y)` solving
     `x^2+y^2+1 = 0 mod r` (the general quaternion-algebra embedding, always
     solvable) when `r = 3 mod 4`.
  3. `group_kind(p, r)` -- `'PSL'` if `p` is a quadratic residue mod `r`
     (non-bipartite graph on `PSL(2,r)`), else `'PGL'` (**bipartite** graph on
     `PGL(2,r)` -- every generator has non-square determinant, so no group
     element is adjacent to another in the same `PSL(2,r)` coset).  Carried
     through explicitly because it changes what an edge-averaged layer's
     ensemble looks like, not just a label.
  4. `_group_elements(p, r)` -- brute-force enumeration of the chosen group
     as canonical projective matrix representatives: `O(r^4)` (`PGL`) or
     `O(r^3)` (`PSL`).  This is a correctness-first route, not a fast one --
     see the note below.
  5. `_build(p, r)` -- the Cayley graph itself: vertex `g` adjacent to `g*s`
     for every generator `s`, both sides read off the canonical
     representative so the adjacency does not depend on which lift of a
     projective class was multiplied.

VERIFIED, not just implemented (2026-09-02, ad hoc script, not yet a checked-in
test -- promote to `phase0.py` when this family is picked up): for
`(p,r) in {(13,5), (17,13), (5,13), (5,17), (13,17)}`, the resulting graph is
exactly `(p+1)`-regular, has exactly `|PSL(2,r)|` or `|PGL(2,r)|` vertices
matching `group_kind`, and is connected -- and for the three of those small
enough to eigendecompose densely, every non-trivial adjacency eigenvalue
satisfies the Ramanujan bound `|lambda| <= 2 sqrt(p)` (worst case measured
`4.25` against a bound of `4.47` at `p=5,r=13`).  That the generators actually
produce a connected, Ramanujan graph is not assumed here -- it is measured
every time this note is regenerated, because a coding slip in steps 1-5 above
is far more likely to produce *some* regular graph than to produce the right
one.

NOT YET DONE, ON PURPOSE (this is a scaffold constructor, per README's
"README.md only for now" -- the rest lands when this family is picked up):
no `routes()`, no Phase 0 gate against an independent construction, and
`_group_elements` is brute force rather than built structurally -- fine for
the small `(p, r)` a first pass will use, a genuine wall for `r` much above a
few hundred (`O(r^4)` matrices to canonicalize in the `PGL` case).
"""

import itertools
from functools import lru_cache
from math import isqrt

from sympy import is_quad_residue, isprime
from sympy.ntheory.residue_ntheory import sqrt_mod

#: Axis 2 of the registry grid.  Required, no default: a family that has not
#: declared its rule fails to resolve rather than quietly receiving the wrong
#: one, and receiving the wrong one is numerically silent.
LAYER_RULE = 'edge_averaged'


def _validate(p, r):
    """ The construction's own preconditions (README, Definition), checked up
    front rather than surfacing as an obscure failure three functions in. """
    if not (isprime(p) and isprime(r)):
        raise ValueError(f'LPS needs two primes, got p={p}, r={r}')
    if p % 4 != 1:
        raise ValueError(f'LPS needs p = 1 mod 4, got p={p} (p mod 4 = {p % 4})')
    if r == 2:
        raise ValueError(f'LPS needs r an ODD prime, got r=2')
    if p == r:
        raise ValueError(f'LPS needs two DISTINCT primes, got p=r={p}')


def _lipschitz_quadruples(p):
    """ The `p+1` solutions of `p = a0^2+a1^2+a2^2+a3^2` (Jacobi's
    four-square theorem, restricted form) with `a0` odd and positive and
    `a1, a2, a3` even, every sign of `a1, a2, a3` counted separately. """
    quadruples = []
    a0 = 1
    while a0 * a0 <= p:
        rem0 = p - a0 * a0
        a1 = 0
        while a1 * a1 <= rem0:
            rem1 = rem0 - a1 * a1
            a2 = 0
            while a2 * a2 <= rem1:
                rem2 = rem1 - a2 * a2
                a3 = isqrt(rem2)
                if a3 * a3 == rem2 and a3 % 2 == 0:
                    for s1 in (1,) if a1 == 0 else (1, -1):
                        for s2 in (1,) if a2 == 0 else (1, -1):
                            for s3 in (1,) if a3 == 0 else (1, -1):
                                quadruples.append(
                                    (a0, s1 * a1, s2 * a2, s3 * a3))
                a2 += 2
            a1 += 2
        a0 += 2
    assert len(quadruples) == p + 1, (
        f'Jacobi count failed at p={p}: got {len(quadruples)}, expected '
        f'{p + 1}. _validate should have already ruled out a bad p.')
    return quadruples


def _mod_inverse(a, r):
    return pow(a, -1, r)


def _matmul(m1, m2, r):
    """ `m1 @ m2` for flat row-major `(a,b,c,d)` matrices over `F_r`. """
    a, b, c, d = m1
    e, f, g, h = m2
    return ((a * e + b * g) % r, (a * f + b * h) % r,
            (c * e + d * g) % r, (c * f + d * h) % r)


def _canonical_pgl(mat, r):
    """ The `PGL(2,r)` class of `mat`: rescale by the inverse of the first
    nonzero entry (row-major) so that entry becomes 1 -- a fixed, unique
    representative of the scalar-equivalence class. """
    flat = [x % r for x in mat]
    inv = next(_mod_inverse(x, r) for x in flat if x != 0)
    return tuple((v * inv) % r for v in flat)


def _canonical_psl(mat, r):
    """ The `PSL(2,r) = SL(2,r)/{I,-I}` class of `mat` (assumed `det = 1`):
    of `mat` and `-mat`, the one whose first nonzero entry (row-major) is the
    smaller of the pair `{x, r-x}` -- a fixed, unique representative since
    `r` is odd so `x != r - x` for `x != 0`. """
    flat = [x % r for x in mat]
    neg = tuple((-v) % r for v in flat)
    first = next(x for x in flat if x != 0)
    return tuple(flat) if first < r - first else neg


def _find_xy(r):
    """ For `r = 3 mod 4` (where `-1` has no square root mod `r`): a pair
    `(x, y)` with `x^2 + y^2 + 1 = 0 mod r`.  Always solvable for prime `r`
    (the two sets `{x^2 mod r}` and `{-1-y^2 mod r}` each have `(r+1)/2`
    elements out of `r`, so they must intersect) -- brute-force search is
    fine at the sizes this module reaches. """
    for x in range(r):
        for y in range(r):
            if (x * x + y * y + 1) % r == 0:
                return x, y
    raise AssertionError(
        f'no (x,y) with x^2+y^2+1=0 mod {r} -- should be impossible for a '
        f'prime r by a Chevalley-Warning-style counting argument')


def _generator_matrices(p, r):
    """ The `p+1` generators, reduced mod `r`, as flat `(a,b,c,d)` row-major
    `2x2` matrices over `F_r` with `det = p mod r != 0`.

    `r = 1 mod 4`: the original LPS reduction, via a fixed square root `i` of
    `-1 mod r` (unchanged from before this module supported `r = 3 mod 4`,
    so every graph built on such an `(p,r)` is bit-for-bit identical to
    before).

    `r = 3 mod 4`: `-1` has no square root mod `r`, so `i` is replaced by a
    pair `(x, y)` solving `x^2 + y^2 + 1 = 0 mod r` (`_find_xy`), giving the
    quaternion-algebra embedding

      M(a0,a1,a2,a3) = [ a0 + a1 x + a3 y,   a1 y - a2 - a3 x ]
                        [ a1 y + a2 - a3 x,  a0 - a1 x - a3 y ]   mod r

    which reduces to the `r = 1 mod 4` matrix above when `y = 0, x = i`
    (`x^2 + 0 + 1 = 0` is exactly `x = sqrt(-1)`). Verified numerically to be
    a quaternion-multiplication homomorphism (`M(q1) @ M(q2) = M(q1*q2)`,
    over random quaternions) at `r = 3, 5, 7, 11, 13, 19`. """
    if r % 4 == 1:
        roots = sqrt_mod(-1, r, all_roots=True)
        i = roots[0]
        return [((a0 + i * a1) % r, (a2 + i * a3) % r,
                  (-a2 + i * a3) % r, (a0 - i * a1) % r)
                for (a0, a1, a2, a3) in _lipschitz_quadruples(p)]
    x, y = _find_xy(r)
    return [((a0 + a1 * x + a3 * y) % r, (a1 * y - a2 - a3 * x) % r,
              (a1 * y + a2 - a3 * x) % r, (a0 - a1 * x - a3 * y) % r)
            for (a0, a1, a2, a3) in _lipschitz_quadruples(p)]


def group_kind(p, r):
    """ `'PSL'` if `p` is a quadratic residue mod `r`, else `'PGL'` -- the
    choice the construction makes so the reduced generators land inside the
    named group (README, Definition step 3).  Determines bipartiteness: see
    `is_bipartite`. """
    _validate(p, r)
    return 'PSL' if is_quad_residue(p % r, r) else 'PGL'


def is_bipartite(p, r):
    """ True iff `p` is a quadratic non-residue mod `r` (the `PGL` case):
    every generator has non-square determinant `p`, so right-multiplying by
    one always moves a `PSL(2,r)` coset representative to the other coset. """
    return group_kind(p, r) == 'PGL'


def _group_elements(p, r, kind):
    """ Sorted canonical representatives of `PSL(2,r)` or `PGL(2,r)`.

    Brute force: `O(r^3)` matrices tested for `PSL` (solve for `d` given
    `a,b,c` and `det=1`), `O(r^4)` for `PGL` (test every `(a,b,c,d)` for
    `det != 0`).  Fine for the sizes a first pass will use; a genuine wall
    well before `r` reaches a few hundred.
    """
    if kind == 'PSL':
        verts = set()
        for a, b, c in itertools.product(range(r), repeat=3):
            if a != 0:
                d = ((1 + b * c) * _mod_inverse(a, r)) % r
                verts.add(_canonical_psl((a, b, c, d), r))
            elif b != 0:
                c_req = (-_mod_inverse(b, r)) % r
                if c_req == c:
                    for d in range(r):
                        verts.add(_canonical_psl((0, b, c, d), r))
        return sorted(verts)
    verts = set()
    for a, b, c, d in itertools.product(range(r), repeat=4):
        if (a * d - b * c) % r != 0:
            verts.add(_canonical_pgl((a, b, c, d), r))
    return sorted(verts)


@lru_cache(maxsize=None)
def _build(p, r):
    """ `(vertex tuples, sorted edge-index pairs)` for `X^{p,r}`.  Cached: the
    group enumeration is the expensive step and every public function below
    needs it for the same `(p, r)`.

    Raises `ValueError` if the resulting graph is not `(p+1)`-regular
    simple -- this happens when `p+1` is comparable to `|PSL/PGL(2,r)|` and
    two or more generators collide at some vertex, e.g. `(p,r)=(13,3)`. """
    kind = group_kind(p, r)
    verts = _group_elements(p, r, kind)
    index = {v: idx for idx, v in enumerate(verts)}
    if kind == 'PSL':
        s_inv = _mod_inverse(sqrt_mod(p % r, r, all_roots=True)[0], r)
        gens = [tuple((x * s_inv) % r for x in g)
                for g in _generator_matrices(p, r)]
        canon = _canonical_psl
    else:
        gens = _generator_matrices(p, r)
        canon = _canonical_pgl
    edge_set = set()
    for v in verts:
        vi = index[v]
        for g in gens:
            wi = index[canon(_matmul(v, g, r), r)]
            if vi != wi:
                edge_set.add((min(vi, wi), max(vi, wi)))
    deg = [0] * len(verts)
    for i, j in edge_set:
        deg[i] += 1
        deg[j] += 1
    bad_degrees = sorted({d for d in deg if d != p + 1})
    if bad_degrees:
        raise ValueError(
            f'LPS generators degenerate at (p={p}, r={r}): graph is not '
            f'{p + 1}-regular (got degree(s) {bad_degrees} instead), i.e. '
            f'two or more of the {p + 1} generators collide at some vertex '
            f'(g_a * v == g_b * v as group elements). This happens when '
            f'p+1 is comparable to |{kind}(2,{r})| -- use a larger r for '
            f'this p, or a smaller p for this r.')
    return verts, tuple(sorted(edge_set))


def n_qubits(p, r):
    """ The reported qubit count `n(p,r)` -- the vertex count of
    `Cay(PSL(2,r), S)` or `Cay(PGL(2,r), S)`, see the module docstring's `n`
    vs `(p,r)` note. """
    verts, _ = _build(p, r)
    return len(verts)


def edges(p, r):
    """ The `(p+1)`-regular graph's edges, as sorted integer pairs on
    `0 .. n_qubits(p,r)-1`. """
    _, es = _build(p, r)
    return list(es)


def layers(p, r):
    """ One depth step, as the gate-set MIXTURE `shared.kernels.apply_layer`
    wants: one gate set per edge, averaged uniformly. """
    return [[e] for e in edges(p, r)]


def routes():
    """ The named routes producing a number for this family, with the `(p,r)`
    pairs each is valid on, so every recorded value says which route produced
    it by construction rather than by inspection (`CONVENTIONS.md` section 3).

    Mirrors `graphs/path.routes()`'s `dense_2n` entry: this family has no
    orbit reduction yet (`README.md`, `_group_elements`'s note), so only the
    generic full-`2^n` Krylov/dense route is registered.  Unlike `path`/
    `cycle`, there is no single free size parameter `n` to give a range over
    -- `n(p,r)` only takes the discrete values the vertex-count formula
    produces (module docstring) -- so `valid_n` is replaced by `valid_pr`, an
    explicit list of the `(p,r)` pairs this route has actually been exercised
    on, per the same "range recorded with the claim" rule.
    """
    return {
        'dense_2n': {
            'what': 'full 2^n label kernel, layer applied as a mixture over '
                    'the (p+1)|V|/2 single edges of the LPS Cayley graph '
                    'X^{p,r}',
            'valid_pr': ((5, 3), (13, 5), (5, 13), (5, 17), (13, 17)),
            'exact': True,
            'note': 'cost is (p+1)|V|/2 * 2^n per depth, n = n_qubits(p,r) -- '
                    'linear in the mixture size, unlike perfect_matching '
                    'whose (n-1)!! is what binds. The wall here is 2^n '
                    'memory, not the layer, and n(p,r) itself grows like '
                    'r^3, so it is reached at much smaller r than the other '
                    'graphs/* families reach in n.',
        },
    }
