#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
The perfect-matching (PM / PCG) ensemble: what one depth step is.

One layer draws a perfect matching **uniformly from all `(n-1)!!` perfect
matchings of `K_n`** (`n` even) and applies an independent Haar two-site gate to
every pair SIMULTANEOUSLY.  Layers are i.i.d. across depth, so the depth-`T`
kernel is the `T`-th power of the one-layer kernel -- a property of *this*
family, not a general one (`README.md`).

THE RULE IS NOT EDGE-AVERAGING, and that is the whole reason this module
declares `LAYER_RULE`.  `graphs/complete` sits on the same graph with the same
six edges at `n = 4` and is a different ensemble: it mixes over single edges,
this family takes a product over a matching's `n/2` disjoint gates.  Measured at
`n = 4, q = 2` the two kernels differ by `||dK||_max = 0.81` (same-sign) and the
additive error by a factor rising from 2.6 at `T = 2` to 64 at `T = 12` -- a
different decay rate, and every structural oracle passes on the wrong one
(correctness audit F3).  So `layers(n)` is handed to
`shared.kernels.apply_layer` as a MIXTURE OF MATCHINGS, never to
`apply_row_transfer`, which refuses a matching argument for exactly this reason.
"""

#: Axis 2 of the registry grid.  Required, no default: a family that has not
#: declared its rule fails to resolve rather than quietly receiving
#: edge-averaging (`shared/registry.py`).
LAYER_RULE = 'uniform_random_matching'


def matchings(n):
    """ Every perfect matching of `K_n`, as a tuple of `(i, j)` pairs, `i < j`.

    `(n-1)!!` of them: 3 at `n = 4`, 15 at `n = 6`, 10395 at `n = 12`.  The
    recursion pairs the lowest unmatched site with each remaining site, which
    generates each matching exactly once and needs no de-duplication.
    """
    if n % 2:
        raise ValueError(f'a perfect matching needs an even number of sites, '
                         f'got n={n}')
    if n == 0:
        return [()]
    rest = tuple(range(1, n))
    out = []
    for k, j in enumerate(rest):
        others = rest[:k] + rest[k+1:]
        index = {s: t for t, s in enumerate(others)}
        for sub in matchings(n - 2):
            out.append(((0, j),) + tuple((others[a], others[b])
                                         for a, b in sub))
    return out


def layers(n):
    """ One depth step, as the gate-set MIXTURE `shared.kernels.apply_layer`
    wants: the outer list is averaged (uniformly, `(n-1)!!` ways), the inner
    list is a product of simultaneous disjoint gates. """
    return [list(m) for m in matchings(n)]


def routes():
    """ The named routes producing a number for this family, with the `n` range
    each is valid on.  Recorded so every value can say which route produced it
    by construction rather than by inspection (`CONVENTIONS.md` section 3). """
    return {
        'dense_2n': {
            'what': 'full 2^n label kernel, layer applied as a mixture over '
                    'all (n-1)!! matchings',
            'valid_n': (2, 10),
            'exact': True,
            'note': 'cost is (n-1)!! * (n/2) * 2^n per depth; the double '
                    'factorial is what binds, not 2^n.',
        },
        'definitions_oracle': {
            'what': 'K(b,a) = Tr[Pi_a Phi(Pi_b)]/Tr Pi_b built from the Haar '
                    'moment tensor on the full (q^2)^n operator space; shares '
                    'no closed form, factorisation or Haar reference with '
                    'dense_2n',
            'valid_n': (2, 6),
            'exact': True,
            'note': 'the Phase 0 gate. Independent construction, per '
                    'PATTERN.md section 0.1.',
        },
    }
