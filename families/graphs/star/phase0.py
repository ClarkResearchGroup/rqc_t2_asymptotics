#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
`PATTERN.md` Phase 0 and Phase 0b for `graphs/star`.

Phase 0 gates the production route against an INDEPENDENT construction
(`tests/test_independent_kernel.py`, which propagates the full `q^(4n)`
two-copy operator and shares no closed form, no factorisation and no Haar
reference with production).  Phase 0b feeds that gate deliberate corruptions and
records the margin by which each is caught, on the full kernel and on the
diagonal alone.

PHASE 0b's NAMED CORRUPTION IS INERT ON THIS FAMILY TOO, AND FOR A NEW REASON.
The document says to feed the gate "the wrong layer rule -- an edge-averaged
mixture over the same edges".  Edge-averaging IS this family's rule, so that is
a no-op.  `graphs/path` reported the same defect and substituted
`alternating_disjoint` on the same connectivity (its `brickwork` sibling).  That
substitution is **not available here**: the star has matching number 1, so
`alternating_disjoint` on a star is a single deterministic gate, and
`families/README.md`'s grid has no such family.  The live confusion for a star is
instead the **sweep** -- all `n-1` spokes applied as a sequential product in one
layer, `n-1` gates per layer instead of 1 -- which is exactly the
gates-per-layer hazard of `PATTERN.md` section 0.7 in the shape this
connectivity makes available.  That is corruption (a) below.

EXEMPTIONS, written down rather than skipped (`PATTERN.md` section 0.8 rule 5):

  * *Phase 0 is exempt from section 0.6 item 6 (carry the deviation, reproject
    every step): it compares whole kernels entrywise, so there is no reference
    row to deviate from and no tail being read.*

Run: python families/graphs/star/phase0.py
"""

import json
import os
import sys
import time

import numpy as np

_ROOT = os.path.dirname(os.path.dirname(os.path.dirname(
    os.path.dirname(os.path.abspath(__file__)))))
if _ROOT not in sys.path:
    sys.path.insert(0, _ROOT)

from shared import kernels as K                                    # noqa: E402
from shared import notions as N                                    # noqa: E402
from shared import budget as cap                                   # noqa: E402
from families.graphs.star import ensemble                          # noqa: E402

sys.path.insert(0, os.path.join(_ROOT, 'tests'))
import test_independent_kernel as oracle                           # noqa: E402


TOL_MULTIPLE = 64.0


def tol(n):
    return TOL_MULTIPLE*N.row_functional_floor(n)


# ---------------------------------------------------------------- production
def dense_kernel(n, q, sector, depth, gatesets=None, transpose_applier=False,
                 sweep=False):
    """ The full `2^n x 2^n` label kernel at `depth`, row direction.

    `K[b, a] = R_b(a)`.  Built by propagating all `2^n` delta columns at once
    through `shared.kernels.apply_layer`, which is the ROW direction.

    `transpose_applier` and `sweep` are the two Phase 0b corruptions and are
    False in production.
    """
    L = 1 << n
    if gatesets is None:
        gatesets = ensemble.layers(n)
    S = np.eye(L).reshape((2,)*n + (L,))
    for _ in range(depth):
        if sweep:
            # corruption (a): all n-1 spokes as a sequential PRODUCT, i.e. one
            # sweep of the star per layer.  Not expressible as a `gatesets`
            # argument -- the spokes share the hub and are not disjoint -- so it
            # is composed edge by edge, which is precisely what makes it a
            # different operator.
            for e in ensemble.edges(n):
                S = K.apply_layer(S, [[e]], q, sector)
        else:
            S = K.apply_layer(S, gatesets, q, sector)
    M = S.reshape(L, L)          # M[a, b] = R_b(a)
    return M.T if not transpose_applier else M


# --------------------------------------------------------------- the stages
def stage_predict(n_gate, depths, sectors, q=2):
    """ `PATTERN.md` Phase 0: estimate the cost before running anything, and
    cover EVERY stage -- `graphs/path` blew the cap by predicting only the
    stage it was thinking about. """
    lines = []
    total = 0.0
    L = 1 << n_gate
    # production: (n-1) edges x 2^n x 2^n floats per depth, per sector
    prod = len(sectors)*max(depths)*(n_gate - 1)*L*L*8/1e9
    lines.append(f'production dense_2n at n={n_gate}: {prod:.4f} GB-ops')
    # oracle: q^(4n) bytes per label, times 2^n labels, times depths, sectors
    ob = (q**(4*n_gate))*16/1e6
    lines.append(f'oracle state at n={n_gate}: {ob:.3f} MB per label, '
                 f'{L} labels, {len(sectors)} sectors, depths {list(depths)}')
    est = len(sectors)*len(depths)*L*ob*8.6e-3
    lines.append(f'oracle predicted wall time: {est:.1f} s')
    total += est
    # corruptions run against production only (n=4,6,8), no oracle
    lines.append('corruption margins run against the already-gated production '
                 'route, no oracle: negligible below n=10')
    lines.append(f'TOTAL predicted: {total:.1f} s against a 600 s cap tonight')
    return lines, total


def stage_gate(n, q, depths, sectors):
    """ Production vs the independent oracle. """
    out = []
    for sector in sectors:
        rows = list(range(1 << n))
        for T in depths:
            prod = dense_kernel(n, q, sector, T)
            ora = oracle.kernel(n, q, sector, ensemble.layers(n), depth=T,
                                rows=rows)
            d = float(np.abs(prod - np.asarray(ora)).max())
            out.append({'sector': sector, 'depth': T, 'max_abs_diff': d,
                        'tol': tol(n), 'pass': bool(d <= tol(n))})
    return out


def stage_asserts(n, q, sectors):
    """ The kernel's assert-oracles, plus `A7`'s one-line witness. """
    out = []
    K.assert_conjugation_invariance(q)
    K.assert_sectors_complete(q)
    for sector in sectors:
        K.assert_inter_layer_local_invariance(q, sector)
        H = K.haar_kernel(n, q, sector)
        N.assert_haar_structure(H, n, sector)
        N.assert_haar_reference(H, n, q, sector)
        Kk = dense_kernel(n, q, sector, 1)
        N.assert_no_leakage_off_support(Kk, H)
        # A7: rank of the Haar kernel is exactly 2, and it absorbs K.
        r = int(np.linalg.matrix_rank(H, tol=1e-10))
        out.append({'sector': sector, 'haar_rank': r,
                    'KH_minus_H': float(np.abs(Kk @ H - H).max()),
                    'HK_minus_H': float(np.abs(H @ Kk - H).max()),
                    'H2_minus_H': float(np.abs(H @ H - H).max())})
    return out


def stage_teeth(n, q, depths, sectors, against_oracle):
    """ Phase 0b: corrupt on purpose, record the margin on the FULL kernel and
    on the DIAGONAL alone.  The two columns are the point.

    `against_oracle` selects the reference: the oracle where it is affordable,
    otherwise the already-gated production route.
    """
    out = []
    for sector in sectors:
        for T in depths:
            good = dense_kernel(n, q, sector, T)
            if against_oracle:
                ref = np.asarray(oracle.kernel(n, q, sector,
                                               ensemble.layers(n), depth=T,
                                               rows=list(range(1 << n))))
            else:
                ref = good
            for name, kw in (('sweep_layer_rule', {'sweep': True}),
                             ('transposed_applier',
                              {'transpose_applier': True})):
                bad = dense_kernel(n, q, sector, T, **kw)
                full = float(np.abs(bad - ref).max())
                diag = float(np.abs(np.diag(bad) - np.diag(ref)).max())
                out.append({'sector': sector, 'depth': T, 'corruption': name,
                            'reference': 'oracle' if against_oracle
                                         else 'production',
                            'margin_full_kernel': full,
                            'margin_diagonal': diag,
                            'tol': tol(n),
                            'caught_on_full': bool(full > tol(n)),
                            'caught_on_diagonal': bool(diag > tol(n))})
    return out


def main():
    q = 2
    sectors = ('same', 'mixed')
    n_gate, depths = 4, (1, 2, 3)
    lines, est = stage_predict(n_gate, depths, sectors, q)
    for ln in lines:
        print('[predict]', ln)

    res = {'q': q, 'predicted_seconds': est, 'stages': {}}
    with cap.capped(560):
        t0 = time.time()
        res['stages']['asserts'] = stage_asserts(n_gate, q, sectors)
        print(f'[asserts] {time.time()-t0:.1f}s', res['stages']['asserts'])

        t0 = time.time()
        res['stages']['gate'] = stage_gate(n_gate, q, depths, sectors)
        print(f'[gate] {time.time()-t0:.1f}s')
        for r in res['stages']['gate']:
            print('   ', r)

        t0 = time.time()
        teeth = stage_teeth(n_gate, q, (2,), sectors, against_oracle=True)
        teeth += stage_teeth(6, q, (2,), sectors, against_oracle=False)
        teeth += stage_teeth(8, q, (2,), sectors, against_oracle=False)
        res['stages']['teeth'] = teeth
        print(f'[teeth] {time.time()-t0:.1f}s')
        for r in teeth:
            print('   ', r)

    ok = (all(r['pass'] for r in res['stages']['gate'])
          and all(r['caught_on_full'] for r in teeth))
    res['phase0_pass'] = bool(ok)
    d = os.path.join(os.path.dirname(os.path.abspath(__file__)), 'results')
    os.makedirs(d, exist_ok=True)
    with open(os.path.join(d, 'phase0.json'), 'w') as f:
        json.dump(res, f, indent=1, sort_keys=True)
    print('PHASE 0', 'PASS' if ok else 'FAIL')
    return 0 if ok else 1


if __name__ == '__main__':
    sys.exit(main())
