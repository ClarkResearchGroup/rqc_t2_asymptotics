#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
The complete-graph ensemble: what one depth step is.

One layer draws a **single edge uniformly from the `C(n,2)` edges of `K_n`** and
applies one Haar two-site gate to it.  Gates are drawn i.i.d. across depth, so
the depth-`T` kernel is the `T`-th power of the one-layer kernel.

THE RULE IS `edge_averaged`, AND THE FAMILY IT IS NOT IS `perfect_matching`.
Those two cells of `families/README.md`'s grid sit on **the same connectivity**
-- both are `K_n` -- and are different ensembles: this one draws ONE edge per
layer, `perfect_matching` draws a whole matching and applies its `n/2` gates
together.  The difference is already measured in `shared/registry.py`: at
`n = 4`, `q = 2`, same six edges, `||dK||_max = 0.81` and the additive error
differs by a factor rising from 2.6 at `T = 2` to 64 at `T = 12`.  A different
decay rate, not a different constant, and every assert-oracle passes on either.
`phase0.py` stage `teeth` runs that substitution as a deliberate corruption and
records the margin.

Read `layers(n)` in the shape `shared.kernels.apply_layer` documents: the outer
list is a MIXTURE (averaged uniformly), the inner list is a PRODUCT of
simultaneous disjoint gates.  Here every inner list has exactly one edge, which
is what `edge_averaged` means.  `[[e] for e in edges]` and `[edges]` are
different operators and only the first is this family -- and on `K_n` the second
is not even well formed, since the edges are not disjoint.

ONE LAYER IS ONE GATE HERE (`PATTERN.md` section 0.7).  A perfect-matching layer
is `n/2` gates; a `graphs/*` layer is one.  So the paper's circuit-size variable
`s` and the layer count `T` coincide for this family and there is no factor of
order `n` to reconcile.  Any comparison against `perfect_matching` at equal `T`
is comparing `T` gates against `Tn/2` gates.

WHY THIS FAMILY IS CHEAP, WHICH IS THE ONE STRUCTURAL FACT TO KNOW BEFORE
WRITING ANY CODE HERE.  The layer is an average over *all* edges, so it commutes
with the full symmetric group `S_n` (measured: `||P^T A P - A|| <= 3.3e-16`).
Two consequences, both exploited in `chains.py`:

  * there are only `n+1` distinct rows -- one per Hamming weight of the query
    label `b` -- and every row is exactly constant on the orbits of `Stab(b)`;
  * the chain is strongly lumpable by Hamming weight, and per row it is lumpable
    to the `(h+1)(n-h+1)` orbits of `S_h x S_{n-h}`.

So the exact reach of this family is **polynomial**, not `2^n`.  The dense route
below exists to be obviously correct and to gate the reduced one; it is not the
production route and its `n` range is not this family's reach.

Aliases: upstream calls this family `complete` too (`families/README.md`), but
`figure_common.FIGURE_MAX_N['complete'] = 20` is **not** a reach -- it is where
an old cluster run stopped.  See `working_notes.md`.
"""

import itertools

#: Axis 2 of the registry grid.  Required, no default: a family that has not
#: declared its rule fails to resolve rather than quietly receiving the wrong
#: one, and receiving the wrong one is numerically silent.
LAYER_RULE = 'edge_averaged'

#: **A1** (transposition invariance) is what `shared.notions._sectors_for`
#: needs, with no default, before it will collapse the sixteen orientation
#: words onto `{same, mixed}` for a STRONG notion -- A1 is measured FALSE at
#: even brickwork depth, so a default would make the answer depend on which
#: family happens to be active.  For `graphs/complete` it is a THEOREM:
#: `theory/convergence_reductions.tex` `lem:palindrome` part (3) gives A1 from
#: the layer word being a palindrome in distribution, `(P_L)`, plus per-layer
#: transposition invariance.  Every layer here is ONE independent Haar gate on
#: one uniformly random edge, i.i.d. across depth (`layers` above), so `(P_L)`
#: holds at EVERY depth with no parity restriction -- unlike brickwork, whose
#: alternating offsets break it at even depth.  Pass this to
#: `sector_collapse_licensed=` at every strong-notion call site rather than
#: defaulting it locally.  Before this constant existed, nothing in this
#: family called `shared.notions.additive_error`/`relative_error` at all, so
#: A1 had never been answered here (auditor finding F-C1.9(1)):
#: undeclared-and-true reads identically to undeclared-and-false.
A1_LICENSED = True


def edges(n):
    """ The `C(n,2)` edges of `K_n`, as `(i, j)` with `i < j`. """
    if n < 2:
        raise ValueError(f'K_n needs at least 2 sites, got n={n}')
    return [tuple(e) for e in itertools.combinations(range(n), 2)]


def layers(n):
    """ One depth step, as the gate-set MIXTURE `shared.kernels.apply_layer`
    wants: `C(n,2)` gate sets, each a single edge, averaged uniformly. """
    return [[e] for e in edges(n)]


def routes():
    """ The named routes producing a number for this family, with the `n` range
    each is valid on, so every recorded value says which route produced it by
    construction rather than by inspection (`CONVENTIONS.md` section 3). """
    return {
        'dense_2n': {
            'what': 'full 2^n label kernel, layer applied as a mixture over '
                    'the C(n,2) edges of K_n',
            'valid_n': (2, 12),
            'exact': True,
            'note': 'cost is C(n,2) * 2^n per depth. Present to gate the '
                    'reduced routes, not to produce numbers: this family is '
                    'not a 2^n family.',
        },
        'definitions_oracle': {
            'what': 'K(b,a) = Tr[Pi_a Phi(Pi_b)]/Tr Pi_b propagated on the '
                    'full (q^2)^n two-copy operator, via the invariant-theory '
                    'twirl of tests/test_independent_kernel.py; shares no '
                    'closed form, no factorisation and no Haar reference with '
                    'dense_2n',
            'valid_n': (2, 4),
            'exact': True,
            'note': 'the Phase 0 gate, per PATTERN.md section 0.1. Cost is '
                    'q^(4n) per label: 0.5 MB at n=4, 134 MB at n=6, times '
                    '2^n labels times C(n,2) edges per depth.',
        },
        'orbit_chain': {
            'what': 'per-query-row lumped chain on the (h+1)(n-h+1) orbits of '
                    'Stab(b) = S_h x S_{n-h}, carrying CLASS MASSES; one row '
                    'per Hamming weight h of b',
            'valid_n': (2, 230),
            'exact': True,
            'note': 'O(n^2) states per row, O(n^3) for all rows, per depth. '
                    'Exact by strong lumpability (gated against dense_2n at '
                    'n = 6, 8, both sectors, depths 1..6). This is the '
                    'max-over-labels route. The wall is TIME (the 120 s cap), '
                    'BRACKETED not extrapolated: the all-rows sweep measures '
                    '0.13/0.68/5.31/20.76/67.87/136.09 s at n = '
                    '25/50/100/150/200/250, so n=200 is inside the cap and '
                    'n=250 is outside it (SP2-e2). Memory is idle at 0.141 '
                    'GiB. Chaining short scripts reaches further and is the '
                    'right answer; this field says what ONE script does.',
        },
        # ONE NAME USED TO COVER THE TWO ROUTES BELOW, and their walls differ by
        # a factor of five on different resources.  That ambiguity cost real
        # time: when the absolute-mask bug was found in the CURVE, the family's
        # headline `n(1-lambda_1)` at n=4096/8192 came from the SPECTRUM and the
        # shared name made it impossible to tell from the registry whether the
        # published number was affected.  It was not -- the eigensolve builds
        # its gauge from the kernel (`sqrt(W_ij W_ji)`) and never forms `Pi` at
        # all -- but the registry should have said so.
        'weight_chain_curve': {
            'what': 'the h=0 (all-zeros query label) orbit chain, which '
                    'collapses to the n+1-state Hamming-weight chain '
                    '(tridiagonal in steps of 2 same-sign, 1 mixed), '
                    'PROPAGATED IN DEPTH to give eps_r(T) and TVD(T)',
            'valid_n': (2, 2470),
            'exact': True,
            'note': 'O(n) states per depth. This is the ANTICONCENTRATION / '
                    'single-label curve, NOT the max over labels; the handover '
                    'between the two is a claim with a verified range -- see '
                    'theory.tex. The wall is DYNAMIC RANGE and it is on the '
                    'ANSWER, not the reference: eps_r ~ 10^(0.125 n) leaves '
                    'float64 at n = 2471 (same) / 2470 (mixed), bisected, and '
                    'the route RAISES chains.DynamicRangeExceeded there. Time '
                    'and memory are both idle (n=16384 in 28.2 s, 0.099 GiB), '
                    'so this reach is bought back only by carrying '
                    'log(1+error) end to end.',
        },
        'weight_chain_eigenvector': {
            'what': 'the dominant EIGENVECTOR of the same n+1-state chain in '
                    'density coordinates, by the three-term recurrence run '
                    'from EACH end toward the peak of pi and matched in the '
                    'middle (eigenvector.shoot). The eigenvalue comes from '
                    'weight_chain_spectrum; only the vector comes from here.',
            'valid_n': (4, 1024),
            'exact': True,
            'note': 'A THIRD ROUTE OFF THE SAME CHAIN, with a wall that is '
                    'neither of the other two. Reading v = phi/sqrt(Pi) off an '
                    'eigh instead -- what amplitude.dominant_mode does -- asks '
                    'for an eigenvector entry O(n) nats below the vector own '
                    'norm, which is the correctness audit class 2: at q=2 the '
                    'refusal bound at the all-zeros component is 3.2e-09 at '
                    'n=128, 2.2e-01 at n=256 and inf at n=384, and the true '
                    'error there is 2.5e-11 / 1.8e-11 / 1.0. So the eigh route '
                    'is sound to n ~ 300 at q=2 (earlier at larger q, and only '
                    'to n ~ 50 at the ALL-ONES label) and returns noise as an '
                    'answer beyond it. This route has no such wall '
                    '(self-mismatch ~1e-11 flat to n=1024) and is gated '
                    'against eigh over the components eigh certifies, to '
                    '2.2e-11, q=2,3,4,5, both parities, n=24,48,96. valid_n '
                    'upper end is TESTED, not walled: nothing was measured '
                    'above n=1024.',
        },
        'mixed_cluster_eigenvectors': {
            'what': 'the MIXED sector r=2 cluster on the same h=0 chain '
                    '(n states after deleting the unreachable all-ones '
                    'label): the projector, its trap direction (the weight-1 '
                    'Pauli shell indicator, exact and closed form) and its '
                    'bulk member, the latter defined as the top eigenvector '
                    'of the chain KILLED at the trap and computed by the '
                    'two-sided recurrence (mixed_eigenvector.shoot).',
            'valid_n': (8, 256),
            'exact': True,
            'note': 'A FOURTH route off the same chain, mixed sector, and its '
                    'wall is neither time nor memory nor the answer\'s dynamic '
                    'range. TWO things stop it. (i) The recurrence route\'s '
                    'self-mismatch degrades with q, not with n alone: '
                    '1.2e-12 at q=2 n=256, 1.4e-4 at q=5 n=256, 3.6e-1 at '
                    'q=5 n=512 -- so valid_n is quoted for q <= 5 and the '
                    'mismatch is returned by every call rather than assumed. '
                    '(ii) The two EIGENVECTORS of the cluster are basis-'
                    'dependent from n ~ 56 / 40 / 32 / 32 at q = 2,3,4,5, '
                    'where the pair splitting hits the float64 floor '
                    '(mixed_eigenvector.stage_basis_wall; an earlier version '
                    'of this line said 32 / . / 16 / 16 and was wrong by '
                    'eight decades). This route therefore returns the '
                    'PROJECTOR and the two canonical members and never '
                    'u_1, u_2. Gated against the dense 2^n kernel at '
                    'n = 6, 8 (q = 2, 3) for the claim that both members are '
                    'class functions of the Hamming weight.',
        },
        'mixed_cluster_splitting': {
            'what': 'the r=2 cluster\'s SPLITTING and additive_strong\'s '
                    'slope b(n), in closed form off the two canonical '
                    'members: lambda_1-lambda_2 = 2 sqrt(pi_sh) dn[n-1] '
                    '|u_bulk(n-2)| and b = dn[n-1] |u_bulk(n-2)| '
                    'E_pi|u_bulk| / lambda_1 '
                    '(mixed_eigenvector.splitting_tunnelling, b_tunnelling).',
            'valid_n': (12, 256),
            'exact': False,
            'note': 'DERIVED, not fitted, and its wall is NOT the one above. '
                    'The splitting is Theta(n q^-n) and this route returns it '
                    'correctly at every n, where eigh on the same chain is at '
                    'the float64 floor from n ~ 56/40/32/32 -- so read the '
                    'splitting from HERE and not from a spectrum. What does '
                    'stop it is the l1 lattice sum E_pi|u_bulk|: log Pi '
                    'underflows float64 at n ~ 678/358/275/234/209/182 for '
                    'q = 2..7 and bulk_moments RAISES there rather than '
                    'silently dropping live shells. Accuracy is 1 + O(1/n) '
                    'against the fitted slope, measured at q = 2..7, '
                    'n = 24..256. b -> c_q sqrt(n) with '
                    'c_q = 2(q^2-1)^{5/2} sqrt(2/pi)/(q^2(q^2+1)); c_2 is '
                    '1.24378 and is NOT sqrt(pi/2).',
        },
        'weight_chain_spectrum': {
            'what': 'lambda_1 of the same-sign parity block off the SAME '
                    'n+1-state chain, as a symmetric tridiagonal eigensolve '
                    '(spectral.weight_chain_gap). No depth propagation.',
            'valid_n': (2, 12000),
            'exact': True,
            'note': 'Measured 0.11/0.43/0.90 s and 0.31/1.21/2.39 GiB at n = '
                    '4096/8192/12000. The wall is MEMORY -- the (n+1)^2 dense '
                    'build -- growing as n^2, so the 8 GiB ceiling binds near '
                    'n ~ 21000 (extrapolated from the measured n^2 law; '
                    'n=12000 is the largest MEASURED). It shares no dynamic '
                    'range with weight_chain_curve: the gauge is built from '
                    'the kernel as sqrt(W_ij W_ji), never from pi, so no '
                    'reference measure is ever formed. lambda_1 at n=8192 '
                    'carries an a-posteriori residual certificate of 4.3e-16.',
        },
    }
