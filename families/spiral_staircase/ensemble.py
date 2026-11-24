#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
The spiral staircase: a star whose spokes are swept in a fixed cyclic order.

DEFINITION.  Star graph, hub = site 0, leaves 1..n-1.  Layer `t` (t = 0,1,2,...)
applies ONE Haar two-site gate on the spoke `(0, 1 + (t mod (n-1)))`.  Placement
is deterministic; only the gates are random.  One layer is one gate, so the
paper's circuit-size variable `s` equals the layer count `T`.  The schedule has
period `n-1` layers.

REGISTRY CELL: `('star', 'alternating_disjoint')`.  A star has matching number 1,
so a disjoint layer is a single spoke and the deterministic-cycle rule is a
cycle of single-spoke layers.  It is NOT `graphs/star` (one spoke drawn
uniformly per layer) -- same graph, same gate count per layer, different
ensemble.  `graphs/star/phase0.py` already uses this sweep as a Phase-0
corruption of the star.

SYMMETRY.  The random star has the leaf symmetry `S_{n-1}`.  The fixed sweep
breaks it to the cyclic group `Z_{n-1}` (rotation of the leaf order), so the
star's orbit and lumped routes (`graphs/star/reduced.py`, `gate_reduced.py`) do
NOT apply to this family.

TWO EXACT IDENTITIES, both consequences of one fact: a Haar two-site gate's
moment kernel absorbs the SWAP of its two sites, `G_{ij} = Sigma_{ij} G_{ij} =
G_{ij} Sigma_{ij}` (Haar `U` and `SWAP*U` have the same law).  Write
`M_t[b, a]` for the depth-`t` row kernel; `apply_layer` carries rows, so
`M_t = G_0 G_1 ... G_{t-1}` (row-stochastic matrices, gate 0 leftmost).

(a) HELIX EQUIVALENCE.  Let `H_t` be the same product for the "helical
staircase" on the `n`-cycle whose gate `s` acts on bond `(s mod n, (s+1) mod n)`.
Then `M_t = H_t P_t` for a site permutation `P_t` built from adjacent swaps on
the cycle (indices mod `n`).  As an operation on the axes of the state
(`helix_site_swaps`, `apply_helix_relabeling`): swapping axes `(0,1)`, then
`(1,2)`, ..., then `(t-2,t-1)` of the SPIRAL state gives the HELIX state; no
swaps for `t <= 1`.  (Equivalently the helix state with the swaps in reverse
order is the spiral state.)  Proof: after `t` gates the hub sits at position `t-1` and the
next leaf at `t+1`; `G_{t-1,t+1} = Sigma_{t-1,t} G_{t,t+1} Sigma_{t-1,t}` and the
left `Sigma` is absorbed by the previous helix gate on `(t-1,t)`.

(b) CO-MOVING OPERATOR.  Let `R` be the leaf rotation under which the gate on
spoke `k` is carried to the gate on spoke `k+1` (leaves mod `n-1`), so that
`G_{0,1+s}` is `G_{0,1}` conjugated by `R^s`.  Then

    M_t = (G_{0,1} R)^t R^{-t},     K := G_{0,1} R  (`comoving_step`),

a single fixed per-gate operator whose `(n-1)`-th power is the period operator
(`K^{n-1} = M_{n-1} R^{n-1} = M_{n-1}` since `R^{n-1} = 1`).  In the array code
`R` is `leaf_rotate(S, -1)` (the content of leaf axis `k` moves to axis `k-1`;
fixed by numerics, the opposite shift fails).

Site convention: site `k` is axis `k` of `S` (shape `(2,)*n + (L,)`) and the bit
`n-1-k` of an integer label (site 0 = most significant bit).
"""

import numpy as np

from shared import kernels as K

#: Axis 2 of the registry grid.  Required, no default.
LAYER_RULE = 'alternating_disjoint'

#: The hub.
HUB = 0


def period(n):
    """ Layers per period of the schedule: one sweep of the `n-1` spokes. """
    if n < 3:
        raise ValueError(f'a spiral staircase needs at least 3 sites, got n={n}')
    return n - 1


#: Alias with the brickwork spelling (`brickwork.open_boundary.PERIOD` is a
#: constant there; here it depends on `n`).
PERIOD = period


def edges(n):
    """ The `n-1` spokes `(0, k)`, `k = 1 .. n-1`, in sweep order. """
    period(n)
    return [(HUB, k) for k in range(1, n)]


def layers(n):
    """ ONE PERIOD as a layer CYCLE: `[[[(0,1)]], [[(0,2)]], ..., [[(0,n-1)]]]`.

    Three deep, as in `brickwork/*`: cycle of layers, layer of gate sets, gate
    set of edges.  Each layer is a one-element mixture of a one-gate set.
    Consumers go through `families.brickwork.cycle_driver.apply_cycle`
    (index `t % len(cycle)`), never `apply_layer` directly.
    """
    return [[[e]] for e in edges(n)]


def gates_per_layer(n):
    """ Brickwork-style `(even, odd, mean)` signature: every layer is one gate. """
    period(n)
    return 1, 1, 1.0


# ------------------------------------------------------------------ helpers
def apply_gates(S, t0, t1, q, sector):
    """ Apply layers `t0 .. t1-1` in order (row direction) to the state `S` of
    shape `(2,)*n + (L,)`.  Layer `t` is the gate on `(0, 1 + t mod (n-1))`. """
    n = S.ndim - 1
    m = period(n)
    for t in range(t0, t1):
        S = K.apply_layer(S, [[(HUB, 1 + t % m)]], q, sector)
    return S


def helix_apply_gates(S, t0, t1, q, sector):
    """ The helical staircase on the `n`-cycle: layer `t` is the gate on bond
    `(t mod n, (t+1) mod n)`.  Reference object for identity (a). """
    n = S.ndim - 1
    for t in range(t0, t1):
        S = K.apply_layer(S, [[(t % n, (t + 1) % n)]], q, sector)
    return S


def helix_site_swaps(t, n):
    """ The relabeling `P_t` of identity (a) as a list of site transpositions,
    in the order they are applied to the AXES of the spiral state to give the
    helix state:

        S_helix_t = swap(i_{t-1},j_{t-1}) ... swap(i_1,j_1) S_spiral_t,

    `(i_k, j_k) = (k-1, k)` mod `n`, `k = 1 .. t-1`, applied in increasing `k`
    (`(0,1)` first).  Empty for `t <= 1`. """
    return [((k - 1) % n, k % n) for k in range(1, t)]


def apply_helix_relabeling(S, t):
    """ Relabel the axes of the depth-`t` SPIRAL state `S` into the depth-`t`
    helix state (swaps of `helix_site_swaps`, in order). """
    n = S.ndim - 1
    out = S
    for i, j in helix_site_swaps(t, n):
        out = np.swapaxes(out, i, j)
    return out


def leaf_rotate(S, shift=1):
    """ The leaf rotation `R^shift` acting on the site axes of `S`: the content
    of leaf axis `k` moves to leaf axis `k + shift` (mod `n-1`, leaves
    `1..n-1`), hub axis 0 fixed.  The co-moving `R` is `shift=-1`. """
    n = S.ndim - 1
    m = n - 1
    # axis permutation: output axis (1 + (k+shift) % m) is input axis 1 + k
    perm = [0] * (n + 1)
    perm[n] = n
    for k in range(m):
        perm[1 + (k + shift) % m] = 1 + k
    return np.ascontiguousarray(np.transpose(S, perm))


def comoving_step(S, q, sector):
    """ One application of `K = G_{0,1} R`: the gate on `(0,1)`, then the leaf
    rotation `R = leaf_rotate(., -1)`.  `M_t = K^t R^{-t}`, i.e.
    `leaf_rotate(K^t S0, +t) = apply_gates(S0, 0, t)`. """
    return leaf_rotate(K.apply_layer(S, [[(HUB, 1)]], q, sector), -1)


def routes():
    """ The named routes producing a number for this family, with the `n` range
    each is valid on (`CONVENTIONS.md` section 3). """
    return {
        'dense_2n': {
            'what': 'full 2^n label kernel: one single-spoke layer per depth, '
                    'layer t on (0, 1 + t mod (n-1)), via apply_gates / '
                    'shared.kernels.apply_layer on the identity state',
            'valid_n': (3, 12),
            'exact': True,
            'note': 'cost is 2^n * 2^n floats for the kernel and O(2^n) per '
                    'gate per column. Not a power of one layer: use apply_gates '
                    'with the depth, not repeated apply_layer of one layer.',
        },
        'matrix_free_2n': {
            'what': 'one row vector of 2^n floats, gates applied in schedule '
                    'order (apply_gates with L=1 column)',
            'valid_n': (3, 20),
            'exact': True,
            'note': 'O(2^n) per gate; the per-gate operator K of comoving_step '
                    'is a fixed operator so ARPACK applies to it (spectrum of '
                    'K, then period operator = K^(n-1)). Untested at scale.',
        },
        'definitions_oracle_cycle': {
            'what': 'K^T(b,a) = Tr[Pi_a Phi^T(Pi_b)]/Tr Pi_b on the full '
                    '(q^2)^n two-copy operator, via the twirl of '
                    'tests/test_independent_kernel.py, gate by gate in '
                    'schedule order',
            'valid_n': (3, 5),
            'exact': True,
            'note': 'the Phase 0 gate; checked at n=4 against dense_2n in '
                    'tests/test_spiral_staircase_ensemble.py. State is q^(4n) '
                    'float64 per label.',
        },
        'helix': {
            'what': 'the helical staircase on the n-cycle (gate t on bond '
                    '(t mod n, (t+1) mod n)); the depth-t spiral kernel equals '
                    'it up to the site relabeling P_t (identity (a))',
            'valid_n': (4, 12),
            'exact': True,
            'note': 'verified n=4..7, all t <= 2(n-1)n, both sectors, '
                    'in tests/test_spiral_staircase_ensemble.py. Geometrically '
                    'local on a ring, so MPS/transfer methods apply in '
                    'principle (untested).',
        },
    }
