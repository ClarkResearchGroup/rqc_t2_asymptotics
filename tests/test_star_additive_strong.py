"""`additive_strong` / `measurable_strong` on `graphs/star`
(`families/graphs/star/additive_strong.py`).

Pins the four things the row rests on that are NOT restatements of the code:
the label claim, the two-scale structure of the top cluster (rank 1 illegal,
rank 2 legal at the cluster boundary), the multiplet guard that refuses
basis-dependent numbers, and the refuted alternatives kept as teeth.

`[GUARD]` versus `[VERIFIED]` (`theory/README.md`): the label test and the
cluster tests compare a *closed-form claim* against an eigensolve/propagation
that knows nothing about it, so they are verification.  The multiplet test is a
regression guard on one constant and is labelled as such below.
"""
import numpy as np
import pytest

from families.graphs.star import additive_strong as AS


@pytest.mark.parametrize('n,q', [(8, 2), (12, 2), (16, 2), (12, 3), (12, 4)])
def test_additive_argmax_is_the_near_all_ones_label(n, q):
    """The additive argmax in the mixed sector is `(hub 1, leaf weight n-2)`,
    measured on the ADDITIVE readout at each `eps` -- not inherited from the
    relative-error argmax, which is a different claim about a different
    function."""
    rows = [r for r in AS.stage_B_label(qs=(q,), ns=(n,))]
    assert rows, 'no row produced'
    for r in rows:
        assert tuple(r['argmax']) == (1, n - 2), r
        # and it is not a near-tie: the runner-up ratio, not the tie count
        assert r['runner_up_ratio'] < 0.7, r


@pytest.mark.parametrize('n,q', [(16, 2), (24, 2), (16, 3), (16, 4)])
def test_top_cluster_is_two_scales_not_one(n, q):
    """Rank 1 is geometrically dead (`D ~ n q^-n`) and the cut belongs at the
    CLUSTER boundary, where `D` is `Theta(1)` in `n` and `~ q^-4` in `q`."""
    r, = AS.stage_C_cluster(qs=(q,), ns=(n,))
    assert r['D_rank1'] < 1e-2
    assert r['D_rank2'] > 20*r['D_rank1']
    assert 1.0 < r['D_rank2']*q**4 < 2.0


@pytest.mark.parametrize('n,q', [(16, 2), (20, 2), (16, 3)])
def test_the_trap_is_dressed_and_the_readout_ratio_is_gaussian(n, q):
    """`|u_1(b*)| sqrt(n pi_b) -> 1/sqrt2` -- the trap mode spreads over the
    `~n` near-all-ones orbits, so the BARE indicator is wrong by `sqrt n` --
    and `E_pi|g| -> sqrt(2/pi)`, approached from below."""
    r, = AS.stage_C_cluster(qs=(q,), ns=(n,))
    assert not r['unresolved_multiplet']
    assert 0.70 <= r['dressed_trap_ratio'] <= 0.75
    # the same eigenvector value read against the BARE indicator's
    # normalisation is smaller by exactly sqrt(n): that IS the dressing
    assert np.isclose(r['dressed_trap_ratio'],
                      np.sqrt(n)*r['u1_over_bare_indicator'], rtol=1e-10)
    assert r['u1_over_bare_indicator'] < 0.3
    assert 0.93 <= r['g_over_sqrt_2_over_pi'] <= 1.02


def test_unresolvable_pair_is_refused_not_reported():
    """`lem:cutbasis`, numerically: once the pair is a float64-exact multiplet
    the per-member quantities are basis-dependent and must not be recorded.
    THIS IS A [GUARD] on `MULTIPLET_TOL`, not evidence about the physics -- it
    fails only if that line is edited.  It is here because the failure mode is
    silent: at `q=4, n=32` the dressed-trap ratio prints `1.0159` against a
    true `~0.72`."""
    r, = AS.stage_C_cluster(qs=(4,), ns=(32,))
    assert r['unresolved_multiplet']
    assert r['dressed_trap_ratio'] is None and r['c1'] is None
    assert r['u1_over_bare_indicator'] is None
    # the plane-level quantities survive: a cut inside a multiplet gives no
    # information, but the multiplet is still there
    assert r['lam'][0] > 0.9 and r['D_rank2'] > 0


def test_the_refuted_alternatives_stay_refuted():
    """The teeth, in the refuted direction (`CONVENTIONS.md` section 6 tier 3).
    A rank-1 / projector amplitude is `>4` decades high at `n=32`, a constant
    (non-affine) amplitude is `>1` decade low, and the weak row's amplitude does
    not serve the strong row."""
    teeth = {t['tooth']: t for t in AS.stage_F_teeth(q=2, n=32)}
    assert abs(teeth['clean']['log10_ratio']) < 0.2
    assert teeth['rank1_no_cancellation']['log10_ratio'] > 4.0
    assert teeth['constant_amplitude']['log10_ratio'] < -1.0
    assert abs(teeth['weak_amplitude_for_strong_row']['log10_ratio']) > 0.5
    assert np.isclose(teeth['bare_indicator_for_trap']['log10_ratio'],
                      np.log10(np.sqrt(32)))


@pytest.mark.parametrize('n', [16, 24, 32])
def test_closed_form_depth_lands_on_the_exact_curve(n):
    """The boxed form against the exact crossing depth, `q=2`, `eps=1e-2`,
    using the MEASURED `lam_1` (the `O(n^-2)` gap shift is a separate open
    item and is not being tested here)."""
    rows = {r['n']: r for r in AS.stage_G_recorded(q=2)}
    r = rows[n]
    assert abs(r['ratio@0.01'] - 1.0) < 0.02
