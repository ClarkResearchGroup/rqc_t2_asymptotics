"""
Tests for the F-hc-23 fix in `families/graphs/hypercube/lumped_stab.py`: the D /
lam_next fields of the spectrum stage and the diag-curve cross-check.

WHAT IS PINNED.
  - label_visibility on synthetic spectra, one scenario per failure mode of the old
    rule (absolute floor VISIBLE_C = 1e-20, whatever ARPACK returned):
      * a partial (non-converged) set          -> every D / lam_next field is None;
      * a mode whose weight is under its OWN noise floor (Lanczos-like residual)
        but over 1e-20                          -> undetermined, D None, bracket given
        (the old rule called it visible and returned the too-large D);
      * a genuinely invisible mode with a tiny floor (dense-like residual)
                                                -> skipped, D determined;
      * a tiny weight that is far above a tiny floor -> visible (no absolute scale);
      * an unresolved top pair (n = 32 mixed: split 7.6e-8 < 10 * resid)
                                                -> single-mode D None, pair D given;
      * an exactly degenerate top multiplet      -> D from the next eigenvalue;
      * the last returned cluster is an edge, never certified.
  - the matrix pencil recovers the nodes of a synthetic positive exponential sum, and
    `crosscheck_spec_curve` is consistent on the full spec but FAILS when a mode is
    removed from the spec or lam_1 is shifted.
  - real chains (n = 8, 16; mixed and same_odd): the D values are the three-route values
    of the correctness audit (n = 16 odd D1 = 0.2223514 [exact; 3 routes], mixed single-zero
    D1 = 0.0201369), dense eigh and Lanczos agree, a forced partial ARPACK run (maxiter=6:
    4 of 12 pairs) gives None for every D field, a run with zero converged pairs writes a
    record instead of raising, and the cross-check on the real diag curves is consistent.

TIMING.  ~10 s after numba is warm (~25 s cold).  No n = 32 numerics.
"""

import numpy as np
import pytest

from families.graphs.hypercube import lumped_stab as LS

PI_B = 1e-3


def _vis(ev, c, resid, pair=False, converged=True, complete=False, status='converged'):
    """ label_visibility on a synthetic spectrum: only V[b, i] and Pi[b] are used. """
    k = len(ev)
    V = np.zeros((1, k))
    V[0, :] = np.sqrt(np.asarray(c, float))
    return LS.label_visibility(np.asarray(ev, float), V, 0, np.array([PI_B]), pair=pair,
                               resid=np.asarray(resid, float), converged=converged,
                               solver_status=status, complete=complete)


def _D(l1, l2):
    return np.log(l1 / l2) / np.log(1 / l1)


# ------------------------------------------------------ label_visibility, synthetic
def test_clean_dense_like_spectrum():
    ev = [0.95, 0.90, 0.85, 0.80]
    r = _vis(ev, [0.3, 0.3, 0.2, 0.2], [1e-14] * 4)
    assert r['vis_state'] == ['visible', 'visible', 'visible', 'edge']
    assert r['D1_PATTERN15'] == pytest.approx(_D(0.95, 0.90), rel=1e-14)
    assert r['lam_next_visible'] == pytest.approx(0.90)
    assert r['D_status'].startswith('determined')
    assert r['D1_bracket'] is None


@pytest.mark.parametrize('pair', [False, True])
def test_partial_set_gives_null_d(pair):
    ev = [0.95, 0.90, 0.85, 0.80]
    r = _vis(ev, [0.3, 0.3, 0.2, 0.2], [1e-14] * 4, pair=pair, converged=False,
             status='NOT fully converged: 4 of 12 Ritz pairs')
    assert r['D1_PATTERN15'] is None and r['lam_next_visible'] is None
    assert r['D1_bracket'] is None
    assert r['D_status'].startswith('NULL') and 'NOT fully converged' in r['D_status']
    if pair:
        assert r['D_top_pair_as_cluster'] is None
        assert r['lam_next_visible_below_top_pair'] is None
        assert r['D_pair_status'].startswith('NULL')


def test_weight_under_own_noise_floor_is_undetermined_not_visible():
    # Lanczos-like residual 1e-4, gap 0.05 to the next mode: floor (1e-4/0.05)^2 = 4e-6.
    # Mode 1 has weight 1e-9: above the OLD absolute floor 1e-20, far under its own.
    ev = [0.95, 0.90, 0.85, 0.80, 0.75]
    r = _vis(ev, [0.3, 1e-9, 0.2, 0.2, 0.1], [1e-4] * 5)
    assert 1e-9 > 1e-20                                   # the old rule would say visible
    assert r['vis_state'][1] == 'undetermined'
    assert r['D1_PATTERN15'] is None and r['lam_next_visible'] is None
    lo, hi = r['D1_bracket']
    assert lo == pytest.approx(_D(0.95, 0.90)) and hi == pytest.approx(_D(0.95, 0.85))
    assert r['D_status'].startswith('UNDETERMINED')
    # the too-large D the old rule would have returned if it skipped the mode is D_upper
    assert hi > lo


def test_symmetry_invisible_mode_with_tiny_floor_is_skipped():
    ev = [0.95, 0.90, 0.85, 0.80]
    r = _vis(ev, [0.3, 1e-30, 0.2, 0.2], [1e-15] * 4)
    assert r['vis_state'][1] == 'invisible'
    assert r['D1_PATTERN15'] == pytest.approx(_D(0.95, 0.85))
    assert r['D_status'].startswith('determined')


def test_no_absolute_scale():
    # weight 1e-22 is below the old absolute floor 1e-20 but 1e5 x its own floor
    ev = [0.95, 0.90, 0.85, 0.80]
    r = _vis(ev, [1e-22, 1e-22, 1e-22, 1e-22], [1e-15] * 4)
    assert r['vis_state'][:3] == ['visible'] * 3
    assert r['D1_PATTERN15'] == pytest.approx(_D(0.95, 0.90))


def test_unresolved_top_pair_n32_style():
    # n = 32 mixed: even/odd tops split by 7.6e-8, Ritz residual 4e-8
    ev = [0.966917811228, 0.966917735518, 0.9600, 0.9550, 0.9500]
    r = _vis(ev, [0.02, 0.02, 0.2, 0.2, 0.1], [4e-8, 4e-8, 1e-8, 1e-8, 1e-8], pair=True)
    assert r['clusters'][0]['members'] == [0, 1]
    assert r['top_pair_resolved'] is False
    assert r['D1_PATTERN15'] is None and 'not separate' in r['D_status']
    assert r['D_top_pair_as_cluster'] == pytest.approx(_D(ev[0], 0.9600))
    assert r['D_pair_status'].startswith('determined')


def test_resolved_top_pair_n16_style():
    ev = [0.9384799196, 0.9372807753, 0.9238785807, 0.9232736755, 0.9084932395]
    r = _vis(ev, [0.024, 0.026, 0.098, 0.103, 0.157], [1e-14] * 5, pair=True)
    assert r['top_pair_resolved'] is True
    assert r['D1_PATTERN15'] == pytest.approx(0.0201369, abs=1e-7)
    assert r['D_top_pair_as_cluster'] == pytest.approx(0.2469658, abs=1e-7)


def test_degenerate_top_multiplet_uses_next_eigenvalue():
    ev = [0.90, 0.90 - 1e-12, 0.80, 0.70]
    r = _vis(ev, [0.2, 0.2, 0.3, 0.3], [1e-14] * 4)
    assert r['clusters'][0]['members'] == [0, 1]
    assert r['D1_PATTERN15'] == pytest.approx(_D(0.90, 0.80))


def test_last_cluster_is_an_edge_unless_spectrum_complete():
    ev = [0.95, 0.90]
    r = _vis(ev, [0.5, 0.5], [1e-14] * 2)
    assert r['vis_state'] == ['visible', 'edge']
    assert r['D1_PATTERN15'] is None and r['D1_bracket'][0] == pytest.approx(_D(0.95, 0.90))
    r = _vis(ev, [0.5, 0.5], [1e-14] * 2, complete=True)
    assert r['vis_state'] == ['visible', 'visible']
    assert r['D1_PATTERN15'] == pytest.approx(_D(0.95, 0.90))


def test_top_cluster_not_certified_gives_null():
    ev = [0.95, 0.90, 0.85, 0.80]
    r = _vis(ev, [1e-12, 0.3, 0.3, 0.3], [1e-4] * 4)       # top weight under its floor
    assert r['vis_state'][0] != 'visible'
    assert r['D1_PATTERN15'] is None and 'top cluster is not certified' in r['D_status']


# --------------------------------------------------------------- pencil, synthetic
def _expsum(rho, a, T):
    return sum(ai * ri ** T for ai, ri in zip(a, rho))


def test_pencil_recovers_nodes():
    rho = [0.97, 0.955, 0.93]
    T = np.arange(1, 801)
    y = _expsum(rho, [1.0, 2.0, 5.0], T)
    f = LS.pencil_fit(y, 300)
    assert f['rank'] == 3
    assert np.allclose(f['roots'], rho, atol=1e-9)


def _spec(ev, state=None):
    return dict(top=list(ev), vis_state=state or ['visible'] * len(ev))


def test_crosscheck_flags_missed_mode_and_lam1_shift():
    rho = [0.97, 0.955, 0.93, 0.90]
    T = np.arange(1, 1001)
    y = _expsum(rho, [1.0, 2.0, 5.0, 3.0], T)
    ok = LS.crosscheck_spec_curve(_spec(rho), y)
    assert ok['status'].startswith('consistent') and ok['quotable_D']
    miss = LS.crosscheck_spec_curve(_spec([0.97, 0.93, 0.90]), y)       # 0.955 not returned
    assert miss['status'].startswith('FAILED') and 'MISSED' in miss['status']
    assert not miss['quotable_D']
    shifted = LS.crosscheck_spec_curve(_spec([0.9702] + rho[1:]), y)
    assert shifted['status'].startswith('FAILED') and not shifted['quotable_D']
    inv = LS.crosscheck_spec_curve(_spec(rho, ['visible', 'invisible', 'visible', 'visible']), y)
    assert inv['status'].startswith('FAILED')       # an 'invisible' mode that the curve sees


# ---------------------------------------------------------------------- real chains
@pytest.fixture(scope='module')
def wd(tmp_path_factory):
    return str(tmp_path_factory.mktemp('lumped_stab'))


@pytest.fixture(scope='module')
def real(wd):
    """ n = 8 and n = 16 chains, spec by dense (n=8) and Lanczos, curve, crosscheck. """
    out = {}
    for n, case in ((8, 'mixed'), (8, 'same_odd'), (16, 'mixed'), (16, 'same_odd')):
        LS.run_enum(n, case, wd, None, 4)
        LS.run_chain(n, case, wd, None, 4)
        ch = LS.Chain(n, case, wd)
        sp = LS.run_spec(n, case, wd, None, 4, chain=ch, method='eigsh', tol=1e-13)
        cu = LS.run_curve(n, case, wd, None, 4, chain=ch)
        xc = LS.run_crosscheck(n, case, None, sp, cu['curve'])
        out[(n, case)] = dict(ch=ch, spec=sp, curve=cu, xc=xc)
    return out


def test_n16_d_values_unchanged(real):
    od = real[(16, 'same_odd')]['spec']
    assert od['status'] == 'converged'
    assert od['D1_PATTERN15'] == pytest.approx(0.2223514, abs=1e-7)       # exact; 3 routes (audit)
    assert od['lam_next_visible'] == pytest.approx(0.9238785807, abs=1e-9)
    mx = real[(16, 'mixed')]['spec']
    assert mx['D1_PATTERN15'] == pytest.approx(0.0201369, abs=1e-7)
    assert mx['D_top_pair_as_cluster'] == pytest.approx(0.2469658, abs=1e-7)
    assert mx['top_pair_resolved'] is True
    for r in (od, mx):
        assert r['D_status'].startswith('determined')
        assert all(s == 'visible' for s in r['vis_state'][:-1])      # label-complete at b


def test_n8_d_values(real):
    od = real[(8, 'same_odd')]['spec']
    assert od['D1_PATTERN15'] == pytest.approx(0.0067073, abs=1e-7)   # exact; module and audit agree
    mx = real[(8, 'mixed')]['spec']
    assert mx['D1_PATTERN15'] == pytest.approx(0.4298327, abs=1e-7)
    assert mx['D_top_pair_as_cluster'] == pytest.approx(0.4394231, abs=1e-7)


def test_dense_and_lanczos_agree_n8(real, wd):
    for case in ('mixed', 'same_odd'):
        ch = real[(8, case)]['ch']
        dn = LS.run_spec(8, case, wd, None, 4, chain=ch, method='dense')
        lz = real[(8, case)]['spec']
        assert dn['D1_PATTERN15'] == pytest.approx(lz['D1_PATTERN15'], abs=1e-10)
        assert dn['vis_state'][:8] == lz['vis_state'][:8]


def test_forced_partial_arpack_gives_null_d(real, wd):
    ch = real[(16, 'mixed')]['ch']
    r = LS.run_spec(16, 'mixed', wd, None, 4, chain=ch, method='eigsh', tol=1e-13, maxiter=6)
    assert r['status'].startswith('NOT fully converged') and 0 < r['k'] < 12
    assert r['D1_PATTERN15'] is None and r['lam_next_visible'] is None
    assert r['D_top_pair_as_cluster'] is None and r['D_status'].startswith('NULL')
    assert r['top'] == sorted(r['top'], reverse=True)        # the partial Ritz values are still recorded


def test_zero_converged_pairs_writes_a_record(real, wd):
    ch = real[(16, 'same_odd')]['ch']
    r = LS.run_spec(16, 'same_odd', wd, None, 4, chain=ch, method='eigsh', tol=1e-13, maxiter=1)
    assert r['k'] == 0 and r['top'] == []
    assert r['D1_PATTERN15'] is None and r['D_status'].startswith('NULL')


@pytest.mark.parametrize('key', [(8, 'mixed'), (8, 'same_odd'), (16, 'mixed'), (16, 'same_odd')])
def test_crosscheck_on_real_curves_is_consistent(real, key):
    xc = real[key]['xc']
    assert xc['status'].startswith('consistent'), xc['status']
    assert xc['quotable_D']
    sp = real[key]['spec']
    assert xc['pencil_lam1'] == pytest.approx(sp['lam1'], abs=1e-6)
    used = [w for w in xc['windows'] if 'roots' in w]
    assert max(w['rank'] for w in used) >= 3
    # the interlacing excess never goes positive beyond noise on genuine data
    assert max(e for w in used for e in w['excess_rho_j_minus_lam_j'][1:] if e is not None) < 1e-8


@pytest.mark.parametrize('key', [(16, 'mixed'), (16, 'same_odd')])
def test_crosscheck_detects_a_dropped_mode_on_real_curves(real, key):
    sp = real[key]['spec']
    diag = real[key]['curve']['curve']['diag']
    for drop in (1, 2):
        keep = [i for i in range(len(sp['top'])) if i != drop]
        sp2 = dict(top=[sp['top'][i] for i in keep],
                   vis_state=[sp['vis_state'][i] for i in keep])
        x2 = LS.crosscheck_spec_curve(sp2, diag)
        assert x2['status'].startswith('FAILED') and not x2['quotable_D']
