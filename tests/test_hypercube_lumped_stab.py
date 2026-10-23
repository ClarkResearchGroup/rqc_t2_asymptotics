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
  - F-hc-46 (the guard was blind to a missed even/odd pair in the mixed case): the rank-free
    `residual_test` (diag minus the listed modes must decay no slower than the lowest listed
    level) and the merged-pair pencil.  A synthetic curve built from the recorded n = 32 mixed
    spectrum reproduces the auditor's witness (old pencil rule: 'consistent' after deleting the
    k = 1 pair); planted deletions (a pair, one pair member, a single same_odd level) at n = 8,
    16 and, when the fetched JSONs exist, n = 32 must make the guard FAIL, and the real records
    must pass.
  - F-hc-49: `top_pair_note` only when `top_pair_resolved` is not True; the mixed L1 late ratio
    is labelled as not a rate.
  - real chains (n = 8, 16; mixed and same_odd): the D values are the three-route values
    of the correctness audit (n = 16 odd D1 = 0.2223514 [exact; 3 routes], mixed single-zero
    D1 = 0.0201369), dense eigh and Lanczos agree, a forced partial ARPACK run (maxiter=6:
    4 of 12 pairs) gives None for every D field, a run with zero converged pairs writes a
    record instead of raising, and the cross-check on the real diag curves is consistent.

TIMING.  ~10 s after numba is warm (~25 s cold).  No n = 32 numerics.
"""

import json
import os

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


def _spec(ev, state=None, c=None):
    sp = dict(top=list(ev), vis_state=state or ['visible'] * len(ev))
    if c is not None:
        sp['c_diag'] = list(c)
    return sp


def _drop(sp, idx):
    """ the spec with the modes at positions `idx` removed from every per-mode list """
    idx = set(idx)
    n0 = len(sp['top'])
    out = dict(sp)
    for key, val in sp.items():
        if isinstance(val, list) and len(val) == n0 and key not in ('clusters',):
            out[key] = [v for i, v in enumerate(val) if i not in idx]
    return out


def test_crosscheck_flags_missed_mode_and_lam1_shift():
    rho = [0.97, 0.955, 0.93, 0.90]
    a = [1.0, 2.0, 5.0, 3.0]
    T = np.arange(1, 1001)
    y = _expsum(rho, a, T)
    ok = LS.crosscheck_spec_curve(_spec(rho, c=a), y)
    assert ok['status'].startswith('consistent') and ok['quotable_D']
    miss = LS.crosscheck_spec_curve(_spec([0.97, 0.93, 0.90], c=[1.0, 5.0, 3.0]), y)   # 0.955 not returned
    assert miss['status'].startswith('FAILED') and 'MISSED' in miss['status']
    assert not miss['quotable_D']
    shifted = LS.crosscheck_spec_curve(_spec([0.9702] + rho[1:], c=a), y)
    assert shifted['status'].startswith('FAILED') and not shifted['quotable_D']
    inv = LS.crosscheck_spec_curve(_spec(rho, ['visible', 'invisible', 'visible', 'visible'], c=a), y)
    assert inv['status'].startswith('FAILED')       # an 'invisible' mode that the curve sees
    # no per-mode c_diag in the record: the primary test cannot run, never 'consistent'
    nc = LS.crosscheck_spec_curve(_spec(rho), y)
    assert nc['status'].startswith('INCONCLUSIVE') and not nc['quotable_D']


# ------------------------------------------- F-hc-46: residual test, merged-pair pencil
def test_merge_close_chain_and_top_member_kept():
    tops, sizes = LS.merge_close([0.9669178112, 0.9669177355, 0.9614300320, 0.9614300041, 0.9558], 1e-4)
    assert sizes == [2, 2, 1]
    assert tops == pytest.approx([0.9669178112, 0.9614300320, 0.9558], abs=1e-15)
    tops, sizes = LS.merge_close([0.9085, 0.90845, 0.9083, 0.8951], 1e-4)    # n = 16 mixed triple
    assert sizes == [2, 1, 1]                                                # 1.5e-4 spacing is not merged
    assert LS.merge_close([0.9, 0.9, 0.9], 0.0)[1] == [1, 1, 1]               # merge = 0: no merging


def test_residual_test_synthetic():
    rho = np.array([0.97, 0.96, 0.95, 0.90, 0.85, 0.80])
    a = np.array([1.0, 2.0, 4.0, 3.0, 5.0, 7.0])
    T = np.arange(1, 1201)
    y = _expsum(rho, a, T)
    # listed = the top 4; the two lower modes are unlisted and sit BELOW the lowest listed level
    ok = LS.residual_test(_spec(rho[:4], c=a[:4]), y)
    assert ok['passed'] and ok['rate'] < 0.90          # the tail is the unlisted 0.85, 0.80 modes
    assert ok['status'].startswith('passed')
    # a missed mode between listed levels: rate = that mode's eigenvalue
    keep = [0, 1, 3]
    miss = LS.residual_test(_spec(rho[keep], c=a[keep]), y)
    assert miss['fired'] and not miss['passed'] and miss['status'].startswith('FAILED')
    assert miss['rate'] == pytest.approx(0.95, abs=1e-4)
    # complete spec: the listed modes reproduce the curve everywhere
    full = LS.residual_test(_spec(rho, c=a), y)
    assert full['passed'] and full['rate'] is None
    # a wrong weight on the top mode leaves a residual at the top rate
    wrong = LS.residual_test(_spec(rho, c=a * np.array([1.001, 1, 1, 1, 1, 1])), y)
    assert wrong['fired'] and wrong['rate'] == pytest.approx(0.97, abs=1e-4)
    # too few gates above the floor
    short = LS.residual_test(_spec(rho[keep], c=a[keep]), y[:6])
    assert short['status'].startswith('INCONCLUSIVE') and not short['passed']
    # even/odd pair: deleting ONE member (the pencil cannot see it) is seen
    pr = np.array([0.97, 0.97 - 1e-8, 0.96, 0.96 - 1e-8, 0.95, 0.95 - 1e-8, 0.90])
    ca = np.array([1.0, 1.0, 3.0, 3.0, 5.0, 5.0, 4.0])
    yp = _expsum(pr, ca, T)
    base = _spec(pr, c=ca)
    assert LS.residual_test(base, yp)['passed']
    one = LS.residual_test(_drop(base, {3}), yp)
    assert one['fired'] and one['rate'] == pytest.approx(0.96, abs=1e-4)


# the recorded n = 32 mixed spectrum (lumped_stab_n32_mixed.json spec: top, c_diag, 12 modes),
# plus four unlisted modes below the lowest listed level (assumed weights): the curve has the
# pencil-blind structure of the real one, six even/odd pairs split by <= 7.6e-8
M32_LAM = [0.966917811228, 0.966917735518, 0.961430032049, 0.961430004076, 0.955804574872,
           0.955804572527, 0.949991519506, 0.949991519353, 0.943921449093, 0.943921449069,
           0.940802861255, 0.940749516132]
M32_C = [8.53005e16, 8.53015e16, 4.27750e17, 4.27752e17, 8.63249e17, 8.63251e17,
         8.79557e17, 8.79541e17, 4.54594e17, 4.54917e17, 5.61499e15, 5.66388e15]
M32_TAIL_LAM = [0.9375, 0.9362, 0.931, 0.925]
M32_TAIL_C = [6e16, 1e17, 5e16, 1e17]


@pytest.fixture(scope='module')
def mimic32():
    T = np.arange(1, 1455)
    y = _expsum(M32_LAM + M32_TAIL_LAM, M32_C + M32_TAIL_C, T)
    return _spec(M32_LAM, ['visible'] * 11 + ['edge'], M32_C), y


def test_f_hc_46_witness_old_pencil_rule_is_blind_in_the_mixed_case(mimic32):
    sp, y = mimic32
    assert LS.crosscheck_spec_curve(sp, y)['status'].startswith('consistent')
    for dele in ({2, 3}, {4, 5}, {6, 7}):                 # k = 1, 2, 3 pairs
        sp2 = _drop(sp, dele)
        # the old rule (no merging, no residual test) still says consistent: the witness
        old = LS.crosscheck_spec_curve(sp2, y, merge=0.0, resid_tol=1.0)
        assert old['status'].startswith('consistent') and old['quotable_D']
        # pencil with the near-degenerate members merged: fires
        new = LS.crosscheck_spec_curve(sp2, y, resid_tol=1.0)
        assert new['status'].startswith('FAILED') and 'MISSED' in new['status']
        # the full guard fires, through both routes
        full = LS.crosscheck_spec_curve(sp2, y)
        assert full['status'].startswith('FAILED') and not full['quotable_D']
        assert full['residual_test']['fired']
        assert full['residual_test']['rate'] == pytest.approx(M32_LAM[min(dele)], abs=2e-4)


def test_f_hc_46_one_pair_member_is_seen_only_by_the_residual_test(mimic32):
    sp, y = mimic32
    for dele in ({1}, {3}, {5}):
        sp2 = _drop(sp, dele)
        pen = LS.crosscheck_spec_curve(sp2, y, resid_tol=1.0)           # pencil alone
        assert pen['status'].startswith('consistent')                   # blind, as documented
        full = LS.crosscheck_spec_curve(sp2, y)
        assert full['status'].startswith('FAILED') and full['residual_test']['fired']
        assert not full['quotable_D']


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


# ------------------------------------------- F-hc-46 on real curves: planted deletions
def _real_inputs(real, key):
    return real[key]['spec'], real[key]['curve']['curve']


@pytest.mark.parametrize('key', [(8, 'mixed'), (8, 'same_odd'), (16, 'mixed'), (16, 'same_odd')])
def test_real_records_pass_the_residual_test_with_margin(real, key):
    sp, cv = _real_inputs(real, key)
    xc = LS.crosscheck_spec_curve(sp, cv['diag'], T=cv['T'])
    rt = xc['residual_test']
    assert xc['status'].startswith('consistent') and xc['quotable_D'], xc['status']
    assert rt['passed'] and rt['n_points'] >= LS.RESID_MIN_POINTS
    assert rt['rate'] < rt['lam_min_listed']                  # clean data sit BELOW the lowest listed level
    assert rt['rel_resid_at_window_end'] < 1.5 * LS.RESID_REL_FLOOR


#: (key, indices into the spec lists) -- the n = 8 mixed chain is not a pair ladder (F-hc-48), its
#: near-degenerate pair is (1, 2); at n = 16 mixed the k = 1 pair is (2, 3)
PLANTED = [
    ('pair', (8, 'mixed'), (1, 2)), ('pair', (16, 'mixed'), (2, 3)),
    ('pair', (16, 'mixed'), (4, 5)), ('pair', (8, 'same_odd'), (0, 1)),
    ('member', (8, 'mixed'), (1,)), ('member', (16, 'mixed'), (3,)), ('member', (16, 'mixed'), (1,)),
    ('level', (8, 'same_odd'), (2,)), ('level', (16, 'same_odd'), (1,)),
    ('level', (16, 'same_odd'), (2,)), ('level', (16, 'same_odd'), (4,)),
]


@pytest.mark.parametrize('kind,key,idx', PLANTED)
def test_planted_deletions_fire_on_real_curves(real, kind, key, idx):
    sp, cv = _real_inputs(real, key)
    sp2 = _drop(sp, idx)
    xc = LS.crosscheck_spec_curve(sp2, cv['diag'], T=cv['T'])
    assert xc['status'].startswith('FAILED') and not xc['quotable_D'], (kind, key, idx, xc['status'])
    # the residual test (the licence) fires by itself, at the deleted eigenvalue
    rt = xc['residual_test']
    assert rt['fired'] and rt['rate'] == pytest.approx(sp['top'][idx[0]], abs=3e-3)


@pytest.mark.parametrize('key', [(8, 'mixed'), (8, 'same_odd'), (16, 'mixed'), (16, 'same_odd')])
def test_any_single_deletion_in_the_upper_spectrum_fires(real, key):
    # every one of the first 6 listed modes, deleted alone, is seen (weights at n = 8, 16 are O(1)
    # of the curve above the 1e-10 floor); the lowest listed levels are below the test's resolution
    sp, cv = _real_inputs(real, key)
    for i in range(6):
        xc = LS.crosscheck_spec_curve(_drop(sp, {i}), cv['diag'], T=cv['T'])
        assert xc['status'].startswith('FAILED'), (key, i)


# ------------------------------------------------ F-hc-46 on the fetched n = 32 records
N32 = {c: os.path.join(LS.RESULTS, f'lumped_stab_n32_{c}.json') for c in ('mixed', 'same_odd')}


@pytest.fixture(scope='module', params=['mixed', 'same_odd'])
def rec32(request):
    if not os.path.exists(N32[request.param]):
        pytest.skip('fetched n = 32 record not on this machine (results/ is gitignored)')
    with open(N32[request.param]) as f:
        return request.param, json.load(f)


def test_n32_real_records_pass_and_planted_deletions_fire(rec32):
    case, rec = rec32
    sp, cv = rec['spec'], rec['curve']['curve']
    ok = LS.crosscheck_spec_curve(sp, cv['diag'], T=cv['T'])
    assert ok['status'].startswith('consistent') and ok['quotable_D'], ok['status']
    assert ok['residual_test']['rate'] < sp['top'][-1] - 2e-3           # clean margin 3.4e-3 / 4.6e-3
    dels = {'mixed': {'pair k=1': (2, 3), 'pair k=2': (4, 5), 'member k=1': (3,), 'top member': (1,)},
            'same_odd': {'level k=1': (1,), 'level k=2': (2,), 'level 0.94075': (5,)}}[case]
    for name, idx in dels.items():
        xc = LS.crosscheck_spec_curve(_drop(sp, idx), cv['diag'], T=cv['T'])
        assert xc['status'].startswith('FAILED') and not xc['quotable_D'], (case, name)
        assert xc['residual_test']['rate'] == pytest.approx(sp['top'][idx[0]], abs=2e-4), (case, name)


# --------------------------------------------------------------------------- F-hc-49
def test_top_pair_note_only_when_not_resolved():
    assert LS.top_pair_note(True) is None
    for flag in (False, None):
        note = LS.top_pair_note(flag)
        assert note.startswith(f'top_pair_resolved {flag}:') and 'basis-dependent' in note


def test_spec_record_note_agrees_with_flag(real, wd):
    for key in ((8, 'mixed'), (16, 'mixed')):
        sp = real[key]['spec']
        if sp['top_pair_resolved'] is True:
            assert 'top_pair_note' not in sp
        else:
            assert sp['top_pair_note'].startswith(f'top_pair_resolved {sp["top_pair_resolved"]}:')
    assert real[(16, 'mixed')]['spec']['top_pair_resolved'] is True
    assert 'top_pair_note' not in real[(16, 'mixed')]['spec']
    ch = real[(16, 'mixed')]['ch']
    part = LS.run_spec(16, 'mixed', wd, None, 4, chain=ch, method='eigsh', tol=1e-13, maxiter=6)
    assert part['top_pair_resolved'] is None                  # partial run: nothing is certified
    assert part['top_pair_note'].startswith('top_pair_resolved None:')


def test_mixed_l1_late_ratio_is_labelled_not_a_rate(real):
    lr = real[(16, 'mixed')]['curve']['late_per_step_ratio']
    assert lr['L1_is_rate'] is False and lr['note'].startswith('DIAGNOSTIC, NOT A RATE')
    assert 'pair' in lr['note'] or 'tunnelling' in lr['note']
    lo = real[(16, 'same_odd')]['curve']['late_per_step_ratio']
    assert lo['L1_is_rate'] is None and lo['note'].startswith('diagnostic only')
