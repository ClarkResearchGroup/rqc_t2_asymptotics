"""
Tests for `families/graphs/hypercube/lumped_aut.py`: the exact Aut(Q_m)-lumped
label chain of graphs/hypercube (same-sign sector, q = 2).

GATES (what is pinned, and against what).
  - n = 16 orbit counts: 222 even + 180 odd = 402 total (Burnside is asserted
    inside the enum stage, so a wrong count cannot reach these asserts).
  - n = 16 top eigenvalues of the Aut-invariant sector: even 0.9384799196,
    odd 0.9372807753.  Both spec records carry `class_top_status`.
  - label visibility (c, visible, lam_next, D1) is recorded only where the
    query label is fixed by the whole group (even class, b = 0).  The odd
    query label 1 has stabiliser order |G|/n, so the Aut-invariant modes are
    not label-complete there: the odd record has no such fields,
    `label_visibility` is called with an assert, and a dense label-1
    propagation shows the extra decay rate (0.92388, the k = 1 momentum-shell
    top) that the Aut-invariant sector misses (F-hc-12).
  - n = 16 b=0 curve (L1, rel, diag, all 481 depths) against the exact dense
    2^n propagation `results/exact_dense/hypercube_zero_same_n16.json` to 1e-12
    relative (skipped if that gitignored file is absent), and always against a
    dense propagation through `shared.solvers.layer_matvec`
    (`LA.gate_dense_curve`; T = 1..LA.GATE_DENSE_DEPTHS = 150, agreement
    ~4e-14).
  - the same curve against EXACT RATIONAL arithmetic on the lumped chain
    (`LA.gate_rational_curve`; T = 1..LA.GATE_RATIONAL_T = 4; the dense JSON
    itself is only good to ~6e-13 at early depth, the lumped float64 curve to
    ~2e-15).
  - the `gates` block of the JSON record is written by `LA.run_gates` from
    these same functions and constants (so the ranges and function names it
    records are the ones used here); n = 32: see the last gate below.
  - n = 4, 8: the full lumped curve against the shared dense route.
  - the orbit partition, orbit sizes, Haar masses and the lumped transfer
    against `shared.orbits.canonical_labels` / `build_lumped_chain` (an
    independent canonicaliser, which does allocate 2^n) at n = 8, 16.
  - the per-weight Haar row equals `shared.kernels.stationary`.
  - the detailed-balance check has teeth (a perturbed chain fails it).
  - if `results/lumped_aut_n32.json` exists (gitignored), its headline numbers
    equal the reference values of an independent IMPLEMENTATION OF THE SAME
    ROUTE (recorded when the route was ported).  This certifies the port, not
    the lumping (both share the Aut-lumped factorisation and canonicaliser);
    the generic-route overlap at n = 32 waits on hc_z32 (F-hc-9).  Skipped,
    not failed, when absent.
  - the group: certified by `LA.group()`, which asserts order 2^m m! and edge
    preservation (a subgroup of Aut(Q_m) of full order is Aut(Q_m)).  The
    Burnside agreement inside the enum stage checks the canonicaliser and the
    enumeration against the group used, not the group itself (F-hc-15).

TIMING.  The n = 16 pipeline is ~1 s once numba is warm (~20 s cold compile);
the rational check and the shared cross-checks are a few seconds.  Nothing
here touches n = 32 numerics.
"""

import json
from fractions import Fraction
from math import factorial
from pathlib import Path

import numpy as np
import pytest

from shared import kernels as K
from shared import orbits as OB
from shared import solvers as SV
from families.graphs.hypercube import ensemble as E
from families.graphs.hypercube import lumped_aut as LA

HC = Path(LA.__file__).resolve().parent
DENSE_JSON = HC / 'results' / 'exact_dense' / 'hypercube_zero_same_n16.json'
N32_JSON = HC / 'results' / 'lumped_aut_n32.json'

# n = 32 reference values from the auditor's independent implementation of the
# same route (own group, own oracle edge kernel, own Haar row, own
# interpolation); recorded when the route was ported.  Rounded copy of
# LA.REF32_SCRATCH, which the `gates` block records in full (a test below ties
# the two together).
REF32 = dict(
    lam1_even=0.966917811228085,
    orbits=(616126, 612032),
    T_L1={'0.1': 111.3605, '0.01': 180.6618, '0.001': 249.2273,
          '1e-05': 386.1364, '1e-10': 728.3579},
    T_rel_1e3=307.1548,
)


# ------------------------------------------------------------------ helpers
# The comparison routines live in lumped_aut (the module writes the `gates`
# block with them); the tests use them directly.
dense_curve = LA.gate_dense_curve
max_rel_diff = LA.max_rel_diff


@pytest.fixture(scope='module')
def run16(tmp_path_factory):
    wd = tmp_path_factory.mktemp('lumped_aut_n16')
    jp = str(wd / 'lumped_aut_n16.json')
    out = LA.run_all(16, workdir=str(wd), json_path=jp)
    return out, wd, jp


# --------------------------------------------------------------------- group
@pytest.mark.parametrize('n', [4, 8, 16, 32])
def test_group_is_full_automorphism_group(n):
    m = n.bit_length() - 1
    G = LA.group(n)                         # asserts the order and edge preservation
    assert len(G) == (1 << m) * factorial(m)
    assert len({tuple(g) for g in G.tolist()}) == len(G)


# ---------------------------------------------------------------- n=16 gate
def test_n16_orbit_counts(run16):
    out, _, _ = run16
    assert out['enum0']['n_orbits'] == out['enum0']['burnside'] == 222
    assert out['enum1']['n_orbits'] == out['enum1']['burnside'] == 180
    assert out['enum0']['n_orbits'] + out['enum1']['n_orbits'] == 402
    for p in (0, 1):
        assert out[f'enum{p}']['sum_orbit_sizes'] == 1 << 15
        assert out[f'enum{p}']['group_order'] == 384


def test_n16_chain_checks(run16):
    out, _, _ = run16
    for p in (0, 1):
        c = out[f'chain{p}']
        assert c['rowsum_err'] < 1e-14
        assert c['detailed_balance_rel_resid'] < 1e-14
        assert c['targets_outside'] == 0


def test_n16_eigenvalues(run16):
    out, _, _ = run16
    ev, od = out['spec0'], out['spec1']
    assert ev['lam1'] == pytest.approx(0.9384799196, abs=5e-11)
    assert od['lam1'] == pytest.approx(0.9372807753, abs=5e-11)
    assert max(ev['residual']) < 1e-12 and max(od['residual']) < 1e-12
    assert all(ev['visible'])                # every listed mode is visible at b = 0
    assert ev['top'] == sorted(ev['top'], reverse=True)
    for r in (ev, od):                       # F-hc-13
        assert 'Aut-invariant sector' in r['class_top_status']
        assert 'equals the class top' in r['class_top_status']      # n <= 16: verified
        assert 'CONDITIONALLY' not in r['class_top_status']
    assert 'unconditional' in ev['class_top_status']
    assert 'unconditional' not in od['class_top_status']


def test_class_top_status_is_conditional_at_n32():
    for par in (0, 1):
        s = LA.class_top_status(32, par)
        assert 'CONDITIONALLY' in s and 'UNVERIFIED' in s
        assert ('unconditional' in s) == (par == 0)
    assert 'CONDITIONALLY' not in LA.class_top_status(4, 0)


def test_class_top_status_per_n_parity_from_comparison(tmp_path):
    """ F-hc-19: the status is the outcome of comparing the computed Aut-invariant
    top with the class top, per (n, parity).  At n = 4 odd the class top 0.7 is not
    Aut-invariant (Aut-invariant top 0.5), so the status must say NOT equal. """
    recs = {}
    for n in (4, 8):
        for p in (0, 1):
            LA.run_enum(n, p, str(tmp_path))
            LA.run_chain(n, p, str(tmp_path))
            recs[n, p] = LA.run_spec(n, p, str(tmp_path))
    r = recs[4, 1]
    assert r['lam1'] == pytest.approx(0.5, abs=1e-12)
    assert LA.CLASS_TOP_REF[4, 1] == pytest.approx(0.7, abs=1e-12)
    assert 'does NOT equal the class top' in r['class_top_status']
    assert 'equals the class top' not in r['class_top_status'].replace('does NOT equal', '')
    assert '0.5' in r['class_top_status'] and '0.7' in r['class_top_status']
    assert 'F-hc-19' in r['class_top_status']
    for key in [(4, 0), (8, 0), (8, 1)]:
        assert 'equals the class top' in recs[key]['class_top_status'], key
        assert 'does NOT' not in recs[key]['class_top_status'], key
    # same lam1 vs a different (n, parity): the verdict follows the comparison
    assert 'does NOT equal' in LA.class_top_status(8, 0, 0.5)
    assert 'equals the class top' in LA.class_top_status(4, 1, 0.7)
    assert 'no comparison' in LA.class_top_status(4, 1)
    # n = 32 conditional text names the n = 4 odd exception
    assert 'n = 4 odd' in LA.class_top_status(32, 0)


def test_class_top_ref_matches_spectrum_json():
    sp = HC / 'results' / 'spectrum.json'
    if not sp.exists():
        pytest.skip('results/spectrum.json not present (gitignored)')
    blocks = {(b['n'], b['block']): b['lambda1']
              for b in json.loads(sp.read_text())['summary']['blocks']}
    for (n, p), v in LA.CLASS_TOP_REF.items():
        assert v == pytest.approx(blocks[n, f'same_parity{p}'], abs=1e-12)


def test_odd_record_has_no_label_visibility_fields(run16):
    """ F-hc-12: the odd query label 1 is not fixed by Aut, so c / visibility /
    lam_next / D1 computed in the Aut-invariant sector are not label-complete
    there and must not be recorded.  The eigenvalues are. """
    out, wd, jp = run16
    ev, od = out['spec0'], out['spec1']
    fields = ('c_at_query', 'visible', 'lam_next_visible', 'D1_PATTERN15',
              'query_label', 'query_orbit')
    for f in fields:
        assert f in ev, f
        assert f not in od, f
    assert od['label_visibility'].startswith('NOT computed')
    assert 'stabiliser order 24 = |G|/16' in od['label_visibility']
    assert ev['label_visibility'].startswith('computed')
    assert ev['D1_PATTERN15'] == pytest.approx(0.514288937805925, abs=1e-9)
    assert od['lam1'] > 0 and len(od['top']) == 10 and od['n_times_gap'] > 0
    rec = json.loads(Path(jp).read_text())
    for f in fields:
        assert f not in rec['spec']['odd'], f
    # label_visibility itself refuses a query orbit that is not group-fixed
    reps, stab, ng, M, Pi = LA.load_chain(16, 1, str(wd))
    lab, b = LA.query_orbit(reps, 1)
    assert lab == 1 and stab[b] == ng // 16
    V = np.eye(len(reps))[:, :3]
    with pytest.raises(AssertionError, match='not label-complete'):
        LA.label_visibility(np.array([0.9, 0.5, 0.4]), V, b, stab, ng)


def test_n16_label1_row_has_modes_outside_the_aut_invariant_sector(run16):
    """ F-hc-12 negative control, dense 2^16.  The Aut-invariant prediction of
    the signed label-1 readout w_t(1)/pi(1) is d_t[O]/Pi_O (lumped odd chain
    from e_O).  The dense label-1 propagation differs from it by modes fixed by
    Stab(1) but not by Aut; they decay at the k = 1 momentum-shell top
    0.9238785807 (round-2 spectrum), slower than the Aut-invariant modes that
    were once recorded as `lam_next_visible` (0.8886). """
    out, wd, _ = run16
    reps, stab, ng, M, Pi = LA.load_chain(16, 1, str(wd))
    lab, b = LA.query_orbit(reps, 1)
    TT = 550
    d = -Pi.copy()
    d[b] += 1.0
    MT = M.T.tocsr()
    pred = []
    for _ in range(TT):
        d = MT @ d
        d -= d.sum() * Pi
        pred.append(d[b] / Pi[b])
    pred = np.array(pred)
    pi = K.stationary(16, 2, 'same', 1)
    matvec, _ = SV.layer_matvec(E.layers(16), 'layer', 16, 2, 'same')
    w = -pi.copy()
    w[lab] += 1.0
    dense = []
    for _ in range(TT):
        w = matvec(w)
        w -= w.sum() * pi
        dense.append(w[lab] / pi[lab])
    diff = np.array(dense) - pred
    # (a) the label-1 readout is NOT the Aut-invariant one: 48 % apart at T = 100
    assert abs(diff[99]) > 0.3 * abs(pred[99])
    # (b) the remainder decays at the k = 1 shell top
    rate = (abs(diff[549]) / abs(diff[499])) ** (1 / 50)
    assert rate == pytest.approx(0.9238785807, abs=1e-5)
    assert rate > 0.8886476 + 0.03


def test_n16_curve_vs_exact_dense(run16):
    out, _, _ = run16
    cur = out['curve']['curve']
    # (i) dense 2^n propagation through the shared applier, built here (always runs)
    L1, REL, DG = dense_curve(16, 150)
    for name, ref in (('L1', L1), ('rel', REL), ('diag', DG)):
        assert max_rel_diff(cur[name][:150], ref) <= 1e-12, name
    # (ii) the recorded dense reference, all 481 depths (gitignored: skipped if absent)
    if DENSE_JSON.exists():
        d = json.loads(DENSE_JSON.read_text())
        ref = d['curve']
        assert out['curve']['T_final'] == d['T_final'] == 481
        assert len(cur['T']) == len(ref['T'])
        for name in ('L1', 'rel', 'diag'):
            assert max_rel_diff(cur[name], ref[name]) <= 1e-12, name
        for eps in ('0.1', '0.01', '0.001'):
            assert out['curve']['T_reach']['L1'][eps] == pytest.approx(
                d['T_reach_L1'][eps], rel=1e-12)
            assert out['curve']['T_reach']['rel'][eps] == pytest.approx(
                d['T_reach_rel'][eps], rel=1e-12)


def test_n16_curve_vs_exact_rational(run16):
    """ Exact Fraction arithmetic on the lumped chain, T <= LA.GATE_RATIONAL_T
    (= 4): the float64 curve is right to a few ulp.  Independent of every dense
    route. """
    out, wd, _ = run16
    reps, stab, ng, M, Pi = LA.load_chain(16, 0, str(wd))
    rl1, rrel = LA.gate_rational_curve(reps, stab, ng, M, LA.GATE_RATIONAL_T)
    assert len(rl1) == LA.GATE_RATIONAL_T == 4
    cur = out['curve']['curve']
    for t in range(LA.GATE_RATIONAL_T):
        assert cur['L1'][t] == pytest.approx(rl1[t], rel=1e-13)
        assert cur['rel'][t] == pytest.approx(rrel[t], rel=1e-13)


def test_gates_block_is_written_by_the_module(run16):
    """ F-hc-14: the `gates` block is produced by LA.run_gates, with the ranges
    and function names of the tests above, and says what T counts. """
    out, _, jp = run16
    g = json.loads(Path(jp).read_text())['gates']
    assert g is not None and out['gates']['passed'] is True and g['passed'] is True
    assert g['status'].startswith('[V]') and 'generic dense 2^n route' in g['status']
    assert g['recorded_by'].startswith('written by lumped_aut.run_gates')
    assert g['date']
    assert g['depth_unit'] == LA.DEPTH_UNIT and 'T counts gates' in LA.DEPTH_UNIT
    assert 'edge_averaged' in LA.DEPTH_UNIT and '1 layer = 1 gate' in LA.DEPTH_UNIT
    d = g['n16_vs_shared_dense_route']
    assert d['depths'] == f'T=1..{LA.GATE_DENSE_DEPTHS}' == 'T=1..150'
    assert 'shared.solvers.layer_matvec' in d['reference']
    assert max(d['max_rel_diff'].values()) <= 1e-12 and d['passed']
    r = g['n16_vs_exact_rational']
    assert r['depths'] == f'T=1..{LA.GATE_RATIONAL_T}' == 'T=1..4' and r['passed']
    assert max(r['max_rel_diff'].values()) <= 1e-13
    if DENSE_JSON.exists():
        j = g['n16_vs_exact_dense_json']
        assert j['passed'] and j['depths'].startswith('T=1..481 (all')
        assert max(j['max_rel_diff'].values()) <= 1e-12
    else:
        assert 'not run' in g['n16_vs_exact_dense_json']['status']
    assert 'private' not in json.dumps(g)         # no ephemeral scratch path


def test_json_record_has_provenance(run16):
    _, _, jp = run16
    rec = json.loads(Path(jp).read_text())
    for key in ('route', 'exact', 'exact_label', 'group_order', 'enum', 'chain',
                'spec', 'curve', 'gates', 'depth_unit', 'generated_by', 'host'):
        assert key in rec, key
    assert rec['route'] == 'lumped_aut' and rec['exact'] is True
    assert rec['group_order'] == 384
    assert 'T counts gates' in rec['depth_unit']
    for st in ('enum', 'chain', 'spec'):
        for par in ('even', 'odd'):
            assert rec[st][par]['wall_s'] >= 0 and rec[st][par]['peak_rss_MB'] > 0


# -------------------------------------------------- small n, shared dense gate
@pytest.mark.parametrize('n', [4, 8])
def test_small_n_full_curve_vs_shared_dense(n, tmp_path):
    out = LA.run_all(n, workdir=str(tmp_path), json_path=None)
    cur = out['curve']['curve']
    L1, REL, DG = dense_curve(n, 4000)
    assert out['curve']['T_final'] == len(L1)
    for name, ref in (('L1', L1), ('rel', REL), ('diag', DG)):
        assert max_rel_diff(cur[name], ref) <= 1e-12, name


# ----------------------------------- independent shared canonicaliser (n <= 16)
@pytest.mark.parametrize('n', [8, 16])
def test_orbits_pi_and_chain_vs_shared_orbits(n, tmp_path):
    for p in (0, 1):
        LA.run_enum(n, p, str(tmp_path))
        LA.run_chain(n, p, str(tmp_path))
    gens = E.automorphism_generators(n)
    G = OB.close_group(gens, n)
    canon, reps_all, counts_all, orbit_of = OB.canonical_labels(n, gens)
    es = E.edges(n)
    pc = np.bitwise_count(np.arange(1 << n, dtype=np.uint64)) & 1
    for p in (0, 1):
        reps, stab, ng, M, Pi = LA.load_chain(n, p, str(tmp_path))
        # partition: same representatives and orbit sizes as the shared tool
        sel = np.flatnonzero((np.bitwise_count(reps_all.astype(np.uint64)) & 1) == p)
        assert np.array_equal(reps_all[sel].astype(np.int64), reps)
        assert np.array_equal(counts_all[sel], ng // stab)
        # Haar masses = shared stationary summed over each orbit
        pi_lab = K.stationary(n, 2, 'same', p)
        mass = np.bincount(orbit_of, weights=pi_lab, minlength=len(reps_all))[sel]
        assert np.allclose(Pi, mass, rtol=1e-12, atol=0.0)
        # lumped transfer = shared build_lumped_chain restricted to this parity
        ch = OB.build_lumped_chain(n, es, G, 2, 'same', 0)
        Msh = ch.M.toarray()[np.ix_(sel, sel)]
        assert np.abs(Msh - M.toarray()).max() < 1e-14
        # and the rows of this parity block leave no mass outside it
        assert np.abs(ch.M.toarray()[sel].sum(axis=1) - 1).max() < 1e-13
        assert np.abs(Msh.sum(axis=1) - 1).max() < 1e-13


@pytest.mark.parametrize('n', [8, 16])
def test_label_weight_row_equals_shared_stationary(n):
    wt = np.bitwise_count(np.arange(1 << n, dtype=np.uint64)).astype(float)
    for p in (0, 1):
        ref = K.stationary(n, 2, 'same', p)
        mine = LA.label_weight_row(n, wt, p)
        live = ref > 0
        assert np.allclose(mine[live], ref[live], rtol=1e-13, atol=0.0)


# ------------------------------------------------------- checks that have teeth
def test_detailed_balance_check_detects_corruption(tmp_path):
    n = 8
    LA.run_enum(n, 0, str(tmp_path))
    LA.run_chain(n, 0, str(tmp_path))
    reps, stab, ng, M, Pi = LA.load_chain(n, 0, str(tmp_path))
    out = np.zeros(len(reps))
    LA._db_residual(M.indptr, M.indices, M.data, Pi, out)
    assert out.max() < 1e-14
    bad = M.data.copy()
    bad[len(bad) // 2] *= 1.001                       # one entry off by 0.1 %
    LA._db_residual(M.indptr, M.indices, bad, Pi, out)
    assert out.max() > 1e-4
    wrong_pi = Pi * np.linspace(1.0, 1.01, len(Pi))   # a Haar row of the wrong shape
    LA._db_residual(M.indptr, M.indices, M.data, wrong_pi, out)
    assert out.max() > 1e-4


def test_group_certification_catches_a_subgroup(monkeypatch):
    """ The group is certified by `LA.group()`: its order (2^m m!) and edge
    preservation.  A subgroup of Aut(Q_m) of full order is the whole group, so
    this is sufficient.  Negative control: with only the translations Z_2^m the
    order assert fires. """
    real = OB.close_group
    monkeypatch.setattr(LA.OB, 'close_group', lambda gens, n: real(gens[:4], n))
    with pytest.raises(AssertionError):
        LA.group(16)


def test_burnside_cannot_certify_the_group(tmp_path, monkeypatch):
    """ Burnside agreement (inside the enum stage) checks the canonicaliser and
    the enumeration against the group they were GIVEN, not the group.  Negative
    control: hand the enum stage the translations Z_2^4 only.  Burnside still
    agrees (with that subgroup), and the orbit count is no longer 222, so it is
    the order assert in `group()` (test above) that protects the count. """
    G_tr = OB.close_group(E.automorphism_generators(16)[:4], 16)
    assert len(G_tr) == 16
    monkeypatch.setattr(LA, 'group', lambda n: G_tr)
    rec = LA.run_enum(16, 0, str(tmp_path))
    assert rec['n_orbits'] == rec['burnside'] != 222
    assert rec['group_order'] == 16 and rec['n_orbits'] > 222


# ---------------------------------------------------------- n = 32 record pin
@pytest.mark.skipif(not N32_JSON.exists(), reason='results/lumped_aut_n32.json not generated here')
def test_n32_record_matches_scratch_reference():
    rec = json.loads(N32_JSON.read_text())
    assert rec['route'] == 'lumped_aut' and rec['n'] == 32 and rec['group_order'] == 3840
    # the rounded copy above is the recorded reference
    R = LA.REF32_SCRATCH
    assert (R['orbits']['even'], R['orbits']['odd']) == REF32['orbits']
    assert R['top']['even'][0] == pytest.approx(REF32['lam1_even'], abs=1e-15)
    for eps, ref in REF32['T_L1'].items():
        assert R['T_reach']['L1'][eps] == pytest.approx(ref, abs=6e-5)
    assert R['T_reach']['rel']['0.001'] == pytest.approx(REF32['T_rel_1e3'], abs=6e-5)
    # the gates block is the module's, and says what the comparison certifies
    g = rec['gates']
    assert g['passed'] is True and g['status'].startswith('[V]')
    assert 'NOT the lumping' in g['status'] and 'hc_z32' in g['status']
    assert g['reference']['values'] == json.loads(json.dumps(R))   # inline, no scratch path
    assert 'private' not in json.dumps(g) and 'independent scratch implementation' in g['reference']['source']
    assert 'T counts gates' in g['depth_unit'] and 'T counts gates' in rec['depth_unit']
    cls = rec['spec']['even']['class_top_status'], rec['spec']['odd']['class_top_status']
    assert all('CONDITIONALLY' in c for c in cls)
    assert 'c_at_query' not in rec['spec']['odd'] and 'D1_PATTERN15' not in rec['spec']['odd']
    assert (rec['enum']['even']['n_orbits'], rec['enum']['odd']['n_orbits']) == REF32['orbits']
    assert rec['spec']['even']['lam1'] == pytest.approx(REF32['lam1_even'], abs=1e-12)
    reach = rec['curve']['even_b0']['T_reach']
    for eps, ref in REF32['T_L1'].items():
        assert reach['L1'][eps] == pytest.approx(ref, abs=6e-5)
    assert reach['rel']['0.001'] == pytest.approx(REF32['T_rel_1e3'], abs=6e-5)
    assert reach['diag']['0.001'] == reach['rel']['0.001']
