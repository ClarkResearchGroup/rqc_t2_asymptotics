"""
Tests for the F-hc-53 fixes in `families/graphs/hypercube/ladder_theory.py`.

  (a) `pair_modes` keeps an unpaired last mode (the n = 32 mixed record's 12th mode was dropped);
  (b) `shell_bound_table` is keyed by (m, k) with the max over parities (it was the max of one value,
      the last parity winning);
  (c) the `aut_curve --resume` checkpoint carries a chain fingerprint (n, parts, N, nnz, part-file
      sizes) and a resume on a different chain, or from a checkpoint without one, is refused.

(c) runs the real n = 16 Aut-lumped mixed chain (one part, ~90 KB) in a temp directory: it needs the
gitignored `results/ladder_aut/n16_mixed_part0of1.npz` and is skipped without it.  ~15 s (numba).
"""

import os
import shutil

import numpy as np
import pytest

from families.graphs.hypercube import ladder_theory as LT


def test_pair_modes_keeps_unpaired_last_mode():
    # the recorded n = 32 mixed tail: ..., 0.9408029 (even), 0.9407495 (odd), 5.3e-5 apart: two singles
    lam = [0.96691781, 0.96691774, 0.96143003, 0.96143000, 0.94080286, 0.94074952]
    assert LT.pair_modes(lam) == [(0, 1), (2, 3), (4,), (5,)]
    assert LT.pair_modes(lam[:5]) == [(0, 1), (2, 3), (4,)]
    assert LT.pair_modes(lam[:1]) == [(0,)]
    assert LT.pair_modes([]) == []
    # a pair at the very end is still a pair
    assert LT.pair_modes([0.9, 0.8, 0.7, 0.7 - 1e-9]) == [(0,), (1,), (2, 3)]
    for n in range(0, 9):
        l = list(np.linspace(0.95, 0.5, n))
        assert sorted(i for p in LT.pair_modes(l) for i in p) == list(range(n))


def test_shell_bound_table_max_over_parities():
    rows = [dict(m=5, k=1, parity=0, deg2_nn=1.2551433319307868),
            dict(m=5, k=1, parity=1, deg2_nn=1.255143318441326),
            dict(m=5, k=2, parity=0, deg2_nn=1.4306524863325902),
            dict(m=5, k=2, parity=1, deg2_nn=1.4306524784982815),
            dict(m=4, k=1, parity=0, deg2_nn=9.0)]
    R = LT.shell_bound_table(rows, 5)
    assert set(R) == {(5, 1), (5, 2)}                           # m = 4 rows are not mixed in
    assert R[(5, 1)] == 1.2551433319307868 and R[(5, 2)] == 1.4306524863325902
    # order of the rows does not matter (the old dict kept whichever parity came last)
    assert LT.shell_bound_table(rows[::-1], 5) == R


N16_PART = os.path.join(LT.RES, 'ladder_aut', 'n16_mixed_part0of1.npz')


@pytest.fixture()
def aut16(tmp_path, monkeypatch):
    if not os.path.exists(N16_PART):
        pytest.skip('results/ladder_aut/n16_mixed_part0of1.npz not on this machine (gitignored)')
    work = tmp_path / 'ladder_aut'
    work.mkdir()
    shutil.copy(N16_PART, work / os.path.basename(N16_PART))
    monkeypatch.setattr(LT, 'AUT_WORK', str(work))
    monkeypatch.setattr(LT, 'OUT', str(tmp_path / 'ladder_theory.json'))
    return work


def test_resume_checks_the_chain_fingerprint(aut16):
    ck = aut16 / 'n16_mixed_curve_ckpt.npz'
    LT.stage_aut_curve(16, 1, tmax=30, resume=False)
    z = np.load(ck)
    assert int(z['T']) == 30 and 'fp' in z.files
    # resume continues the curve and equals the uninterrupted run
    LT.stage_aut_curve(16, 1, tmax=40, resume=True)
    seg = np.load(ck)['L1']
    assert len(seg) == 40
    os.remove(ck)
    LT.stage_aut_curve(16, 1, tmax=40, resume=False)
    assert np.array_equal(np.load(ck)['L1'], seg)
    # a part rebuilt between segments (different file size) is refused
    part = aut16 / os.path.basename(N16_PART)
    zz = dict(np.load(part))
    zz['padding'] = np.zeros(7)
    np.savez(part, **zz)
    with pytest.raises(ValueError, match='different chain'):
        LT.stage_aut_curve(16, 1, tmax=50, resume=True)


def test_resume_refuses_a_checkpoint_without_fingerprint(aut16):
    ck = aut16 / 'n16_mixed_curve_ckpt.npz'
    LT.stage_aut_curve(16, 1, tmax=10, resume=False)
    z = dict(np.load(ck))
    del z['fp']
    np.savez(ck, **z)
    with pytest.raises(ValueError, match='no chain fingerprint'):
        LT.stage_aut_curve(16, 1, tmax=20, resume=True)
