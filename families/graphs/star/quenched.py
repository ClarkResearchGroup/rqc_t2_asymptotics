#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
The "quenched star": fix a seed, draw ONE spoke sequence s_1, s_2, ... i.i.d.
uniform on the leaves 1..n-1, and take the depth-t ensemble G_{s_t} ... G_{s_1}
(Haar gate on spoke (0, s_t) applied last).  The only randomness is the Haar
gates; the observer knows the sequence.  A fixed-word ensemble, like the spiral
staircase, but the word is a typical random one.

A1 (transposition).  The transposed ensemble at depth t is the REVERSED prefix
(s_t, ..., s_1).  Its label kernel is the adjoint of the forward one,
    R_t[b, a] = M_t[a, b] mu(a) / mu(b),     mu(b) = Tr Pi_b (product over sites),
because every gate kernel is self-adjoint in mu (checked against explicit
reversed words and against the definitions oracle, `a1`).  The strong notions
are therefore taken as the max over the FOUR kernels {forward, reversed} x
{same, mixed}.  LABEL: that this four-kernel max equals the supremum over the 16
orientation words is the project's A1/A4 reduction; the repo has no route that
evaluates the 16-word supremum itself, so the oracle check certifies the
kernels entering the rule, not the rule.  Weak notions use the forward 'same'
kernel only.

Routes (everything exact except the A1 handling above):
  'fixed-word dense'        n <= 12: forward kernels by applying the gate word to
        the identity state (shared.kernels.apply_layer), reversed kernels by the
        exact adjoint, all nine notions via shared.notions.notions_at_depth.
  'fixed-word single rows'  n >= 13: one 2^n row vector per start label, gates
        applied in sequence (row_exact machinery, deviation form, no helix map).
        Forward prefix only; the reversed prefix is NOT included (see report).
        rows: 'same' label 0 (weak notions); 'mixed' hub=1 with exactly one
        leaf = 0 (n-1 rows) and hub=0 with all leaves 1 (hub-only row).

Labels: site k is bit n-1-k, hub = site 0 = MSB.  'mixed': bit 1 = identity
Pauli.  q = 2.  Seeds 0,1,2; word of seed s at size n is
np.random.default_rng([20261213, s, n]).integers(1, n, size=Tcap).

CLI (big runs go to the group computer; see run_quenched.sh there):
    quenched.py a1                      n = 4, 5 transposition gate (local)
    quenched.py dense N SEED            fixed-word dense, one (n, seed)
    quenched.py row N SEED LABEL        one single row, forward prefix
    quenched.py merge                   results/quenched.json
"""
import json
import os
import sys
import time

for _v in ('OMP_NUM_THREADS', 'OPENBLAS_NUM_THREADS', 'MKL_NUM_THREADS'):
    os.environ.setdefault(_v, '1')
os.environ.setdefault('RQC_USE_NUMBA', '1')

import numpy as np                                                  # noqa: E402

_ROOT = os.path.dirname(os.path.dirname(os.path.dirname(os.path.dirname(
    os.path.abspath(__file__)))))
for _p in (_ROOT, os.path.join(_ROOT, 'tests')):
    if _p not in sys.path:
        sys.path.insert(0, _p)

from shared import kernels as K                                     # noqa: E402
from shared import notions as N                                     # noqa: E402
from families.spiral_staircase import notions_all as NA             # noqa: E402
from families.spiral_staircase import row_exact as RX               # noqa: E402

FAMILY = 'graphs/star'
ENS = os.environ.get('QENS', 'star')
RFORCE = int(os.environ['QRFORCE']) if os.environ.get('QRFORCE') else None
ENSEMBLE = 'quenched_star' if ENS == 'star' else f'quenched_{ENS}'
Q = 2
GENERATED_BY = 'families/graphs/star/quenched.py'
CODE_VERSION = 1
HERE = os.path.dirname(os.path.abspath(__file__))
TYPPARTS = os.environ.get('QTYPPARTS') or os.path.join(
    HERE, '..', '..', 'spiral_staircase', 'results', 'quenched_typ_parts')
STARRES = os.path.join(HERE, 'results')
RESDIR = (STARRES if ENS == 'star' else os.path.join(
    HERE, '..', '..', 'spiral_staircase', 'results'))
PARTS = os.environ.get('QPARTS') or os.path.join(
    RESDIR, 'quenched_parts' if ENS == 'star' else f'quenched_{ENS}_parts')
EPS = NA.EPS
DEPTH_KEYS = NA.DEPTH_KEYS
STRONG = ('additive_strong', 'relative_strong', 'measurable_strong')
ROUTE_DENSE = 'fixed-word dense'
ROUTE_ROWS = 'fixed-word single rows'
SEEDS = (0, 1, 2)
A1_STATUS = ('[V] reversed-prefix kernel = mu-adjoint of the forward kernel, '
             'and both agree with the definitions oracle, n=4,5 (a1). The '
             'strong notions are max over {fwd,rev} x {same,mixed}; that this '
             'equals the 16-orientation-word supremum is the project A1/A4 '
             'reduction, not independently evaluated (no such route exists).')


# ============================================================ word and kernels
MODEL_ID = {'sweep': 1, 'rotate': 2}
_RBLK = 1024


def word(n, seed, length, ens='star', rforce=None):
    """ spoke sequence s_1..s_length (entry i is s_{i+1}), leaves 1..n-1.
    'star'  : i.i.d. uniform, rng([20261213, seed, n])  (the original quenched star)
    'sweep' : each period (n-1 gates) an independent uniform permutation of 1..n-1
    'rotate': each period the cyclic order r, r+1, .., n-1, 1, .., r-1, r uniform and
              independent per period (r drawn in blocks of 1024, so any length is a
              prefix of any longer one); `rforce` fixes r (r=1 gives the spiral)
    'spiral': 1, 2, .., n-1 repeated.
    sweep/rotate use rng([20261214, seed, n, model_id]). """
    if ens == 'star':
        return np.random.default_rng([20261213, seed, n]).integers(1, n, size=length)
    m = n - 1
    nper = -(-length // m)
    if ens == 'spiral':
        return np.tile(np.arange(1, n), nper)[:length]
    rng = np.random.default_rng([20261214, seed, n, MODEL_ID[ens]])
    if ens == 'sweep':
        return np.concatenate([rng.permutation(m) + 1 for _ in range(nper)])[:length]
    if ens == 'rotate':
        r = period_r(n, seed, nper, rforce)
        k = np.arange(m)
        return (((r[:, None] - 1 + k[None, :]) % m) + 1).ravel()[:length]
    raise ValueError(ens)


def period_r(n, seed, nper, rforce=None):
    """ the per-period rotation offsets r of the 'rotate' word. """
    if rforce is not None:
        return np.full(nper, int(rforce), np.int64)
    rng = np.random.default_rng([20261214, seed, n, MODEL_ID['rotate']])
    out = [rng.integers(1, n, size=_RBLK) for _ in range(-(-nper // _RBLK))]
    return np.concatenate(out)[:nper]


def mu_table(n, sector, q=Q):
    """ mu(b) = Tr Pi_b, the weight in which every gate kernel is self-adjoint. """
    if sector == 'same':
        w0, w1 = q*(q + 1)//2, q*(q - 1)//2
    else:
        w0, w1 = q*q - 1, 1
    c = np.array([bin(b).count('1') for b in range(1 << n)])
    return float(w0)**(n - c)*float(w1)**c


def adjoint(M, mu):
    """ kernel of the reversed word: R[b,a] = M[a,b] mu(a)/mu(b). """
    return (M.T*mu[None, :])/mu[:, None]


def fwd_kernels(n, w):
    """ forward-prefix kernels {sector: matrix} of the gate word `w` (spokes). """
    return {s: NA._word_kernel(n, [int(x) - 1 for x in w], s)
            for s in K.SECTORS}


def both_orientations(F, R, n, H, check):
    """ notions of the forward kernels F and reversed kernels R.  Returns
    (oF, oR, vals): vals has the seven depth notions with the strong ones the
    max over the four kernels, plus the forward-only and reversed-only strong
    values and the winner among the four. """
    oF = N.notions_at_depth(F, n, Q, haar=H, check=check,
                            sector_collapse_licensed=True)
    oR = N.notions_at_depth(R, n, Q, haar=H, check=check,
                            sector_collapse_licensed=True)
    v = {k: float(oF[k]) for k in DEPTH_KEYS}
    for k in STRONG:
        v[k + '_fwd'] = float(oF[k])
        v[k + '_rev'] = float(oR[k])
        v[k] = max(v[k + '_fwd'], v[k + '_rev'])
    cand = {('fwd', 'same'): (oF['tvd_same'], oF['relative_same']),
            ('fwd', 'mixed'): (oF['tvd_mixed'], oF['relative_mixed']),
            ('rev', 'same'): (oR['tvd_same'], oR['relative_same']),
            ('rev', 'mixed'): (oR['tvd_mixed'], oR['relative_mixed'])}
    for j, name in ((0, 'additive'), (1, 'relative')):
        best = max(c[j] for c in cand.values())
        wins = [o + '/' + s for (o, s), c in cand.items()
                if abs(c[j] - best) <= 1e-9*max(best, 1e-300)]
        v['winner_' + name] = wins
    return oF, oR, v


# ================================================================== A1 gate
def a1(ns=(4, 5), nwords=3, T=15, rev_oracle_depths=None):
    """ Compare, for random words, depths 1..T:
      (i)  explicit reversed-prefix dense kernel vs the mu-adjoint of forward;
      (ii) forward and reversed kernels vs the definitions oracle;
      (iii) the max rule from dense kernels vs from oracle kernels (all notions);
      (iv) forward-only two-sector strong values vs the max rule.
    Also records what notions_at_depth does with sector_collapse_licensed=False.
    """
    import test_independent_kernel as O
    rec = {'rows': []}
    n0 = ns[0]
    Fk = {s: NA._word_kernel(n0, [0, 1], s) for s in K.SECTORS}
    Hk = {s: K.haar_kernel(n0, Q, s) for s in K.SECTORS}
    out = N.notions_at_depth(Fk, n0, Q, haar=Hk, sector_collapse_licensed=False)
    rec['licensed_false'] = {
        'has_strong_keys': [k for k in STRONG if k in out],
        'withheld_text': out.get('strong_notions_withheld')}
    for n in ns:
        H = {s: K.haar_kernel(n, Q, s) for s in K.SECTORS}
        mu = {s: mu_table(n, s) for s in K.SECTORS}
        P = {s: [O.projector(n, Q, s, a) for a in range(1 << n)]
             for s in K.SECTORS}
        for seed in range(nwords):
            w = word(n, 100 + seed, T)
            Y = {s: [P[s][b] for b in range(1 << n)] for s in K.SECTORS}
            t0 = time.time()
            for t in range(1, T + 1):
                pre = w[:t]
                F = fwd_kernels(n, pre)
                R = fwd_kernels(n, pre[::-1])
                ad = max(float(abs(adjoint(F[s], mu[s]) - R[s]).max())
                         for s in K.SECTORS)
                rs = max(float(abs(R[s].sum(axis=1) - 1).max())
                         for s in K.SECTORS)
                Of = {s: NA._oracle_rows(
                    O, n, None, Y[s], P, s, [int(pre[-1]) - 1])
                    for s in K.SECTORS}
                if rev_oracle_depths is None or t in rev_oracle_depths(n):
                    Or = {}
                    for s in K.SECTORS:
                        Yr = [P[s][b] for b in range(1 << n)]
                        Or[s] = NA._oracle_rows(
                            O, n, None, Yr, P, s,
                            [int(x) - 1 for x in pre[::-1]])
                else:
                    Or = None
                _, _, vd = both_orientations(F, R, n, H, True)
                _, _, vo = both_orientations(
                    Of, Or if Or is not None else R, n, H, True)
                diff = {k: abs(vd[k] - vo[k]) for k in
                        DEPTH_KEYS + tuple(k + '_fwd' for k in STRONG)
                        + tuple(k + '_rev' for k in STRONG)}
                r = dict(
                    n=n, word_seed=100 + seed, t=t, word=[int(x) for x in pre],
                    adjoint_vs_explicit_rev=ad, rev_row_sum_dev=rs,
                    oracle_fwd_kernel=max(float(abs(Of[s] - F[s]).max())
                                          for s in K.SECTORS),
                    oracle_rev_kernel=(max(float(abs(Or[s] - R[s]).max())
                                           for s in K.SECTORS)
                                       if Or is not None else None),
                    rev_oracle_run=Or is not None,
                    max_rule_dense_vs_oracle=max(diff.values()),
                    fwdonly_vs_maxrule={k: vd[k + '_fwd'] - vd[k]
                                        for k in STRONG},
                    rel_gap_fwdonly={k: 1 - vd[k + '_fwd']/vd[k]
                                     for k in STRONG},
                    winner_additive=vd['winner_additive'],
                    winner_relative=vd['winner_relative'],
                    seconds=round(time.time() - t0, 1))
                rec['rows'].append(r)
                print({k: (round(v, 3) if isinstance(v, float) else v)
                       for k, v in r.items() if k != 'word'}, flush=True)
    rows = rec['rows']
    rec['summary'] = dict(
        worst_adjoint_vs_explicit_rev=max(r['adjoint_vs_explicit_rev']
                                          for r in rows),
        worst_oracle_fwd_kernel=max(r['oracle_fwd_kernel'] for r in rows),
        worst_oracle_rev_kernel=max(r['oracle_rev_kernel'] for r in rows
                                    if r['oracle_rev_kernel'] is not None),
        worst_max_rule_dense_vs_oracle=max(r['max_rule_dense_vs_oracle']
                                           for r in rows),
        max_rule_matches_oracle_1e10=all(r['max_rule_dense_vs_oracle'] < 1e-10
                                         for r in rows),
        n_rows=len(rows),
        n_rows_fwdonly_below_maxrule_1e10={
            k: sum(1 for r in rows if r['fwdonly_vs_maxrule'][k] < -1e-10)
            for k in STRONG},
        worst_rel_gap_fwdonly={k: max(r['rel_gap_fwdonly'][k] for r in rows)
                               for k in STRONG},
        status=A1_STATUS)
    os.makedirs(PARTS, exist_ok=True)
    with open(os.path.join(PARTS, 'a1.json'), 'w') as f:
        json.dump(NA.jsonable(rec), f)
    print('A1 SUMMARY', json.dumps(NA.jsonable(rec['summary']), indent=1))
    return rec


# ================================================================= dense curves
def _processing_order(w, t, orient):
    """ spokes in the order the kernel's row is pushed through them. """
    pre = [int(x) for x in w[:t]]
    return pre if orient == 'fwd' else pre[::-1]


def leaf_stats(n, order):
    """ per leaf: number of hits and position of the last hit (-1 = never). """
    hits = [0]*n
    last = [-1]*n
    for i, s in enumerate(order):
        hits[s] += 1
        last[s] = i
    return hits, last


def row_leaf_info(n, label, order):
    """ if `label` is a mixed row with hub=1 and exactly one non-identity
    (0) leaf j, how that leaf ranks by recency and by hit count (rank 0 =
    least recently hit / fewest hits; ties share the minimum rank). """
    bits = [(label >> (n - 1 - k)) & 1 for k in range(n)]
    zeros = [k for k in range(1, n) if bits[k] == 0]
    d = {'hub_bit': bits[0], 'n_zero_leaves': len(zeros)}
    if bits[0] == 1 and len(zeros) == 1:
        j = zeros[0]
        hits, last = leaf_stats(n, order)
        L = range(1, n)
        d.update(leaf=j, hits=hits[j], last_hit=last[j],
                 rank_by_recency=sum(1 for k in L if last[k] < last[j]),
                 rank_by_count=sum(1 for k in L if hits[k] < hits[j]),
                 is_least_recent=last[j] == min(last[k] for k in L),
                 is_least_often=hits[j] == min(hits[k] for k in L))
    elif bits[0] == 0 and not zeros:
        d['class'] = 'hub-only non-identity row'
    return d


def dense(n, seed, budget=560.0, Tcap=None):
    t_start = time.time()
    Tcap = Tcap or int(6*n*n + 100)
    w = word(n, seed, Tcap, ENS, RFORCE)
    H = {s: K.haar_kernel(n, Q, s) for s in K.SECTORS}
    mu = {s: mu_table(n, s) for s in K.SECTORS}
    S = {s: NA.ident(n) for s in K.SECTORS}
    curve, keep = {}, {}
    why = 'Tcap'
    t_first, cost0 = 1, 0.0
    ck = os.path.join(os.environ.get('QCKPT', PARTS),
                      f'ckpt_dense_n{n}_s{seed}.pkl')
    if os.path.exists(ck):
        import pickle
        S, curve, keep, t_first, cost0 = pickle.load(open(ck, 'rb'))
    for t in range(t_first, Tcap + 1):
        if time.time() - t_start > budget:
            if os.environ.get('QCKPT'):
                import pickle
                pickle.dump((S, curve, keep, t, cost0 + time.time() - t_start),
                            open(ck, 'wb'))
                print(f'dense n={n} seed={seed} checkpoint at t={t}', flush=True)
                sys.exit(3)
            why = 'budget'
            break
        for s in K.SECTORS:
            S[s] = K.apply_layer(S[s], [[(0, int(w[t - 1]))]], Q, s)
        F = {s: np.ascontiguousarray(NA.as_kernel(S[s])) for s in K.SECTORS}
        R = {s: adjoint(F[s], mu[s]) for s in K.SECTORS}
        oF, oR, v = both_orientations(F, R, n, H, check=(t == 1 or t % 40 == 0))
        curve[t] = v
        keep[t] = (NA._keep(oF), NA._keep(oR))
        if max(abs(v[k]) for k in DEPTH_KEYS) < 5e-4:
            why = 'ok'
            break
    cost = round(cost0 + time.time() - t_start, 2)
    if os.path.exists(ck):
        os.remove(ck)
    rec = dict(n=n, q=Q, seed=seed, family=FAMILY, ensemble=ENSEMBLE,
               route=ROUTE_DENSE, stop=why, Tmax_evaluated=max(curve),
               Tcap=Tcap, A1_status=A1_STATUS, cost_seconds=cost,
               generated_by=GENERATED_BY, code_version=CODE_VERSION,
               status='[V] exact dense 2^n kernels, fixed word; strong notions '
                      'via the A1 max rule (labelled)',
               word_head=[int(x) for x in w[:60]])
    keys = DEPTH_KEYS + tuple(k + '_fwd' for k in STRONG) + tuple(
        k + '_rev' for k in STRONG)
    for k in keys:
        for e in EPS:
            T, a, b = NA.depth_to_reach(curve, k, e)
            rec[f'{k}@{e:g}'] = T
    # diagnostics at the integer crossing depth of each notion
    diag = {}
    for k in DEPTH_KEYS:
        for e in EPS:
            T, a, b = NA.depth_to_reach(curve, k, e)
            if T is None:
                continue
            tc = min(t for t in curve if curve[t][k] <= e and t >= a)
            oF, oR = keep[tc]
            d = {'integer_crossing_depth': tc}
            if k.startswith(('additive', 'measurable')):
                src = [('fwd', 'same', oF)] if k.endswith('weak') else [
                    (o, s, oo) for o, oo in (('fwd', oF), ('rev', oR))
                    for s in K.SECTORS]
                c = [(oo[f'tvd_{s}'], o, s, oo) for o, s, oo in src]
                top = max(x[0] for x in c)
                d['winners'] = []
                for val, o, s, oo in c:
                    if abs(val - top) <= 1e-9*top:
                        lab = oo[f'arg_additive_{s}']
                        d['winners'].append(dict(
                            orientation=o, sector=s, label=NA.bits(n, lab),
                            ties=oo[f'ties_additive_{s}'],
                            leaf_info=(row_leaf_info(
                                n, lab, _processing_order(w, tc, o))
                                if s == 'mixed' else None)))
                d['value_by_kernel'] = {f'{o}/{s}': oo[f'tvd_{s}']
                                        for o, s, oo in src}
            elif k.startswith('relative'):
                src = [('fwd', 'same', oF)] if k.endswith('weak') else [
                    (o, s, oo) for o, oo in (('fwd', oF), ('rev', oR))
                    for s in K.SECTORS]
                c = [(oo[f'relative_{s}'], o, s, oo) for o, s, oo in src]
                top = max(x[0] for x in c)
                d['winners'] = []
                for val, o, s, oo in c:
                    if abs(val - top) <= 1e-9*top:
                        lab = oo[f'arg_relative_{s}']
                        col = oo[f'arg_relative_col_{s}']
                        d['winners'].append(dict(
                            orientation=o, sector=s, row=NA.bits(n, lab),
                            col=NA.bits(n, col),
                            ties_row=oo[f'ties_relative_{s}'],
                            ties_col=oo[f'ties_relative_col_{s}'],
                            leaf_info=(row_leaf_info(
                                n, lab, _processing_order(w, tc, o))
                                if s == 'mixed' else None)))
                d['value_by_kernel'] = {f'{o}/{s}': oo[f'relative_{s}']
                                        for o, s, oo in src}
            else:
                d['note'] = 'single entry K^T(0,0)/H(0,0)-1, forward same'
            diag[f'{k}@{e:g}'] = d
    rec['diag'] = diag
    rec['curve'] = {str(t): {k: v for k, v in c.items()
                             if not k.startswith('winner_')}
                    for t, c in curve.items()}
    os.makedirs(PARTS, exist_ok=True)
    with open(os.path.join(PARTS, f'dense_n{n}_s{seed}.json'), 'w') as f:
        json.dump(NA.jsonable(rec), f)
    print(f"dense n={n} seed={seed} stop={why} cost={cost}s "
          f"addS@.01={rec['additive_strong@0.01']} "
          f"(fwd-only {rec['additive_strong_fwd@0.01']}) "
          f"relS@.01={rec['relative_strong@0.01']} "
          f"(fwd-only {rec['relative_strong_fwd@0.01']})", flush=True)
    return rec


# ================================================================ single rows
def row_label_of(n, spec):
    """ 'z' = same-sector label 0; 'hub' = mixed hub-only non-identity;
    integer j = mixed, hub 1, leaf j non-identity. """
    full = (1 << n) - 1
    if spec == 'z':
        return 'same', 0
    if spec == 'hub':
        return 'mixed', full - (1 << (n - 1))
    j = int(spec)
    return 'mixed', full - (1 << (n - 1 - j))


def row(n, seed, spec, stop=1e-3, Tcap=None, budget=540.0):
    """ one exact row through the forward prefix, until L1 and the max-ratio
    are both below `stop`.  Deviation form (row_exact).  If a segment exceeds
    `budget` seconds the state is checkpointed (QCKPT dir) and the process
    exits with code 3; rerunning the same arguments resumes. """
    t_start = time.time()
    sector, b = row_label_of(n, spec)
    Tcap = Tcap or int(6*n*n + 100)
    w = word(n, seed, Tcap, ENS, RFORCE)
    par = bin(b).count('1') & 1 if sector == 'same' else 0
    tab, mp = RX.pi_table(n, sector, Q, par)
    kk = np.ascontiguousarray(K.edge_kernel(Q, sector))
    ck = os.path.join(os.environ.get('QCKPT', PARTS),
                      f'ckpt_n{n}_s{seed}_{spec}.npz')
    T, L1, REL, DG = [], [], [], []
    cost0 = 0.0
    if os.path.exists(ck):
        z = np.load(ck)
        x = z['x']
        T = [int(i) for i in z['T']]
        L1 = list(map(float, z['L1']))
        REL = list(map(float, z['REL']))
        DG = list(map(float, z['DG']))
        cost0 = float(z['cost'])
    else:
        x = np.empty(1 << n)
        RX._init(x, tab, mp)
        x[b] += 1.0
    why = 'Tcap'
    t = len(T)
    while t < Tcap:
        t += 1
        s = RX._gate(x, n - 1, n - 1 - int(w[t - 1]), kk)
        l1, rel, dg = RX._reproject(x, tab, mp, s, b)
        T.append(t)
        L1.append(float(l1))
        REL.append(float(rel))
        DG.append(float(dg))
        if l1 < stop and rel < stop:
            why = 'ok'
            break
        if time.time() - t_start > budget:
            np.savez(ck, x=x, T=T, L1=L1, REL=REL, DG=DG,
                     cost=cost0 + time.time() - t_start)
            print(f'row n={n} seed={seed} {spec} checkpoint at t={t}',
                  flush=True)
            sys.exit(3)
    cost = round(cost0 + time.time() - t_start, 2)
    rec = dict(n=n, q=Q, seed=seed, spec=str(spec), sector=sector, label=b,
               label_bits=NA.bits(n, b), route=ROUTE_ROWS, stop=why,
               stop_threshold=stop, T=T, L1=L1, REL=REL, DIAG=DG,
               cost_seconds=cost, family=FAMILY, ensemble=ENSEMBLE,
               generated_by=GENERATED_BY, code_version=CODE_VERSION,
               status='[V] exact single row, fixed word, forward prefix only')
    os.makedirs(PARTS, exist_ok=True)
    with open(os.path.join(PARTS, f'row_n{n}_s{seed}_{spec}.json'), 'w') as f:
        json.dump(rec, f)
    if os.path.exists(ck):
        os.remove(ck)
    print(f'row n={n} seed={seed} {spec} {why} T={T[-1]} cost={cost}s',
          flush=True)
    return rec


def merge_rows(n, seed):
    """ combine the row parts of one (n, seed) into curves and crossing data. """
    specs = ['z', 'hub'] + [str(j) for j in range(1, n)]
    parts = {}
    for sp in specs:
        p = os.path.join(PARTS, f'row_n{n}_s{seed}_{sp}.json')
        if not os.path.exists(p):
            return None
        parts[sp] = json.load(open(p))
    if any(r['stop'] != 'ok' for r in parts.values()):
        return None
    Tm = max(r['T'][-1] for r in parts.values())
    ts = list(range(1, Tm + 1))

    def val(sp, key, t):
        r = parts[sp]
        return r[key][t - 1] if t <= r['T'][-1] else 0.0

    mixed = [s for s in specs if s != 'z']
    curve = {}
    for t in ts:
        c = {'additive_weak': val('z', 'L1', t),
             'relative_weak': val('z', 'REL', t),
             'anticoncentration': val('z', 'DIAG', t),
             'additive_strong': max(val(s, 'L1', t) for s in mixed),
             'relative_strong': max(val(s, 'REL', t) for s in mixed)}
        c['measurable_weak'] = c['additive_weak']
        c['measurable_strong'] = c['additive_strong']
        curve[t] = c
    rec = dict(n=n, seed=seed, route=ROUTE_ROWS, Tmax=Tm,
               cost_seconds=round(sum(r['cost_seconds']
                                      for r in parts.values()), 1))
    w = word(n, seed, max(Tm + 1, 1), ENS, RFORCE)
    for k in DEPTH_KEYS:
        for e in EPS:
            T, a, b = NA.depth_to_reach(curve, k, e)
            rec[f'{k}@{e:g}'] = T
    diag = {}
    for k, key in (('additive_strong', 'L1'), ('relative_strong', 'REL')):
        for e in EPS:
            T, a, b = NA.depth_to_reach(curve, k, e)
            if T is None:
                continue
            tc = min(t for t in curve if curve[t][k] <= e and t >= a)
            tq = max(1, tc - 1)         # last depth above eps
            vals = {s: val(s, key, tq) for s in mixed}
            top = max(vals.values())
            win = [s for s in mixed if abs(vals[s] - top) <= 1e-9*top]
            d = {'integer_crossing_depth': tc, 'read_depth': tq,
                 'winners': win, 'winner_value': top,
                 'ties': len(win)}
            order = _processing_order(w, tq, 'fwd')
            d['leaf_info'] = [row_leaf_info(n, parts[s]['label'], order)
                              for s in win]
            ranked = sorted(mixed, key=lambda s: -vals[s])[:3]
            d['top3'] = [(s, vals[s]) for s in ranked]
            diag[f'{k}@{e:g}'] = d
    rec['diag'] = diag
    rec['curve_every'] = {str(t): curve[t] for t in ts}
    return rec


# ================================================================ cover proxy
def cover_run(n, seed, M=2000):
    """ worst-start cover-time quantiles (quenched_cover.py), one part file. """
    import quenched_cover as QC
    t0 = time.time()
    b = QC.worst_start_quantiles(n, seed, M)
    rec = dict(n=n, seed=seed, M=M, q=Q, T_P0p1=b[0.1], T_P0p01=b[0.01],
               route='cover-time proxy (Monte Carlo over the support chain)',
               status='[P] proxy, not exact; M samples per start',
               cost_seconds=round(time.time() - t0, 1),
               generated_by='families/graphs/star/quenched_cover.py',
               code_version=1)
    os.makedirs(PARTS, exist_ok=True)
    with open(os.path.join(PARTS, f'cover_n{n}_s{seed}.json'), 'w') as f:
        json.dump(rec, f)
    print(rec, flush=True)


def coverchunk_run(n, seed, jlo, jhi, M=2000):
    import quenched_cover as QC
    t0 = time.time()
    L, out = QC.start_chunk(n, seed, M, jlo, jhi, ENS)
    rec = dict(n=n, seed=seed, M=M, ens=ENS, L=L, jlo=jlo, jhi=jhi, starts=out,
               cost_seconds=round(time.time() - t0, 1))
    os.makedirs(PARTS, exist_ok=True)
    with open(os.path.join(PARTS, f'coverchunk_n{n}_s{seed}_{jlo}_{jhi}.json'), 'w') as f:
        json.dump(rec, f)
    print(f'coverchunk n={n} s={seed} j={jlo}..{jhi} never={sum(x["never"] for x in out)} '
          f'cost={rec["cost_seconds"]}s', flush=True)


def typ_run(n, seed, mlo, mhi):
    import quenched_cover as QC
    t0 = time.time()
    cap, out = QC.typ_chunk(ENS, n, seed, mlo, mhi)
    rec = dict(n=n, seed=seed, ens=ENS, mlo=mlo, mhi=mhi, cap=int(cap),
               cover_times=[int(x) for x in out], never=int((out < 0).sum()),
               cost_seconds=round(time.time() - t0, 1), start=1,
               status='[P] proxy, Monte Carlo over the support chain')
    os.makedirs(TYPPARTS, exist_ok=True)
    with open(os.path.join(TYPPARTS, f'typ_{ENS}_n{n}_s{seed}_{mlo}_{mhi}.json'), 'w') as f:
        json.dump(rec, f)
    print(f'typ {ENS} n={n} s={seed} m={mlo}..{mhi} never={rec["never"]} '
          f'cost={rec["cost_seconds"]}s', flush=True)


# ================================================================= comparison
CMP_KEYS = ('additive_strong', 'relative_strong', 'additive_weak',
            'anticoncentration')


def _other_families():
    sd = os.path.join(HERE, '..', '..', 'spiral_staircase', 'results')
    out = {'star': {}, 'spiral': {}, 'permuted': {}}
    for r in json.load(open(os.path.join(STARRES, 'notions_all_curves.json'))):
        out['star'][r['n']] = {k: r[f'{k}@0.01'] for k in CMP_KEYS}
    for r in json.load(open(os.path.join(sd, 'notions_all_curves.json'))):
        out['spiral'][r['n']] = {k: r[f'{k}@0.01'] for k in CMP_KEYS}
    for r in json.load(open(os.path.join(sd, 'row_exact.json')))['records']:
        out['spiral'].setdefault(r['n'], {}).setdefault(
            r['notion'], r['T@0.01'])
    pa = json.load(open(os.path.join(sd, 'permuted_avg.json')))
    for r in pa['dense'] + pa['rows']:
        out['permuted'].setdefault(r['n'], {k: r[f'{k}@0.01']
                                            for k in CMP_KEYS})
    return out


def compare(res):
    """ T(1e-2) and T/n: quenched (median, min, max over seeds) against the
    random star, spiral and permuted spiral.  Quenched source per n: 'dense'
    (n <= 11: exact, strong additive with the A1 max rule) else 'rows'
    (strong additive forward prefix only, weak additive = row 0 only). """
    oth = _other_families()
    q = {}
    for r in res['dense']:
        if r['stop'] == 'ok':
            q.setdefault(r['n'], {}).setdefault('dense', []).append(r)
    for r in res['rows']:
        q.setdefault(r['n'], {}).setdefault('rows', []).append(r)
    out = {}
    for n in sorted(q):
        e = {}
        for src, rs in q[n].items():
            for k in CMP_KEYS:
                v = [r[f'{k}@0.01'] for r in rs]
                if None in v or len(v) < 1:
                    continue
                e[f'{k}[{src}]'] = dict(median=float(np.median(v)),
                                        min=min(v), max=max(v),
                                        per_n=float(np.median(v))/n)
        for fam in oth:
            if n in oth[fam]:
                e[fam] = {k: oth[fam][n].get(k) for k in CMP_KEYS}
        out[str(n)] = e
    return out


def _q(v):
    v = np.asarray(v, float)
    return dict(n=int(len(v)), median=float(np.median(v)),
                q25=float(np.percentile(v, 25)), q75=float(np.percentile(v, 75)),
                min=float(v.min()), max=float(v.max()))


def cover_calibration(res):
    """ exact (rows, forward) strong-additive T over the proxy, per (n, seed):
    T@1e-2 vs proxy P=0.01 and T@1e-1 vs proxy P=0.1. """
    ex = {(r['n'], r['seed']): r for r in res['rows']}
    out = []
    for c in res['cover_proxy']:
        r = ex.get((c['n'], c['seed']))
        if r is None:
            continue
        out.append(dict(n=c['n'], seed=c['seed'],
                        ratio_1e2=r['additive_strong@0.01']/c['T_P0p01'],
                        ratio_1e1=r['additive_strong@0.1']/c['T_P0p1']))
    return out


def fwd_shift(res):
    """ how much dropping the reversed prefix underestimates additive_strong
    T (dense, n <= 11): fraction of (n,seed) affected (> 1e-6 gates), and the
    absolute / relative shift (max rule minus forward-only). """
    out = {}
    for e in ('0.01', '0.001'):
        rows = [r for r in res['dense'] if r['stop'] == 'ok']
        by = {}
        for r in rows:
            a, b = r[f'additive_strong@{e}'], r[f'additive_strong_fwd@{e}']
            by.setdefault(r['n'], []).append((a - b, (a - b)/a))
        d = {}
        for n, v in sorted(by.items()):
            ab = np.array([x[0] for x in v])
            rl = np.array([x[1] for x in v])
            d[str(n)] = dict(
                n_seeds=len(v), frac_affected=float(np.mean(ab > 1e-6)),
                median_abs=float(np.median(ab)), max_abs=float(ab.max()),
                median_rel=float(np.median(rl)), max_rel=float(rl.max()),
                median_abs_among_affected=(float(np.median(ab[ab > 1e-6]))
                                           if (ab > 1e-6).any() else 0.0))
        allab = np.array([x[0] for nn, v in by.items() if nn >= 6 for x in v])
        allrl = np.array([x[1] for nn, v in by.items() if nn >= 6 for x in v])
        d['all_n6_11'] = dict(n_cases=len(allab), frac_affected=float(np.mean(allab > 1e-6)),
                        median_abs_among_affected=float(np.median(allab[allab > 1e-6])),
                        median_abs=float(np.median(allab)), max_abs=float(allab.max()),
                        median_rel=float(np.median(allrl)), max_rel=float(allrl.max()))
        out[f'T@{e}'] = d
    return out


def stats_by_n(res):
    """ per n: T(1e-2)/n over seeds (median, quartiles, min, max) for strong
    additive (exact: dense max rule for n <= 11 and rows forward-only; proxy P=0.01),
    weak additive and anticoncentration. """
    out = {}
    for src, key in (('dense', 'dense'), ('rows', 'rows')):
        for r in res[key]:
            if src == 'dense' and r['stop'] != 'ok':
                continue
            n = r['n']
            e = out.setdefault(str(n), {}).setdefault(src, {})
            for k in ('additive_strong', 'relative_strong', 'additive_weak',
                      'relative_weak', 'anticoncentration'):
                v = r.get(f'{k}@0.01')
                if v is not None:
                    e.setdefault(k, []).append(v/n)
            if src == 'dense':
                e.setdefault('additive_strong_fwdonly', []).append(
                    r['additive_strong_fwd@0.01']/n)
    for c in res['cover_proxy']:
        e = out.setdefault(str(c['n']), {}).setdefault('proxy', {})
        e.setdefault('P0.01', []).append(c['T_P0p01']/c['n'])
        e.setdefault('P0.1', []).append(c['T_P0p1']/c['n'])
    for n, d in out.items():
        for src, dd in d.items():
            for k in list(dd):
                dd[k] = _q(dd[k])
    cal = {}
    for c in res['cover_vs_exact']:
        cal.setdefault(str(c['n']), []).append(c['ratio_1e2'])
    for n, v in cal.items():
        out[n]['exact_over_proxy_1e2'] = _q(v)
    return out


# ===================================================================== merge
def merge_chunks(glob):
    """ combine per-start chunks into one record per (n, seed): max over starts. """
    by = {}
    for p in sorted(glob.glob(os.path.join(PARTS, 'coverchunk_n*_s*_*.json'))):
        r = json.load(open(p))
        by.setdefault((r['n'], r['seed']), []).append(r)
    out = []
    for (n, seed), rs in sorted(by.items()):
        st = [x for r in rs for x in r['starts']]
        if len(st) != n - 1 or len({x['j'] for x in st}) != n - 1:
            continue
        out.append(dict(
            n=n, seed=seed, M=rs[0]['M'], L=rs[0]['L'],
            T_P0p1=max(x['T_P0p1'] for x in st), T_P0p01=max(x['T_P0p01'] for x in st),
            n_never=sum(x['never'] for x in st), cost_seconds=sum(r['cost_seconds'] for r in rs),
            route='cover-time proxy (Monte Carlo over the support chain)',
            status='[P] proxy, not exact'))
    return out


def merge_typ(glob, ens=None):
    by = {}
    for p in sorted(glob.glob(os.path.join(TYPPARTS, 'typ_*_n*_s*_*.json'))):
        r = json.load(open(p))
        if ens is not None and r['ens'] != ens:
            continue
        by.setdefault((r['ens'], r['n'], r['seed']), []).append(r)
    out = []
    for (e_, n, seed), rs in sorted(by.items()):
        ct = np.array([x for r in rs for x in r['cover_times']])
        cap = rs[0]['cap']
        never = int((ct < 0).sum())
        v = np.where(ct < 0, cap, ct).astype(float)
        out.append(dict(
            n=n, seed=seed, ens=e_, M=len(ct), cap=cap, never=never,
            P0p5=float(np.quantile(v, 0.5)), P0p1=float(np.quantile(v, 0.9)),
            P0p01=float(np.quantile(v, 0.99)), mean=float(v.mean()),
            cost_seconds=sum(r['cost_seconds'] for r in rs),
            status='[P] proxy, start on leaf 1, fixed word'))
    return out


def merge():
    import glob
    res = {'family': FAMILY, 'ensemble': ENSEMBLE, 'q': Q,
           'generated_by': GENERATED_BY, 'code_version': CODE_VERSION,
           'A1_status': A1_STATUS, 'seeds': list(SEEDS),
           'word': 'np.random.default_rng([20261213, seed, n]).integers(1, n, '
                   'size=Tcap)', 'dense': [], 'rows': []}
    p = os.path.join(PARTS, 'a1.json')
    if os.path.exists(p):
        a = json.load(open(p))
        res['a1'] = {'summary': a['summary'],
                     'licensed_false': a['licensed_false']}
    for p in sorted(glob.glob(os.path.join(PARTS, 'dense_n*_s*.json'))):
        r = json.load(open(p))
        r.pop('curve', None)
        res['dense'].append(r)
    ns = sorted({int(os.path.basename(p).split('_')[1][1:])
                 for p in glob.glob(os.path.join(PARTS, 'row_n*_s*_*.json'))})
    for n in ns:
        seeds = sorted({int(os.path.basename(p).split('_')[2][1:])
                        for p in glob.glob(os.path.join(
                            PARTS, f'row_n{n}_s*_z.json'))})
        for seed in seeds:
            r = merge_rows(n, seed)
            if r is not None:
                r.pop('curve_every', None)
                res['rows'].append(r)
    res['seeds'] = sorted({r['seed'] for r in res['dense']}
                          | {r['seed'] for r in res['rows']})
    res['cover_proxy'] = [json.load(open(p)) for p in sorted(glob.glob(
        os.path.join(PARTS, 'cover_n*_s*.json')))]
    if ENS != 'star':
        res['ensemble'] = ENSEMBLE
        res['word'] = ('quenched.word(n, seed, length, ens); rng([20261214, seed, n, '
                       'model_id]); sweep=1, rotate=2')
        res['cover_proxy'] = merge_chunks(glob)
        res['typical_start'] = merge_typ(glob, ENS)
    res['cover_vs_exact'] = cover_calibration(res)
    res['forward_only_shift'] = fwd_shift(res)
    if ENS == 'star':
        res['comparison_eps0.01'] = compare(res)
    res['stats_by_n'] = stats_by_n(res)
    with open(os.path.join(RESDIR, 'quenched.json' if ENS == 'star'
                           else f'quenched_{ENS}.json'), 'w') as f:
        json.dump(NA.jsonable(res), f)
    print('merged', len(res['dense']), 'dense,', len(res['rows']), 'rows')


if __name__ == '__main__':
    cmd = sys.argv[1]
    if cmd == 'a1':
        a1()
    elif cmd == 'dense':
        dense(int(sys.argv[2]), int(sys.argv[3]))
    elif cmd == 'row':
        row(int(sys.argv[2]), int(sys.argv[3]), sys.argv[4])
    elif cmd == 'cover':
        cover_run(int(sys.argv[2]), int(sys.argv[3]),
                  int(sys.argv[4]) if len(sys.argv) > 4 else 2000)
    elif cmd == 'coverchunk':
        coverchunk_run(int(sys.argv[2]), int(sys.argv[3]), int(sys.argv[4]),
                       int(sys.argv[5]), int(sys.argv[6]) if len(sys.argv) > 6 else 2000)
    elif cmd == 'typ':
        typ_run(int(sys.argv[2]), int(sys.argv[3]), int(sys.argv[4]), int(sys.argv[5]))
    elif cmd == 'mergetyp':
        import glob
        with open(os.path.join(HERE, '..', '..', 'spiral_staircase', 'results',
                               'quenched_typ.json'), 'w') as f:
            json.dump(NA.jsonable(merge_typ(glob)), f)
    elif cmd == 'merge':
        merge()
