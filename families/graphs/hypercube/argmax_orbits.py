#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
graphs/hypercube: three exact checks on the single-row curves, one file.

    argmax_orbits.py rloc                      PATTERN 11: local decay rate of the deep-tail curves
    argmax_orbits.py argmax --n N --sector S [--chunk i --nchunks k]
                                               PATTERN 14: certified argmax over ALL labels
    argmax_orbits.py merge                     merge argmax chunk files -> results/argmax_orbits.json
    argmax_orbits.py validate                  equivariance gate: orbit reps vs brute force over all labels
    argmax_orbits.py collapse                  PATTERN 7: Gram-collapse check, K^T explicit, n=4,8
    argmax_orbits.py report                    markdown tables from the JSONs

EXACT.  Every number here is float64 dense-2^n propagation of single rows in the
DEVIATION gauge (w_0 = delta_b - pi, reprojected each step, PATTERN 12), by the
same kernels as `families/graphs/cycle/exact_dense.py`.  The orbit reduction is
the only reduction: L1(T), rel(T), diag(T) of row b are invariant under
b -> g.b for g in Aut(Q_m) (|Aut| = 2^m m!, acting on SITES = vertices), so one
propagation per orbit representative gives every label.  `validate` checks that
by brute force at n = 4, 8 (all labels) and on a random sample at n = 16.

Units: L1 = sum_a |K^T(b,a) - pi(a)| = 2*TVD; rel = max_a |.|/pi(a); diag =
|K^T(b,b) - pi(b)|/pi(b).  T = layers = gates (edge_averaged, one edge/layer).

Labels: bit n-1-i of the integer is site i (shared/orbits.py, F117).  Site i is
the cube vertex i (bit-string of length m).  Mixed sector: bit 0 = non-identity
Pauli at that site; the ALL-ONES label (identity Pauli) is absorbing, has pi = 0
and is excluded (valid_rows).  Same sector: bit 1 = antisymmetric projector; the
two parity classes of popcount(b) are closed with different pi
(K.stationary(.., parity)); each row is referenced to ITS OWN class's pi.
"""
import argparse
import glob
import json
import os
import socket
import sys
import time

if __name__ == '__main__':
    os.environ.setdefault('RQC_USE_NUMBA', '1')
    os.environ.setdefault('RQC_NUMBA_THREADS', '1')

import numpy as np

_HERE = os.path.dirname(os.path.abspath(__file__))
_ROOT = os.path.dirname(os.path.dirname(os.path.dirname(_HERE)))
_CYCLE = os.path.join(os.path.dirname(_HERE), 'cycle')
if _ROOT not in sys.path:
    sys.path.insert(0, _ROOT)

from shared import kernels as K                         # noqa: E402
from shared import kernels_numba as KN                  # noqa: E402
from shared import orbits as O                          # noqa: E402
from shared import registry as R                        # noqa: E402
from shared import solvers as SV                        # noqa: E402
import importlib.util as _ilu                           # noqa: E402


def _load_by_path(name, path):
    """ load a module by file path: `ensemble` / `exact_dense` exist in several family
    folders, so a sys.path import would silently pick whichever folder comes first. """
    spec = _ilu.spec_from_file_location(name, path)
    mod = _ilu.module_from_spec(spec)
    spec.loader.exec_module(mod)
    return mod


E = _load_by_path('hypercube_ensemble', os.path.join(_HERE, 'ensemble.py'))
ED = _load_by_path('cycle_exact_dense', os.path.join(_CYCLE, 'exact_dense.py'))

Q = 2
EPS_LIST = (1e-1, 1e-2, 1e-3, 1e-6)
STOP = 1e-6                    # propagate each row until L1 and rel are below this
RESULTS = os.path.join(_HERE, 'results')
DENSE_DIR = os.path.join(RESULTS, 'exact_dense')
OUT_JSON = os.path.join(RESULTS, 'argmax_orbits.json')
COLLAPSE_JSON = os.path.join(RESULTS, 'collapse_check.json')
TIE_RTOL = 1e-9


# ----------------------------------------------------------------- helpers
def _update_json(path, key, value):
    """ read-modify-write one top-level key (atomic replace). """
    data = json.load(open(path)) if os.path.exists(path) else {}
    data[key] = value
    os.makedirs(os.path.dirname(path), exist_ok=True)
    with open(path + '.tmp', 'w') as f:
        json.dump(data, f, indent=1)
    os.replace(path + '.tmp', path)


def aut_orbits(n):
    """ (canon, reps, counts, orbit_of) of ALL labels under Aut(Q_m). """
    return O.canonical_labels(n, E.automorphism_generators(n))


def pi_for(n, sector, b):
    if sector == 'same':
        return K.stationary(n, Q, 'same', bin(int(b)).count('1') & 1)
    return K.stationary(n, Q, 'mixed')


def live_row(n, sector, b):
    """ the mixed all-ones label (identity Pauli) is not a query row. """
    return not (sector == 'mixed' and int(b) == (1 << n) - 1)


def describe(b, n):
    """ Orbit-invariant description of a label b on Q_m (sites = vertices).
    Zero set Z = {vertices with bit 0}, one set W = {vertices with bit 1}. """
    m = n.bit_length() - 1
    Z = [i for i in range(n) if not (int(b) >> (n - 1 - i)) & 1]
    W = [i for i in range(n) if (int(b) >> (n - 1 - i)) & 1]

    def induced_edges(S):
        s = set(S)
        return sum(1 for v in S for k in range(m) if (v ^ (1 << k)) in s) // 2

    def affine(S):
        if not S:
            return None
        s = set(S)
        if any((x ^ y ^ z) not in s for x in S for y in S for z in S):
            return None
        d = len(S).bit_length() - 1
        if (1 << d) != len(S):
            return None
        v0 = S[0]
        dirs = sorted({bin(v ^ v0).count('1') for v in S if v != v0})
        return d, dirs

    def side(S, name):
        if not S:
            return f'{name}=empty'
        ev = sum(1 for v in S if bin(v).count('1') % 2 == 0)
        a = affine(S)
        shape = ''
        if len(S) == 1:
            shape = ' (single vertex)'
        elif a is not None:
            shape = f' (affine subspace dim {a[0]}, direction weights {a[1]})'
        if len(S) == n // 2 and ev in (0, len(S)):
            shape += ' = one bipartition class (all-' + ('even' if ev else 'odd') + ' vertices)'
        return (f'{name}=|{len(S)}|, induced edges {induced_edges(S)}, '
                f'even-vertices {ev}/{len(S)}{shape}')

    nz = len(Z)
    if nz == 0:
        head = 'all-ones (identity Pauli / all antisymmetric)'
    elif nz == n:
        head = 'all-zero'
    elif nz == 1:
        head = 'single-zero'
    elif len(W) == 1:
        head = 'single-one'
    else:
        head = f'{nz} zeros / {len(W)} ones'
    def dist(S):
        return bin(S[0] ^ S[1]).count('1')

    zc = (nz == n // 2 and len({bin(v).count('1') & 1 for v in Z}) == 1)
    if nz in (0, n) or nz == 1 or len(W) == 1:
        short = head
    elif zc:
        short = 'checkerboard (zeros = one bipartition class)'
    elif nz == 2:
        short = f'2 zeros at Hamming distance {dist(Z)}'
    elif len(W) == 2:
        short = f'2 ones at Hamming distance {dist(W)}'
    else:
        short = f'{nz} zeros, {induced_edges(Z)} edges inside Z'
    return dict(b_int=int(b), b_bin=format(int(b), f'0{n}b'), n_zero=nz, short=short,
                n_one=len(W), popcount_parity=len(W) & 1, head=head,
                desc=head + '; ' + side(Z, 'Z') + '; ' + side(W, 'W'),
                zero_vertices=Z, one_vertices=W)


# ------------------------------------------------------ dense row propagation
class RowRunner:
    """ exact dense propagation of single rows, one thread, preallocated. """

    def __init__(self, n, sector):
        self.n, self.sector = n, sector
        self.N = 1 << n
        self.shape = (2,) * n
        self.spec = R.load(R.translate('hypercube')).layers(n)
        self.w = np.empty(self.N)
        self.buf = np.empty(self.N)
        self.pis = ({0: K.stationary(n, Q, 'same', 0), 1: K.stationary(n, Q, 'same', 1)}
                    if sector == 'same' else {None: K.stationary(n, Q, 'mixed')})

    def pi(self, b):
        return self.pis[bin(int(b)).count('1') & 1] if self.sector == 'same' else self.pis[None]

    def curves(self, b, stop_l1=STOP, stop_rel=STOP, tmax=20000):
        """ (T, L1, REL, DIAG) arrays; stops when L1<stop_l1 and rel<stop_rel """
        b = int(b)
        pi = self.pi(b)
        assert pi[b] > 0, f'row {b} not live'
        w, buf = self.w, self.buf
        ED._init(w, pi)
        w[b] += 1.0
        T, L1, REL, DIAG = [], [], [], []
        for t in range(1, tmax + 1):
            KN.apply_layer_numba(w.reshape(self.shape), self.spec, Q, self.sector,
                                 out=buf.reshape(self.shape), parallel=False)
            w, buf = buf, w
            s = ED._total(w)
            l1, rel = ED._reproject(w, pi, s)
            T.append(t)
            L1.append(l1)
            REL.append(rel)
            DIAG.append(abs(w[b]) / pi[b])
            if l1 < stop_l1 and rel < stop_rel:
                break
        self.w, self.buf = w, buf
        return np.array(T, float), np.array(L1), np.array(REL), np.array(DIAG)


def reach_all(T, L1, REL, DIAG):
    out = {}
    for name, E_ in (('L1', L1), ('rel', REL), ('diag', DIAG)):
        out[name] = {str(e): SV.depth_to_reach(T, E_, e) for e in EPS_LIST}
    return out


# --------------------------------------------------------------------- argmax
def run_chunk(a):
    n, sector = a.n, a.sector
    canon, reps, counts, orbit_of = aut_orbits(n)
    sel = np.arange(a.chunk, len(reps), a.nchunks)
    rr = RowRunner(n, sector)
    t0 = time.perf_counter()
    rows = []
    for idx in sel:
        b = int(reps[idx])
        if not live_row(n, sector, b):
            continue
        T, L1, REL, DIAG = rr.curves(b, tmax=a.tmax)
        assert L1[-1] < STOP and REL[-1] < STOP, f'b={b}: hit tmax={a.tmax}'
        rows.append(dict(b=b, orbit_size=int(counts[idx]), T_final=int(T[-1]),
                         reach=reach_all(T, L1, REL, DIAG)))
    out = dict(n=n, sector=sector, chunk=a.chunk, nchunks=a.nchunks,
               n_orbits_total=int(len(reps)), exact=True,
               route='exact dense 2^n deviation-gauge propagation of one row per Aut(Q_m)-orbit rep',
               dtype='float64', wall_s=time.perf_counter() - t0,
               host=socket.gethostname(), rows=rows)
    os.makedirs(a.chunkdir, exist_ok=True)
    p = os.path.join(a.chunkdir, f'argmax_{sector}_n{n}_c{a.chunk}of{a.nchunks}.json')
    with open(p, 'w') as f:
        json.dump(out, f)
    print(f'wrote {p}: {len(rows)} reps, {out["wall_s"]:.1f}s')


def summarize(n, sector, rows, canon_rows):
    """ per (parity class, readout, eps): argmax orbit(s), runner-up, gap, ties. """
    summ = {}
    for cls in ('all', 'even', 'odd'):
        sel = [r for r in rows if cls == 'all' or (bin(r['b']).count('1') & 1) == (cls == 'odd')]
        if not sel:
            continue
        for ro in ('L1', 'rel', 'diag'):
            for e in EPS_LIST:
                key = f'{cls}|{ro}|{e:g}'
                vals = [(r['reach'][ro][str(e)], r) for r in sel]
                vals = [(v, r) for v, r in vals if v is not None]
                vals.sort(key=lambda x: -x[0])
                vmax = vals[0][0]
                ties = [r for v, r in vals if v >= vmax * (1 - TIE_RTOL)]
                rest = [(v, r) for v, r in vals if v < vmax * (1 - TIE_RTOL)]
                ru = rest[0] if rest else None
                summ[key] = dict(
                    T_argmax=vmax,
                    argmax_orbits=[dict(b=r['b'], orbit_size=r['orbit_size'],
                                        **{k: describe(r['b'], n)[k] for k in
                                           ('b_bin', 'n_zero', 'n_one', 'short', 'desc')})
                                   for r in ties],
                    tie_count_labels=int(sum(r['orbit_size'] for r in ties)),
                    runner_up=(dict(T=ru[0], b=ru[1]['b'], orbit_size=ru[1]['orbit_size'],
                                    **{k: describe(ru[1]['b'], n)[k] for k in
                                       ('b_bin', 'n_zero', 'n_one', 'short', 'desc')})
                               if ru else None),
                    gap=(vmax - ru[0]) if ru else None,
                    n_orbits_in_class=len(sel))
    # reference rows
    ref = {}
    refb = {'same': {'b0 (all-zero)': 0}, 'mixed': {'single-zero b=(1<<n)-2': (1 << n) - 2}}[sector]
    for name, b in refb.items():
        r = [x for x in rows if x['b'] == canon_rows(b)]
        if r:
            ref[name] = dict(b=b, rep=r[0]['b'], orbit_size=r[0]['orbit_size'], reach=r[0]['reach'])
    return summ, ref


def merge(a):
    res = json.load(open(OUT_JSON)).get('argmax', {}) if os.path.exists(OUT_JSON) else {}
    for n in a.ns:
        canon, reps, counts, orbit_of = aut_orbits(n)
        for sector in ('same', 'mixed'):
            fs = sorted(glob.glob(os.path.join(a.chunkdir, f'argmax_{sector}_n{n}_c*of*.json')))
            if not fs:
                continue
            ch = [json.load(open(f)) for f in fs]
            assert len({c['nchunks'] for c in ch}) == 1 and len(ch) == ch[0]['nchunks'], \
                f'n={n} {sector}: have {len(ch)} chunk files of {ch[0]["nchunks"]}'
            rows = [r for c in ch for r in c['rows']]
            nlab = sum(r['orbit_size'] for r in rows)
            expect = (1 << n) - (1 if sector == 'mixed' else 0)
            assert nlab == expect, f'labels covered {nlab} != {expect}'
            summ, ref = summarize(n, sector, rows, lambda b: int(canon[b]))
            res[f'n{n}_{sector}'] = dict(
                n=n, sector=sector, n_orbits=len(rows), n_labels_covered=nlab,
                eps_list=list(EPS_LIST), stop=STOP,
                eps_unit='L1 = sum_a|K^T(b,a)-pi(a)| = 2*TVD; rel = max_a|.|/pi(a); diag = |K^T(b,b)-pi(b)|/pi(b)',
                T_unit='layers = gates (edge_averaged); log-interpolated shared.solvers.depth_to_reach',
                exact=True, route=ch[0]['route'],
                wall_s_chunks=[c['wall_s'] for c in ch], summary=summ, reference_rows=ref,
                rows=sorted(rows, key=lambda r: r['b']))
            print(f'merged n={n} {sector}: {len(rows)} orbits, {nlab} labels, '
                  f'chunk wall sum {sum(c["wall_s"] for c in ch):.0f}s')
    _update_json(OUT_JSON, 'argmax', res)
    _update_json(OUT_JSON, 'meta', dict(
        family='graphs/hypercube', layer_rule='edge_averaged (1 layer = 1 gate = 1 uniformly random edge of Q_m)',
        q=Q, dtype='float64',
        epistemic_status='EXACT: dense 2^n deviation-gauge propagation of every Aut(Q_m)-orbit representative; '
                         'no fit, no truncation, no extrapolation.  rloc section additionally uses the EXACT '
                         'lumped route under Stab_Aut(b) (cross-checked against dense to <= 7e-13 relative).',
        verified_range=dict(n=[4, 8, 16], sectors=['same', 'mixed'], eps=list(EPS_LIST),
                            readouts=['L1 (=2 TVD)', 'rel (single-row max_a |.|/pi)', 'diag'],
                            labels='ALL 2^n labels (65535 in mixed: all-ones/identity Pauli excluded) via orbit reps; '
                                   'equivariance gate in `equivariance_gate`'),
        assumptions=['Aut(Q_m) (sites = vertices) commutes with the layer: validated, not assumed',
                     'same sector: each row referenced to its own parity class pi (K.stationary(.,parity))',
                     'mixed sector: popcount parity is NOT conserved (see equivariance_gate.popcount_parity_leakage); '
                     'the even/odd columns are label-subset maxima, not closed classes'],
        not_covered='n=32 (cluster jobs hc_z32/hc_p32); eps outside the list; T_reach is log-interpolated between integer T',
        tie_rule=f'orbits within relative {TIE_RTOL:g} in T are reported together; tie_count_labels = total labels in them',
        script='families/graphs/hypercube/argmax_orbits.py'))


# ------------------------------------------------------------------- validate
def validate(a):
    """ equivariance gate: T_reach (all readouts, all eps) of EVERY label equals that of its
    Aut-orbit representative (n=4,8 exhaustive; n=16 random sample). """
    out = {}
    rng = np.random.default_rng(0)
    for n in (4, 8, 16):
        canon, reps, counts, orbit_of = aut_orbits(n)
        for sector in ('same', 'mixed'):
            rr = RowRunner(n, sector)
            labels = (np.arange(1 << n) if n <= 8 else rng.choice(1 << n, size=a.sample, replace=False))
            cache = {}
            worst = 0.0
            nchk = 0
            t0 = time.perf_counter()
            for b in labels:
                b = int(b)
                if not live_row(n, sector, b):
                    continue
                rep = int(canon[b])
                for x in (b, rep):
                    if x not in cache:
                        T, L1, REL, DIAG = rr.curves(x)
                        cache[x] = reach_all(T, L1, REL, DIAG)
                for ro in ('L1', 'rel', 'diag'):
                    for e in EPS_LIST:
                        u, v = cache[b][ro][str(e)], cache[rep][ro][str(e)]
                        worst = max(worst, abs(u - v) / v)
                nchk += 1
            out[f'n{n}_{sector}'] = dict(labels_checked=nchk, max_rel_diff_T_reach=worst,
                                         exhaustive=bool(n <= 8), wall_s=time.perf_counter() - t0)
            print(f'validate n={n} {sector}: {nchk} labels, max rel diff of T_reach vs orbit rep '
                  f'{worst:.2e} ({"exhaustive" if n <= 8 else "random sample"}), '
                  f'{time.perf_counter() - t0:.1f}s')
    # negative control: the gate must FAIL for a permutation that is not an automorphism
    n = 8
    rr = RowRunner(n, 'mixed')
    perm = np.arange(n)
    perm[[0, 3]] = perm[[3, 0]]               # swap vertices 0 and 3 of Q_3 (not adjacent-preserving)
    assert not any(sorted(perm.tolist()) != list(range(n)) for _ in [0])
    worst, cache = 0.0, {}
    for b in range(1 << n):
        if not live_row(n, 'mixed', b):
            continue
        b2 = int(O.bit_permute(np.array([b]), perm, n)[0])
        for x in (b, b2):
            if x not in cache:
                T, L1, REL, DIAG = rr.curves(x)
                cache[x] = SV.depth_to_reach(T, L1, 1e-3)
        worst = max(worst, abs(cache[b] - cache[b2]) / cache[b2])
    out['negative_control_n8_mixed_nonautomorphism_swap_vertices_0_3'] = dict(
        max_rel_diff_T_reach_L1_1e3=worst,
        note='same comparison with a NON-automorphism; must be >> the 1e-14 above or the gate is vacuous')
    print(f'negative control (non-automorphism swap 0<->3, n=8 mixed): max rel diff {worst:.3e}')
    # does the mixed kernel preserve popcount parity?  (decides whether an even/odd split is a class split)
    par = {}
    for n in (4, 8):
        for sector in ('same', 'mixed'):
            Km = kernel_matrix(n, sector)
            pc = np.bitwise_count(np.arange(1 << n, dtype=np.int64)) & 1
            cross = Km[pc[:, None] != pc[None, :]]
            valid = np.ones(1 << n, bool)
            if sector == 'mixed':
                valid[-1] = False
            leak = Km[np.ix_(valid & (pc == 0), pc == 1)].sum(1).max()
            par[f'n{n}_{sector}'] = dict(max_row_mass_crossing_popcount_parity=float(leak))
            print(f'popcount-parity leakage n={n} {sector}: max row mass crossing parity = {leak:.3e}')
    out['popcount_parity_leakage'] = par
    _update_json(OUT_JSON, 'equivariance_gate', out)


# ----------------------------------------------------------------------- rloc
def lumped_log_curves(n, sector, b, tmax):
    """ exact lumped route (Stab_Aut(b) orbits, masses, deviation gauge, renormalised each
    step so E is carried as log E and never hits a floor).  Returns (logL1, logREL, logDIAG,
    lumped eigen info, n_orbits). """
    gens = E.automorphism_generators(n)
    reps, counts, orbit_of, stab = O.stab_orbits(n, gens, b)
    ch = O.build_lumped_chain(n, E.edges(n), stab, Q, sector, b)
    pm = ch.pi_mass
    live = pm > 0
    Ml = ch.M[live][:, live].tocsr()
    MT = Ml.T.tocsr()
    pml = pm[live]
    ob = int(ch.orbit_of[b])
    bi = int(np.flatnonzero(np.flatnonzero(live) == ob)[0])
    # spectrum (reversible wrt pi_mass => D^{1/2} M D^{-1/2} symmetric)
    dd = np.sqrt(pml)
    S = dd[:, None] * Ml.toarray() / dd[None, :]
    asym = float(np.abs(S - S.T).max())
    w, V = np.linalg.eigh((S + S.T) / 2)
    d0 = -pml.copy()
    d0[bi] += 1.0
    c = V.T @ (d0 / dd)
    order = np.argsort(-w)
    nonunit = [i for i in order if abs(w[i] - 1.0) > 1e-9]
    cmax = max(abs(c[i]) for i in nonunit)
    eig = [dict(lam=float(w[i]), r=float(-np.log(w[i])) if 0 < w[i] < 1 else None,
                c=float(c[i]), c_rel=float(abs(c[i]) / cmax)) for i in nonunit[:8]]
    top = next(e for e in eig if e['c_rel'] > 1e-8)
    d = d0.copy()
    lg = 0.0
    LL1, LREL, LDIAG = [], [], []
    for t in range(tmax):
        d = MT @ d
        d -= d.sum() * pml
        s = np.abs(d).sum()
        a_ = np.abs(d)
        LL1.append(lg + np.log(s))
        LREL.append(lg + np.log((a_ / pml).max()))
        LDIAG.append(lg + np.log(a_[bi] / pml[bi]) if a_[bi] > 0 else -np.inf)
        d /= s
        lg += np.log(s)
    return (np.array(LL1), np.array(LREL), np.array(LDIAG),
            dict(eigs=eig, top=top, asym=asym, n_orbits=int(len(reps)), n_live=int(live.sum())))


def class_top_eigs(n, sector, b, k=3):
    """ top-k decaying eigenvalues of the whole class (not just the Stab(b)-invariant block). """
    pi = pi_for(n, sector, b)
    spec = R.load(R.translate('hypercube')).layers(n)
    matvec, _ = SV.layer_matvec(spec, 'layer', n, Q, sector)
    if int((pi > 0).sum()) <= 64:
        live = np.flatnonzero(pi > 0)
        N = 1 << n
        Kc = np.zeros((len(live), len(live)))
        for j, a_ in enumerate(live):
            e = np.zeros(N)
            e[a_] = 1.0
            Kc[j] = matvec(e)[live]         # row a_ of K (rows carry probability)
        d = np.sqrt(pi[live])
        Sy = d[:, None] * Kc / d[None, :]
        w = np.sort(np.linalg.eigvalsh((Sy + Sy.T) / 2))[::-1]
        return [float(x) for x in w[1:1 + k]], 'dense eigvalsh of the class block'
    m = SV.eigen_model(matvec, pi, int(b), k)
    return [float(x) for x in m.lam[:k]], 'scipy eigsh (SV.eigen_model) on the class block'


def flat_from(rl, Tv, rinf, tol):
    ok = np.abs(rl / rinf - 1) < tol
    if not ok[-1]:
        return None
    bad = np.flatnonzero(~ok)
    i = 0 if bad.size == 0 else int(bad[-1]) + 1
    return int(Tv[i])


def self_window(rl, Tv, tol):
    mn = mx = rl[-1]
    j = len(rl) - 1
    while j > 0:
        mn2, mx2 = min(mn, rl[j - 1]), max(mx, rl[j - 1])
        if (mx2 - mn2) / (0.5 * (mx2 + mn2)) >= tol:
            break
        mn, mx = mn2, mx2
        j -= 1
    return int(Tv[j]), int(Tv[-1])


def rloc(a):
    out = {}
    for sector, rowname, bfun in (('same', 'zero', lambda n: 0),
                                  ('mixed', 'probe', lambda n: (1 << n) - 2)):
        for n in (4, 8, 16):
            b = bfun(n)
            rec = json.load(open(os.path.join(DENSE_DIR, f'hypercube_{rowname}_{sector}_n{n}.json')))
            cv = rec['curve']
            Tn = np.array(cv['T'], float)
            tl = time.perf_counter()
            LL1, LREL, LDIAG, eigi = lumped_log_curves(n, sector, b, a.lumped_tmax)
            cls_lam, cls_route = class_top_eigs(n, sector, b)
            top = eigi['top']
            rinf = top['r']
            floor_L1 = (1 << n) * 2.2e-16
            row = dict(n=n, sector=sector, row=rowname, b=format(b, f'0{n}b'),
                       dense_T_final=int(Tn[-1]), dense_route=rec['route'],
                       lumped_route='exact lumped under Stab_Aut(Q_m)(b), masses, deviation gauge '
                                    f'({eigi["n_orbits"]} orbits, {eigi["n_live"]} live)',
                       lumped_eigs_top=eigi['eigs'], lumped_top_lambda=top['lam'],
                       lumped_top_r=rinf, lumped_symmetry_residual=eigi['asym'],
                       class_wide_top_lambdas=cls_lam, class_wide_route=cls_route,
                       raw_gauge_floor_L1=floor_L1, readouts={})
            for ro, key, lg in (('L1', 'L1', LL1), ('rel', 'rel', LREL), ('diag', 'diag', LDIAG)):
                E_ = np.array(cv[key])
                rl = np.log(E_[:-1] / E_[1:])
                Tv = Tn[:-1]
                lE = lg[:len(Tn)]
                rd = float(np.max(np.abs(np.exp(lE) - E_) / E_))
                rlL = lg[:-1] - lg[1:]
                TvL = np.arange(1, len(lg))
                ent = dict(
                    dense_E_final=float(E_[-1]),
                    dense_E_final_over_rawfloor=float(E_[-1] / floor_L1),
                    dense_vs_lumped_max_rel_diff=rd,
                    r_loc_dense={str(t): float(rl[t - 1]) for t in (10, 20, 40, 80, 120, 160, 200, 300, 400, 500, 600)
                                 if t - 1 < len(rl)},
                    r_loc_dense_last=float(rl[-1]),
                    r_loc_dense_last_over_rinf=float(rl[-1] / rinf),
                    dense_flat_from_T_tol1e3=flat_from(rl, Tv, rinf, 1e-3),
                    dense_flat_from_T_tol1e2=flat_from(rl, Tv, rinf, 1e-2),
                    dense_selfref_window_tol1e3=self_window(rl, Tv, 1e-3),
                    dense_selfref_window_tol1e3_value=float(np.mean(rl[int(self_window(rl, Tv, 1e-3)[0]) - 1:])),
                    lumped_flat_from_T_tol1e3=flat_from(rlL, TvL, rinf, 1e-3),
                    lumped_flat_from_T_tol1e2=flat_from(rlL, TvL, rinf, 1e-2),
                    lumped_log10E_at_flat1e3=(float(lg[flat_from(rlL, TvL, rinf, 1e-3)] / np.log(10))
                                              if flat_from(rlL, TvL, rinf, 1e-3) else None),
                    r_loc_over_rinf_minus1_at_T_reach={
                        str(e): (float(rl[int(SV.depth_to_reach(Tn, E_, e)) - 1] / rinf - 1)
                                 if SV.depth_to_reach(Tn, E_, e) is not None else None)
                        for e in (1e-3, 1e-6)},
                    log10E_at_flat1e2=(float(lg[flat_from(rlL, TvL, rinf, 1e-2)] / np.log(10))
                                       if flat_from(rlL, TvL, rinf, 1e-2) else None),
                    lumped_r_loc={str(t): float(rlL[t - 1]) for t in (200, 400, 600, 800, 1000, 1500, 2000, 3000, 4000)
                                  if t - 1 < len(rlL)},
                    lumped_T_end=int(len(lg)))
                row['readouts'][ro] = ent
            out[f'{sector}_{rowname}_n{n}'] = row
            print(f'rloc {sector} n={n}: r_inf={rinf:.7f} (lam={top["lam"]:.9f}) class-wide lam={cls_lam[:2]} '
                  f'L1 flat-from(1e-3)={row["readouts"]["L1"]["lumped_flat_from_T_tol1e3"]} '
                  f'({time.perf_counter() - tl:.1f}s)')
    _update_json(OUT_JSON, 'rloc', out)


# ------------------------------------------------------------------- collapse
def kernel_matrix(n, sector):
    """ explicit K(b,a), N x N, from the SAME batched applier (columns of the identity batch). """
    N = 1 << n
    spec = R.load(R.translate('hypercube')).layers(n)
    S = np.eye(N).reshape((2,) * n + (N,))
    out = np.empty_like(S)
    K.apply_layer(S, spec, Q, sector, out=out)
    return out.reshape(N, N).T.copy()           # column b of out = row K(b,.)


def class_blocks(n, sector):
    N = 1 << n
    pc = np.bitwise_count(np.arange(N, dtype=np.int64)) & 1
    if sector == 'same':
        return [('same parity %d' % p, np.flatnonzero(pc == p), K.stationary(n, Q, 'same', p)) for p in (0, 1)]
    return [('mixed non-identity', np.arange(N - 1), K.stationary(n, Q, 'mixed'))]


def collapse(a):
    out = {}
    for n in (4, 8):
        for sector in ('same', 'mixed'):
            t0 = time.perf_counter()
            Km = kernel_matrix(n, sector)
            assert np.abs(Km.sum(1) - 1).max() < 1e-13, 'K not row-stochastic'
            res = dict(n=n, sector=sector, classes={})
            for name, idx, pi in class_blocks(n, sector):
                Kc = Km[np.ix_(idx, idx)]
                leak = float(np.abs(Km[np.ix_(idx, np.setdiff1d(np.arange(1 << n), idx))]).sum()) \
                    if sector == 'same' else float(np.abs(Km[np.ix_(idx, [(1 << n) - 1])]).sum())
                assert np.abs(Kc.sum(1) - 1).max() < 1e-13, f'{name}: class not closed (leak {leak})'
                pc = pi[idx]
                assert (pc > 0).all()
                # A6 (detailed balance in pi) and spectrum of the pi-symmetrised layer
                Sy = np.sqrt(pc)[:, None] * Kc / np.sqrt(pc)[None, :]
                a6 = float(np.abs(Sy - Sy.T).max())
                lam = np.linalg.eigvalsh((Sy + Sy.T) / 2)
                Pi = np.tile(pc, (len(idx), 1))
                Dm = Kc - Pi                              # K^1 - Pi; deviation gauge, D_{T+1} = D_T K
                rows = []
                T = 0
                raw = Kc.copy()
                raw_check = 0.0
                while True:
                    T += 1
                    if T > 1:
                        Dm = Dm @ Kc
                        raw = raw @ Kc
                    # re-project every row onto sum = 0 (same role as `w -= sum(w)*pi` in
                    # exact_dense.py): the lam = 1 direction is the one rounding noise
                    # does not damp, and divided by tiny pi(a) it swamps u_T at late T.
                    Dm -= np.outer(Dm.sum(axis=1), pc)
                    U = Dm / pc[None, :]                  # u_T(b,a) = K^T(b,a)/pi(a) - 1
                    diag = np.diag(U).copy()
                    off = np.abs(U - np.diag(diag)).max()
                    gmax = float(np.abs(U).max())
                    dmax = float(diag.max())
                    ib, ia = np.unravel_index(np.argmax(np.abs(U)), U.shape)
                    # gram PSD margin: smallest eigenvalue of u_T relative to dmax
                    ug = (U + U.T) / 2
                    uasym = float(np.abs(U - U.T).max())
                    gmin = float(np.linalg.eigvalsh(ug)[0])
                    dmaxb = [int(idx[j]) for j in np.flatnonzero(diag >= dmax * (1 - 1e-9))]
                    gl = [(int(idx[i]), int(idx[j])) for i, j in zip(*np.nonzero(np.abs(U) >= gmax * (1 - 1e-9)))]
                    if T <= 3 or T == 40:   # raw-power cross-check of the deviation recursion
                        raw_check = max(raw_check, float(np.abs(raw / pc[None, :] - 1 - U).max()))
                    rows.append(dict(T=T, gmax=gmax, dmax=dmax,
                                     gmax_over_dmax=gmax / dmax if dmax > 0 else None,
                                     offdiag_max=float(off), offdiag_over_dmax=float(off / dmax) if dmax > 0 else None,
                                     argmax_global_attained_on_diagonal=bool(any(x == y for x, y in gl)),
                                     argmax_global_pairs=gl[:8], n_global_pairs=len(gl),
                                     argmax_diag_labels=dmaxb[:8], n_diag_argmax=len(dmaxb),
                                     gram_min_eig_over_dmax=gmin / dmax if dmax > 0 else None,
                                     u_asymmetry_over_dmax=uasym / dmax if dmax > 0 else None))
                    if dmax < a.stop or T >= a.tmax:
                        break
                res['classes'][name] = dict(
                    n_labels=int(len(idx)), class_closed_leak=leak, detailed_balance_residual_A6=a6,
                    lam_min_symmetrised_layer=float(lam[0]), lam_second=float(lam[-2]),
                    raw_power_vs_deviation_max_diff_checked=raw_check,
                    T_final=T, series=rows)
                print(f'collapse n={n} {sector} [{name}]: N={len(idx)} lam_min={lam[0]:.4f} A6 resid {a6:.1e} '
                      f'T_end={T}')
            res['wall_s'] = time.perf_counter() - t0
            out[f'n{n}_{sector}'] = res
    out = dict(
        what='Gram collapse check (PATTERN 7; theory/convergence_reductions.tex lem:gramcollapse): '
             'max_{(b,a) in C} |K^T(b,a)/pi_C(a) - 1| vs max_{b in C} |K^T(b,b)/pi_C(b) - 1|, '
             'K^T the explicit dense T-step kernel of graphs/hypercube edge_averaged, per closed class C',
        exact=True, route='explicit dense N x N K from the batched applier; K^T by the deviation recursion D_{T+1} = D_T K (D_1 = K - 1 pi^T)',
        runs=out)
    with open(COLLAPSE_JSON + '.tmp', 'w') as f:
        json.dump(out, f)
    os.replace(COLLAPSE_JSON + '.tmp', COLLAPSE_JSON)
    print(f'wrote {COLLAPSE_JSON}')


# --------------------------------------------------------------------- report
def report(a):
    d = json.load(open(OUT_JSON))['argmax']
    for key, v in d.items():
        n, sector = v['n'], v['sector']
        print(f'\n### n={n} {sector}  ({v["n_orbits"]} orbits, {v["n_labels_covered"]} labels)')
        classes = ('all', 'even', 'odd')
        print('| class | readout | argmax orbit (size = tie count) | T at eps=1e-1 / 1e-2 / 1e-3 / 1e-6 '
              '| runner-up (orbit size) | gap at 1e-3 / 1e-6 |')
        print('|---|---|---|---|---|---|')
        for cls in classes:
            for ro in ('L1', 'rel', 'diag'):
                ss = [v['summary'].get(f'{cls}|{ro}|{e:g}') for e in EPS_LIST]
                if ss[0] is None:
                    continue
                am = {tuple(x['b_bin'] for x in s_['argmax_orbits']) for s_ in ss}
                a0 = ss[2]['argmax_orbits'][0]
                name = a0['short'] + ('' if len(am) == 1 else ' [CHANGES WITH eps]')
                ru = ss[2]['runner_up']
                print(f'| {cls} | {ro} | {name} ({a0["orbit_size"]}) | '
                      + ' / '.join(f'{s_["T_argmax"]:.2f}' for s_ in ss)
                      + f' | {ru["short"] if ru else "-"} ({ru["orbit_size"] if ru else "-"}) | '
                      + (f'{ss[2]["gap"]:.2f} / {ss[3]["gap"]:.2f}' if ru else '-') + ' |')
        for name, r in v['reference_rows'].items():
            print(f'- reference {name}: orbit size {r["orbit_size"]}; '
                  + '; '.join(f'{ro} ' + '/'.join(f'{r["reach"][ro][str(e)]:.2f}' for e in EPS_LIST)
                              for ro in ('L1', 'rel', 'diag')))


# --------------------------------------------------------------------- main
if __name__ == '__main__':
    ap = argparse.ArgumentParser()
    ap.add_argument('mode', choices=('rloc', 'argmax', 'merge', 'validate', 'collapse', 'report'))
    ap.add_argument('--n', type=int)
    ap.add_argument('--sector', choices=('same', 'mixed'))
    ap.add_argument('--chunk', type=int, default=0)
    ap.add_argument('--nchunks', type=int, default=1)
    ap.add_argument('--tmax', type=int, default=20000)
    ap.add_argument('--chunkdir', default=os.path.join(RESULTS, 'argmax_orbits_chunks'))
    ap.add_argument('--ns', type=int, nargs='+', default=[4, 8, 16])
    ap.add_argument('--sample', type=int, default=10)
    ap.add_argument('--lumped-tmax', type=int, default=6000, dest='lumped_tmax')
    ap.add_argument('--stop', type=float, default=1e-11, help='collapse: stop when max diag < this')
    a = ap.parse_args()
    if a.mode == 'rloc':
        rloc(a)
    elif a.mode == 'argmax':
        assert a.n and a.sector
        run_chunk(a)
    elif a.mode == 'merge':
        merge(a)
    elif a.mode == 'validate':
        validate(a)
    elif a.mode == 'collapse':
        collapse(a)
    elif a.mode == 'report':
        report(a)
