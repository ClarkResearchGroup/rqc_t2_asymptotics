#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
The rank-`k` Krylov route on `graphs/path` and `graphs/cycle`: gate, and reach.

WHY THESE TWO FAMILIES.  They are the thinnest columns on the board
(`path` 10, `cycle` 24 against `perfect_matching` 4096), and the limit is
STRUCTURAL: dihedral/reflection symmetry only, so the `2^n`-collapsing orbit
reduction `graphs/complete` and `graphs/star` run on does not exist here.  The
only exact route is "propagate one deviation row", which is `O(T n 2^n)` and
**linear in the depth**; the depths these notions are read at are
`Theta(n log n)` weak and `Theta(n^2)` strong, so the 120 s cap binds on `T`
before it binds on `2^n`.  `shared/solvers.py` removes the `T`.

EVERY NUMBER THIS FILE WRITES IS APPROXIMATE AND SAYS SO.  The JSON carries
`approximate: true`, the `k` used, the gate against the exact route on the
overlap, and the error **in depth units** -- because a rank-`k` eigenvalue error
and a depth error differ by a logarithm and that conversion has already caused
one defect on this project.

STAGES, SEPARATELY RUNNABLE, because no single invocation may approach the cap:

  gate       rank-`k` against `exact_l1_curve` on the overlap, in depth units.
  deflation  the stationary-deflation guard, shown FIRING.
  gauge      the symmetric-gauge ordering (`sym`) against the `pi^{-1}` route (`row`).
  selection  the leading-EXCITED-mode correction, shown mattering.
  reach      timings and memory at one `n`, for the reach table.
  assemble   collect the stage outputs already on disk into the results JSON.

Usage:  python rank_k_reach.py <stage> [family] [n ...]
"""

import json
import os
import resource
import sys
import time

import numpy as np

_ROOT = os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
if _ROOT not in sys.path:
    sys.path.insert(0, _ROOT)

from shared import budget                          # noqa: E402
from shared import kernels as K                    # noqa: E402
from shared import solvers as SV                   # noqa: E402
from families.graphs.path import ensemble as path_ensemble    # noqa: E402
from families.graphs.cycle import ensemble as cycle_ensemble  # noqa: E402

CODE_VERSION = 1
EPS_TARGETS = (1e-1, 1e-2, 1e-3)
HERE = os.path.dirname(os.path.abspath(__file__))

ENSEMBLES = {'path': path_ensemble, 'cycle': cycle_ensemble}


def rss_gib():
    return resource.getrusage(resource.RUSAGE_SELF).ru_maxrss/2**30


def query_label(n):
    """ `1...10` -- the `additive_strong` argmax on `graphs/path`
    (`families/graphs/path/README.md`, dominant-label table) and one of the two
    single-zero labels on `graphs/cycle`.  Fixed here rather than swept: this
    file measures a ROUTE, and sweeping the query would mix the route's error
    with the argmax question, which is a different family's work. """
    return (1 << n) - 2


def setup(family, n, q, sector):
    """ `(pi, matvec)` for one instance.  The layer rule comes from the family's
    own `ensemble.layers`, never rebuilt here: a layer specified as a flat edge
    list rather than a list of gate SETS is numerically silent and off by a
    factor rising to 64 in the readout (`shared.kernels`). """
    ens = ENSEMBLES[family]
    if ens.LAYER_RULE != 'edge_averaged':
        raise ValueError(f'{family} is not edge_averaged')
    b = query_label(n)
    if sector == 'same':
        pi = K.stationary(n, q, 'same', int(bin(b).count('1')) & 1)
    elif sector == 'mixed':
        pi = K.stationary(n, q, 'mixed')
    else:
        raise ValueError(sector)
    gatesets = ens.layers(n)

    def matvec(w):
        S = w.reshape((2,)*n)
        out = np.empty_like(S)
        K.apply_layer(S, gatesets, q, sector, out=out)
        return out.reshape(-1)

    return pi, matvec, b


# --------------------------------------------------------------------- gate
def stage_gate(family, ns=(8, 10, 12), qs=(2, 3), sectors=('same', 'mixed'),
               ks=(10, 20, 40, 80), verbose=True):
    """ THE GATE: rank-`k` against the exact propagation route on the overlap,
    read in DEPTH UNITS at each of `EPS_TARGETS`, by ONE `depth_to_reach`
    applied to both curves so a difference cannot be a readout artefact.

    The exact curve is computed to a depth generous enough to cross `1e-3`; if
    it does not, that `(n, q, sector)` is skipped rather than reported against a
    truncated reference.
    """
    rows = []
    for sector in sectors:
        for q in qs:
            for n in ns:
                pi, mv, b = setup(family, n, q, sector)
                tmax = int(80*n*np.log(max(n, 3))) + 800
                t0 = time.perf_counter()
                Tx, Ex = SV.exact_l1_curve(mv, pi, b, tmax)
                t_exact = time.perf_counter() - t0
                d_ex = {t: SV.depth_to_reach(Tx, Ex, t) for t in EPS_TARGETS}
                if d_ex[min(EPS_TARGETS)] is None:
                    if verbose:
                        print(f'  {family} n={n} q={q} {sector}: exact curve '
                              f'did not cross {min(EPS_TARGETS):g} by T={tmax}'
                              f' -- skipped, not reported against a truncated '
                              f'reference')
                    continue
                for k in ks:
                    if k >= int((pi > 0).sum()):
                        continue
                    t0 = time.perf_counter()
                    M = SV.rank_k(mv, pi, b, k, gauge='sym')
                    t_k = time.perf_counter() - t0
                    Ek = M.l1_curve(Tx)
                    lam, _ = M.leading()
                    rec = dict(family=family, n=n, q=q, sector=sector, k=k,
                               lam_leading=lam,
                               lam_ritz_max=float(M.lam[0]),
                               depth_error_bound=M.depth_error_bound(1e-3),
                               t_exact_s=t_exact, t_rank_k_s=t_k)
                    for t in EPS_TARGETS:
                        dk = SV.depth_to_reach(Tx, Ek, t)
                        rec[f'T_exact@{t:g}'] = d_ex[t]
                        rec[f'T_rank{k}@{t:g}'] = dk
                        rec[f'depth_rel_err@{t:g}'] = (
                            None if dk is None or d_ex[t] is None
                            else abs(dk - d_ex[t])/d_ex[t])
                    rows.append(rec)
                    if verbose:
                        errs = '  '.join(
                            f'{rec[f"depth_rel_err@{t:g}"]:.2e}'
                            if rec[f'depth_rel_err@{t:g}'] is not None else '  --   '
                            for t in EPS_TARGETS)
                        print(f'  {family} n={n:2d} q={q} {sector:5s} k={k:3d} '
                              f'lam={lam:.9f} depth rel err @1e-1/1e-2/1e-3: '
                              f'{errs}   bound={rec["depth_error_bound"]:.2e}')
    return rows


# ---------------------------------------------------------------- deflation
def stage_deflation(family, n=10, q=2, ks=(60,), verbose=True):
    """ THE GUARD, SHOWN FIRING (house rule: a guard demonstrates itself in the
    commit that adds it, or is marked unvalidated).

    Without the stationary deflation, roundoff reintroduces the `pi` component
    that `w_0` is orthogonal to exactly, Lanczos returns a Ritz value of `1.0`,
    and `1.0**T = 1.0` -- so the reconstructed `eps_a(T)` FLATTENS TO A CLEAN
    CONSTANT at large `T` and passes a plateau test.  That is the failure
    `PATTERN.md` 0.6 item 6 is about, arriving through a different door.
    """
    rows = []
    deep = np.array([2000, 5000, 20000])
    for sector in ('same', 'mixed'):
        pi, mv, b = setup(family, n, q, sector)
        for k in ks:
            off = SV.rank_k(mv, pi, b, k, gauge='sym', deflate=False)
            on = SV.rank_k(mv, pi, b, k, gauge='sym', deflate=True)
            rec = dict(family=family, n=n, q=q, sector=sector, k=k,
                       lam_max_no_deflation=float(off.lam[0]),
                       lam_max_with_deflation=float(on.lam[0]),
                       deep_T=deep.tolist(),
                       eps_a_no_deflation=[float(x) for x in off.l1_curve(deep)],
                       eps_a_with_deflation=[float(x) for x in on.l1_curve(deep)])
            rec['guard_fired'] = bool(
                abs(rec['lam_max_no_deflation'] - 1.0) < 1e-9
                and abs(rec['lam_max_with_deflation'] - 1.0) > 1e-6)
            rows.append(rec)
            if verbose:
                print(f'  {family} n={n} q={q} {sector:5s} k={k}: lam_max '
                      f'{rec["lam_max_no_deflation"]:.12f} (off) vs '
                      f'{rec["lam_max_with_deflation"]:.12f} (on); deep eps_a '
                      f'{rec["eps_a_no_deflation"][-1]:.3e} (off, FLAT) vs '
                      f'{rec["eps_a_with_deflation"][-1]:.3e} (on)  '
                      f'{"FIRED" if rec["guard_fired"] else "did not fire"}')
    return rows


# -------------------------------------------------------------------- gauge
def stage_gauge(family, ns=(8, 10, 12), qs=(2, 3, 5), k=40, verbose=True):
    """ The symmetric-gauge ordering -- Lanczos on the symmetric gauge, similarity applied
    ONCE to the `k` Ritz vectors, depth taken on the `k` eigenvalues afterwards
    -- against the `pi^{-1}`-inner-product route that never forms `D^{+-1/2}`
    at all.  Reported with `sqrt(pi_max/pi_min)`, which is the number people
    reach for, and with the `l1` reconstruction floor, which is the one that is
    actually about this readout.
    """
    rows = []
    for sector in ('same', 'mixed'):
        for q in qs:
            for n in ns:
                pi, mv, b = setup(family, n, q, sector)
                Ms = SV.rank_k(mv, pi, b, k, gauge='sym')
                Mr = SV.rank_k(mv, pi, b, k, gauge='row')
                ls, lr = Ms.leading()[0], Mr.leading()[0]
                Ts = np.arange(1, 4001)
                Es, Er = Ms.l1_curve(Ts), Mr.l1_curve(Ts)
                ds = SV.depth_to_reach(Ts, Es, 1e-3)
                dr = SV.depth_to_reach(Ts, Er, 1e-3)
                rec = dict(family=family, n=n, q=q, sector=sector, k=k,
                           kappa_sqrt_pimax_over_pimin=SV.gauge_condition_number(pi),
                           l1_reconstruction_floor=SV.l1_reconstruction_floor(pi, b),
                           lam_sym=ls, lam_row=lr,
                           T_sym=ds, T_row=dr,
                           depth_disagreement=(None if ds is None or dr is None
                                               else abs(ds - dr)/ds))
                rows.append(rec)
                if verbose:
                    dd = rec['depth_disagreement']
                    print(f'  {family} n={n:2d} q={q:2d} {sector:5s} '
                          f'kappa={rec["kappa_sqrt_pimax_over_pimin"]:9.2e} '
                          f'l1floor={rec["l1_reconstruction_floor"]:8.1e} '
                          f'sym/row depth disagreement '
                          f'{"n/a" if dd is None else f"{dd:.2e}"}')
    return rows


# ---------------------------------------------------------------- selection
def stage_selection(family, ns=(10, 12, 14, 16), q=2, k=120, verbose=True):
    """ The largest Ritz value against the largest EXCITED one, with the exact
    propagation rate beside both.

    On `graphs/cycle` same-sign these are DIFFERENT NUMBERS and the difference
    is `13%` in depth; on `graphs/path` same-sign they coincide.  A route that
    reads `lam.max()` is therefore right on one of these two families and wrong
    on the other, with nothing in the output saying which.
    """
    rows = []
    for sector in ('same', 'mixed'):
        for n in ns:
            pi, mv, b = setup(family, n, q, sector)
            M = SV.rank_k(mv, pi, b, k, gauge='sym')
            i = M.leading_index()
            w = M.weights()
            lam_max, lam_lead = float(M.lam[0]), float(M.lam[i])
            rate = (np.log(1.0/lam_lead)/np.log(1.0/lam_max) - 1.0
                    if 0 < lam_max < 1 and 0 < lam_lead < 1 else None)
            rec = dict(family=family, n=n, q=q, sector=sector, k=k,
                       lam_ritz_max=lam_max, weight_on_lam_max=float(w[0]),
                       lam_leading_excited=lam_lead,
                       weight_on_lam_leading=float(w[i]),
                       leading_index=i,
                       depth_error_if_lam_max_used=rate)
            rows.append(rec)
            if verbose:
                r = rec['depth_error_if_lam_max_used']
                shown = 'n/a' if r is None else f'{r:.2%}'
                print(f'  {family} n={n:2d} {sector:5s} lam_max={lam_max:.9f} '
                      f'(weight {w[0]:.1e})  lam_leading={lam_lead:.9f} '
                      f'(weight {w[i]:.1e})  depth error if lam_max used: '
                      f'{shown}')
    return rows


# -------------------------------------------------------------------- reach
def stage_reach(family, n, q=2, sector='same', k=40, verbose=True):
    """ One `(family, n, sector)`: cost of the rank-`k` route, cost of the exact
    route to the SAME readout, and the memory both need.  One `n` per
    invocation, because the point of the exercise is that a single script stays
    under the cap.
    """
    pi, mv, b = setup(family, n, q, sector)
    N = int((pi > 0).sum())
    budget.predict_bytes(f'rank_k(k={k}) Krylov basis + Ritz vectors',
                         2*k*(1 << n)*8, ns=n)
    t0 = time.perf_counter()
    v = mv(pi.copy())
    t_matvec = time.perf_counter() - t0
    del v
    t0 = time.perf_counter()
    M = SV.rank_k(mv, pi, b, k, gauge='sym')
    t_lanczos = time.perf_counter() - t0
    lam, resid = M.leading()
    t0 = time.perf_counter()
    T_reach = SV.depth_to_reach_model(M, 1e-3)
    t_readout = time.perf_counter() - t0
    rec = dict(family=family, n=n, q=q, sector=sector, k=k, N_live=N,
               t_matvec_s=t_matvec, t_lanczos_s=t_lanczos,
               t_depth_readout_s=t_readout,
               lam_leading=lam, resid=resid,
               T_reach_1e_3=T_reach,
               depth_error_bound=M.depth_error_bound(1e-3),
               t_exact_route_projected_s=(None if T_reach is None
                                          else T_reach*t_matvec),
               bytes_rank_k=2*k*(1 << n)*8,
               bytes_exact_route=2*(1 << n)*8,
               peak_rss_gib=rss_gib(),
               load_at_start=os.getloadavg()[0])
    if verbose:
        print(f'  {family} n={n} {sector} k={k}: matvec {t_matvec*1e3:.1f} ms, '
              f'lanczos {t_lanczos:.2f} s, depth readout {t_readout:.2f} s, '
              f'T_reach(1e-3) = {T_reach}, exact route would need '
              f'{rec["t_exact_route_projected_s"]:.1f} s, '
              f'rank-k memory {rec["bytes_rank_k"]/2**30:.2f} GiB vs exact '
              f'{rec["bytes_exact_route"]/2**30:.3f} GiB, peak RSS '
              f'{rec["peak_rss_gib"]:.2f} GiB, load {rec["load_at_start"]:.1f}')
    return [rec]


STAGES = {'gate': stage_gate, 'deflation': stage_deflation,
          'gauge': stage_gauge, 'selection': stage_selection,
          'reach': stage_reach}


def _out(family, stage):
    return os.path.join(HERE, f'rank_k_reach_{family}__{stage}.json')


def main(argv):
    if len(argv) < 2 or argv[1] not in STAGES and argv[1] != 'assemble':
        print(__doc__)
        print('stages:', ', '.join(sorted(STAGES)) + ', assemble')
        return 2
    stage = argv[1]
    family = argv[2] if len(argv) > 2 else 'path'
    if family not in ENSEMBLES:
        raise SystemExit(f'family is one of {sorted(ENSEMBLES)}, got {family}')
    t0 = time.time()
    if stage == 'assemble':
        return assemble(family)
    kw = {}
    if stage == 'reach':
        kw['n'] = int(argv[3])
        if len(argv) > 4:
            kw['sector'] = argv[4]
    print(f'=== {stage}  {family} ===')
    rows = STAGES[stage](family, **kw)
    path = _out(family, stage)
    existing = []
    if stage == 'reach' and os.path.exists(path):
        existing = json.load(open(path))['rows']
        key = ('n', 'sector', 'k', 'q')
        seen = {tuple(r[c] for c in key) for r in rows}
        existing = [r for r in existing if tuple(r[c] for c in key) not in seen]
    with open(path, 'w') as f:
        json.dump(dict(stage=stage, family=family,
                       generated_by='families/graphs/rank_k_reach.py',
                       code_version=CODE_VERSION,
                       cost_seconds=time.time() - t0,
                       load_at_start=os.getloadavg(),
                       rows=existing + rows), f, indent=1)
    print(f'wrote {path}  ({time.time() - t0:.2f}s)')
    return 0


def assemble(family):
    """ Collect whichever stage files exist into one results record.  Refuses to
    write a record with no gate in it: an approximate number whose gate against
    the exact route is missing is exactly the number that cannot be told apart
    from exact data. """
    parts = {}
    for stage in STAGES:
        p = _out(family, stage)
        if os.path.exists(p):
            parts[stage] = json.load(open(p))
    if 'gate' not in parts:
        raise SystemExit(
            'refusing to assemble: no gate stage on disk. Run '
            f'`rank_k_reach.py gate {family}` first -- an approximate curve '
            'recorded without its gate against the exact route is a number '
            'that cannot be told apart from exact data, which is worse than '
            'no number.')
    gate = parts['gate']['rows']
    worst = {}
    for t in EPS_TARGETS:
        for k in sorted({r['k'] for r in gate}):
            e = [r[f'depth_rel_err@{t:g}'] for r in gate
                 if r['k'] == k and r[f'depth_rel_err@{t:g}'] is not None]
            if e:
                worst[f'k={k}@{t:g}'] = max(e)
    out = dict(
        family=f'graphs/{family}', sector='same+mixed', notion='additive_*',
        route='rank_k_krylov_sym_gauge',
        approximate=True,
        approximate_because=(
            'the moment operator is replaced by its rank-k Krylov (Lanczos) '
            'compression in the symmetrised gauge. Exact only for T < k; an '
            'approximation at every larger depth, which is every depth these '
            'notions are read at.'),
        status='[V]',
        eps_unit='2*TVD (l1 over the whole row, the diamond-norm distance)',
        depth_unit='layers; one layer is ONE gate on graphs/* (PATTERN.md 0.7), '
                   'so T equals the circuit-size variable s and T/n is gates '
                   'per site',
        eps_targets=list(EPS_TARGETS),
        worst_depth_rel_err_vs_exact_on_overlap=worst,
        tolerance='see worst_depth_rel_err_vs_exact_on_overlap; there is no '
                  'single tolerance, the error is a function of k and n',
        generated_by='families/graphs/rank_k_reach.py',
        code_version=CODE_VERSION,
        stages={s: parts[s]['rows'] for s in parts},
        cost_seconds=sum(parts[s]['cost_seconds'] for s in parts),
    )
    p = os.path.join(HERE, f'rank_k_reach_{family}.json')
    with open(p, 'w') as f:
        json.dump(out, f, indent=1)
    print(f'wrote {p}')
    for kk, v in sorted(worst.items()):
        print(f'  worst depth rel err vs exact, {kk}: {v:.3e}')
    return 0


if __name__ == '__main__':
    raise SystemExit(main(sys.argv))
