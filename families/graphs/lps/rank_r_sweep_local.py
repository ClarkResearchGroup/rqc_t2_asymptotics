#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
LOCAL COPY of `families/rank_r_sweep.py`, owned by `families/graphs/lps/`.

`families/rank_r_sweep.py` is not production code and is not edited in place;
this file is a fork carrying the changes this session's LPS n=24 run needed,
so the fork and the original can be reconciled later by diffing the two.

    python families/graphs/lps/rank_r_sweep_local.py <n> [family ...] [--k K] [--sector same|mixed|both] [--outdir DIR]
    python families/graphs/lps/rank_r_sweep_local.py --probe <n> [family ...]

Everything below this point through `main` is unchanged from
`families/rank_r_sweep.py` except where marked "LOCAL CHANGE" -- see
"Local changes vs families/rank_r_sweep.py" at the end of this docstring for
the complete list, kept in one place rather than scattered across comments so
a future reconciliation pass has a single checklist.

WHAT MAKES IT GENERAL.  Three things, and each replaces an assumption that
would have hard-coded a family:

1. **The matvec comes from `shared/kernels` via the family's DECLARED
   `LAYER_RULE`**, through `shared.solvers.layer_matvec`, and never from a
   second copy of a layer rule.  Dispatch is on the declared rule, not on the
   shape of `layers(...)`: `[[e1, e2]]`, `[[e1], [e2]]` and `[[[e1]], [[e2]]]`
   are three different operators, two of the three confusions are numerically
   silent (`||dK||_max = 0.81` with the diagonal moving by exactly `0.0`), and
   only the declaration distinguishes them.

2. **`n` is read off the layer spec** (`1 + max site index`), not off the
   argument.  Families do not agree on how size is spelled: `layers(n)` for
   seven of them, `layers(p, r)` for `graphs/lps`, `layers(m)` for
   `graphs/prism`.  A sweep keyed on `n` as an argument name is not general and
   breaks on the next family that lands.

3. **The size arguments come from `routes()`** when `layers(n)` does not
   typecheck: any `routes()` entry carrying a `valid_<something>` list of
   tuples is read as the family's list of legal instances.  `graphs/lps`
   declares `valid_pr = ((5,3), (13,5), ...)` and works without being named
   here.

ADDING A FAMILY NEEDS NO EDIT TO THIS FILE.  It needs the family in
`shared.registry.ACTIVE` with `LAYER_RULE`, `layers` and `routes` -- which is
already the interface `CONVENTIONS.md` section 3 requires of everyone.

WHAT THE ROUTE IS.  `shared.solvers.eigen_model`: `eigsh` on the symmetrised
gauge, `k+1` pairs requested with `ncv` comfortably above `2k`, the stationary
`lam = 1` pair asserted present and dropped so "rank `r`" means `r` DECAYING
modes, then `RankK.truncate(r)` for any `r <= k` off the same vectors.

FOUR GUARDS TRAVEL WITH IT, each for a failure measured on this project:
  * `lam = 1` refused in `RankK.__init__` -- a non-decaying term makes
    `eps_a(T)` flatten to a constant that passes a plateau test;
  * integral `T` in `l1_curve` -- `(-0.3)**200.5` is `nan` and propagates into
    a `T_reach` of `1.0`;
  * `legal_ranks`/`splits_multiplet` -- an `r` that cuts a degenerate
    eigenspace is not an approximation, it is a property of the solver's basis
    (measured movement `2.8e-2`--`1.8e-1` in depth under a rotation inside the
    eigenspace).  **Reported per family, never silently returned;**
  * `depth_error_bound` -- the residual converted into DEPTH units, which is a
    logarithm away from the eigenvalue.

DEPTH UNIT DIFFERS BY LAYER RULE AND IS RECORDED, NOT ASSUMED.  For a family
whose layer is a mixture, one call is one layer and the depth-`T` kernel is a
power.  For `alternating_disjoint` it is not: the depth-`T` kernel is an
ordered product `... K_odd K_even`, so the operator with an eigendecomposition
is the PERIOD, and every depth this route reports for brickwork is **in
periods**.  `steps_per_call` is in every record.

THE PROBE RUNS FIRST AND IS THE POINT.  `--probe` sizes every family without
solving: mixture size, bytes, predicted matvec cost.  A family that cannot be
reached is named with the resource that stops it, before anything allocates --
`shared/budget.py` exists because a killed process reports no reason at all and
the `n` it died at then gets written down as a reach.

Local changes vs families/rank_r_sweep.py
------------------------------------------
1. `K_PAIRS = 8` (was `20`) -- the LPS n=24 job at k=20/ncv=43 was sized at
   ~6-10 GiB per sector; at k=8 the eigsh basis is `~19` vectors instead of
   `43`, cutting the Krylov footprint to ~2.5 GiB. Rank 8 is then the TOP
   rank a solve at this k produces; ranks 1..8 remain available from the
   same solve via `RankK.truncate`, same as before.
2. `NCV = None` module default (was a fixed `43`).  `probe`/`run_one` now
   pass `ncv=None` through to `shared.solvers.eigen_model`, which applies
   its own default `min(N_live, max(2*(k+1)+1, 20))` -- so `ncv` tracks `k`
   instead of being fixed independent of it.  `probe`'s `bytes_krylov`
   estimate uses the same formula with `N_live` upper-bounded by `2**n`
   (a safe overestimate: the true live block is `<= 2**n`), since `probe`
   must size before building the stationary vector.
3. Output is written PER FAMILY, not one file per invocation covering every
   family requested.  `families/rank_r_sweep.py` keys its output file by
   `n` alone, so two families run separately at the same `n` silently
   overwrite each other; this fork writes
   `families/graphs/lps/results/rank_r_sweep_n<n>__<family_tag>.json` (tag
   = the family's registry folder with `/` replaced by `_`), so running
   `path` and `cycle` at the same `n` in one invocation -- or two separate
   invocations -- never collides.
4. `--k K` and `--sector {same,mixed,both}` CLI flags added. `--sector`
   restricts a real run to one sector (default `both`, i.e. the original
   behaviour); `--k` overrides `K_PAIRS` for that invocation without
   editing the file.
5. `code_version` bumped to distinguish this fork's output files from
   `families/rank_r_sweep.py`'s in any downstream comparison.
6. `--outdir DIR` redirects the output file; a single-sector run
   (`--sector same|mixed`) gets a `__<sector>` suffix so it cannot overwrite
   a both-sector file or the other sector's file.
"""

import json
import os
import resource
import sys
import time

import numpy as np

_ROOT = os.path.dirname(os.path.dirname(os.path.dirname(
    os.path.dirname(os.path.abspath(__file__)))))
if _ROOT not in sys.path:
    sys.path.insert(0, _ROOT)

from shared import budget                              # noqa: E402
from shared import kernels as K                        # noqa: E402
from shared import registry as R                       # noqa: E402
from shared import solvers as SV                       # noqa: E402

CODE_VERSION = 'local-1'                                # LOCAL CHANGE (5)
Q = 2
K_PAIRS = 8                                             # LOCAL CHANGE (1)
NCV = None                                              # LOCAL CHANGE (2)
EPS = 1e-3
HERE = os.path.dirname(os.path.abspath(__file__))
RESULTS_DIR = os.path.join(HERE, 'results')             # LOCAL CHANGE (3)

#: Refuse a layer whose mixture is this large rather than enumerating it.
#: `perfect_matching` averages over `(n-1)!!` matchings: 6.5e8 gate sets at
#: `n = 20`.  Its own `routes()` records that the enumeration is removed by a
#: recursion which builds a DENSE `2^n x 2^n` layer matrix (8 TB at `n = 20`)
#: and that no matrix-free apply exists -- so the refusal here is structural,
#: not a gap in this file.
MAX_GATESETS = 4096

#: Seconds allowed for BUILDING one layer spec.  Not a performance knob -- a
#: refusal.  `perfect_matching.layers(20)` enumerates `19!! = 6.5e8` matchings
#: and never returns; probing it without a bound hangs the sweep before a
#: single byte is allocated, which is how a family ends up recorded as
#: "unreachable, reason unknown". `shared.budget.capped` fires inside a pure-
#: Python recursion (SIGALRM between bytecodes), which is exactly what
#: `matchings()` is.
SPEC_SECONDS = 8.0


def build_spec(mod, args):
    """ `mod.layers(*args)` under a hard time cap, so a family whose LAYER SPEC
    is itself intractable says so instead of hanging. """
    with budget.capped(SPEC_SECONDS):
        return mod.layers(*args)


def rss_gib():
    return resource.getrusage(resource.RUSAGE_SELF).ru_maxrss/2**30


def ncv_for(k, n_live_upper):
    """ `shared.solvers.eigen_model`'s own default rule, LOCAL CHANGE (2):
    `min(N_live, max(2*(k+1)+1, 20))`, reproduced here (not imported -- it is
    computed inside `eigen_model` from the true `N_live`, which is not known
    until the stationary vector is built) so `probe`'s budget estimate tracks
    `k` instead of a fixed `NCV`. """
    return min(n_live_upper, max(2*(k + 1) + 1, 20))


# ------------------------------------------------------------ instance lookup
def _valid_lists(mod):
    """ Every `routes()` entry's `valid_<x>` list of argument tuples. """
    out = []
    for spec in mod.routes().values():
        for key, val in spec.items():
            if not key.startswith('valid_'):
                continue
            if (isinstance(val, (list, tuple)) and val
                    and all(isinstance(v, (list, tuple)) for v in val)):
                out.extend(tuple(v) for v in val)
    return out


def instances(mod, n_target):
    """ Argument tuples for which this family's spec has exactly `n_target`
    sites.  Tries the `layers(n)` convention first, then `routes()`.

    Returns `(args_list, available_ns)`: the second is what the family CAN do
    near the target, so a family with no instance at `n_target` reports the
    grid it actually has instead of looking broken.
    """
    kind = SV.LAYER_KIND[mod.LAYER_RULE]
    hits, avail = [], []
    reason = None
    try:
        spec = build_spec(mod, (n_target,))
    except TypeError:
        spec = None                       # wrong arity: not the layers(n) shape
    except budget.CapExceeded:
        spec = None
        reason = (f'building the layer spec did not finish in '
                  f'{SPEC_SECONDS:.0f}s -- the MIXTURE is the cost, not 2^n')
    except Exception:
        spec = None                       # legal arity, illegal value
    if spec is not None:
        got = SV.spec_sites(spec, kind)
        avail.append(got)
        if got == n_target:
            hits.append((n_target,))
    for args in _valid_lists(mod):
        try:
            got = SV.spec_sites(build_spec(mod, args), kind)
        except budget.CapExceeded:
            reason = reason or (f'building the layer spec for args={args} did '
                                f'not finish in {SPEC_SECONDS:.0f}s')
            continue
        except Exception:
            continue
        avail.append(got)
        if got == n_target and args not in hits:
            hits.append(args)
    return hits, sorted(set(avail)), reason


# -------------------------------------------------------------------- probing
def probe(cell, n_target, q=Q, k=K_PAIRS, ncv=NCV):
    """ Size one family at `n_target` WITHOUT solving.  Never allocates `2^n`.
    """
    folder = R.folder(cell)
    rec = dict(family=folder, cell=list(cell), n_target=n_target, q=q,
               reachable=False, reason=None)
    try:
        mod = R.load(cell)
    except Exception as e:
        rec['reason'] = f'{type(e).__name__}: {e}'
        return rec
    rule = mod.LAYER_RULE
    kind = SV.LAYER_KIND.get(rule)
    rec.update(layer_rule=rule, layer_kind=kind)
    if kind is None:
        rec['reason'] = f'layer rule {rule!r} has no declared spec kind'
        return rec
    args_list, avail, why = instances(mod, n_target)
    rec['available_n_near_target'] = avail
    if not args_list:
        rec['reason'] = why or (
            f'no instance at n={n_target}: this family\'s sizes are a discrete '
            f'grid and the nearest available are {avail}')
        return rec
    args = args_list[0]
    spec = build_spec(mod, args)
    n = SV.spec_sites(spec, kind)
    m = SV.mixture_size(spec, kind)
    rec.update(args=list(args), n=n, mixture_size=m,
               steps_per_call=(len(spec) if kind == 'cycle' else 1))
    if m > MAX_GATESETS:
        rec['reason'] = (
            f'the layer averages over {m} gate sets; enumerating it is the '
            f'cost, not 2^n. Refused above {MAX_GATESETS}')
        return rec
    edges_per_call = sum(len(g) for lay in (spec if kind == 'cycle' else [spec])
                         for g in lay)
    rec['edges_per_call'] = edges_per_call
    ncv_est = ncv if ncv is not None else ncv_for(k, 1 << n)  # LOCAL CHANGE (2)
    rec['ncv_est'] = ncv_est
    rec['bytes_krylov'] = ncv_est*(1 << n)*8
    rec['bytes_state'] = 2*(1 << n)*8
    rec['reachable'] = True
    return rec


# ---------------------------------------------------------------------- solve
def probe_row(b, n):
    return format(b, f'0{n}b')


def run_one(cell, n_target, q=Q, sector='same', k=K_PAIRS, ncv=NCV,
            verbose=True):
    """ One `(family, n, sector)`: solve once, report rank `r = 1..k`.

    THE QUERY ROW IS A FIXED, FAMILY-INDEPENDENT PROBE -- the single-zero label
    `1...10` when it is in the live block, else `1...1`.  It is deliberately NOT
    each family's own argmax: this file measures a ROUTE across families, and a
    per-family argmax would mix the route's error with the dominant-label
    question, which is a different cell's work and is family code.
    """
    rec = probe(cell, n_target, q=q, k=k, ncv=ncv)
    rec['sector'] = sector
    if not rec['reachable']:
        if verbose:
            print(f'  {rec["family"]:30s} {sector:5s} REFUSED: {rec["reason"]}')
        return rec
    mod = R.load(cell)
    n = rec['n']
    kind = rec['layer_kind']
    spec = build_spec(mod, tuple(rec['args']))
    budget.predict_bytes(f'{rec["family"]} rank-{k} Krylov (ncv={rec["ncv_est"]})',
                         rec['bytes_krylov'], ns=n)
    matvec, steps = SV.layer_matvec(spec, kind, n, q, sector)
    b = (1 << n) - 2
    if sector == 'same':
        pi = K.stationary(n, q, 'same', int(bin(b).count('1')) & 1)
    else:
        pi = K.stationary(n, q, 'mixed')
        if pi[b] <= 0:
            b = (1 << n) - 1
    t0 = time.perf_counter()
    matvec(pi.copy())
    t_matvec = time.perf_counter() - t0
    rec['t_matvec_s'] = t_matvec
    try:
        t0 = time.perf_counter()
        M = SV.eigen_model(matvec, pi, b, k, ncv=ncv)          # ncv=None -> SV default
        rec['t_solve_s'] = time.perf_counter() - t0
    except Exception as e:
        rec.update(reachable=False,
                   reason=f'solve failed: {type(e).__name__}: {e}')
        if verbose:
            print(f'  {rec["family"]:30s} {sector:5s} SOLVE FAILED: '
                  f'{type(e).__name__}: {str(e)[:80]}')
        return rec
    lam, resid = M.leading()
    legal = M.legal_ranks()
    rec.update(
        approximate=True,
        approximate_because='the moment operator is replaced by its top-r '
                            'eigenpairs; exact only for the retained subspace',
        b=probe_row(b, n), k=k, ncv=rec['ncv_est'], r_max=len(M.lam),
        steps_per_call=steps,
        depth_unit=('periods (%d layers each)' % steps if steps > 1
                    else 'layers'),
        lam=[float(x) for x in M.lam],
        resid=[float(x) for x in M.resid],
        max_resid=float(M.resid.max()),
        converged_at_1e_9=M.converged_rank(1e-9),
        legal_ranks=legal,
        illegal_ranks=[r for r in range(1, len(M.lam) + 1) if r not in legal],
        lam_leading=lam, resid_leading=resid,
        depth_error_bound=M.depth_error_bound(EPS),
        eps=EPS,
        T_reach_by_r={},
        peak_rss_gib=rss_gib(), load=os.getloadavg()[0])
    for r in legal:
        rec['T_reach_by_r'][str(r)] = SV.depth_to_reach_model(
            M.truncate(r), EPS)
    if verbose:
        Tr = rec['T_reach_by_r'].get(str(len(M.lam)))
        print(f'  {rec["family"]:30s} {sector:5s} n={n:3d} mix={rec["mixture_size"]:4d} '
              f'matvec={t_matvec*1e3:8.1f}ms solve={rec["t_solve_s"]:6.1f}s '
              f'maxresid={rec["max_resid"]:.1e} legal r: '
              f'{len(legal)}/{len(M.lam)}  T({EPS:g})={Tr if Tr is None else round(Tr, 1)} '
              f'{rec["depth_unit"]}')
    return rec


def _family_tag(folder):
    """ LOCAL CHANGE (3): a filesystem-safe tag for the per-family output
    file, e.g. `graphs/path` -> `graphs_path`. """
    return folder.replace('/', '_')


def main(argv):
    if len(argv) < 2:
        print(__doc__)
        return 2
    args = argv[1:]
    probe_only = False
    k = K_PAIRS
    sector_filter = 'both'                              # LOCAL CHANGE (4)
    outdir = RESULTS_DIR                                # LOCAL CHANGE (6)
    positional = []
    i = 0
    while i < len(args):
        a = args[i]
        if a == '--probe':
            probe_only = True
        elif a == '--k':
            i += 1
            k = int(args[i])
        elif a == '--outdir':
            i += 1
            outdir = os.path.abspath(args[i])
        elif a == '--sector':
            i += 1
            sector_filter = args[i]
            if sector_filter not in ('same', 'mixed', 'both'):
                raise ValueError(f'--sector must be same|mixed|both, got '
                                 f'{sector_filter!r}')
        else:
            positional.append(a)
        i += 1
    n_target = int(positional[0])
    names = positional[1:]
    cells = ([R.translate(x) for x in names] if names
             else sorted(R.active(), key=R.folder))
    sectors = ('same', 'mixed') if sector_filter == 'both' else (sector_filter,)
    t0 = time.time()
    rows_by_family = {}                                  # LOCAL CHANGE (3)
    print(f'=== rank-r sweep (local), n = {n_target}, q = {Q}, k = {k}, '
          f'ncv = eigen_model default, load {os.getloadavg()[0]:.1f} ===')
    for cell in cells:
        folder = R.folder(cell)
        rows_by_family.setdefault(folder, [])
        if probe_only:
            r = probe(cell, n_target, k=k)
            rows_by_family[folder].append(r)
            tag = 'ok' if r['reachable'] else f'REFUSED: {r["reason"]}'
            extra = ''
            if r['reachable']:
                extra = (f'mix={r["mixture_size"]:5d} edges/call='
                         f'{r["edges_per_call"]:4d} ncv={r["ncv_est"]:3d} '
                         f'krylov={r["bytes_krylov"]/2**30:5.2f}GiB')
            print(f'  {r["family"]:30s} {extra}  {tag}')
        else:
            for sector in sectors:
                rows_by_family[folder].append(run_one(cell, n_target, sector=sector, k=k))
    written = []
    for folder, rows in rows_by_family.items():
        out = dict(generated_by='families/graphs/lps/rank_r_sweep_local.py',
                   code_version=CODE_VERSION, q=Q, n_target=n_target,
                   k=k, ncv='eigen_model default: min(N_live, max(2*(k+1)+1, 20))',
                   eps=EPS, approximate=True,
                   probe_only=probe_only,
                   eps_unit='2*TVD (l1 over the whole row)',
                   error_unit='relative depth error at eps, |T_r - T_exact|/T_exact',
                   cost_seconds=time.time() - t0,
                   load_at_start=os.getloadavg(), rows=rows)
        os.makedirs(outdir, exist_ok=True)
        p = os.path.join(outdir, f'rank_r_sweep_n{n_target}'
                         + ('__probe' if probe_only else '')
                         + f'__{_family_tag(folder)}'
                         + ('' if sector_filter == 'both'
                            else f'__{sector_filter}') + '.json')
        with open(p, 'w') as f:
            json.dump(out, f, indent=1)
        written.append(p)
    for p in written:
        print(f'wrote {p}')
    print(f'({time.time() - t0:.2f}s total)')
    return 0


if __name__ == '__main__':
    raise SystemExit(main(sys.argv))
