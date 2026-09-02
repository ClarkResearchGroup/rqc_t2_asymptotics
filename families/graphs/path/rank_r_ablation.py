#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
Rank `r = 1..20` on `graphs/path`, from ONE converged eigensolve, against the
exact curve and against this family's own asymptotic form.

WHY THIS FILE EXISTS, AND IT IS A CORRECTION.  `shared/solvers.py::rank_k(k)`
builds a `k`-step Krylov space and keeps ALL `k` Ritz pairs.  A `k`-step
Lanczos run converges roughly the outer `k/2`; the interior Ritz values are
still moving, and they are exactly the levels still contributing at the depth
an `l1` readout crosses `1e-3`.  So `rank_k(k=20)` was never "rank 20" -- it
was about ten converged pairs plus ten unconverged directions.  ARPACK's own
default `ncv = 2k+1` exists for precisely this distinction.

Measured cost of the conflation, `n = 10`, same-sign, query row `10...01`,
relative depth error at `eps = 1e-3`:

    rank_k(k=20), Krylov dim 20, all pairs kept   2.41e-02
    eigsh k=20 ncv=41, r = 20                     9.4e-13

Eleven orders, from the same `k`.  **And it retires the explanation that went
with the old number**: "the same-sign sector needs `k ~ n^{1.5}` because its
top of spectrum is a continuum with gap `Theta(n^-3)`" was a statement about
Krylov CONVERGENCE, not about how many LEVELS the readout needs, and the two
were being reported as one number.  The level count is measured here and it is
small.

THE ROUTE.  `scipy.sparse.linalg.eigsh` on the symmetric gauge -- not a
hand-rolled Lanczos, because ARPACK does implicit restarts, selective
reorthogonalisation and per-pair convergence testing.  **`k + 1 = 21` pairs
are requested, the stationary `lam = 1` pair is asserted present (exactly one,
to `1e-12`) and DROPPED, and 20 decaying modes are kept.**  Asking for 20 and
dropping one would make "rank 20" silently mean rank 19, which is the axis the
whole ablation is read on.  Letting ARPACK find the unit mode rather than
deflating it inside the matvec is Daniel's call and measured no slower; the
two routes agree to `5.7e-15` in every eigenvalue. One solve per
`(n, sector)`; every `r` is a slice of the same 20 vectors.

THE QUERY ROW IS THE ROW THE NOTION IS READ AT, not a convenient one.  The
`l1` readout `eps_a = sum_a |w|` IS the `additive_*` notion, so:
  same-sign -> `additive_weak`, argmax `10...01`, even parity
  mixed     -> `additive_strong`, argmax `1...10`
Both taken from `deliverables.amplitudes` / this family's dominant-label table,
not chosen here.  Comparing a rank-`r` curve at one row against a form whose
amplitude is a max over a different row would price the truncation and the
argmax together.

THE CHECK ONLY THIS FAMILY ALLOWS.  The whole same-sign spectrum is closed
form -- the `2^{n-1}` subset sums `1 - sum_{k in S} e_k`,
`e_k = (1 - 2c cos(k pi/n))/(n-1)` -- so `stage_closed_form` checks all 20
eigsh eigenvalues against it, and the ONE-WALL eigenvectors against
`wall_form.u_dense`.  **The multi-wall eigenvectors are NOT in closed form on
this family** (`README.md`: "the vectors are Slater determinants and only the
one-particle ones are written out here"), and the two-wall levels interleave
from the fourth level down, so a closed-form rank-`r` truncation exists only
for `r <= r_onewall(n)`, which the stage reports rather than assumes.  Above
that the gold standard is a dense `eigh` on the parity block, which is what
`stage_dense_gate` runs.

Stages, separately runnable, none near the 120 s cap:

  solve       the eigensolve itself: 20 pairs, per-pair residual, converged count
  sweep       r = 1..20 depth error vs the exact curve, both sectors
  form        this family's asymptotic form's OWN depth error, recomputed
  closed      eigenvalues and one-wall eigenvectors against the closed forms
  dense       eigsh rank-r against a dense `eigh` rank-r on the parity block
  assemble    collect into results/rank_r_ablation.json

Usage:  python rank_r_ablation.py <stage> [n ...]
"""

import json
import os
import sys
import time

import numpy as np

_ROOT = os.path.dirname(os.path.dirname(os.path.dirname(
    os.path.dirname(os.path.abspath(__file__)))))
if _ROOT not in sys.path:
    sys.path.insert(0, _ROOT)

from shared import kernels as K                          # noqa: E402
from shared import solvers as SV                         # noqa: E402
from families.graphs.path import ensemble as ensemble    # noqa: E402
from families.graphs.path import wall_form as WF         # noqa: E402
from families.graphs.path import asymptotics as AS       # noqa: E402
from families.graphs.path import deliverables as DL      # noqa: E402

CODE_VERSION = 1
Q = 2
NS = (8, 10, 12, 14, 16)
K_PAIRS = 20        # DECAYING modes kept; k+1 = 21 are requested
NCV = 43            # comfortably above 2(k+1); ARPACK's own default is 2k+1
EPS = 1e-3
HERE = os.path.dirname(os.path.abspath(__file__))
RESULTS = os.path.join(HERE, 'results')

#: which notion each sector's `l1` readout IS.  `eps_a = sum_a |w|` is `2*TVD`,
#: the additive notion, in both sectors; the weak/strong split is the sector.
NOTION = {'same': 'additive_weak', 'mixed': 'additive_strong'}


def query_row(n, sector):
    """ `(b, parity)`: the label the notion's amplitude is attained at.

    Same-sign: `deliverables.amplitudes(...)['additive_weak']` -- its argmax
    and its parity, so the row and the form refer to the same object.
    Mixed: the `additive_strong` argmax `1...10` from the dominant-label table.
    """
    if sector == 'same':
        d = DL.amplitudes(n, Q, weak_only=True)['additive_weak']
        return int(d['argmax'], 2), int(d['parity'])
    return (1 << n) - 2, None


def setup(n, sector):
    b, p = query_row(n, sector)
    pi = (K.stationary(n, Q, 'same', p) if sector == 'same'
          else K.stationary(n, Q, 'mixed'))
    gatesets = ensemble.layers(n)

    def matvec(w):
        S = w.reshape((2,)*n)
        out = np.empty_like(S)
        K.apply_layer(S, gatesets, Q, sector, out=out)
        return out.reshape(-1)

    return pi, matvec, b, p


# --------------------------------------------------------------------- solve
def stage_solve(ns=NS, verbose=True):
    """ The eigensolve, and HOW MANY OF THE 20 ARE ACTUALLY CONVERGED.

    The residual reported is measured (`||S v - lam v||`, one extra matvec per
    pair), not ARPACK's internal estimate, and it is converted into depth units
    -- `resid/(lam ln(1/lam))` -- because that is the unit the plot is in and a
    residual and a depth error differ by a logarithm.
    """
    rows = []
    for sector in ('same', 'mixed'):
        for n in ns:
            pi, mv, b, p = setup(n, sector)
            t0 = time.perf_counter()
            M = SV.eigen_model(mv, pi, b, K_PAIRS, ncv=NCV)
            dt = time.perf_counter() - t0
            depth_cost = [float(r/(l*np.log(1.0/l))) if 0 < l < 1 else None
                          for l, r in zip(M.lam, M.resid)]
            rec = dict(n=n, q=Q, sector=sector, k=K_PAIRS, ncv=NCV,
                       b=format(b, f'0{n}b'), parity=p,
                       pairs_requested=K_PAIRS + 1,
                       pairs_kept_decaying=len(M.lam),
                       unit_mode='asserted present, exactly one, dropped',
                       lam=[float(x) for x in M.lam],
                       resid=[float(x) for x in M.resid],
                       resid_in_depth_units=depth_cost,
                       max_resid=float(M.resid.max()),
                       converged_at_1e_6=M.converged_rank(1e-6),
                       converged_at_1e_9=M.converged_rank(1e-9),
                       solve_seconds=dt)
            rows.append(rec)
            if verbose:
                print(f'  n={n:2d} {sector:5s} b={rec["b"]}  '
                      f'{K_PAIRS + 1} requested / {len(M.lam)} decaying kept in '
                      f'{dt:5.2f}s  max||Sv-lam v||={rec["max_resid"]:.2e}  '
                      f'converged (depth 1e-9): {rec["converged_at_1e_9"]}/20')
    return rows


# --------------------------------------------------------------------- sweep
def stage_sweep(ns=NS, verbose=True):
    """ `r = 1..20` from ONE solve per `(n, sector)`, against the exact curve.
    """
    rows = []
    for sector in ('same', 'mixed'):
        for n in ns:
            pi, mv, b, p = setup(n, sector)
            tmax = int(30*n*np.log(n)) + 600
            t0 = time.perf_counter()
            T, E = SV.exact_l1_curve(mv, pi, b, tmax)
            t_exact = time.perf_counter() - t0
            d_ex = SV.depth_to_reach(T, E, EPS)
            if d_ex is None:
                print(f'  n={n} {sector}: exact curve did not cross {EPS:g} by '
                      f'T={tmax} -- skipped rather than reported against a '
                      f'truncated reference')
                continue
            M = SV.eigen_model(mv, pi, b, K_PAIRS, ncv=NCV)
            errs, Ts = [], []
            for r in range(1, K_PAIRS + 1):
                dr = SV.depth_to_reach(T, M.truncate(r).l1_curve(T), EPS)
                Ts.append(dr)
                errs.append(None if dr is None else abs(dr - d_ex)/d_ex)
            splits = [bool(M.splits_multiplet(r))
                      for r in range(1, K_PAIRS + 1)]
            rec = dict(n=n, q=Q, sector=sector, notion=NOTION[sector],
                       b=format(b, f'0{n}b'), eps=EPS,
                       T_exact=d_ex, T_rank=Ts, depth_rel_err=errs,
                       #: True where the cut goes THROUGH a degenerate
                       #: eigenspace. Such an `r` is basis-dependent and its
                       #: error is not a number -- measured disagreement
                       #: between ARPACK and dense `eigh` up to 1.5e-1 in
                       #: depth (stage_dense). Plotted open, not filled.
                       splits_multiplet=splits,
                       legal_ranks=M.legal_ranks(),
                       max_resid=float(M.resid.max()),
                       converged_at_1e_9=M.converged_rank(1e-9),
                       t_exact_seconds=t_exact)
            rows.append(rec)
            if verbose:
                shown = '  '.join(
                    f'r{r}{"*" if splits[r-1] else ""}={errs[r-1]:.2e}'
                    for r in (1, 2, 3, 5, 10, 20))
                print(f'  n={n:2d} {sector:5s} T_exact={d_ex:8.2f}  {shown}'
                      f'   (* = cut splits a multiplet, error is not a number)')
    return rows


# ---------------------------------------------------------------------- form
def stage_form(ns=NS, verbose=True):
    """ This family's asymptotic form's OWN relative depth error at `eps`,
    recomputed here rather than carried in.

    `asymptotics.depth_row` is `ln(A/eps)/(-ln lam_1)` with `lam_1` closed-form
    EXACT (`spectrum.py`), so the only approximation in it is the amplitude.
    The reference is the exact `l1` curve at the SAME row the amplitude is
    attained at -- `stage_sweep`'s reference, by construction.
    """
    rows = []
    for sector in ('same', 'mixed'):
        for n in ns:
            pi, mv, b, p = setup(n, sector)
            tmax = int(30*n*np.log(n)) + 600
            T, E = SV.exact_l1_curve(mv, pi, b, tmax)
            d_ex = SV.depth_to_reach(T, E, EPS)
            if d_ex is None:
                continue
            d_form = AS.depth_row(n, Q, EPS, NOTION[sector])
            rec = dict(n=n, q=Q, sector=sector, notion=NOTION[sector],
                       b=format(b, f'0{n}b'), eps=EPS,
                       T_exact=d_ex, T_form=d_form,
                       depth_rel_err=abs(d_form - d_ex)/d_ex,
                       route='asymptotics.depth_row = ln(A/eps)/(-ln lam_1), '
                             'lam_1 closed-form exact')
            rows.append(rec)
            if verbose:
                print(f'  n={n:2d} {sector:5s} {NOTION[sector]:16s} '
                      f'T_form={d_form:8.2f} T_exact={d_ex:8.2f}  '
                      f'rel err={rec["depth_rel_err"]:.3e}')
    return rows


# -------------------------------------------------------------------- closed
def closed_spectrum(n, q, top):
    """ The `top` largest same-sign eigenvalues from the closed form: the
    subset sums `1 - sum_{k in S} e_k` over `S subset {1..n-1}`, with the
    number of walls `|S|` carried alongside so the caller can see where the
    one-wall levels stop. """
    e = np.array([WF.band(n, q, k) for k in range(1, n)])
    sums, walls = np.zeros(1), np.zeros(1, int)
    for ek in e:
        sums = np.concatenate([sums, sums + ek])
        walls = np.concatenate([walls, walls + 1])
    lam = 1.0 - sums
    # DROP THE EMPTY SUBSET.  `S = {}` is `lambda = 1`, the STATIONARY mode,
    # and `eigen_model` deflates it before the solve -- so comparing against a
    # closed-form list that still contains it is an off-by-one that shows up
    # as a 1.4e-2--3.7e-2 "deviation" and looks like a real disagreement. It
    # did, on the first run of this stage.
    keep = walls > 0
    lam, walls = lam[keep], walls[keep]
    o = np.argsort(lam)[::-1][:top]
    return lam[o], walls[o]


def stage_closed(ns=NS, verbose=True):
    """ THE GATE ONLY `graphs/path` ALLOWS.

    (a) all 20 eigsh eigenvalues against the closed-form subset sums;
    (b) the ONE-WALL eigenvectors against `wall_form.u_dense`, by `|cos|`;
    (c) `r_onewall(n)`: how far down the top-20 list the levels are still
        one-wall, i.e. how far a closed-form rank-`r` truncation can be built
        at all. Reported, not assumed.
    """
    rows = []
    for n in ns:
        pi, mv, b, p = setup(n, 'same')
        M = SV.eigen_model(mv, pi, b, K_PAIRS, ncv=NCV)
        lam_cf, walls = closed_spectrum(n, Q, K_PAIRS)
        d_lam = float(np.abs(M.lam - lam_cf).max())
        r_onewall = int(np.argmax(walls != 1)) if (walls != 1).any() else K_PAIRS
        cos = []
        idx = np.flatnonzero(pi > 0)
        for i in range(r_onewall):
            kk = int(round(n*np.arccos(
                (1.0 - (1.0 - M.lam[i])*(n - 1.0))
                / (2.0*K.gate_coefficient(Q)))/np.pi))
            _, u, pib = WF.u_dense(n, Q, kk, p)
            v_cf = np.sqrt(pib)*u
            v_cf /= np.linalg.norm(v_cf)
            # `W[idx, i] = sqrt(pi) * v_sym`, so the SYM-GAUGE eigenvector is
            # `W/sqrt(pi)`.  Comparing `W` itself against `v_cf = sqrt(pi)*u`
            # compares `pi*u` against `sqrt(pi)*u` -- two different vectors,
            # and it reads as |cos| = 0.73-0.85, which looks like a real
            # disagreement rather than a gauge slip.  It did, first run.
            v = M.W[idx, i]/np.sqrt(pi[idx])
            v /= np.linalg.norm(v)
            cos.append(float(abs(v_cf @ v)))
        rec = dict(n=n, q=Q, sector='same',
                   max_abs_eigenvalue_deviation=d_lam,
                   lam_eigsh=[float(x) for x in M.lam],
                   lam_closed_form=[float(x) for x in lam_cf],
                   walls_per_level=[int(x) for x in walls],
                   r_onewall=r_onewall,
                   abs_cos_one_wall=cos,
                   worst_one_wall_abs_cos=float(min(cos)) if cos else None,
                   #: the gap below the one-wall prefix: if it is not open,
                   #: the r_onewall-th eigenvector is only defined up to a
                   #: multiplet and |cos| is not the right comparison at all.
                   gap_below_one_wall_prefix=float(
                       M.lam[r_onewall - 1] - M.lam[r_onewall])
                   if 0 < r_onewall < len(M.lam) else None)
        rows.append(rec)
        if verbose:
            print(f'  n={n:2d}  |lam_eigsh - lam_closed|_max = {d_lam:.2e}   '
                  f'top-20 wall numbers {rec["walls_per_level"]}   '
                  f'one-wall prefix r<={r_onewall}, worst |cos| = '
                  f'{rec["worst_one_wall_abs_cos"]}')
    return rows


# --------------------------------------------------------------------- dense
def stage_dense(ns=(8, 10, 12), verbose=True):
    """ eigsh rank-`r` against a DENSE `eigh` rank-`r` on the same parity
    block -- the gold standard that needs no closed form, so it covers the
    multi-wall levels the closed form does not reach.

    `2^n x 2^n` doubles: 134 MB at `n = 12`.  `n = 14` is 2.1 GB and an `eigh`
    on 8192 states, which is a separate run and not in the default grid.
    """
    import scipy.linalg as sla
    rows = []
    for sector in ('same', 'mixed'):
        for n in ns:
            pi, mv, b, p = setup(n, sector)
            live = np.flatnonzero(pi > 0)
            N = 1 << n
            # dense S on the live block, column by column through the matvec:
            # no second copy of the layer rule.
            sp = np.sqrt(pi[live])
            cols = np.zeros((len(live), len(live)))
            for j, a in enumerate(live):
                y = np.zeros(N)
                y[a] = sp[j]
                cols[:, j] = (mv(y)/np.where(pi > 0, np.sqrt(pi), 1.0))[live]
            S = 0.5*(cols + cols.T)
            asym = float(np.abs(cols - cols.T).max())
            val, vec = sla.eigh(S)
            o = np.argsort(val)[::-1]
            val, vec = val[o], vec[:, o]
            # drop the stationary mode: it is the lam = 1 pair
            assert abs(val[0] - 1.0) < 1e-9, val[0]
            val, vec = val[1:1 + K_PAIRS], vec[:, 1:1 + K_PAIRS]
            M = SV.eigen_model(mv, pi, b, K_PAIRS, ncv=NCV)
            tmax = int(30*n*np.log(n)) + 600
            T, E = SV.exact_l1_curve(mv, pi, b, tmax)
            d_ex = SV.depth_to_reach(T, E, EPS)
            # dense rank-r model, same readout machinery
            W = np.zeros((N, K_PAIRS))
            W[live, :] = sp[:, None]*vec
            w0 = -pi.copy()
            w0[b] += 1.0
            c = vec.T @ (w0[live]/sp)
            Md = SV.RankK(val, W, c, np.zeros(K_PAIRS), pi, b, K_PAIRS, 'eigh')
            diffs = []
            for r in range(1, K_PAIRS + 1):
                de = SV.depth_to_reach(T, M.truncate(r).l1_curve(T), EPS)
                dd = SV.depth_to_reach(T, Md.truncate(r).l1_curve(T), EPS)
                diffs.append(None if de is None or dd is None
                             else abs(de - dd)/d_ex)
            rec = dict(n=n, q=Q, sector=sector, symmetry_residual=asym,
                       max_abs_eigenvalue_deviation=float(
                           np.abs(val - M.lam).max()),
                       depth_disagreement_by_r=diffs,
                       worst_depth_disagreement=float(
                           max(d for d in diffs if d is not None)))
            rows.append(rec)
            if verbose:
                print(f'  n={n:2d} {sector:5s} S asymmetry {asym:.1e}  '
                      f'|lam_eigh - lam_eigsh|_max '
                      f'{rec["max_abs_eigenvalue_deviation"]:.2e}  worst '
                      f'rank-r depth disagreement '
                      f'{rec["worst_depth_disagreement"]:.2e}')
    return rows


def stage_basis(ns=(8, 10, 12, 14, 16), verbose=True):
    """ THE MULTIPLET GUARD, SHOWN FIRING, deterministically.

    For every `r` that cuts through a degenerate eigenspace, ROTATE inside that
    eigenspace by an arbitrary angle and recompute the rank-`r` depth.  A
    rotation inside a degenerate eigenspace leaves the OPERATOR untouched -- any
    orthonormal basis of it is as good as any other -- so a truncation whose
    answer moves under the rotation is not a property of the operator, and its
    error is not a number.  A truncation at a legal `r` cannot move, because it
    keeps the whole eigenspace.

    Measured, `graphs/path` MIXED, `n = 8`, `q = 2`, `eps = 1e-3`, rotating the
    top pair through `0..75` degrees:

        theta      0      15      30      45      60      75
        r = 1   5.3e-2  1.9e-2  2.4e-3  3.0e-4  5.3e-3  4.6e-3
        r = 2   3.0132e-4 at every angle (8 digits)

    A factor of 178 in `r = 1` from a choice of basis, and nothing in `r = 2`.

    AND AN INSTABILITY I COULD NOT ISOLATE, recorded because it is the reason
    to distrust these numbers rather than a curiosity: three runs of
    `stage_sweep` on this same file returned `1.59e-1`, `5.12e-4` and `5.34e-2`
    for mixed `r = 1` at `n = 8`, while every EVEN `r` was stable to `1e-13`
    across all three.  I could not reproduce the variation from `eigsh`'s `v0`,
    from repeated solves in one process, or from preceding unrelated solves --
    so the trigger is unknown and is stated as unknown.  The conclusion does not
    rest on it: the rotation above is deterministic and settles the same point.
    """
    rows = []
    angles = (0.0, 15.0, 30.0, 45.0, 60.0, 75.0)
    for sector in ('same', 'mixed'):
        for n in ns:
            pi, mv, b, p = setup(n, sector)
            tmax = int(30*n*np.log(n)) + 600
            T, E = SV.exact_l1_curve(mv, pi, b, tmax)
            d_ex = SV.depth_to_reach(T, E, EPS)
            if d_ex is None:
                continue
            M = SV.eigen_model(mv, pi, b, K_PAIRS, ncv=NCV)
            #: THE ROTATION IS ONLY LEGITIMATE INSIDE A DEGENERATE EIGENSPACE.
            #: Rotating two eigenvectors with DIFFERENT eigenvalues changes the
            #: operator, so the readout moves for a reason that says nothing
            #: about the truncation -- it read as a `1.8e-1` "spread" on the
            #: same-sign sector, which has no degeneracy at all, on the first
            #: run of this stage. Only exactly-degenerate adjacent pairs.
            pairs = [i for i in range(K_PAIRS - 1)
                     if abs(M.lam[i] - M.lam[i + 1])
                     <= 1e-9*max(abs(M.lam[i]), 1e-300)]
            rot = []
            for th in angles:
                t = np.deg2rad(th)
                R = np.array([[np.cos(t), -np.sin(t)],
                              [np.sin(t), np.cos(t)]])
                W, c = M.W.copy(), M.c.copy()
                for i in pairs:
                    W[:, i:i + 2] = W[:, i:i + 2] @ R
                    c[i:i + 2] = R.T @ c[i:i + 2]
                rot.append(SV.RankK(M.lam, W, c, M.resid, M.pi, M.b, M.k,
                                    M.gauge))
            spread, splits = [], []
            for r in range(1, K_PAIRS + 1):
                splits.append(bool(M.splits_multiplet(r)))
                errs = []
                for Mr in rot:
                    d = SV.depth_to_reach(T, Mr.truncate(r).l1_curve(T), EPS)
                    errs.append(np.nan if d is None else abs(d - d_ex)/d_ex)
                spread.append(float(np.nanmax(errs) - np.nanmin(errs)))
            legal = [s for s, sp in zip(spread, splits) if not sp]
            ill = [s for s, sp in zip(spread, splits) if sp]
            rec = dict(n=n, q=Q, sector=sector, angles_deg=list(angles),
                       depth_error_spread_under_rotation=spread,
                       splits_multiplet=splits,
                       worst_spread_on_legal_r=max(legal) if legal else None,
                       worst_spread_on_illegal_r=max(ill) if ill else None,
                       degenerate_pairs=pairs,
                       guard_fired=bool(ill and max(ill) > 1e3*max(legal or [1e-18])))
            rows.append(rec)
            if verbose:
                a = 'n/a' if not legal else f'{max(legal):.2e}'
                bb = 'none split' if not ill else f'{max(ill):.2e}'
                print(f'  n={n:2d} {sector:5s}  depth-error spread under an '
                      f'in-eigenspace rotation: legal r {a}, '
                      f'multiplet-splitting r {bb}   '
                      f'{"FIRED" if rec["guard_fired"] else ""}')
    return rows


STAGES = {'solve': stage_solve, 'sweep': stage_sweep, 'form': stage_form,
          'closed': stage_closed, 'dense': stage_dense, 'basis': stage_basis}


def _out(stage):
    return os.path.join(RESULTS, f'rank_r_ablation__{stage}.json')


def assemble():
    parts = {}
    for stage in STAGES:
        p = _out(stage)
        if os.path.exists(p):
            parts[stage] = json.load(open(p))
    for need in ('sweep', 'form'):
        if need not in parts:
            raise SystemExit(
                f'refusing to assemble without the `{need}` stage: the point '
                f'of this record is the rank-r curve NEXT TO the form\'s own '
                f'error, and either alone is a number that cannot be told '
                f'apart from an exact one.')
    out = dict(
        family='graphs/path', q=Q, notion='additive_weak (same) / '
        'additive_strong (mixed)', route='eigsh k=20 ncv=41, symmetric gauge, '
        'stationary deflated inside the operator; rank r = 1..20 by slicing '
        'the SAME 20 vectors',
        approximate=True,
        approximate_because=(
            'the moment operator is replaced by its top-r eigenpairs. r is the '
            'number of EIGENPAIRS KEPT, not a Krylov dimension -- see the '
            'module docstring for what that distinction cost.'),
        status='[V]', eps=EPS, k=K_PAIRS, ncv=NCV,
        eps_unit='2*TVD (l1 over the whole row, the diamond-norm distance)',
        depth_unit='layers; one layer is ONE gate on graphs/* (PATTERN.md 0.7)',
        error_unit='relative depth error at eps = 1e-3, |T_r - T_exact|/T_exact',
        generated_by='families/graphs/path/rank_r_ablation.py',
        code_version=CODE_VERSION,
        stages={s: parts[s]['rows'] for s in parts},
        cost_seconds=sum(parts[s]['cost_seconds'] for s in parts))
    p = os.path.join(RESULTS, 'rank_r_ablation.json')
    os.makedirs(RESULTS, exist_ok=True)
    with open(p, 'w') as f:
        json.dump(out, f, indent=1)
    print(f'wrote {p}')
    return 0


def main(argv):
    if len(argv) < 2 or (argv[1] not in STAGES and argv[1] != 'assemble'):
        print(__doc__)
        print('stages:', ', '.join(sorted(STAGES)) + ', assemble')
        return 2
    stage = argv[1]
    if stage == 'assemble':
        return assemble()
    t0 = time.time()
    ns = tuple(int(x) for x in argv[2:]) or None
    print(f'=== {stage} ===')
    rows = STAGES[stage](**({'ns': ns} if ns else {}))
    os.makedirs(RESULTS, exist_ok=True)
    with open(_out(stage), 'w') as f:
        json.dump(dict(stage=stage, family='graphs/path', q=Q,
                       generated_by='families/graphs/path/rank_r_ablation.py',
                       code_version=CODE_VERSION,
                       cost_seconds=time.time() - t0,
                       load_at_start=os.getloadavg(), rows=rows), f, indent=1)
    print(f'wrote {_out(stage)}  ({time.time() - t0:.2f}s)')
    return 0


if __name__ == '__main__':
    raise SystemExit(main(sys.argv))
