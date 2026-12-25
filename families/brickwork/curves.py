#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
Phase 1 machinery shared by the two brickwork families.  **STAGING LOCATION.**

Like `families/brickwork/cycle_driver.py` this sits at `families/brickwork/`
rather than in one of the two families, because both need it and
`CONVENTIONS.md` section 9 forbids duplicated *infrastructure*.  Every function
here takes the family module `ens` as its first argument and touches nothing
else family-specific, so it is a candidate for `shared/solvers.py` the moment a
third family wants a depth curve with an argmax table attached -- but it is
NOT proposed for promotion yet: three of its choices (the wall-class
coordinate, the depth-parity subsequence, the period-based local rate) are
brickwork facts and would be noise in a family whose layer word has period 1.

`families/brickwork/*/phase1.py` are thin drivers on top of this.  The reasoning
-- the parity sawtooth, the `PATTERN.md` gaps it exposes, the exemptions -- is
in the open chain's `phase1.py` docstring and is not repeated here.

DEPTHS ARE IN LAYERS EVERYWHERE IN THIS FILE.  `PATTERN.md` section 0.7's
gates-per-layer factor is `(n-1)/2` for the open chain and `n/2` for the periodic
one, and it is applied by the caller, never here.
"""

import numpy as np

from shared import kernels as K
from shared import notions as N
from shared import budget as cap
from families.brickwork import cycle_driver as drv


Q = 2
EPS_TARGETS = (1e-1, 1e-2, 1e-3)

#: Stop a depth sweep two decades below the smallest target: enough to
#: interpolate the last crossing and no more (`PATTERN.md` section 1.1 --
#: deep scans burn budget for no information).
EPS_STOP = 1e-5
DEPTH_CAP = 160


def entangled_boundaries(n):
    """ The paper's claimed optimal experiment, `a = [1 0 0 ... 0 0 1]`.

    Site 0 is the MOST significant bit, matching `_delta`/`_read`, so this is
    `2^(n-1) + 1`.  Named rather than inlined because it is a **claim from the
    source** (the Belkin-Allen-Clark manuscript, "we find empirically that the optimal
    experiment always corresponds to preparing an antisymmetric state on the two
    endpoints of the line and a symmetric state in the bulk") and the whole
    point of carrying it here is that this file CHECKS it instead of assuming
    it.  Status of that claim: **measured, never proved.**
    """
    return (1 << (n - 1)) | 1


def wall_class(n, b):
    """ The label's even-bond pair pattern, as a tuple of `'sym'`/`'anti'`.

    The even bonds `(0,1), (2,3), ...` are the bonds the first layer acts on.
    A pair `00` or `11` is symmetric; `01` or `10` is antisymmetric.  This
    statistic is what the measured argmax tie sets turn out to be constant on,
    in BOTH boundary conditions, so it is the coordinate the dominant-label
    claim should be stated in -- not a single bit string.
    """
    out = []
    for i in range(0, n - 1, 2):
        bi = (b >> (n - 1 - i)) & 1
        bj = (b >> (n - 1 - (i + 1))) & 1
        out.append('anti' if bi != bj else 'sym')
    return tuple(out)


def _delta(n):
    Nl = 1 << n
    S = np.zeros((2,)*n + (Nl,))
    for b in range(Nl):
        S[tuple((b >> (n - 1 - s)) & 1 for s in range(n)) + (b,)] = 1.0
    return S


def _read(S, n):
    Nl = 1 << n
    out = np.zeros((Nl, Nl))
    for a in range(Nl):
        out[:, a] = S[tuple((a >> (n - 1 - s)) & 1 for s in range(n))]
    return out


def _parity(n):
    return np.array([bin(b).count('1') & 1 for b in range(1 << n)])


# --------------------------------------------------------------- 1.1 curves
def curve(ens, n, q=Q, sector='same', eps_stop=EPS_STOP, depth_cap=DEPTH_CAP,
          deadline=None):
    """ The exact `eps_r` curve, per layer, with the whole row kept.

    `PATTERN.md` §2.1: keeping the whole row rather than one number costs one
    extra `O(2^n)` reduction per depth on a step that already costs
    `O(n 2^n 2^n)`, and it is what makes the argmax table free.  The argmax is
    reported **per parity class of `|b|`** as well as overall, because §0.2 says
    to split parity before looking for a dominant label -- the two classes are
    the sector's two closed classes and an unsplit argmax mixes them.

    Every argmax carries a tie count.  Every row carries the floor.
    """
    cyc = ens.layers(n)
    H = K.haar_kernel(n, q, sector)
    par = _parity(n)
    rows_even = np.where(par == 0)[0]
    rows_odd = np.where(par == 1)[0]
    floor = N.row_functional_floor(n)
    eb = entangled_boundaries(n)
    S = _delta(n)
    out = []
    for T in range(1, depth_cap + 1):
        S = drv.apply_cycle(S, cyc, q, sector, 1, t0=(T - 1) % len(cyc))
        Kt = _read(S, n)
        tvd, pair, diag = N.row_functionals(Kt, H)
        v, arg, ties = N.best_row(pair, np.arange(1 << n))
        ve, arge, tie_e = N.best_row(pair, rows_even)
        vo, argo, tie_o = N.best_row(pair, rows_odd)
        tv, targ, tties = N.best_row(tvd, K.valid_rows(n, sector))
        out.append(dict(
            n=n, q=q, sector=sector, T=T,
            eps_r=float(v), arg=int(arg), ties=int(ties),
            eps_r_even=float(ve), arg_even=int(arge), ties_even=int(tie_e),
            eps_r_odd=float(vo), arg_odd=int(argo), ties_odd=int(tie_o),
            additive=float(2.0*tv), arg_additive=int(targ),
            ties_additive=int(tties),
            diagonal_max=float(np.abs(diag).max()),
            # The two labels somebody has already made a claim about, carried
            # as RATIOS to the measured max so the claim is checked at every
            # depth for free rather than at one depth by hand.  `eb` is the
            # paper's entangled-boundaries experiment `[1 0 ... 0 1]`; `0` is
            # the all-zeros collision label that `anticoncentration` fixes by
            # definition and that a squeeze argument would feed in.
            eb_over_max=float(pair[eb]/v) if v > 0 else None,
            zeros_over_max=float(pair[0]/v) if v > 0 else None,
            collapse_exact=bool(abs(v - float(np.abs(diag).max()))
                                <= 1e-10*max(v, 1e-300)),
            floor=float(floor),
            above_floor=bool(v > 100*floor)))
        if v < eps_stop:
            break
        if deadline is not None and cap.remaining(deadline) < 20.0:
            out[-1]['truncated_by_budget'] = True
            break
    return out


def depth_to_reach(rows, eps, key='eps_r', subsequence=None):
    """ The depth at which the curve first drops below `eps`, interpolated
    linearly in `ln eps`.

    `subsequence` selects a depth parity ('even' / 'odd'), which is how the
    sawtooth bias is measured: the straight interpolation crosses parity
    boundaries and is biased by up to half the sawtooth amplitude, and the
    same-parity interpolation is not.  Returning both and differencing them is
    cheaper and more honest than arguing about which is right.
    """
    pts = [(r['T'], r[key]) for r in rows]
    if subsequence == 'even':
        pts = [p for p in pts if p[0] % 2 == 0]
    elif subsequence == 'odd':
        pts = [p for p in pts if p[0] % 2 == 1]
    for (t0, v0), (t1, v1) in zip(pts, pts[1:]):
        if v0 >= eps > v1:
            f = (np.log(v0) - np.log(eps))/(np.log(v0) - np.log(v1))
            return float(t0 + f*(t1 - t0))
    return None


# ------------------------------------------------- 1.2 / 2.4 spectral stage
def in_class_spectrum(ens, n, q=Q, sector='same', keep=6):
    """ The PERIOD operator's spectrum, restricted to each closed class.

    `PATTERN.md` §A G1 / §2.4: the two sectors need different restrictions and
    the same-sign one is the parity blocks of `|b|`.  Index AFTER restricting:
    on the unrestricted kernel `lambda_1 = 1` and every gap statement is
    vacuous.

    The spectrum is of the **two-layer period**, not of a layer and not of
    `K^T`.  Reported with multiplicities, as `(value, multiplicity)` pairs, per
    §0.6 item 7 -- an index is not a place to put a multiplicity, and this
    family has an exactly doubly-degenerate top mode in one of the periodic
    family's blocks, so the field is not decoration here.
    """
    P = _read(drv.apply_cycle(_delta(n), ens.layers(n), q, sector,
                              ens.PERIOD), n)
    par = _parity(n)
    blocks = {}
    for p in (0, 1):
        idx = np.where(par == p)[0]
        ev = np.sort(np.abs(np.linalg.eigvals(P[np.ix_(idx, idx)])))[::-1]
        mult = []
        for v in ev[:keep]:
            if mult and abs(mult[-1][0] - v) <= 1e-12*max(1.0, v):
                mult[-1] = (mult[-1][0], mult[-1][1] + 1)
            else:
                mult.append((float(v), 1))
        l1, l2 = float(ev[1]), float(ev[2])
        blocks[p] = dict(top=[[v, m] for v, m in mult],
                         lam1=l1, lam2=l2,
                         g_out_1=float(1.0 - l2/l1) if l1 > 0 else None,
                         handover_denominator=float(np.log(l1/l2))
                         if l2 > 0 else None,
                         decay_per_relaxation=float((l1 - l2)/(1.0 - l1)))
    iso = float(abs(blocks[0]['lam1'] - blocks[1]['lam1']))
    return dict(n=n, q=q, sector=sector, blocks=blocks,
                parity_blocks_isospectral_to=iso)


def local_rates(rows, window=(1e-3, 1e-1)):
    """ `PATTERN.md` §2.4's local-rate diagnostic, BOTH ways.

    `per_layer` is the diagnostic exactly as written, `eps(T+1)/eps(T)`.
    `per_period` is `eps(T+2)/eps(T)`, which is the one that means anything
    here.  The spread of each over the asymptotic window is the number that
    shows why: a family whose per-layer rate has a spread of `0.5` and whose
    per-period rate has a spread of `1e-3` is not clustered, it is alternating.
    """
    inw = [r for r in rows if window[0] <= r['eps_r'] <= window[1]]
    lay = [rows[i + 1]['eps_r']/rows[i]['eps_r']
           for i in range(len(rows) - 1)
           if window[0] <= rows[i]['eps_r'] <= window[1]]
    per = [rows[i + 2]['eps_r']/rows[i]['eps_r']
           for i in range(len(rows) - 2)
           if window[0] <= rows[i]['eps_r'] <= window[1]]
    def stats(x):
        if not x:
            return None
        return dict(min=float(min(x)), max=float(max(x)),
                    mean=float(np.mean(x)),
                    spread=float(max(x) - min(x)), n=len(x))
    return dict(window=list(window), depths_in_window=len(inw),
                per_layer=stats(lay), per_period=stats(per))


# ------------------------------------------------------- 2.1 the argmax table
def label_structure(ens, n, rows, q=Q, sector='same', depths=None):
    """ `PATTERN.md` §2.1: the argmax TABLE, and what its tie set is constant on.

    Reports, per depth: the tie set's size, the set of even-bond wall classes
    the tied labels realise, and whether the two already-claimed labels attain
    the max.  **A bare argmax here reports index order** -- the tie set is
    `2^floor(n/2)` large -- so this function never returns one without the set.

    The interesting output is `wall_classes`: if every tied label has the SAME
    wall class, the claim is a statement about `floor(n/2)` bond variables and
    not about `n` site variables, and the tie count is then explained rather
    than merely counted.
    """
    cyc = ens.layers(n)
    H = K.haar_kernel(n, q, sector)
    eb = entangled_boundaries(n)
    depths = depths or [d for d in (4, 8, 12, 16, 20) if d <= rows[-1]['T']]
    S = _delta(n)
    out = []
    t = 0
    for T in sorted(depths):
        while t < T:
            S = drv.apply_cycle(S, cyc, q, sector, 1, t0=t % len(cyc))
            t += 1
        _, pair, diag = N.row_functionals(_read(S, n), H)
        top = float(pair.max())
        if top <= 100*N.row_functional_floor(n):
            continue
        tied = np.where(pair >= top*(1 - 1e-10))[0]
        classes = sorted({wall_class(n, int(b)) for b in tied})
        out.append(dict(
            n=n, T=T, eps_r=top, n_ties=int(tied.size),
            ties_equal_2_to_floor_n_over_2=bool(tied.size == 1 << (n//2)),
            wall_classes=[list(c) for c in classes],
            one_wall_class=bool(len(classes) == 1),
            entangled_boundaries_attains=bool(eb in tied),
            all_zeros_attains=bool(0 in tied),
            smallest_tied_label=int(tied.min()),
            example_ties=[format(int(b), '0%db' % n) for b in tied[:8]]))
    return out


def wall_amplitude(q=Q):
    """ `2c = p - r`, the single-gate same-sign wall-survival factor.

    `shared.kernels.gate_weights(q) = (p, r) = ((1+2c)/2, (1-2c)/2)` with
    `c = q/(q^2+1)`, so `p - r = 2c = 2q/(q^2+1)`: `0.8` at `q = 2`, `0.6` at
    `q = 3`.  Taken from `shared.kernels` rather than re-derived, so a change
    to the gate convention cannot leave this stale.
    """
    p, r = K.gate_weights(q)
    return p - r


def band(n, j, q=Q):
    """ `mu_j = (p - r) cos(j pi / n)` -- the conjectured one-wall band.

    See each family's `ensemble.predicted_period_lam1` for what is verified and
    over what range.  This function is the shape; the claim is the family's.
    """
    return wall_amplitude(q)*np.cos(j*np.pi/n)


def floor_probe(ens, n=6, q=Q, depth_cap=130, verbose=True):
    """ Locate the roundoff floor and show it is NOISE, not a clean constant.

    `PATTERN.md` section 0.6 item 6: the standing guard is floor AND plateau
    together, with the plateau primary, because a surviving stationary
    component gives a CLEAN constant that passes a plateau test while roundoff
    does not.  So the useful output is not the floor's value but its
    raggedness -- the spread of the per-period ratio below it.  A too-clean
    plateau down there means a missing reprojection, not a genuine floor.

    Run at one small `n` on purpose: the mechanism is what is being shown and
    it costs `4^n` to look at.
    """
    rows = curve(ens, n, q, eps_stop=0.0, depth_cap=depth_cap)
    fl = N.row_functional_floor(n)
    below = [r for r in rows if r['eps_r'] < fl]
    above = [r for r in rows if r['eps_r'] > 1e4*fl]

    def ratios(rs):
        return [rs[i + 2]['eps_r']/rs[i]['eps_r'] for i in range(len(rs) - 2)
                if rs[i]['eps_r'] > 0]
    rb = ratios(below)
    ra = ratios(above[-20:] if len(above) > 20 else above)
    rec = dict(n=n, q=q, floor=float(fl), depths=len(rows),
               first_depth_below_floor=(below[0]['T'] if below else None),
               eps_at_last_depth=float(rows[-1]['eps_r']),
               per_period_ratio_spread_above=(float(max(ra) - min(ra))
                                              if ra else None),
               per_period_ratio_spread_below=(float(max(rb) - min(rb))
                                              if rb else None),
               ratio_below_is_noise=bool(rb and (max(rb) - min(rb)) > 0.05))
    if verbose:
        print(f'  n={n}: floor = {fl:.2e}, first depth below it = '
              f'{rec["first_depth_below_floor"]}; per-period ratio spread '
              f'ABOVE {rec["per_period_ratio_spread_above"]:.2e} vs BELOW '
              f'{rec["per_period_ratio_spread_below"]}')
        print('    (a clean constant BELOW the floor would mean a surviving '
              'stationary component, not a genuine floor -- PATTERN 0.6 '
              'item 6)')
    return rec


def slope_table(reach, spectra, eps_targets=EPS_TARGETS):
    """ `PATTERN.md` 1.2's three slopes, plus WHY they disagree here.

    1.2 offers two diagnoses for disagreeing slopes -- "not asymptotic yet" and
    "a normalization error" -- and neither is what happens on this family.
    `lambda_1` is still MOVING with `n` (it climbs towards a positive limit), so

        T_reach(n, eps) = C(n) + ln(1/eps) / |ln lambda_layer(n)|

    and `dT/d ln n` picks up a term proportional to `ln(1/eps)`.  The three
    slopes then MUST differ until `lambda_1` settles, and the prediction is
    sharp: consecutive slopes, `eps` a factor of ten apart, differ by
    `ln(10) * d/d ln n [1/|ln lambda_layer|]` -- the SAME increment for both
    gaps, computable from the spectra already in hand.  Checking that is the
    difference between "not asymptotic" and knowing why.
    """
    slopes = {}
    for e in eps_targets:
        pts = [(np.log(r['n']), r[f'T_{e:g}']) for r in reach
               if r.get(f'T_{e:g}') is not None]
        pts = pts[len(pts)//2:] if len(pts) >= 4 else pts
        if len(pts) >= 2:
            x = np.array([p[0] for p in pts])
            y = np.array([p[1] for p in pts])
            slopes[f'{e:g}'] = dict(slope=float(np.polyfit(x, y, 1)[0]),
                                    over_n=[int(np.exp(v).round()) for v in x])
    model = None
    vals = [slopes[f'{e:g}']['slope'] for e in eps_targets
            if f'{e:g}' in slopes]
    if len(vals) == 3 and len(spectra) >= 3:
        d = [vals[1] - vals[0], vals[2] - vals[1]]
        lam = {s['n']: np.sqrt(s['blocks'][0]['lam1']) for s in spectra
               if s['blocks'][0]['lam1'] > 0}
        use = sorted(lam)[-3:]
        x = np.log(np.array(use, float))
        y = np.array([1.0/abs(np.log(lam[k])) for k in use])
        dinv = float(np.polyfit(x, y, 1)[0])
        model = dict(measured_slope_increments=[float(v) for v in d],
                     increments_agree_to=float(abs(d[1] - d[0])),
                     predicted_increment=float(np.log(10.0)*dinv),
                     d_inv_abs_ln_lambda_d_ln_n=dinv,
                     over_n=[int(v) for v in use])
    return slopes, model
