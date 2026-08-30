#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
The `PATTERN.md` Phase 1 runner, shared by the two brickwork cells.

**STAGING LOCATION**, same argument as `cycle_driver.py` and `curves.py`: both
cells need it, `CONVENTIONS.md` section 9 forbids duplicated infrastructure, and
both cells are one owner's.  `families/brickwork/*/phase1.py` are the entry
points and carry the per-cell reasoning; this file carries the loop.
"""

import sys
import time

import numpy as np

from shared import budget as cap
from families.brickwork import curves as C


def run(ens, family, ns, verbose=True, q=C.Q, floor_n=6):
    deadline = cap.hard_cap()
    est = sum(0.36*(4.0**(n - 12))*40 for n in ns) + 30
    token = cap.predict(f'{family} Phase 1', max(est, 1.0), ns=list(ns))
    t0 = time.time()

    if verbose:
        print('== 2.4 spectral stage: the PERIOD operator, in-class, against '
              'the family\'s closed form ==')
    spectra = []
    for n in ns:
        if cap.remaining(deadline) < 60:
            break
        s = C.in_class_spectrum(ens, n, q)
        # The family's own closed form, checked -- never assumed, and never
        # substituted for the eigensolve.  PATTERN 2.6 wants the slope before
        # the amplitude; this is that slope, and it arrived in Phase 1.
        pred = ens.predicted_period_lam1(n, q)
        s['closed_form_lam1'] = float(pred)
        s['closed_form_absdiff'] = float(abs(pred - s['blocks'][0]['lam1']))
        s['closed_form_band_lam2'] = float(C.band(n, 2, q)**2)
        s['closed_form_band_lam2_absdiff'] = float(
            abs(C.band(n, 2, q)**2 - s['blocks'][0]['lam2']))
        spectra.append(s)
        b = s['blocks'][0]
        if verbose:
            print(f'  n={n:2d}: lam_1 = {b["lam1"]:.9f}  closed form '
                  f'{pred:.9f}  |d| = {s["closed_form_absdiff"]:.1e}   '
                  f'g_out(1) = {b["g_out_1"]:.4f}  n^2 g_out = '
                  f'{b["g_out_1"]*n*n:.2f}  | parity blocks agree to '
                  f'{s["parity_blocks_isospectral_to"]:.1e}')

    if verbose:
        print('== 1.1 exact curves and depth-to-reach (LAYERS, not gates) ==')
    curves, reach = {}, []
    for n in ns:
        if cap.remaining(deadline) < 45:
            if verbose:
                print(f'  n={n}: SKIPPED, budget')
            break
        tc = time.time()
        rows = C.curve(ens, n, q, deadline=deadline)
        curves[n] = rows
        rec = dict(n=n, q=q, depths=len(rows),
                   cost_seconds=round(time.time() - tc, 2),
                   local_rates=C.local_rates(rows))
        for e in C.EPS_TARGETS:
            rec[f'T_{e:g}'] = C.depth_to_reach(rows, e)
            rec[f'T_{e:g}_even_only'] = C.depth_to_reach(rows, e,
                                                         subsequence='even')
        rec['sawtooth_bias'] = [
            (rec[f'T_{e:g}_even_only'] - rec[f'T_{e:g}'])
            if (rec[f'T_{e:g}'] is not None
                and rec[f'T_{e:g}_even_only'] is not None) else None
            for e in C.EPS_TARGETS]
        w = [r for r in rows if 1e-3 <= r['eps_r'] <= 1e-1]
        rat = [r['eps_r']/r['additive'] for r in w if r['additive'] > 0]
        rate = [r['eps_r']/r['additive'] for r in w
                if r['additive'] > 0 and r['T'] % 2 == 0]
        rec['eps_over_additive'] = (
            dict(mean=float(np.mean(rat)),
                 rel_spread=float((max(rat) - min(rat))/np.mean(rat)),
                 rel_spread_even_depths_only=(
                     float((max(rate) - min(rate))/np.mean(rate))
                     if len(rate) > 1 else None))
            if rat else None)
        rec['argmax_in_window'] = sorted({r['arg'] for r in w})
        rec['argmax_ties_in_window'] = sorted({r['ties'] for r in w})
        rec['eb_over_max_in_window'] = (
            [float(min(r['eb_over_max'] for r in w)),
             float(max(r['eb_over_max'] for r in w))] if w else None)
        rec['zeros_over_max_in_window'] = (
            [float(min(r['zeros_over_max'] for r in w)),
             float(max(r['zeros_over_max'] for r in w))] if w else None)
        rec['collapse_exact_everywhere'] = bool(all(r['collapse_exact']
                                                    for r in w))
        rec['label_structure'] = C.label_structure(ens, n, rows)
        reach.append(rec)
        if verbose:
            lr = rec['local_rates']
            print(f'  n={n:2d}: {len(rows)} layers in {rec["cost_seconds"]:5.1f}s'
                  f'  T(1e-1)={rec["T_0.1"]:.2f}  T(1e-2)={rec["T_0.01"]:.2f}'
                  f'  T(1e-3)={rec["T_0.001"]:.2f}')
            print(f'        local rate per LAYER spread '
                  f'{lr["per_layer"]["spread"]:.3e} vs per PERIOD spread '
                  f'{lr["per_period"]["spread"]:.3e} (mean per period '
                  f'{lr["per_period"]["mean"]:.6f})')
            eo = rec['eps_over_additive']
            print(f'        eps_r/Err rel spread {eo["rel_spread"]:.3e}, '
                  f'restricted to EVEN depths '
                  f'{eo["rel_spread_even_depths_only"]:.3e}; diagonal collapse '
                  f'exact everywhere in window: '
                  f'{rec["collapse_exact_everywhere"]}')
            ls = rec['label_structure']
            if ls:
                l = ls[-1]
                print(f'        argmax at T={l["T"]}: {l["n_ties"]} tied '
                      f'(=2^floor(n/2)? {l["ties_equal_2_to_floor_n_over_2"]}), '
                      f'one wall class? {l["one_wall_class"]} '
                      f'{l["wall_classes"][0]}; entangled boundaries attains? '
                      f'{l["entangled_boundaries_attains"]}; all-zeros '
                      f'attains? {l["all_zeros_attains"]}')

    if verbose:
        print('== the roundoff floor, and whether it looks like noise ==')
    floor = C.floor_probe(ens, floor_n, q, verbose=verbose)

    slopes, model = C.slope_table(reach, spectra)
    if verbose:
        print('== 1.2 slopes dT/d ln n, over the largest half-decade of n ==')
        for e, s in slopes.items():
            print(f'  eps={e}: dT/d ln n = {s["slope"]:.4f}  (n in '
                  f'{s["over_n"]})')
        vals = [s['slope'] for s in slopes.values()]
        if vals:
            print(f'  spread across the three eps: {max(vals)-min(vals):.4f} '
                  f'({100*(max(vals)-min(vals))/np.mean(vals):.1f}% of the '
                  f'mean) -- PATTERN 1.2 wants these to AGREE, and they do NOT')
        if model:
            print(f'  but the disagreement is STRUCTURED: increments '
                  f'{model["measured_slope_increments"][0]:.4f} and '
                  f'{model["measured_slope_increments"][1]:.4f} agree to '
                  f'{model["increments_agree_to"]:.4f}, against '
                  f'{model["predicted_increment"]:.4f} predicted from '
                  f'ln(10) d/dlnn [1/|ln lambda_layer|] alone')

    budget = cap.check(token)
    return dict(family=family, layer_rule=ens.LAYER_RULE,
                generated_by=f'families/{family}/phase1.py',
                code_version=1, status='[V]', route='all_labels_cycle',
                depth_unit='layers',
                gates_per_layer=[ens.gates_per_layer(n) for n in ns],
                label_claim=ens.LABEL_CLAIM,
                interpreter=sys.executable,
                cost_seconds=round(time.time() - t0, 3), budget=budget,
                spectra=spectra, reach=reach, slopes=slopes,
                slope_model=model, floor=floor,
                curves={str(k): v for k, v in curves.items()})
