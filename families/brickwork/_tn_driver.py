#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
The runner for the matrix-product route, shared by the two brickwork families.
**STAGING LOCATION**, same argument as `_phase1_driver.py`.

Five stages, and the order is the point: **nothing large runs until the gate
against the exact route has passed and the corruptions have been shown to be
caught.**  `CONVENTIONS.md`'s "a gate never shown to fail is worth what no gate
is worth" applies with extra force to a TRUNCATED route, because its failure
mode is a number that is smooth in `n`, smooth in `T`, still monotone and still
the right order of magnitude.

    0   gate       every label, every depth, against `all_labels_cycle`
    0b  corrupt    five deliberate breakages, each with its measured margin
    1   curves     eps_diag at the family's claimed leader, out to large n
    2   model      the paper's closed-form f(n,q,eps) against those curves
    2b  q          the same two things at q=3 -- the standing rule
                   that a coefficient matched only at q=2 has not been checked
    3   accuracy   the same curve at two truncation tolerances
    ----------------------------------------------------------------------
    4   leader     `leader_test`, and a SEPARATE ENTRY POINT (`tn_leader.py`)

Stage 4 is split out because it is the one stage that gets more expensive with
`n` rather than less -- `2^n` curves -- and leaving it in took `tn_phase.py`
from 100 s to 190 s, i.e. it broke the 120 s cap on its own.  Chaining short
scripts is what `CONVENTIONS.md` section 4 asks for; a monolith that needs
minutes is what it forbids.  It is also a different QUESTION: stage 1 evaluates
ONE label and calls it the max on the strength of a claim, and stage 4 is where
that claim is tested rather than repeated.
"""

import sys
import time

import numpy as np

from shared import budget as cap
from shared import kernels as K
from families.brickwork import tn
from families.brickwork import tn_curves as TC
from families.brickwork import curves as C
from shared import notions as N
from families.brickwork import cycle_driver as drv


Q = 2
CODE_VERSION = 1

#: The first depth at which either family's dominant-label claim is asserted.
#: `LABEL_CLAIM['verified_T']` is `(4, 20)` in the open chain and the exceptions
#: list in both says the claim is *not checked* below it, because the argmax
#: changes identity at shallow depth. Scoring the claim from `T = 1` reports a
#: failure of something nobody claimed -- see stage 4.
CLAIM_MIN_T = 4


# ------------------------------------------------------------- stage 0b
def corruptions(ens, n=6, q=Q, sector='same', depth=6):
    """ Four deliberate breakages, each with the margin at which it is caught.

    Every one of these is a mistake this repo has actually shipped, guarded
    against, or explicitly warned about, and each is reported as a MEASURED
    number rather than as a claim that the guard exists.

    `transposed_applier`
        `edge_kernel` where `edge_transfer` belongs -- `shared/kernels.py`'s
        documented convention trap.  **Reported on the deviation VECTOR and on
        the diagonal separately, because the whole content of the trap is that
        the diagonal cannot see it**: the kernel has been measured moving by
        0.62 and the diagonal by 7.8e-16.  A route whose only readout is the
        diagonal -- which is exactly this route's headline readout -- is
        therefore blind to it, and this row is where that is on record.
    averaged_layer
        the two half-layers averaged into one mixture and raised to a power,
        i.e. `graphs/path`'s `edge_averaged` rule on this connectivity.  The
        live wrong-layer-rule corruption for brickwork
        (`cycle_driver.averaged_layer`), and it is silent: row-stochastic,
        non-negative, same Haar limit.
    wrong_phase
        the cycle started on the odd half-layer instead of the even one (`t0=1`).
        On the open chain the two half-layers have DIFFERENT gate counts, so
        this is a different operator; on the ring they are conjugate and it is
        not, which is why the two families report different margins here and that
        difference is itself the check.
    no_reprojection
        the stationary component left in.  Not a wrong operator -- a right
        operator run without the invariant restored -- so its margin GROWS with
        depth where the others do not.  Reported at the deepest depth reached.
    """
    cyc = ens.layers(n)
    H = K.haar_kernel(n, q, sector)
    b = int(ens.dominant_label(n))
    trunc = tn.Truncation(chi_max=4096, rtol=1e-15)
    modes = tn.closed_class_modes(n, q, sector)
    ET = K.edge_transfer(q, sector)

    S = C._delta(n)
    ref_vec, ref_diag = [], []
    for t in range(depth):
        S = drv.apply_cycle(S, cyc, q, sector, 1, t0=t % len(cyc))
        Kt = C._read(S, n)
        ref_vec.append(Kt[b] - H[b])
        ref_diag.append(Kt[b, b]/H[b, b] - 1.0)

    def _gates(state, edges, G):
        for e in edges:
            state.apply_gate(min(e), max(e), G, trunc)
        return state

    def sweep(kind):
        st = tn.deviation_state(n, q, sector, b).canonicalise(0)
        vec, dia = [], []
        for t in range(depth):
            if kind == 'averaged_layer':
                # The mixture, done properly: half the even half-layer plus
                # half the odd one, at ONE depth, instead of alternating them
                # ACROSS depth. An MPS can express a mixture only as a sum of
                # states, which is exactly why a mixture is a bond-2 MPO and a
                # brickwork half-layer is bond 1 -- the cost difference that
                # would make a mixture-based MPS route slow lives in this line.
                a = _gates(st.copy(), cyc[0][0], ET)
                c = _gates(st.copy(), cyc[1 % len(cyc)][0], ET)
                st = a.scaled(0.5).add(c.scaled(0.5))
                st.compress(trunc)
            elif kind == 'even_layer_only':
                st = _gates(st, cyc[0][0], ET)
            elif kind == 'wrong_phase':
                st = _gates(st, cyc[(t + 1) % len(cyc)][0], ET)
            elif kind == 'transposed_applier':
                st = _gates(st, cyc[t % len(cyc)][0], K.edge_kernel(q, sector))
            elif kind == 'clean':
                st = _gates(st, cyc[t % len(cyc)][0], ET)
            else:
                raise ValueError(kind)
            st, _ = tn.reproject(st, modes, trunc)
            vec.append(st.to_dense())
            sgn, lg = st.amplitude_log(b)
            dia.append(sgn*np.exp(lg - np.log(H[b, b])))
        return vec, dia

    def margins(vec, dia):
        return (max(float(np.abs(v - r).max()) for v, r in zip(vec, ref_vec)),
                max(abs(float(d) - r) for d, r in zip(dia, ref_diag)))

    out = {}
    for kind in ('clean', 'transposed_applier', 'averaged_layer',
                 'even_layer_only', 'wrong_phase'):
        v, d = sweep(kind)
        dv, dd = margins(v, d)
        out[kind] = dict(vector=float(dv), diagonal=float(dd))
    out['transposed_applier']['note'] = (
        'the diagonal is the BLIND readout and this route\'s headline readout '
        'is the diagonal: compare the two columns, and note that only the '
        'vector column is a gate on this corruption')

    out['no_reprojection'] = reprojection_demo(ens, q=q, sector=sector)
    return out


def _dense_single(ens, n, b, q, sector, depth):
    """ `eps_diag(b, T)` from the exact route with ONE column instead of `2^n`.

    `shared.kernels.apply_layer` carries an `(2,)*n + (L,)` block of query rows
    and `L = 1` is legal; the family's `routes()` calls this
    `single_label_cycle` and measures it good to `n ~ 26`.  Used where the
    reference has to be DEEP rather than wide -- the reprojection demo below
    needs 40 layers at a size where the truncation actually bites, and the
    all-label route cannot afford that.
    """
    S = np.zeros((2,)*n + (1,))
    S[tuple((b >> (n - 1 - s)) & 1 for s in range(n)) + (0,)] = 1.0
    cyc = ens.layers(n)
    hb = K.haar_row(n, q, sector, b)[b]
    idx = tuple((b >> (n - 1 - s)) & 1 for s in range(n)) + (0,)
    out = []
    for t in range(depth):
        S = drv.apply_cycle(S, cyc, q, sector, 1, t0=t % len(cyc))
        out.append(float(S[idx])/hb - 1.0)
    return out


def reprojection_demo(ens, n=14, q=Q, sector='same', depth=40, rtol=1e-7,
                      chi_max=64):
    """ The same operator, the same tolerance, with and without the
    reprojection -- which is the one line in `tn.py` the accuracy rests on.

    **Run at `n = 14` and not at `n = 6`, and that is not an arbitrary choice.**
    At `n = 6` the exact bond is 8, so `rtol = 1e-7` discards nothing at all and
    the two runs are bit-identical: a demonstration that shows no difference
    because the mechanism was never switched on.  The truncation has to actually
    bite for this to measure anything, and it starts biting where the bond
    exceeds what the tolerance keeps.  `n = 14` is past that and is still inside
    the single-label exact route's reach.
    """
    ref = _dense_single(ens, n, int(ens.dominant_label(n)), q, sector, depth)
    cyc = ens.layers(n)
    b = int(ens.dominant_label(n))
    modes = tn.closed_class_modes(n, q, sector)
    on = tn.deviation_state(n, q, sector, b).canonicalise(0)
    off = tn.deviation_state(n, q, sector, b).canonicalise(0)
    t_on = tn.Truncation(chi_max=chi_max, rtol=rtol)
    t_off = tn.Truncation(chi_max=chi_max, rtol=rtol)
    hb = K.haar_row(n, q, sector, b)[b]
    floor = 1e2*N.row_functional_floor(n)
    worst_on = worst_off = 0.0
    trace = []
    for t in range(depth):
        tn.apply_cycle(on, cyc, q, sector, 1, t0=t % len(cyc), trunc=t_on,
                       modes=modes)
        tn.apply_cycle(off, cyc, q, sector, 1, t0=t % len(cyc), trunc=t_off,
                       modes=None)
        r = ref[t]
        if abs(r) <= floor:
            continue
        a = abs(on.amplitude(b)/hb - r)/abs(r)
        c = abs(off.amplitude(b)/hb - r)/abs(r)
        worst_on, worst_off = max(worst_on, a), max(worst_off, c)
        if (t + 1) % 10 == 0:
            trace.append(dict(T=t + 1, eps=float(r),
                              with_reprojection=float(a), without=float(c)))
    return dict(
        n=n, depth=depth, rtol=rtol, chi_max=chi_max,
        reference_route='single_label_cycle',
        bond_with=t_on.record()['max_bond'],
        bond_without=t_off.record()['max_bond'],
        max_rel_error_with_reprojection=float(worst_on),
        max_rel_error_without=float(worst_off),
        ratio=(float(worst_off/worst_on) if worst_on > 0 else None),
        trace=trace,
        note='same operator, same tolerance, same chi. The only difference is '
             'whether the conserved sum_a d(a) = 0 is restored after each '
             'layer. The margin grows with depth because the mode a '
             'truncation injects is the ONE mode that does not decay.')


# ------------------------------------------------------- the q cross-check
def q_cross_check(ens, ns, qs=(3,), model_mode=None, rtol=tn.DEFAULT_RTOL,
                  chi_max=tn.DEFAULT_CHI_MAX, deadline=None):
    """ The same curves at `q != 2`, against the same closed forms.

    **This project's standing rule, and it is not optional here.**
    *"q=3 sits beside q=2 throughout, with the two derived coefficients 1.76x
    apart and both matched -- which is the check that rules out another q=2
    coincidence."*  Everything in this route is `q`-parametric by construction,
    so the check costs one loop; the reason to run it is that the paper's
    `alpha` and `beta` are explicit functions of `q` with four `q`-dependent
    groupings in `beta` alone, and a transcription that happens to be right at
    `q = 2` is a real possibility.

    `q = 3` also converges FASTER (`p - r = 0.6` against `0.8`, so
    `lambda_1 -> 0.36` against `0.64`), which means fewer layers per curve and
    a cheaper check than the `q = 2` sweep it is checking.
    """
    out = []
    for q in qs:
        for n in ns:
            if deadline is not None and cap.remaining(deadline) < 20:
                break
            trunc = tn.Truncation(chi_max=chi_max, rtol=rtol)
            rows, meta = TC.diagonal_curve(ens, n, int(ens.dominant_label(n)),
                                           q, trunc=trunc, deadline=deadline)
            rec = dict(n=n, q=q, depths=meta['depths'],
                       bond=meta['truncation']['max_bond'],
                       cost_seconds=meta['cost_seconds'],
                       err_bar=rows[-1].get('err_bar'),
                       period_rate=_period_rate(rows),
                       closed_form_period_lam1=float(
                           ens.predicted_period_lam1(n, q)))
            rec.update(TC.reach_record(rows))
            if model_mode is not None:
                for e in TC.EPS_TARGETS:
                    got = rec.get(f'T_{e:g}')
                    rec[f'resid_{e:g}'] = (
                        float(got - TC.paper_depth(n, e, q, model_mode))
                        if got is not None else None)
            out.append(rec)
    return out


# ------------------------------------------------------------- the runner
def estimate(ns, exhaustive_ns, curve_cost, accuracy_n=None):
    """ The cost estimate `shared.budget.predict` wants, by stage.

    `curve_cost(n)` is FAMILY-SPECIFIC and is passed in rather than guessed:
    the open chain's bond saturates around 37 so its curve is linear in `n`,
    and the ring's does not, so the same formula for both is wrong by two
    orders of magnitude at `n = 40`.  That asymmetry is the family's own and
    belongs to the family (`families/brickwork/*/optimizations.md`), not to
    the runner.

    The exhaustive stage dominates whenever it runs -- `2^n` curves -- and its
    constant is measured: `n = 10` open is 1024 curves in ~56 s.
    """
    curves = sum(curve_cost(n) for n in ns)
    # The q=3 stage repeats the six largest curves below n=64 at about 0.6x
    # each -- q=3 converges faster (lambda_1 -> 0.36 against 0.64), so it needs
    # fewer layers than the sweep it is checking.
    qstage = 0.6*sum(curve_cost(n) for n in [x for x in ns if x <= 64][-6:])
    accuracy = 8.0*curve_cost(accuracy_n if accuracy_n else sorted(ns)[-1])
    exhaustive = sum(0.055*(1 << k)*(k/10.0) for k in exhaustive_ns)
    return 6.0 + curves + qstage + accuracy + exhaustive


def run(ens, family, ns, model_mode=None, q=Q, gate_ns=(4, 6),
        exhaustive_ns=(), verbose=True, rtol=tn.DEFAULT_RTOL,
        chi_max=tn.DEFAULT_CHI_MAX, curve_cost=None, accuracy_n=None):
    deadline = cap.hard_cap()
    curve_cost = curve_cost or (lambda n: 0.03*n)
    # WHERE THE TOLERANCE-CONVERGENCE CHECK RUNS IS A FAMILY QUESTION, not
    # automatically the largest `n`.  It costs two curves, one of them at a
    # tolerance three decades tighter -- cheap on the chain, where the bond
    # saturates (7 s + 19 s at n=256), and the single most expensive thing in
    # the file on the ring, where it does not (at n=40 the tight run alone is
    # most of a minute).  The ring therefore checks at a smaller `n` than it
    # sweeps, and says so, rather than the file quietly running for three
    # minutes.
    accuracy_n = accuracy_n if accuracy_n is not None else sorted(ns)[-1]
    token = cap.predict(f'{family} tensor-network route',
                        estimate(ns, exhaustive_ns, curve_cost, accuracy_n),
                        ns=list(ns))
    t0 = time.time()
    rec = dict(family=family, layer_rule=ens.LAYER_RULE, sector='same',
               notion='eps_diag', route='tn_single_label',
               generated_by=f'families/{family}/tn_phase.py',
               code_version=CODE_VERSION, status='[V]', q=q,
               depth_unit='layers', interpreter=sys.executable,
               tolerance=dict(rtol=rtol, chi_max=chi_max),
               label_claim=ens.LABEL_CLAIM)

    if verbose:
        print('== 0. gate: every label, every depth, against '
              'all_labels_cycle ==')
    gate = []
    for n in gate_ns:
        for sector in K.SECTORS:
            g = TC.dense_cross_check(ens, n, q, sector, depth=7)
            gate.append(g)
            if verbose:
                print(f'  n={n} {sector:5s}: max |d_mps - d_dense| = '
                      f'{g["max_abs_deviation"]:.2e}   relative, above the '
                      f'dense floor {g["dense_floor"]:.1e}: '
                      f'{g["max_rel_deviation_above_floor"]:.2e}')
    rec['gate'] = gate

    if verbose:
        print('== 0b. corruptions, with the margin each is caught at ==')
    corr = corruptions(ens, n=max(6, min(gate_ns) + 2), q=q)
    rec['corruptions'] = corr
    if verbose:
        for k, v in corr.items():
            if k == 'no_reprojection':
                print(f'  {k:20s}: rel error {v["max_rel_error_without"]:.2e} '
                      f'without vs {v["max_rel_error_with_reprojection"]:.2e} '
                      f'with, at depth {v["depth"]}, same rtol')
            else:
                print(f'  {k:20s}: vector {v["vector"]:.2e}   '
                      f'diagonal {v["diagonal"]:.2e}')

    if verbose:
        print('== 1. eps_diag at the claimed leader, per layer ==')
    curves, reach = {}, []
    for n in ns:
        if cap.remaining(deadline) < 25:
            if verbose:
                print(f'  n={n}: SKIPPED, budget')
            break
        b = int(ens.dominant_label(n))
        trunc = tn.Truncation(chi_max=chi_max, rtol=rtol)
        rows, meta = TC.diagonal_curve(ens, n, b, q, trunc=trunc,
                                       deadline=deadline)
        curves[n] = rows
        r = dict(n=n, label=meta['label'], label_bits=meta['label_bits'],
                 depths=meta['depths'], cost_seconds=meta['cost_seconds'],
                 bond=meta['truncation']['max_bond'],
                 max_discarded=meta['truncation']['max_discarded_weight'],
                 gates_per_layer=list(ens.gates_per_layer(n)),
                 eps_at_last_depth=rows[-1]['eps'],
                 max_leak_over_signal=max(
                     (x['leak_over_signal'] for x in rows
                      if x['leak_over_signal'] is not None), default=None),
                 # The computed error bar at the deepest depth quoted: `rtol`
                 # times `||d||_2/|d(b)|`. It grows exponentially in `n` -- see
                 # `tn_curves.diagonal_curve` -- and it is the number that says
                 # where this route's accuracy actually stops, which is NOT
                 # where its speed does.
                 amplification=rows[-1].get('amplification'),
                 err_bar=rows[-1].get('err_bar'))
        r.update(TC.reach_record(rows))
        # ANTICONCENTRATION, which is a DIFFERENT LABEL and therefore a
        # different run.  It is `eps_diag` at `b = 0` -- the all-zeros collision
        # label -- and on the ring that IS the claimed leader, so the curve
        # above already is it; on the chain the leader is the
        # entangled-boundaries label and all-zeros has to be run separately.
        # Recorded here rather than inferred, because a notion the chart is
        # going to cite needs an artifact behind it.
        if b == 0:
            r['anticoncentration_is_the_leader_curve'] = True
            arows = rows
        else:
            arows, ameta = TC.diagonal_curve(ens, n, 0, q,
                                             trunc=tn.Truncation(
                                                 chi_max=chi_max, rtol=rtol),
                                             deadline=deadline)
            r['anticoncentration_is_the_leader_curve'] = False
            r['anticoncentration_bond'] = ameta['truncation']['max_bond']
        for e in TC.EPS_TARGETS:
            r[f'T_{e:g}_anticoncentration'] = TC.depth_to_reach(arows, e)
        r['anticoncentration_at_last_depth'] = arows[-1]['eps']
        r['anticoncentration_resid_vs_collision_form'] = {
            f'{e:g}': (float(TC.depth_to_reach(arows, e)
                             - TC.paper_depth(n, e, q, 'collision'))
                       if (model_mode is not None
                           and TC.depth_to_reach(arows, e) is not None)
                       else None)
            for e in TC.EPS_TARGETS}
        r['period_rate'] = _period_rate(rows)
        r['closed_form_period_lam1'] = float(ens.predicted_period_lam1(n, q))
        reach.append(r)
        if verbose:
            print(f'  n={n:4d}: {r["depths"]:3d} layers in '
                  f'{r["cost_seconds"]:6.2f}s  bond {r["bond"]:4d}  '
                  f'T(1e-2)={_f(r["T_0.01"])}  T(1e-4)={_f(r["T_0.0001"])}  '
                  f'T(1e-6)={_f(r["T_1e-06"])}  rate '
                  f'{_f(r["period_rate"], 6)} vs closed form '
                  f'{r["closed_form_period_lam1"]:.6f}  err bar '
                  f'{r["err_bar"]:.1e}')
    rec['reach'] = reach
    rec['curves'] = {str(k): v for k, v in curves.items()}

    if model_mode is not None:
        if verbose:
            print(f"== 2. the paper's f(n,q,eps), mode '{model_mode}' ==")
        resid, drift = TC.model_comparison(reach, q, mode=model_mode)
        rec['model_mode'] = model_mode
        rec['model_residuals'] = resid
        rec['model_drift'] = drift
        rec['model_alpha_equals_gap'] = _alpha_gap_check(ns, ens, q)
        if verbose:
            for e, d in drift.items():
                print(f'  eps={e}: residual {d["first"]:+7.3f} layers at '
                      f'n={d["first_n"]} -> {d["last"]:+7.3f} at '
                      f'n={d["last_n"]}  (spread {d["spread"]:.3f}, slope per '
                      f'ln n {d["slope_per_ln_n"]:+.4f})')
            a = rec['model_alpha_equals_gap']
            print(f'  and alpha == 1/ln(1/sqrt(lambda_1)) to '
                  f'{a["max_absdiff"]:.2e}'
                  f' over n={a["over_n"]} -- the paper\'s alpha and this '
                  f'repo\'s '
                  f'independently verified gap are one statement')
    else:
        rec['model_mode'] = None
        rec['model_note'] = (
            'no published closed form for this cell: the paper writes that '
            'the periodic case follows "by a similar strategy" and does not '
            'carry '
            'it out. The open cell\'s f is NOT reused here -- its beta is '
            'derived from the chain\'s one-wall eigenspace and the ring\'s '
            'minimal configuration has two walls.')

    if verbose:
        print('== 2b. the same thing at q=3, against the same closed forms ==')
    qns = [n for n in ns if n <= 64][-6:]
    rec['q_cross_check'] = q_cross_check(
        ens, qns, qs=(3,), model_mode=model_mode, rtol=rtol, chi_max=chi_max,
        deadline=deadline)
    if verbose:
        for r in rec['q_cross_check']:
            resid = (f'  resid(1e-4) {r["resid_0.0001"]:+.3f}'
                     if r.get('resid_0.0001') is not None else '')
            print(f'  q={r["q"]} n={r["n"]:3d}: rate {_f(r["period_rate"], 6)} '
                  f'vs closed form {r["closed_form_period_lam1"]:.6f}   '
                  f'T(1e-4)={_f(r["T_0.0001"])}{resid}')

    if verbose:
        print('== 3. accuracy: the same curve at two truncation tolerances ==')
    acc = []
    for n in ([accuracy_n] if accuracy_n in ns else list(ns)[-1:]):
        if cap.remaining(deadline) < 40:
            break
        a = TC.rtol_agreement(ens, n, int(ens.dominant_label(n)), q,
                              rtols=(1e-9, 1e-12), chi_max=chi_max)
        acc.append(a)
        if verbose:
            print(f'  n={n:4d}: rtol 1e-9 vs 1e-12 agree to '
                  f'{a["max_rel_dev_1e-09"]:.2e} in the window '
                  f'{a["window"]}, bonds {a["bond_1e-09"]} / '
                  f'{a["bond_1e-12"]}, cost {a["cost_1e-09"]:.2f}s / '
                  f'{a["cost_1e-12"]:.2f}s')
    rec['rtol_agreement'] = acc

    rec['leader'] = ('run tn_leader.py -- the exhaustive max is 2^n curves '
                     'and is a separate entry point so that each script '
                     'fits the cap. See leader_test().')

    rec['cost_seconds'] = round(time.time() - t0, 2)
    rec['budget'] = cap.check(token)
    return rec


def _f(x, d=2):
    return 'None' if x is None else f'{x:.{d}f}'


def _period_rate(rows, window=(1e-6, 1e-2)):
    """ `eps(T+2)/eps(T)` averaged over the window: the measured one-PERIOD
    decay rate, to be compared against the family's closed-form `lambda_1`.

    Per period and not per layer, for the reason `curves.local_rates` gives:
    the two half-layers are different operators, so the per-layer ratio
    alternates and its mean is not a rate.
    """
    r = [rows[i + 2]['eps']/rows[i]['eps'] for i in range(len(rows) - 2)
         if rows[i]['eps'] > 0 and window[0] <= rows[i]['eps'] <= window[1]]
    return float(np.mean(r)) if r else None


def _alpha_gap_check(ns, ens, q):
    """ `1/alpha == ln(1/sqrt(lambda_1))`, with `lambda_1` the family's own
    closed-form period gap.  Two independently derived objects; equal by
    identity, so a difference is a transcription error in one of them.
    """
    d, used = [], []
    for n in ns:
        if n < 3:
            continue
        a, _ = TC.paper_model(n, q)
        lam = ens.predicted_period_lam1(n, q)
        d.append(abs(1.0/a - 0.5*np.log(1.0/lam)))
        used.append(n)
    return dict(max_absdiff=float(max(d)) if d else None, over_n=used)


# --------------------------------------------------------------- stage 4
def leader_test(ens, family, ns, q=Q, sector='same', rtol=tn.DEFAULT_RTOL,
                chi_max=tn.DEFAULT_CHI_MAX, verbose=True, eps_stop=1e-5):
    """ The dominant-label claim, tested by an EXHAUSTIVE max over all `2^n`
    labels.

    **Its own entry point, and that is the architecture rather than a
    convenience.**  `CONVENTIONS.md` section 4: every sweep is a checkpointed
    loop ordered cheapest-first, never a monolith, and chaining short scripts is
    allowed where needing hours is not.  This stage runs `2^n` curves, so it is
    the ONE stage in this route that gets more expensive with `n` rather than
    less -- measured 1.3 s at `n=6`, 18 s at `n=8`, 56-130 s at `n=10` depending
    on machine load -- and leaving it inside `tn_phase.py` took that file from
    100 s to 190 s, i.e. it broke the cap on its own.

    It is also a different QUESTION from the rest of the route.  Stages 0-3
    produce a curve for one label; this one asks whether that label is the right
    one.  Stage 1 assumes the claim, this stage tests it, and keeping them in
    one file made it easy to read the assumption as though the test had covered
    it.

    `eps_stop` is `1e-5` and not the sweep's `1e-8`: the depth every one of the
    `2^n` labels is carried to is the whole cost, and the claim being tested is
    about the ARGMAX's identity, which is settled long before the tail.  The
    range that buys is still `T = 4..~48` at `n = 10` against the `T = 4..20`
    the claim was recorded over, i.e. more than double.  Measured at `1e-6` the
    open chain's sweep ran 114 s under load, which is inside the 120 s cap by too
    little to be a design.
    """
    deadline = cap.hard_cap()
    token = cap.predict(f'{family} exhaustive leader test',
                        sum(0.055*(1 << k)*(k/10.0) for k in ns), ns=list(ns))
    t0 = time.time()
    leader = []
    for n in ns:
        if cap.remaining(deadline) < 30:
            if verbose:
                print(f'  n={n}: SKIPPED, budget')
            break
        t = tn.Truncation(chi_max=chi_max, rtol=rtol)
        rows, meta = TC.max_over_labels(ens, n, q, sector, trunc=t,
                                        eps_stop=eps_stop, deadline=deadline)
        b = int(ens.dominant_label(n))
        mine, _ = TC.diagonal_curve(ens, n, b, q, sector, trunc=t,
                                    eps_stop=0.0, depth_cap=meta['depth'])
        claimed = {r['T']: abs(r['eps']) for r in mine}
        # THE CLAIM IS ABOUT T >= 4 AND THE RECORD SAYS SO.  Both families'
        # LABEL_CLAIM carries the exception verbatim -- "not checked at T < 4,
        # where PATTERN 2.1 warns the argmax changes identity with depth" --
        # it is not a hedge: measured here at n=10 open, the depth-1 argmax is
        # the ALTERNATING label 0101010101 at 66.4 against the claimed label's
        # 13.6, a ratio of 0.20, and from T=2 on the claimed label attains the
        # max exactly.  Scoring the claim over every depth reports that 0.20 as
        # a refutation of something nobody claimed.
        deep = [r for r in rows if r['T'] >= CLAIM_MIN_T and r['eps'] > 0]
        shal = [r for r in rows if r['T'] < CLAIM_MIN_T and r['eps'] > 0]
        ratio = [claimed[r['T']]/r['eps'] for r in deep if r['T'] in claimed]
        sratio = [claimed[r['T']]/r['eps'] for r in shal if r['T'] in claimed]
        leader.append(dict(
            n=n, exhaustive=meta['exhaustive'], labels=meta['labels'],
            depth=meta['depth'], claim_min_T=CLAIM_MIN_T,
            argmax_over_depths=sorted({r['arg'] for r in deep}),
            argmax_bits=sorted({format(r['arg'], '0%db' % n) for r in deep}),
            ties_over_depths=sorted({r['ties'] for r in deep}),
            claimed_label=b,
            claimed_attains_max=bool(ratio and min(ratio) > 1 - 1e-9),
            claimed_over_max_min=float(min(ratio)) if ratio else None,
            shallow_argmax=sorted({r['arg'] for r in shal}),
            shallow_claimed_over_max_min=(float(min(sratio)) if sratio
                                          else None)))
        if verbose:
            L = leader[-1]
            print(f'  n={n:3d}: {L["labels"]} labels to depth {L["depth"]}, '
                  f'exhaustive={L["exhaustive"]}; at T>={CLAIM_MIN_T} argmax '
                  f'{L["argmax_bits"]}, ties {L["ties_over_depths"]}; claimed '
                  f'label attains the max: {L["claimed_attains_max"]} (worst '
                  f'ratio {_f(L["claimed_over_max_min"], 6)}); at T<'
                  f'{CLAIM_MIN_T} worst ratio '
                  f'{_f(L["shallow_claimed_over_max_min"], 4)}')
    return dict(family=family, sector=sector, q=q, notion='eps_diag',
                route='tn_all_labels',
                generated_by=f'families/{family}/tn_leader.py',
                code_version=CODE_VERSION, status='[V]',
                tolerance=dict(rtol=rtol, chi_max=chi_max),
                depth_unit='layers', interpreter=sys.executable,
                label_claim=ens.LABEL_CLAIM, claim_min_T=CLAIM_MIN_T,
                leader=leader, cost_seconds=round(time.time() - t0, 2),
                budget=cap.check(token))


# ------------------------------------------------- stage 4', the class route
def class_leader_test(ens, family, ns, q=Q, rtol=tn.DEFAULT_RTOL,
                      chi_max=tn.DEFAULT_CHI_MAX, verbose=True):
    """ **Seven of the nine notions, EXACTLY, from `2^(n/2)` propagations per
    sector** -- plus the dominant-label claim and the diagonal collapse checked
    rather than assumed.

    What `leader_test` gave: the max of the DIAGONAL PROXY over `2^n` curves, at
    `n <= 10`.  What this gives, at `n <= 16` inside the cap:

      * `anticoncentration`, `relative_weak`, `additive_weak`, `measurable_weak`
        exactly, as maxima over every label;
      * `relative_strong`, `additive_strong`, `measurable_strong` exactly **at
        odd depth**, withheld at even depth because `A1` is false there;
      * whether the family's claimed leader attains the max;
      * **the diagonal collapse**, checked -- it was `[V]` only to `n = 12` and
        it is one of the two unproved claims the single-label route to `n = 256`
        rests on.

    The two spectral-gap notions do not come from here: a gap is a property of
    one period, not of a depth curve, and `phase1.py`'s in-class eigensolve is
    where they live.

    Gated against `shared.notions.notions_at_depth` on dense kernels at
    `n = 6, 8`, both families: worst relative disagreement `1.1e-13` across all
    seven.
    """
    deadline = cap.hard_cap()
    token = cap.predict(f'{family} class-reduced notions',
                        sum(5.0*2.7**((n - 10)/2) for n in ns), ns=list(ns))
    t0 = time.time()
    out, curves = [], {}
    for n in ns:
        if cap.remaining(deadline) < 40:
            if verbose:
                print(f'  n={n}: SKIPPED, budget')
            break
        t = tn.Truncation(chi_max=chi_max, rtol=rtol)
        recs, meta = TC.notions_over_classes(ens, n, q, trunc=t,
                                            deadline=deadline)
        curves[str(n)] = recs
        b = int(ens.dominant_label(n))
        per = len(ens.layers(n)[1][0]) == n//2
        want = TC.label_class(n, b, 'same', per)
        deep = [r for r in recs if r['T'] >= CLAIM_MIN_T
                and r['relative_weak'] > 0]
        rec = dict(n=n, q=q, classes_per_sector=meta['same']['classes'],
                   depth=len(recs),
                   claimed_label=b,
                   claimed_class_attains_relative_weak=bool(all(
                       TC.label_class(n, r['arg_relative_weak'], 'same', per)
                       == want for r in deep)),
                   diagonal_collapse_max_rel_gap=(
                       float(max(r['diagonal_collapse_rel_gap'] for r in deep))
                       if deep else None),
                   strong_withheld_depths=sum(
                       1 for r in recs if 'strong_notions_withheld' in r),
                   truncation=meta['same']['truncation'])
        for notion in ('anticoncentration', 'relative_weak', 'additive_weak',
                       'measurable_weak', 'relative_strong', 'additive_strong',
                       'measurable_strong'):
            have = [r for r in recs if notion in r]
            if not have:
                continue
            rows = [dict(T=r['T'], eps=abs(r[notion])) for r in have]
            for e in TC.EPS_TARGETS:
                rec[f'T_{e:g}_{notion}'] = C.depth_to_reach(rows, e, key='eps')
            rec[f'last_{notion}'] = have[-1][notion]
        out.append(rec)
        if verbose:
            print(f'  n={n:3d}: {rec["classes_per_sector"]:5d} classes/sector '
                  f'(vs 2^n = {1 << n}), depth {rec["depth"]}; leader class '
                  f'attains relative_weak: '
                  f'{rec["claimed_class_attains_relative_weak"]}; collapse to '
                  f'{rec["diagonal_collapse_max_rel_gap"]:.1e}; strong '
                  f'withheld at {rec["strong_withheld_depths"]} even depths; '
                  f'T(1e-4) rel/add '
                  f'{_f(rec.get("T_0.0001_relative_weak"))}/'
                  f'{_f(rec.get("T_0.0001_additive_weak"))}')
    return dict(family=family, q=q, sector='both', route='tn_all_classes',
                notion='seven of nine (not the spectral gaps)',
                generated_by=f'families/{family}/tn_leader.py',
                code_version=CODE_VERSION, status='[V]',
                tolerance=dict(rtol=rtol, chi_max=chi_max),
                depth_unit='layers', interpreter=sys.executable,
                label_claim=ens.LABEL_CLAIM, claim_min_T=CLAIM_MIN_T,
                a1_note=('the four strong notions are withheld at even depth: '
                         'A1 is false there, so a max over the two sectors is '
                         'not a supremum and the error under-reports'),
                reach=out, curves=curves,
                cost_seconds=round(time.time() - t0, 2),
                budget=cap.check(token))
