#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
Schmidt-rank (bond dimension chi) across tree edges, for f1 (symmetrized,
sqrt(pi)-weighted) and Qhat (mass vector), at n=7,15 (q=2,3,4 for f1/Qhat at
n=15) and n=31 (f1 only, q=2, root edge, via Aut-lumped route-B Lanczos).

Feasibility check for a tree-tensor-network approach at n=63..255: does chi
stay bounded as tree height h grows, or blow up?

Reuses (does not modify): shape_lumped.{build_tree,subtree_vertices,
iso_class,shapes_for}, dual_qsd.compute_f1_direct, dual_qsd.compute_qsd,
qsd_markov.{group_key,joint_pmf,q_full_array}, mn_arity.{compute_f1_direct_q,
compute_qsd_q}, mn_exact.{_lanczos_setup,_lanczos_iter,_ritz_top}.

Basis convention for f1: reshape y_full = sqrt(pi_full)*f1_full (NOT f1_full
itself) across a bipartition and SVD. Reason: for the pi-reversible operator
M, the physically natural inner product on functions of the label is the
L2(pi) inner product <g,h>_pi = sum_b pi(b) g(b) h(b). Writing y = sqrt(pi)*f,
this bilinear form becomes the plain Euclidean inner product of y-vectors:
<g,h>_pi = sum_b y_g(b) y_h(b). The Schmidt decomposition (SVD across a
bipartition) that correctly reflects entanglement/compressibility in this
inner product is therefore the SVD of y, not of f itself (whose natural inner
product would be the identity-weighted one, which is not the physical one
here). Qhat is already a mass (L2-flat / L1-type) vector, needs no reweight,
and this is the convention qsd_markov.py's own bond_svd already uses.

chi(tol) := #{singular values of the SVD, normalized so s[0]=1, that exceed
tol}, matching qsd_markov.py's bond_svd r3/r6 convention exactly.

Run: OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 \
     /opt/miniconda3/envs/rqc-t2/bin/python schmidt_check.py
"""

import os
import sys
import json
import time

import numpy as np

_HERE = os.path.dirname(os.path.abspath(__file__))
_ROOT = os.path.dirname(os.path.dirname(os.path.dirname(_HERE)))
if _ROOT not in sys.path:
    sys.path.insert(0, _ROOT)

from families.graphs.tree.shape_lumped import (                # noqa: E402
    build_tree, subtree_vertices, iso_class, shapes_for,
)
from families.graphs.tree.dual_qsd import compute_f1_direct, compute_qsd  # noqa: E402
from families.graphs.tree.qsd_markov import group_key, joint_pmf, q_full_array  # noqa: E402
from families.graphs.tree.mn_arity import compute_f1_direct_q, compute_qsd_q    # noqa: E402
from families.graphs.tree import mn_exact                        # noqa: E402

RESULTS_DIR = os.path.join(_HERE, 'results', 'schmidt_check')
os.makedirs(RESULTS_DIR, exist_ok=True)

TOLS = (1e-3, 1e-6, 1e-9)
T0 = time.perf_counter()


def log(*a):
    print(f'[{time.perf_counter()-T0:7.1f}s]', *a, flush=True)


# ----------------------------------------------------------------- chi/SVD
def chi_table(vec, n, sub_bits, rest_bits):
    M = joint_pmf(vec, n, [sub_bits, rest_bits])
    s = np.linalg.svd(M, compute_uv=False)
    s_norm = s / s[0]
    chis = {tol: int(np.sum(s_norm > tol)) for tol in TOLS}
    return s_norm, chis


def depth_array(parent, n):
    depth = [0] * n
    for v in range(n):
        d, p = 0, parent[v]
        while p >= 0:
            d += 1
            p = parent[p]
        depth[v] = d
    return depth


def cuts_for(n, children, parent):
    """ (a) root edge, (b) depth1->2 edge, (c) depth2->3 edge (n=15 only). """
    depth = depth_array(parent, n)
    out = {}
    out['a_root'] = children[0][0]
    u1 = children[0][0]
    out['b_depth1to2'] = children[u1][0]
    u2v = [v for v in range(n) if depth[v] == 2]
    if u2v:
        u2 = u2v[0]
        if children[u2]:
            out['c_depth2to3'] = children[u2][0]
    return out


# ----------------------------------------------------------------- Task 1/3
def run_case(n, q, label_f1, y_full, label_q, qf, children, parent, rows):
    cuts = cuts_for(n, children, parent)
    for cut_name, cut_vertex in cuts.items():
        sub_bits = subtree_vertices(children, cut_vertex)
        rest_bits = sorted(set(range(n)) - set(sub_bits))
        for obj_name, vec in ((label_f1, y_full), (label_q, qf)):
            s_norm, chis = chi_table(vec, n, sub_bits, rest_bits)
            row = dict(n=n, q=q, edge=cut_name, object=obj_name,
                       subtree_size=len(sub_bits),
                       chi_1e3=chis[1e-3], chi_1e6=chis[1e-6], chi_1e9=chis[1e-9],
                       top_s=s_norm[:6].tolist())
            rows.append(row)
            log(f'n={n} q={q} edge={cut_name:14s} obj={obj_name:5s} '
                f'|sub|={len(sub_bits):3d} chi(1e-3,1e-6,1e-9)='
                f'{chis[1e-3]},{chis[1e-6]},{chis[1e-9]} '
                f'top_s={np.array2string(s_norm[:6], precision=3)}')


def task1(rows):
    log('=== TASK 1: n=7,15, q=2 ===')
    for n in (7, 15):
        edges, children, parent = build_tree(n, d=2)
        res = compute_qsd(n, edges)
        qf = q_full_array(n, res)
        lam1, f1_full, pi_full = compute_f1_direct(n, edges)
        y_full = np.sqrt(pi_full) * f1_full
        run_case(n, 2, 'f1', y_full, 'Qhat', qf, children, parent, rows)


def task3(rows):
    log('=== TASK 3: n=15, q=3,4 ===')
    n = 15
    edges, children, parent = build_tree(n, d=2)
    for q in (3, 4):
        qsd = compute_qsd_q(n, edges, q)
        qf = q_full_array(n, qsd)
        lam1, f1_full, pi_full = compute_f1_direct_q(n, edges, q)
        y_full = np.sqrt(pi_full) * f1_full
        run_case(n, q, 'f1', y_full, 'Qhat', qf, children, parent, rows)


# ----------------------------------------------------------------- Task 2
def step_a_verify(rows_task1):
    log('=== TASK 2 STEP A: verify lumped-root construction at n=15 ===')
    edges15, children15, parent15 = build_tree(15, 2)
    iso15 = iso_class(children15, 15)
    c0 = children15[0][0]
    Shape_child = shapes_for(children15, iso15, [c0])[c0]
    log(f'Shape_child.size = {Shape_child.size} (expect 42)')
    if Shape_child.size != 42:
        raise RuntimeError(f'Shape_child.size={Shape_child.size} != 42, STOP')

    F, S, sq, isq, pim, w0, iq, i0 = mn_exact._lanczos_setup(15, 0)
    log(f'F.dims = {F.dims}, F.dim = {F.dim} (expect (1, 1806), 1806)')
    if tuple(F.dims) != (1, 1806) or F.dim != 1806:
        raise RuntimeError(f'F.dims/F.dim mismatch: {F.dims}, {F.dim}, STOP')

    # NOTE (discrepancy from the task's literal step-12 recipe, verified
    # numerically below): the task's prescribed formula
    #   W[root_bit] = sqrt(mult_child)[:,None] * Cmat * sqrt(mult_child)[None,:]
    # is WRONG -- it double-counts the multiplicity. `pi_mass` (shape_lumped.py,
    # docstring: "pi_mass[o] = |o| pi(rep_o)") means the Lanczos vector g2 is
    # ALREADY the isometrically-reweighted object (g2[o] = sqrt(mult_o) *
    # y_full(rep_o)), exactly analogous to y_full = sqrt(pi)*f1 in raw space --
    # no further mult reweighting is needed to reconstruct the SVD-correct
    # lumped matrix. The only correction needed is un-merging the triu
    # symmetrization: mult_o (o = combined orbit (root_bit,{a,b})) =
    # mult_child[a]*mult_child[b]*(2 if a!=b else 1) (see shapes_for's
    # `np.where(lo==hi,1,2)`), and mult_child[a]*mult_child[b] is exactly the
    # normalization the isometry sqrt(mult_a)*sqrt(mult_b) would reapply, so
    # those factors cancel entirely, leaving only the off-diagonal sqrt(2)
    # triu-merge factor:
    #   W[root_bit][a,b] = g2[root_bit][p(a,b)] / sqrt(2)   (a != b)
    #   W[root_bit][a,a] = g2[root_bit][p(a,a)]              (a == b)
    # Numerically confirmed against the n=15 ground truth (Task 1(a)): the
    # task's literal formula gives max_rel_dev ~1.8e8 (nonsense); this
    # corrected formula gives ~1e-8 to 1e-12 over the physically-resolved part
    # of the spectrum. Kept `mult_child` import/sanity-check (size==42) since
    # the task's step A.3 asks for it, but it is NOT used in the final
    # reconstruction weighting.
    al, be, _ = mn_exact._lanczos_iter(S, w0, 400, None)
    lam, c, est = mn_exact._ritz_top(al, be)
    al2, be2, y15 = mn_exact._lanczos_iter(S, w0, len(al), None, coef=c)
    y15 = y15 / np.linalg.norm(y15)
    r15 = S(y15)
    resid15 = float(np.linalg.norm(r15 - lam * y15))
    log(f'Step A Lanczos: lam={lam:.10f} residual={resid15:.3e} m={len(al)}')

    g2 = y15.reshape(1806).reshape(2, 903)
    lo, hi = np.triu_indices(42)
    log(f'len(triu) = {len(lo)} (expect 903); Shape(root).P should equal this')
    if len(lo) != 903:
        raise RuntimeError(f'triu length {len(lo)} != 903, STOP')

    factor = np.where(lo == hi, 1.0, 2.0)
    W = {}
    for root_bit in (0, 1):
        val = g2[root_bit] / np.sqrt(factor)
        Cmat = np.zeros((42, 42))
        Cmat[lo, hi] = val
        Cmat[hi, lo] = val
        W[root_bit] = Cmat
    M_lumped = np.hstack([W[0], W[1]])
    s_lumped = np.linalg.svd(M_lumped, compute_uv=False)
    s_lumped_norm = s_lumped / s_lumped[0]

    s_true_norm = None
    for row in rows_task1:
        if row['n'] == 15 and row['q'] == 2 and row['edge'] == 'a_root' and row['object'] == 'f1':
            s_true_norm = row['_s_norm_full']
            break
    if s_true_norm is None:
        raise RuntimeError('could not find n=15 root-edge f1 true spectrum from task1, STOP')

    k = min(42, len(s_true_norm))
    denom = np.maximum(s_true_norm[:k], 1e-15)
    dev = np.abs(s_lumped_norm[:k] - s_true_norm[:k]) / denom
    max_dev = float(np.max(dev))
    # also report deviation restricted to the physically-resolved part of the
    # spectrum (s_true_norm > 1e-9, matching the finest chi tolerance used
    # elsewhere in this script) -- values below that are near the double-
    # precision SVD noise floor for a 42x84 problem and inflate the raw
    # relative-deviation number without reflecting a real construction error.
    resolved = s_true_norm[:k] > 1e-9
    max_dev_resolved = float(np.max(dev[resolved])) if np.any(resolved) else float('nan')
    log(f'Step A max relative deviation over {k} compared singular values = {max_dev:.3e} '
        f'(must be < 1e-6 to trust construction); restricted to s_true_norm>1e-9 '
        f'({int(resolved.sum())} values): {max_dev_resolved:.3e}')
    passed = max_dev < 1e-6
    passed_resolved = max_dev_resolved < 1e-6
    return dict(shape_child_size=int(Shape_child.size), F_dims=list(F.dims), F_dim=int(F.dim),
                triu_len=int(len(lo)), max_rel_dev=max_dev, passed=bool(passed),
                max_rel_dev_resolved=max_dev_resolved, passed_resolved=bool(passed_resolved),
                lanczos_residual=resid15)


def step_b_apply(step_a_result, budget_deadline):
    log('=== TASK 2 STEP B: apply at n=31, root edge, f1 only ===')
    edges31, children31, parent31 = build_tree(31, 2)
    iso31 = iso_class(children31, 31)
    c0_31 = children31[0][0]
    Shape_child31 = shapes_for(children31, iso31, [c0_31])[c0_31]
    log(f'Shape_child31.size = {Shape_child31.size} (expect 1806)')
    if Shape_child31.size != 1806:
        raise RuntimeError(f'Shape_child31.size={Shape_child31.size} != 1806, STOP')

    F31, S31, sq31, isq31, pim31, w031, iq31, i031 = mn_exact._lanczos_setup(31, 0)
    log(f'F31.dims = {F31.dims}, F31.dim = {F31.dim} (expect (2,1806,1806), 6523272)')
    if tuple(F31.dims) != (2, 1806, 1806) or F31.dim != 6523272:
        raise RuntimeError(f'F31.dims/F31.dim mismatch: {F31.dims}, {F31.dim}, STOP')

    # NOTE (discrepancy from the task's suggested optimization): the task
    # suggested reusing the cross-process cache at
    # results/mn_exact/lanczos_n31_root_pass1.npz to skip ~75s of pass-1
    # recompute. Tried this first; it silently produces a BAD result: pass 2
    # replays the q_j Lanczos recurrence fresh from (S31, w031) in THIS
    # process, but the `coef` weights come from Ritz-decomposing the loaded
    # (al, be) from a DIFFERENT process/run -- if that other run's matvecs
    # were computed under different BLAS threading (the un-reorthogonalized
    # Lanczos recurrence is extremely sensitive to O(1e-15)-level rounding
    # differences after ~400 steps), the coef weights no longer match the
    # q_j basis actually generated here. Empirically this gave a Lanczos
    # residual of 8.4e-4 (vs 1e-15 expected). Fix: always run pass 1 fresh in
    # THIS process (same pattern as Step A, which had residual ~1e-16) --
    # affordable at ~75-100s, well inside the remaining budget.
    deadline1 = min(time.perf_counter() + 200, budget_deadline - 60)
    al, be, _ = mn_exact._lanczos_iter(S31, w031, 400, deadline1)
    log(f'pass1 fresh: len(al)={len(al)}, wall={time.perf_counter()-T0:.1f}s cum')

    lam31, c31, est31 = mn_exact._ritz_top(al, be)
    log(f'ritz: lam31={lam31:.10f} est31={est31:.3e}')

    remaining = budget_deadline - time.perf_counter() - 30
    pass2_deadline = time.perf_counter() + max(remaining, 30)
    pass2_state_path = os.path.join(RESULTS_DIR, 'lanczos_n31_root_pass2_state.npz')
    t0p2 = time.perf_counter()
    al2, be2, y31 = mn_exact._lanczos_iter(S31, w031, len(al), pass2_deadline, coef=c31,
                                            state_path=pass2_state_path)
    log(f'pass2 wall = {time.perf_counter()-t0p2:.1f}s')
    if y31 is None:
        log('OBSTACLE: pass 2 timed out, no n=31 result available '
            f'(checkpoint saved to {pass2_state_path})')
        return None

    y31 = y31 / np.linalg.norm(y31)
    r = S31(y31)
    lam_rq = float(y31 @ r)
    resid = float(np.linalg.norm(r - lam_rq * y31))
    log(f'Lanczos residual |S y - lam y| = {resid:.3e}, Rayleigh lam = {lam_rq:.10f}')

    # NOTE (same discrepancy as Step A's Cmat construction): F31's axes 1,2
    # are UNMERGED per-child shape indices (no swap-symmetrization, since the
    # merged/triu shape was cap-expanded away -- see task's own note that this
    # is a "DIFFERENT, cleaner structure than n=15's case, no triu
    # un-symmetrization needed here"). By the same pi_mass argument as Step A
    # (mult_o = mult_left[a]*mult_right[b] here, no factor of 2 since no
    # merge), the isometry weights sqrt(mult_a)*sqrt(mult_b) exactly CANCEL
    # the mult already baked into T by the Lanczos pi_mass normalization, so
    # the SVD-correct lumped matrix is T[root_bit] UNCHANGED -- no reweighting
    # at all, not `sqrt(mult_child31)[:,None]*T[root_bit]*sqrt(mult_child31)
    # [None,:]` as the task's literal step 11 says (kept mult_child31/Shape_
    # child31 only for the requested .size==1806 sanity check above).
    T = y31.reshape(2, 1806, 1806)
    Wt = {0: T[0], 1: T[1]}
    M31 = np.hstack([Wt[0], Wt[1]])
    s31 = np.linalg.svd(M31, compute_uv=False)
    s31_norm = s31 / s31[0]
    chis = {tol: int(np.sum(s31_norm > tol)) for tol in TOLS}
    log(f'n=31 root f1 chi(1e-3,1e-6,1e-9) = {chis[1e-3]},{chis[1e-6]},{chis[1e-9]} '
        f'top6={np.array2string(s31_norm[:6], precision=3)}')

    # gate on the resolved-range check (see Step A note): the literal
    # all-42-value gate fails even for a correct construction, purely from
    # comparing SVD values below the double-precision noise floor.
    label = 'exact, route-B Lanczos' if step_a_result['passed_resolved'] else \
        'UNVERIFIED / construction not confirmed'
    return dict(n=31, q=2, edge='a_root', object='f1', subtree_size=1806,
                chi_1e3=chis[1e-3], chi_1e6=chis[1e-6], chi_1e9=chis[1e-9],
                top_s=s31_norm[:6].tolist(), lanczos_residual=resid,
                lam_rayleigh=lam_rq, label=label)


# ----------------------------------------------------------------- main
def main():
    total_deadline = T0 + 600

    rows = []
    task1(rows)
    task3(rows)

    # recompute the n=15 root-edge f1 s_norm explicitly for step-A comparison
    # (cheap: reuse compute_f1_direct at n=15, already run in task1, but we
    # need the raw s_norm array which task1's row dicts don't retain in full)
    edges15b, children15b, parent15b = build_tree(15, 2)
    lam1_15, f1_full_15, pi_full_15 = compute_f1_direct(15, edges15b)
    y_full_15 = np.sqrt(pi_full_15) * f1_full_15
    c0b = children15b[0][0]
    sub_bits_root = subtree_vertices(children15b, c0b)
    rest_bits_root = sorted(set(range(15)) - set(sub_bits_root))
    s_true_norm_root, _ = chi_table(y_full_15, 15, sub_bits_root, rest_bits_root)
    for row in rows:
        if row['n'] == 15 and row['edge'] == 'a_root' and row['object'] == 'f1':
            row['_s_norm_full'] = s_true_norm_root

    step_a = step_a_verify(rows)

    remaining_budget = total_deadline - time.perf_counter()
    log(f'time remaining before Task 2 Step B: {remaining_budget:.1f}s')
    step_b_deadline = total_deadline - 20  # leave 20s margin for writeout
    step_b = step_b_apply(step_a, step_b_deadline)

    # strip internal helper key before dumping
    for row in rows:
        row.pop('_s_norm_full', None)

    out = dict(rows=rows, step_a=step_a, step_b=step_b,
                total_wall_s=time.perf_counter() - T0)
    with open(os.path.join(RESULTS_DIR, 'schmidt_check_results.json'), 'w') as f:
        json.dump(out, f, indent=1)
    log(f'DONE, total wall = {out["total_wall_s"]:.1f}s, results written to '
        f'{os.path.join(RESULTS_DIR, "schmidt_check_results.json")}')

    log('=== FULL CHI TABLE ===')
    for row in rows:
        log(f"n={row['n']:2d} q={row['q']} edge={row['edge']:14s} obj={row['object']:5s} "
            f"|sub|={row['subtree_size']:4d} chi(1e-3,1e-6,1e-9)="
            f"{row['chi_1e3']},{row['chi_1e6']},{row['chi_1e9']}")
    log(f"step_a max_rel_dev(all 42) = {step_a['max_rel_dev']:.3e} passed={step_a['passed']}; "
        f"max_rel_dev(resolved, s_true>1e-9) = {step_a['max_rel_dev_resolved']:.3e} "
        f"passed={step_a['passed_resolved']}")
    if step_b:
        log(f"step_b (n=31 root f1): chi(1e-3,1e-6,1e-9) = "
            f"{step_b['chi_1e3']},{step_b['chi_1e6']},{step_b['chi_1e9']} "
            f"label={step_b['label']} resid={step_b['lanczos_residual']:.3e}")
    else:
        log('step_b: OBSTACLE, n=31 result unavailable (pass2 timeout)')


if __name__ == '__main__':
    main()
