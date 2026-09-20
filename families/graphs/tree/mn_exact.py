#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
m_n / theta / Q-hat / A1 via two routes:

Route A (exact, full enumeration, n<=15): `dual_qsd.compute_qsd` +
`dual_qsd.compute_f1_direct` + `qsd_markov.m_n_exact`, combined with the
corrected b=0-support-complement formulas (see module docstring in the task
spec this script implements -- summarized in the header comments below).

Route B (orbit-lumped, any n): `shape_lumped.build`/`pi_mass`/`index_of` for
the state space, `spectral.make_matvec`/`arnoldi`/`ritz_decompose` for the
top nontrivial eigenpair of the one-layer operator, restricted to the
Stab(marked)-invariant subspace reachable from the query row's deviation
vector -- exact for that subspace (not a truncation), so it reproduces Route
A at n=7,11,15 and reaches n=23,24,31 where full enumeration is impossible.

Key relations (both are the corrected forms; see mn_exact_tight.md for the
one-line reasons):
    phi0 = 1/(2^n+1)
    N = -phi0 / f1(b=0)                              [b=0 has FULL Pauli
                                                        support under the
                                                        bit=1-is-identity
                                                        convention]
    m_n = ((N^2+phi0^2)*(q^{2n}-1) + 1) / q^n         [q=2]
    theta = N * E_pi|f1| / (2*phi0)
    Qhat(v) = phi0 + N*f1(b_v),  b_v = single-zero label at v
    A1(v) = f1(b_v) * E_pi|f1|

Results -> results/mn_exact/*.json (gitignored), written incrementally.
"""

import os
import sys
import json
import time
import math
import argparse

import numpy as np
import scipy.linalg as sla

_HERE = os.path.dirname(os.path.abspath(__file__))
_ROOT = os.path.dirname(os.path.dirname(os.path.dirname(_HERE)))
if _ROOT not in sys.path:
    sys.path.insert(0, _ROOT)

from families.graphs.tree.dual_qsd import compute_qsd, compute_f1_direct   # noqa: E402
from families.graphs.tree.qsd_markov import q_full_array, m_n_exact         # noqa: E402
from families.graphs.tree.shape_lumped import (                             # noqa: E402
    build_tree, build, alloc_buffers, pi_mass, index_of,
)
from families.graphs.tree.ensemble import site_roles                        # noqa: E402
from families.graphs.tree.spectral import make_matvec                        # noqa: E402
from shared.kernels import edge_kernel                                       # noqa: E402

RESULTS_DIR = os.path.join(_HERE, 'results', 'mn_exact')
os.makedirs(RESULTS_DIR, exist_ok=True)

Q = 2


def write_json(name, obj):
    path = os.path.join(RESULTS_DIR, name)
    with open(path, 'w') as f:
        json.dump(obj, f, indent=1)
    print(f'  wrote {path}', flush=True)


def root_leaf_vertices(n):
    roles = site_roles(n, 2)
    depth = [roles[v]['depth'] for v in range(n)]
    root = 0
    maxd = max(depth)
    leaf = min(v for v in range(n) if depth[v] == maxd)
    return root, leaf


# ============================================================== Route A
def route_a(n):
    """ Exact, full enumeration. Reproduces the ground-truth table. """
    t0 = time.perf_counter()
    edge_list, children, parent = build_tree(n, 2)
    root, leaf = root_leaf_vertices(n)

    res = compute_qsd(n, edge_list)
    qf = q_full_array(n, res)
    mn = m_n_exact(qf)

    lam1, f1_full, pi_full = compute_f1_direct(n, edge_list)
    phi0 = 1.0 / (2 ** n + 1)
    N = -phi0 / f1_full[0]
    full_mask = (1 << n) - 1
    b_root = full_mask ^ (1 << root)
    b_leaf = full_mask ^ (1 << leaf)
    Epi_abs_f1 = float((pi_full * np.abs(f1_full)).sum())
    theta = N * Epi_abs_f1 / (2 * phi0)
    Qhat_root = phi0 + N * f1_full[b_root]
    Qhat_leaf = phi0 + N * f1_full[b_leaf]
    A1_root = f1_full[b_root] * Epi_abs_f1
    A1_leaf = f1_full[b_leaf] * Epi_abs_f1

    # cross-check the N^2-vs-m_n exact relation, both directions
    m_n_from_N = ((N ** 2 + phi0 ** 2) * (4.0 ** n - 1) + 1) / (2 ** n)
    rel_err_mn_relation = abs(m_n_from_N - mn) / abs(mn)

    out = dict(
        n=n, route='A_exact', root=root, leaf=leaf, wall_s=time.perf_counter() - t0,
        phi0=phi0, N=N, f1_at_0=float(f1_full[0]),
        m_n=mn, m_n_from_N_relation=m_n_from_N, rel_err_mn_relation=rel_err_mn_relation,
        theta=theta, Epi_abs_f1=Epi_abs_f1,
        Qhat_root=Qhat_root, Qhat_leaf=Qhat_leaf,
        A1_root=A1_root, A1_leaf=A1_leaf, ln_A1_leaf=math.log(A1_leaf),
    )
    print(f"routeA n={n}: m_n={mn:.6e} theta={theta:.6f} Qhat_root={Qhat_root:.6f} "
          f"Qhat_leaf={Qhat_leaf:.6f} A1_root={A1_root:.6f} A1_leaf={A1_leaf:.6f} "
          f"mn_relation_rel_err={rel_err_mn_relation:.3e} wall={out['wall_s']:.2f}s")
    return out


# ============================================================== Route B
def bounded_arnoldi(matvec, u0, m_max, deadline):
    """ Same math as `spectral.arnoldi` (full reorthogonalization, classical
    GS twice), with an added wall-clock deadline: stops early (returning a
    smaller `m_eff`) rather than overrunning the 600s cap. """
    dim = u0.size
    beta0 = float(np.linalg.norm(u0))
    Q = np.zeros((dim, m_max + 1), dtype=np.float64)
    H = np.zeros((m_max + 1, m_max), dtype=np.float64)
    Q[:, 0] = u0 / beta0
    m_eff = m_max
    timed_out = False
    for j in range(m_max):
        if time.perf_counter() > deadline:
            m_eff = j
            timed_out = True
            break
        w = matvec(Q[:, j])
        for _ in range(2):
            h = Q[:, :j + 1].T @ w
            H[:j + 1, j] += h
            w -= Q[:, :j + 1] @ h
        hn = float(np.linalg.norm(w))
        H[j + 1, j] = hn
        if hn < 1e-13 * max(beta0, 1e-300):
            m_eff = j + 1
            break
        if j + 1 <= m_max - 1:
            Q[:, j + 1] = w / hn
    return Q[:, :m_eff], H[:m_eff, :m_eff], beta0, m_eff, timed_out


def top_nontrivial_mode(F, kern, n, m_max, deadline):
    """ Build u0 (deviation row for F's query), run bounded Arnoldi, Ritz-
    decompose, and return the top NON-TRIVIAL, NON-GHOST real eigenvector,
    normalized to unit pi-mass norm and sign-fixed at the query label --
    steps 2-3 of the Route B recipe.

    IMPORTANT convention fix: `apply_layer`'s matvec computes the ROW-VECTOR
    action `x -> x @ M` (measure propagation, as `curve()` uses it), so
    ARPACK/Arnoldi applied to that matvec finds eigenvectors of `M^T`, not
    `M`. Detailed balance (`pi(a) M(a,b) = pi(b) M(b,a)`) gives `M^T = D M
    D^{-1}` with `D = diag(pi)`, so if `M f = lambda f` (the right
    eigenfunction f1 we want, Claim 2 in dual_qsd.py's convention) then
    `M^T (pi*f) = lambda (pi*f)`: the vector Arnoldi returns is `v = pi*f1`,
    NOT `f1` itself. `f1 = v / pi` (elementwise, per orbit) recovers it. """
    alloc_buffers(F, np.float64)
    pim = pi_mass(F, np.float64)
    u0 = -pim.copy()
    u0[index_of(F, F.query_mask)] += 1.0
    u0_flat = u0.reshape(-1).copy()
    eps0_L1 = float(np.abs(u0_flat).sum())

    buf = np.empty(F.dims, dtype=np.float64)
    matvec = make_matvec(F, kern, n, buf)

    t0 = time.perf_counter()
    Qm, H, beta0, m_eff, timed_out = bounded_arnoldi(matvec, u0_flat, m_max, deadline)
    wall_arnoldi = time.perf_counter() - t0

    # ritz_decompose(Qm, H, beta0) would give (evals, S, amps) directly, but
    # its `S` (H's eigenvectors) is exactly what's needed here too -- inline
    # the same two lines to avoid a second, redundant eig() call.
    evals, S = sla.eig(H)
    e1 = np.zeros(H.shape[0], dtype=np.complex128)
    e1[0] = 1.0
    c = np.linalg.solve(S, e1)
    amps = beta0 * c

    stat = np.abs(evals - 1.0) < 1e-4
    order = np.argsort(-np.abs(np.where(stat, 0.0, evals)))
    order = [i for i in order if not stat[i]]

    ghost_floor = 1e-6 * max(eps0_L1, 1e-300)
    chosen = None
    for i in order:
        y = Qm @ S[:, i]
        contrib = float(np.abs(amps[i]) * np.abs(y).sum())
        if contrib > ghost_floor:
            chosen = (i, y, contrib)
            break
    if chosen is None and order:
        i = order[0]
        y = Qm @ S[:, i]
        chosen = (i, y, float(np.abs(amps[i]) * np.abs(y).sum()))

    i, y, contrib = chosen
    lam = evals[i]
    imag_frac = float(np.max(np.abs(y.imag)) / max(np.max(np.abs(y.real)), 1e-300))
    v_real = y.real.reshape(F.dims)   # v = pi * f1, per the convention note above

    f1 = np.divide(v_real, pim, out=np.zeros_like(v_real), where=pim > 0)

    norm2 = float(np.sum(pim * f1 ** 2))
    f1 = f1 / math.sqrt(norm2)
    if f1[index_of(F, F.query_mask)] < 0:
        f1 = -f1

    f1_at_0 = float(f1[index_of(F, 0)])
    f1_at_bv = float(f1[index_of(F, F.query_mask)])
    Epi_abs_f1 = float(np.sum(pim * np.abs(f1)))

    return dict(
        f1_at_0=f1_at_0, f1_at_bv=f1_at_bv, Epi_abs_f1=Epi_abs_f1,
        lam=[float(lam.real), float(lam.imag)], contrib_l1=contrib,
        imag_frac=imag_frac, m_eff=m_eff, m_max=m_max, timed_out=timed_out,
        wall_arnoldi_s=wall_arnoldi, dim=F.dim,
    )


def route_b_one(n, marked, m_max, deadline):
    t0 = time.perf_counter()
    F = build(n, 'mixed', marked, query='single_zero', verbose=False)
    build_wall = time.perf_counter() - t0
    kern = edge_kernel(Q, 'mixed')
    mode = top_nontrivial_mode(F, kern, n, m_max, deadline)
    mode['build_wall_s'] = build_wall

    phi0 = 1.0 / (2 ** n + 1)
    N = -phi0 / mode['f1_at_0']
    m_n = ((N ** 2 + phi0 ** 2) * (4.0 ** n - 1) + 1) / (2 ** n)
    theta = N * mode['Epi_abs_f1'] / (2 * phi0)
    Qhat_v = phi0 + N * mode['f1_at_bv']
    A1_v = mode['f1_at_bv'] * mode['Epi_abs_f1']

    out = dict(n=n, marked=marked, route='B_lumped',
               phi0=phi0, N=N, m_n=m_n, theta=theta, Qhat_v=Qhat_v, A1_v=A1_v,
               **mode)
    return out


def route_b_pair(n, marked_root, marked_leaf, m_max, total_deadline):
    """ Runs Route B for both marked=root and marked=leaf, within
    `total_deadline` (an absolute time.perf_counter() value), splitting the
    remaining budget across the two sub-runs. """
    t_start = time.perf_counter()
    half = t_start + (total_deadline - t_start) / 2.0
    r_root = route_b_one(n, marked_root, m_max, deadline=half)
    r_leaf = route_b_one(n, marked_leaf, m_max, deadline=total_deadline)

    N_root, N_leaf = r_root['N'], r_leaf['N']
    rel_disagree_N = abs(N_root - N_leaf) / max(abs(N_root), abs(N_leaf), 1e-300)
    m_n_avg = 0.5 * (r_root['m_n'] + r_leaf['m_n'])
    theta_avg = 0.5 * (r_root['theta'] + r_leaf['theta'])

    unconverged = r_root['timed_out'] or r_leaf['timed_out']
    status = 'unconverged' if unconverged else (
        'approximate' if rel_disagree_N > 1e-3 else 'converged')

    out = dict(n=n, route='B_lumped', status=status,
               rel_disagree_N_root_vs_leaf=rel_disagree_N,
               m_n=m_n_avg, theta=theta_avg,
               Qhat_root=r_root['Qhat_v'], Qhat_leaf=r_leaf['Qhat_v'],
               A1_root=r_root['A1_v'], A1_leaf=r_leaf['A1_v'],
               ln_A1_leaf=math.log(r_leaf['A1_v']) if r_leaf['A1_v'] > 0 else None,
               root_run=r_root, leaf_run=r_leaf,
               wall_s=time.perf_counter() - t_start)
    print(f"routeB n={n} [{status}]: m_n={m_n_avg:.6e} theta={theta_avg:.6f} "
          f"Qhat_root={r_root['Qhat_v']:.6f} Qhat_leaf={r_leaf['Qhat_v']:.6f} "
          f"A1_root={r_root['A1_v']:.6f} A1_leaf={r_leaf['A1_v']:.6f} "
          f"N_disagree={rel_disagree_N:.3e} "
          f"m_eff(root/leaf)={r_root['m_eff']}/{r_leaf['m_eff']} "
          f"wall={out['wall_s']:.1f}s")
    return out


# ============================================ Route B, large dim: Lanczos
# Full-reorth Arnoldi stores a dim x m basis (6 GB at n=24 leaf, m=250) and
# is unusable beyond that.  S = D^-1/2 M^T D^1/2 (D = diag(pi_mass)) is
# symmetric by detailed balance, so a 3-term Lanczos recurrence needs three
# vectors.  Pass 1 records (alpha, beta); pass 2 replays the recurrence and
# accumulates the Ritz vector.  sqrt(pi) (eigenvalue 1) is projected out every
# step.  Convergence is judged by the explicit residual |S y - lam y|.
def _lanczos_setup(n, marked):
    F = build(n, 'mixed', marked, query='single_zero', verbose=False)
    alloc_buffers(F, np.float64)
    kern = edge_kernel(Q, 'mixed')
    pim = pi_mass(F, np.float64).reshape(-1)
    sq = np.sqrt(pim)
    isq = np.divide(1.0, sq, out=np.zeros_like(sq), where=sq > 0)
    buf = np.empty(F.dims, dtype=np.float64)
    mv = make_matvec(F, kern, n, buf)

    def S(w):
        out = mv(w*sq)
        out *= isq
        out -= sq*float(sq @ out)
        return out
    iq = int(np.ravel_multi_index(index_of(F, F.query_mask), F.dims))
    i0 = int(np.ravel_multi_index(index_of(F, 0), F.dims))
    w0 = -sq.copy()
    w0[iq] += isq[iq]
    w0 -= sq*float(sq @ w0)
    w0 /= np.linalg.norm(w0)
    return F, S, sq, isq, pim, w0, iq, i0


def _lanczos_iter(S, w0, m, deadline, coef=None, state_path=None):
    """ coef=None: pass 1, returns (alpha, beta).  coef given: pass 2, returns
    (alpha, beta, y = sum_j coef[j] q_j). """
    al, be = [], []
    q_prev = np.zeros_like(w0)
    q = w0.copy()
    y = np.zeros_like(w0) if coef is not None else None
    b = 0.0
    j0 = 0
    if state_path and os.path.exists(state_path):      # resume a pass-2 replay
        st = np.load(state_path)
        q_prev, q, y = st['q_prev'], st['q'], st['y']
        b, j0 = float(st['b']), int(st['j'])
        al, be = list(st['al']), list(st['be'])
    for j in range(j0, m):
        if deadline is not None and time.perf_counter() > deadline:
            if coef is None:
                break
            np.savez(state_path, q_prev=q_prev, q=q, y=y, b=b, j=j, al=al, be=be)
            return None, None, None
        if y is not None:
            y += coef[j]*q
        r = S(q)
        a = float(q @ r)
        r -= a*q
        r -= b*q_prev
        b = float(np.linalg.norm(r))
        al.append(a); be.append(b)
        if b < 1e-14:
            break
        q_prev, q = q, r/b
    return np.array(al), np.array(be), y


def _ritz_top(al, be):
    m = len(al)
    T = np.diag(al) + np.diag(be[:m-1], 1) + np.diag(be[:m-1], -1)
    ev, V = np.linalg.eigh(T)
    ok = [k for k in range(m) if ev[k] < 1 - 1e-7 and abs(V[0, k]) > 1e-8]
    k = max(ok, key=lambda k: ev[k])
    # Lanczos-internal residual estimate for this Ritz pair
    return float(ev[k]), V[:, k].copy(), float(abs(be[m-1]*V[m-1, k]))


def lanczos_run(n, which, m, do_pass, budget_s):
    t0 = time.perf_counter()
    root, leaf = root_leaf_vertices(n)
    marked = root if which == 'root' else leaf
    F, S, sq, isq, pim, w0, iq, i0 = _lanczos_setup(n, marked)
    ck = os.path.join(RESULTS_DIR, f'lanczos_n{n}_{which}_pass1.npz')
    if do_pass in ('1', 'both'):
        al, be, _ = _lanczos_iter(S, w0, m, t0 + budget_s*(0.45 if do_pass == 'both' else 0.85))
        np.savez(ck, al=al, be=be)
        lam, c, est = _ritz_top(al, be)
        print(f'pass1 n={n} {which}: m={len(al)} lam={lam:.12f} ritz_resid_est={est:.2e} '
              f'wall={time.perf_counter()-t0:.0f}s', flush=True)
        write_json(f'lanczos_n{n}_{which}_pass1.json',
                   dict(n=n, which=which, marked=marked, dim=F.dim, m=len(al), lam=lam,
                        ritz_resid_est=est, wall_s=time.perf_counter()-t0))
        if do_pass == '1':
            return
    d = np.load(ck)
    al0, be0 = d['al'], d['be']
    lam, c, est = _ritz_top(al0, be0)
    sp = os.path.join(RESULTS_DIR, f'lanczos_n{n}_{which}_pass2_state.npz')
    al, be, y = _lanczos_iter(S, w0, len(al0), t0 + budget_s*0.8, coef=c, state_path=sp)
    if y is None:
        print(f'pass2 n={n} {which}: checkpointed, rerun --do_pass 2 to continue', flush=True)
        return
    if os.path.exists(sp):
        os.remove(sp)
    replay_diff = float(np.max(np.abs(al - al0)))
    y /= np.linalg.norm(y)
    r = S(y)
    lam_rq = float(y @ r)
    resid = float(np.linalg.norm(r - lam_rq*y))
    f1 = y*isq                      # unit pi-norm since |y|_2 = 1
    if f1[iq] < 0:
        f1 = -f1
    phi0 = 1.0/(2**n + 1)
    f1_0, f1_bv = float(f1[i0]), float(f1[iq])
    Eabs = float(np.sum(pim*np.abs(f1)))
    N = -phi0/f1_0
    out = dict(n=n, which=which, marked=marked, dim=F.dim, route='B_lumped_lanczos',
               m=len(al0), lam_ritz=lam, lam_rayleigh=lam_rq, resid=resid,
               ritz_resid_est=est, replay_alpha_maxdiff=replay_diff,
               f1_at_0=f1_0, f1_at_bv=f1_bv, Epi_abs_f1=Eabs, phi0=phi0, N=N,
               m_n=((N**2 + phi0**2)*(4.0**n - 1) + 1)/2**n,
               theta=N*Eabs/(2*phi0), Qhat_v=phi0 + N*f1_bv, A1_v=f1_bv*Eabs,
               wall_s=time.perf_counter()-t0)
    print({k: v for k, v in out.items()}, flush=True)
    write_json(f'lanczos_n{n}_{which}.json', out)


# ============================================================== stages
def stage_route_a():
    out = {}
    for n in (7, 11, 15):
        out[n] = route_a(n)
        write_json(f'route_a_n{n}.json', out[n])
    return out


def stage_validate_small(m_max=160, budget_s=580):
    """ Route B at n=7,11,15, cross-checked against Route A (<1% target). """
    deadline = time.perf_counter() + budget_s
    out = {}
    for n in (7, 11, 15):
        root, leaf = root_leaf_vertices(n)
        rb = route_b_pair(n, root, leaf, m_max, min(deadline, time.perf_counter() + 120))
        ra = route_a(n)
        checks = {}
        for key, a_key, b_key in [
            ('m_n', 'm_n', 'm_n'), ('theta', 'theta', 'theta'),
            ('Qhat_root', 'Qhat_root', 'Qhat_root'), ('Qhat_leaf', 'Qhat_leaf', 'Qhat_leaf'),
            ('A1_root', 'A1_root', 'A1_root'), ('A1_leaf', 'A1_leaf', 'A1_leaf'),
        ]:
            av, bv = ra[a_key], rb[b_key]
            checks[key] = dict(route_a=av, route_b=bv,
                                rel_err=abs(av - bv) / max(abs(av), 1e-300))
        out[n] = dict(route_a=ra, route_b=rb, checks=checks)
        max_rel = max(c['rel_err'] for c in checks.values())
        print(f'VALIDATE n={n}: max rel_err over 6 quantities = {max_rel:.3e} '
              f'({"PASS" if max_rel < 0.01 else "FAIL"} <1% gate)')
        write_json(f'validate_n{n}.json', out[n])
    return out


def stage_large(n, m_max, budget_s=560):
    root, leaf = root_leaf_vertices(n)
    deadline = time.perf_counter() + budget_s
    out = route_b_pair(n, root, leaf, m_max, deadline)
    write_json(f'route_b_n{n}.json', out)
    return out


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument('--stage', required=True,
                     choices=['routeA', 'validate', 'n23', 'n24', 'n31', 'all_small', 'lanczos'])
    ap.add_argument('--n', type=int)
    ap.add_argument('--which', choices=['root', 'leaf'])
    ap.add_argument('--do_pass', choices=['1', '2', 'both'], default='both')
    ap.add_argument('--m_max', type=int, default=160)
    ap.add_argument('--budget_s', type=float, default=560)
    args = ap.parse_args()

    if args.stage == 'lanczos':
        lanczos_run(args.n, args.which, args.m_max, args.do_pass, args.budget_s)
        return
    if args.stage == 'routeA':
        stage_route_a()
    elif args.stage == 'validate':
        stage_validate_small(m_max=args.m_max, budget_s=args.budget_s)
    elif args.stage == 'all_small':
        stage_route_a()
        stage_validate_small(m_max=args.m_max, budget_s=args.budget_s)
    elif args.stage == 'n23':
        stage_large(23, m_max=args.m_max, budget_s=args.budget_s)
    elif args.stage == 'n24':
        stage_large(24, m_max=args.m_max, budget_s=args.budget_s)
    elif args.stage == 'n31':
        stage_large(31, m_max=args.m_max, budget_s=args.budget_s)


if __name__ == '__main__':
    main()
