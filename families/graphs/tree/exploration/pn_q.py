#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
Task set (see pn_q_notes.md for the running log):

(1) Diagnose the q=3, n=31 root-vs-leaf N disagreement (29% in m_n).
(2) p_n := Qhat(S subset L) (L = one root subtree; also S subset L+root) and
    c_n := m_n/p_n^2, for q=2,3,4 at n=7,15 (brute force) and n=31 (lumped
    root-probe Lanczos).
(3) Budget-permitting extension (see notes for the outcome).

READS ONLY from mn_anatomy.py, mn_arity.py, mn_exact.py, shape_lumped.py (no
edits to any of them) -- reuses `mn_anatomy.root_halves`,
`mn_anatomy.cumulative_subset_qhat`, `mn_arity.compute_qsd_q`,
`mn_arity.m_n_exact_general`, `mn_arity._lanczos_setup`,
`mn_exact._lanczos_iter` as building blocks; only the general-q root-probe
cumulative-label Route B driver (`n31_pn_lumped`, generalizing
`mn_anatomy.n31_lumped_cumulative` past its q=2/marked=0 hard-wiring) and the
brute-force driver (`exact_pn`) are new code.

Results -> results/pn_q/*.json (gitignored). Log -> pn_q_notes.md.
"""
import os
import sys
import json
import time
import math

import numpy as np

_HERE = os.path.dirname(os.path.abspath(__file__))
_ROOT = os.path.dirname(os.path.dirname(os.path.dirname(_HERE)))
if _ROOT not in sys.path:
    sys.path.insert(0, _ROOT)

from families.graphs.tree.shape_lumped import build_tree, index_of          # noqa: E402
from families.graphs.tree.mn_anatomy import (                                # noqa: E402
    root_halves, cumulative_subset_qhat,
)
from families.graphs.tree.mn_arity import (                                  # noqa: E402
    compute_qsd_q, m_n_exact_general, _lanczos_setup, root_leaf_vertices,
)
from families.graphs.tree.mn_exact import _lanczos_iter                     # noqa: E402

RESULTS_DIR = os.path.join(_HERE, 'results', 'pn_q')
os.makedirs(RESULTS_DIR, exist_ok=True)


def write_json(name, obj):
    path = os.path.join(RESULTS_DIR, name)
    with open(path, 'w') as f:
        json.dump(obj, f, indent=1)
    print(f'  wrote {path}', flush=True)


# =============================================================== task 2, n<=15
def exact_pn(n, q):
    """ Brute-force (n=7,15): full QSD q_full (`compute_qsd_q`), m_n
    (`m_n_exact_general`), and p_n = Qhat(S subset L) / Qhat(S subset L+root)
    via `cumulative_subset_qhat` (q-agnostic: it only sums q_full over a bit
    mask, so mn_anatomy.py's q=2-built helper is reused unmodified). """
    t0 = time.perf_counter()
    edge_list, children, parent = build_tree(n, 2)
    qsd = compute_qsd_q(n, edge_list, q)
    N_full = 1 << n
    q_full = np.zeros(N_full)
    q_full[qsd['idx']] = qsd['q']
    mn_true = m_n_exact_general(q_full, q)
    Lmask, Rmask, root_bit, Lverts, Rverts = root_halves(n, children)
    cum = cumulative_subset_qhat(n, q_full, Lmask, root_bit)
    p_n = cum['Qhat_S_subset_L']
    p_n_root = cum['Qhat_S_subset_Lroot']
    out = dict(n=n, q=q, route='A_exact', wall_s=time.perf_counter() - t0,
               m_n=mn_true, p_n=p_n, p_n_root=p_n_root,
               c_n=mn_true / p_n ** 2, ln_p_n=math.log(p_n))
    write_json(f'pn_q{q}_n{n}.json', out)
    print(f"exact_pn q={q} n={n}: p_n={p_n:.6e} p_n_root={p_n_root:.6e} "
          f"m_n={mn_true:.6e} c_n={out['c_n']:.4f} wall={out['wall_s']:.1f}s")
    return out


# =============================================================== task 2, n=31
def n31_pn_lumped(q, m=400, budget_s=280):
    """ General-q version of `mn_anatomy.n31_lumped_cumulative`: root-probe
    (Stab(root)-lumped) two-pass Lanczos, general phi0=1/(q^n+1)
    (`mn_arity.mn_formulas`'s correction; mn_anatomy.py's version is q=2-only
    hard-wired to 1/(2^n+1), hence not reused for q>2), evaluated at the
    cumulative-subset labels via `index_of`, not just the single-zero query
    column. """
    n = 31
    edge_list, children, parent = build_tree(n, 2)
    root, leaf = root_leaf_vertices(n, 2)
    Lmask, Rmask, root_bit, Lverts, Rverts = root_halves(n, children)
    full_mask = (1 << n) - 1
    b_S_le_L = full_mask ^ (Rmask | root_bit)
    b_S_le_Lroot = full_mask ^ Rmask
    b_zero = 0

    t0 = time.perf_counter()
    F, S, sq, isq, pim, w0, iq, i0 = _lanczos_setup(n, 2, q, root)
    al, be, _ = _lanczos_iter(S, w0, m, t0 + budget_s * 0.4)
    m_eff = len(al)
    T = np.diag(al) + np.diag(be[:m_eff - 1], 1) + np.diag(be[:m_eff - 1], -1)
    ev, V = np.linalg.eigh(T)
    ok = [k for k in range(m_eff) if ev[k] < 1 - 1e-7 and abs(V[0, k]) > 1e-8]
    k = max(ok, key=lambda k: ev[k])
    lam, c = float(ev[k]), V[:, k].copy()
    print(f'q={q} n=31 pass1: dim={F.dim:,} m={m_eff} lam={lam:.12f} '
          f'wall={time.perf_counter() - t0:.0f}s', flush=True)
    al2, be2, y = _lanczos_iter(S, w0, m_eff, t0 + budget_s, coef=c)
    if y is None:
        print(f'q={q} n=31: pass2 did not finish in budget -- skipping', flush=True)
        return None
    y /= np.linalg.norm(y)
    r = S(y)
    resid = float(np.linalg.norm(r - float(y @ r) * y))
    f1 = y * isq
    if f1[iq] < 0:
        f1 = -f1
    phi0 = 1.0 / (q ** n + 1)
    N = -phi0 / float(f1[i0])

    def qhat_at(label):
        pos = int(np.ravel_multi_index(index_of(F, label), F.dims))
        return phi0 + N * float(f1[pos])

    p_n = qhat_at(b_S_le_L)
    p_n_root = qhat_at(b_S_le_Lroot)
    m_n = ((N ** 2 + phi0 ** 2) * (q ** (2 * n) - 1) + 1) / q ** n
    out = dict(n=n, q=q, route='B_lumped_lanczos_root', dim=F.dim, m=m_eff,
               lam=lam, resid=resid, wall_s=time.perf_counter() - t0,
               phi0=phi0, N=N, f1_at_0=float(f1[i0]), m_n=m_n,
               p_n=p_n, p_n_root=p_n_root, c_n=m_n / p_n ** 2,
               ln_p_n=math.log(p_n))
    write_json(f'pn_q{q}_n31.json', out)
    print(f"n31_pn_lumped q={q}: p_n={p_n:.6e} p_n_root={p_n_root:.6e} "
          f"m_n={m_n:.6e} c_n={out['c_n']:.4f} resid={resid:.2e} "
          f"wall={out['wall_s']:.0f}s", flush=True)
    return out


# ============================================== degenerate-mode spread (task1)
def n31_pn_degenerate_spread(q, m=400, total_budget_s=560, tol=1e-6):
    """ Task 1's diagnosis (see pn_q_notes.md): the root-lumped top
    nontrivial eigenvalue at n=31 is (near-)exactly triply degenerate --
    q-INDEPENDENT (confirmed at q=2,3,4 alike via a Cullum-Willoughby
    ghost-eigenvalue test at q=3: the 3 near-identical Ritz values persist to
    1e-15/1e-16 under the first-row/col-deleted recursion, so this is a
    genuine multiplicity of the tree's root-symmetric sector at n=31, not a
    Lanczos artifact). A single Lanczos run converges to an ARBITRARY
    combination within that degenerate eigenspace, so N/p_n/m_n from any one
    run carry no error bar unless the spread ACROSS the degenerate directions
    is reported. This function replays pass-2 separately for each near-top
    Ritz direction (eigenvalue within `tol` of the top) and reports the
    resulting spread in N, p_n, m_n as the honest uncertainty. """
    n = 31
    edge_list, children, parent = build_tree(n, 2)
    root, leaf = root_leaf_vertices(n, 2)
    Lmask, Rmask, root_bit, Lverts, Rverts = root_halves(n, children)
    full_mask = (1 << n) - 1
    b_S_le_L = full_mask ^ (Rmask | root_bit)

    t0 = time.perf_counter()
    F, S, sq, isq, pim, w0, iq, i0 = _lanczos_setup(n, 2, q, root)
    al, be, _ = _lanczos_iter(S, w0, m, t0 + total_budget_s * 0.3)
    m_eff = len(al)
    T = np.diag(al) + np.diag(be[:m_eff - 1], 1) + np.diag(be[:m_eff - 1], -1)
    ev, V = np.linalg.eigh(T)
    order = np.argsort(-ev)
    lam_top = ev[order[0]]
    deg_idx = [k for k in order if ev[k] < 1 - 1e-7 and abs(V[0, k]) > 1e-8
               and (lam_top - ev[k]) < tol]
    print(f'q={q} n=31: {len(deg_idx)} near-degenerate direction(s) within '
          f'{tol:.0e} of lam_top={lam_top:.12f}, pass1 wall='
          f'{time.perf_counter() - t0:.0f}s', flush=True)
    phi0 = 1.0 / (q ** n + 1)
    modes = []
    for j, k in enumerate(deg_idx):
        remaining = total_budget_s - (time.perf_counter() - t0)
        if remaining < 40:
            print(f'  mode {j}: budget exhausted, stopping', flush=True)
            break
        c = V[:, k].copy()
        al2, be2, y = _lanczos_iter(S, w0, m_eff, time.perf_counter() + remaining, coef=c)
        if y is None:
            print(f'  mode {j}: pass2 timed out', flush=True)
            break
        y /= np.linalg.norm(y)
        f1 = y * isq
        if f1[iq] < 0:
            f1 = -f1
        N = -phi0 / float(f1[i0])
        pos = int(np.ravel_multi_index(index_of(F, b_S_le_L), F.dims))
        p_n = phi0 + N * float(f1[pos])
        m_n = ((N ** 2 + phi0 ** 2) * (q ** (2 * n) - 1) + 1) / q ** n
        modes.append(dict(k=int(k), lam=float(ev[k]), N=N, p_n=p_n, m_n=m_n,
                           f1_at_0=float(f1[i0])))
        print(f'  mode {j} (lam={ev[k]:.12f}): N={N:.4e} p_n={p_n:.4e} '
              f'm_n={m_n:.4e}', flush=True)
    if not modes:
        return None
    Ns = [mm['N'] for mm in modes]
    pns = [mm['p_n'] for mm in modes]
    mns = [mm['m_n'] for mm in modes]
    out = dict(n=n, q=q, route='B_lumped_lanczos_root_degenerate_spread',
               n_modes=len(modes), modes=modes, wall_s=time.perf_counter() - t0,
               N_mean=float(np.mean(Ns)), N_spread=float(np.max(Ns) - np.min(Ns)),
               p_n_mean=float(np.mean(pns)),
               p_n_spread=float(np.max(pns) - np.min(pns)),
               m_n_mean=float(np.mean(mns)),
               m_n_spread=float(np.max(mns) - np.min(mns)))
    write_json(f'pn_q{q}_n31_degenerate_spread.json', out)
    print(f"q={q} n=31 spread over {len(modes)} modes: p_n={out['p_n_mean']:.4e} "
          f"+/- {out['p_n_spread']:.4e}  m_n={out['m_n_mean']:.4e} +/- "
          f"{out['m_n_spread']:.4e}  wall={out['wall_s']:.0f}s", flush=True)
    return out


# ==================================================================== table
def table_task2():
    rows = {}
    for q in (2, 3, 4):
        for n in (7, 15):
            fp = os.path.join(RESULTS_DIR, f'pn_q{q}_n{n}.json')
            rows[(q, n)] = json.load(open(fp)) if os.path.exists(fp) else exact_pn(n, q)
        fp31 = os.path.join(RESULTS_DIR, f'pn_q{q}_n31.json')
        if os.path.exists(fp31):
            rows[(q, 31)] = json.load(open(fp31))
    print('\nq  n   p_n         ln p_n     c_n')
    for q in (2, 3, 4):
        for n in (7, 15, 31):
            if (q, n) in rows:
                r = rows[(q, n)]
                print(f"{q}  {n:3d} {r['p_n']:.6e} {r['ln_p_n']:9.4f} {r['c_n']:.4f}")
    return rows


if __name__ == '__main__':
    import argparse
    ap = argparse.ArgumentParser()
    ap.add_argument('--stage', required=True,
                     choices=['exact', 'lumped31', 'degenerate_spread', 'table'])
    ap.add_argument('--q', type=int)
    ap.add_argument('--n', type=int)
    args = ap.parse_args()
    if args.stage == 'exact':
        exact_pn(args.n, args.q)
    elif args.stage == 'lumped31':
        n31_pn_lumped(args.q)
    elif args.stage == 'degenerate_spread':
        n31_pn_degenerate_spread(args.q)
    elif args.stage == 'table':
        table_task2()
