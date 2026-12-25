"""Sequential-stage (hypoexponential / branching-max) model for the rank-1 amplitude.
Completion time of a height-k subtree: tau_k = X_k + max(tau_{k-1}, tau'_{k-1}), X_k ~ Exp(nu_k),
nu_k = wall gap of level-k edges (ring units). Root probe: A1 ~ E[exp(mu * max(tau, tau'))], mu = root-edge gap.

Extended (task: exact level-resolved gaps via symmetry-character classification of the
FULL, non-Aut-lumped same-sign operator; feed into the stage model; leaf-probe climb
stages; large-h extrapolation). See stage_model_tight.md and stage_model_notes.md.
"""
import os
import sys
import json
import time

import numpy as np
from scipy.signal import lfilter
from scipy.sparse import diags
from scipy.sparse.linalg import eigsh

_HERE = os.path.dirname(os.path.abspath(__file__))
_ROOT = os.path.dirname(os.path.dirname(os.path.dirname(_HERE)))
if _ROOT not in sys.path:
    sys.path.insert(0, _ROOT)

from families.graphs.tree.shape_lumped import build_tree           # noqa: E402
from families.graphs.tree.weight_profile import build_M_sector_q   # noqa: E402
from shared.kernels import stationary                               # noqa: E402

RESULTS_DIR = os.path.join(_HERE, 'results', 'stage_model')
os.makedirs(RESULTS_DIR, exist_ok=True)

DT = 0.004
T = np.arange(0, 250, DT)


def conv_exp(S, nu):
    """Survival function of X + Y, X ~ Exp(nu), Y with survival S (on grid T)."""
    e = np.exp(-nu * DT)
    src = (1 - e) * 0.5 * (S[1:] + S[:-1])
    G = np.ones_like(S)
    G[1:] = lfilter([1], [1, -e], src, zi=[e])[0]
    return G


def ln_A_root(rates_leaf_to_top, mu):
    """rates_leaf_to_top: stage rates from leaf-level edges up to the level just below the root edge."""
    S = np.exp(-rates_leaf_to_top[0] * T)
    for nu in rates_leaf_to_top[1:]:
        S = conv_exp(2 * S - S * S, nu)
    M = 2 * S - S * S
    return float(np.log(1 + mu * np.trapezoid(np.exp(mu * T) * M, T)))


def ln_A_leaf(climb_rates, fill_rates, mu):
    """Leaf probe: the marked leaf's support climbs to the root through h
    edges (rates climb_rates[0..h-1], leaf edge first, root edge last, each
    an independent Exp -- climbing is SEQUENTIAL, not a max). At the level-k
    step (k=1..h-1) the climb must additionally wait for the sibling subtree
    hanging off the climb path (height k) to finish its own fill, modeled with
    the SAME per-level cascade as ln_A_root (fill_rates, deepest first, length
    h-1): the process at that level is max(climb-so-far, sibling-fill), and
    the sibling fill for a height-k subtree is itself 2*S_fill-S_fill^2
    convolved up through fill_rates[0..k-2]. Root edge (climb_rates[-1]=mu's
    own edge) is applied last via the same exp(mu*T) reweighting as
    ln_A_root. NOTE: this is one plausible reading of "leaf probe = h climb
    stages before the fill" -- see stage_model_notes.md for why it does not
    reproduce the exact ln A1(leaf) at n=7 and is reported as inconclusive.
    """
    Sclimb = np.exp(-climb_rates[0] * T)
    Sfill_cum = np.exp(-fill_rates[0] * T) if fill_rates else None
    for k in range(1, len(climb_rates) - 1):
        Sclimb = conv_exp(Sclimb, climb_rates[k])
        if Sfill_cum is not None:
            fill_doubled = 2 * Sfill_cum - Sfill_cum * Sfill_cum
            Sclimb = Sclimb * fill_doubled
            if k <= len(fill_rates) - 1:
                Sfill_cum = conv_exp(Sfill_cum, fill_rates[k])
    S = conv_exp(Sclimb, climb_rates[-1])  # cross the root edge itself
    M = S
    return float(np.log(1 + mu * np.trapezoid(np.exp(mu * T) * M, T)))


# =====================================================================
# Task 1: exact level-resolved gaps via symmetry-character classification
# =====================================================================

def depth_of(v):
    return (v + 1).bit_length() - 1


def _mirror(children, u, w, mapping):
    mapping[u] = w
    mapping[w] = u
    for cu, cw in zip(children[u], children[w]):
        _mirror(children, cu, cw, mapping)


def swap_perm(n, children, v):
    """Vertex permutation swapping v's two children subtrees (identity elsewhere)."""
    perm = list(range(n))
    kids = children[v]
    assert len(kids) == 2, f'vertex {v} is not internal (children={kids})'
    mapping = {}
    _mirror(children, kids[0], kids[1], mapping)
    for u, w in mapping.items():
        perm[u] = w
    return perm


def bit_permute_labels(n, perm):
    """idx[b] = label obtained by moving bit j of b to position perm[j]."""
    N = 1 << n
    b = np.arange(N, dtype=np.int64)
    out = np.zeros(N, dtype=np.int64)
    for j in range(n):
        bit = (b >> j) & 1
        out |= bit << perm[j]
    return out


def full_same_sign_operator(n, q, parity=0):
    """pi-symmetrized full (non-lumped) same-sign layer operator, restricted
    to one parity block. Returns (S_dense, idx, pi_sub)."""
    edge_list, children, parent = build_tree(n, 2)
    M = build_M_sector_q(n, edge_list, 'same', q)
    pi_full = stationary(n, q, 'same', parity=parity)
    idx = np.nonzero(pi_full > 0)[0]
    pi_sub = pi_full[idx]
    Msub = M[idx][:, idx]
    sqrt_pi = np.sqrt(pi_sub)
    S = diags(sqrt_pi) @ Msub @ diags(1.0 / sqrt_pi)
    S = (S + S.T) * 0.5
    return S, idx, pi_sub, children


def mode_symmetry_overlap(vec, idx, perm_full):
    """<vec, P_v vec> for a normalized eigenvector `vec` (indexed by `idx`),
    P_v the involution induced by vertex permutation `perm_full` (length n)."""
    label_perm = perm_full  # already the full-length bit-permuted-label array
    permuted_labels = label_perm[idx]
    pos = np.searchsorted(idx, permuted_labels)
    ok = (idx[pos] == permuted_labels)
    assert ok.all(), 'permutation does not preserve this parity block support'
    return float(vec @ vec[pos])


def level_gaps(n, q, ktop=60, parity=0, tol=1e-10):
    """Diagonalize the full (unlumped) same-sign operator; classify each
    retained eigenvector's symmetry character under swap_perm(v) for one
    canonical v per depth d=0..h-1; return nu_d = (n-1)(1-lam) of the
    slowest mode found antisymmetric (overlap < -0.99) at each depth."""
    t0 = time.perf_counter()
    S, idx, pi_sub, children = full_same_sign_operator(n, q, parity=parity)
    dim = S.shape[0]
    k = min(ktop, dim - 2)
    evals, evecs = eigsh(S, k=k, which='LA', tol=tol, maxiter=8000)
    order = np.argsort(-evals)
    evals, evecs = evals[order], evecs[:, order]
    nt = [j for j in range(len(evals)) if evals[j] < 1 - 1e-8]

    h = depth_of(n - 1) + 1 if n > 1 else 0  # leaves at depth h; deepest internal depth h-1
    # canonical internal vertex at each depth 0..h-1 with two children: BFS leftmost
    canon_v = {}
    for v in range(n):
        d = depth_of(v)
        if len(children[v]) == 2 and d not in canon_v:
            canon_v[d] = v
    perms = {d: bit_permute_labels(n, swap_perm(n, children, v))
             for d, v in canon_v.items()}

    modes = []
    for j in nt:
        vec = evecs[:, j]
        gap = float((n - 1) * (1 - evals[j]))
        overlaps = {d: mode_symmetry_overlap(vec, idx, p) for d, p in perms.items()}
        modes.append(dict(lam=float(evals[j]), gap=gap, overlaps=overlaps))

    # assign: for each depth d, the smallest-gap mode with overlaps[d] < -0.99
    # AND overlaps[d'] > 0.99 for every OTHER canonical d' (pure single-depth
    # antisymmetry, not a mixed/degenerate combination).
    nu = {}
    assign_detail = {}
    for d in canon_v:
        cands = [m for m in modes
                 if m['overlaps'][d] < -0.99
                 and all(m['overlaps'][dp] > 0.99 for dp in canon_v if dp != d)]
        if cands:
            best = min(cands, key=lambda m: m['gap'])
            nu[d] = best['gap']
            assign_detail[d] = dict(gap=best['gap'], lam=best['lam'],
                                     overlaps=best['overlaps'], n_candidates=len(cands))
        else:
            assign_detail[d] = dict(error='no pure single-depth-antisymmetric '
                                     'mode found in top-k window', n_candidates=0)
    wall = time.perf_counter() - t0
    return dict(n=n, q=q, dim=int(dim), ktop=k, h=h, wall_s=wall,
                nu=nu, assign_detail=assign_detail,
                all_modes=[dict(gap=m['gap'], overlaps=m['overlaps']) for m in modes])


def run_task1():
    out = {}
    jobs = [(7, 2, 40), (7, 3, 40), (7, 4, 40),
            (15, 2, 80), (15, 3, 80), (15, 4, 80)]
    for n, q, ktop in jobs:
        t0 = time.perf_counter()
        r = level_gaps(n, q, ktop=ktop)
        wall = time.perf_counter() - t0
        print(f'n={n} q={q}: dim={r["dim"]} wall={wall:.1f}s nu={r["nu"]}', flush=True)
        if wall > 590:
            print(f'  n={n} q={q}: OVER 590s CAP', flush=True)
        out[f'{n}_{q}'] = r
        with open(os.path.join(RESULTS_DIR, f'level_gaps_n{n}_q{q}.json'), 'w') as f:
            json.dump(r, f, indent=1)
    return out


def symmetric_band(modes, ntop=6):
    """mu (=smallest gap, symmetric under every tested swap) and the next
    `ntop` symmetric-band gaps, from a level_gaps()-style mode list."""
    sym = [m for m in sorted(modes, key=lambda m: m['gap'])
           if all(v > 0.99 for v in m['overlaps'].values())]
    return [m['gap'] for m in sym[:ntop]]


# Exact ln A1(root)/ln A1(leaf), q=2/3/4, n=7/15/31 (reference/amplitude.json,
# mn_arity_tight.md route_a_q4_n{7,15}.json; q=4 n=31 excluded, unreliable).
EXACT_ROOT = {(2, 7): 0.8693, (2, 15): 2.7355, (2, 31): 5.0443,
              (3, 7): 1.5524, (3, 15): 3.8296, (3, 31): 5.9571,
              (4, 7): np.log(8.678335), (4, 15): np.log(95.141702)}
EXACT_LEAF = {(2, 7): 1.735, (2, 15): 4.4227, (2, 31): 7.7845,
              (3, 7): 3.1099, (3, 15): 6.7926, (3, 31): 10.5894,
              (4, 7): 4.2724, (4, 15): 8.3807}


def run_task2(gaps_json):
    """Root probe: compare exact-antisymmetric nu_d (task 1, FALSIFIED below)
    against the symmetric-band heuristic (same_band.md's own numbers,
    recovered here rigorously as the swap-SYMMETRIC part of the spectrum)."""
    out = {}
    for n in (7, 15):
        for q in (2, 3, 4):
            r = gaps_json[f'{n}_{q}']
            mu, *band = symmetric_band(r['all_modes'], ntop=4)
            nu = r['nu']
            exact = EXACT_ROOT[(q, n)]
            # rigorous swap-antisymmetric nu_1 as the sole sub-root stage
            # (nu_2 at n=15 was not found within the top-80 window: its
            # depth-2 antisymmetric mode lies beyond this budget's Lanczos
            # window, see stage_model_notes.md).
            nu1_key = '1' if '1' in nu else 1
            pred_antisym = ln_A_root([nu[nu1_key]], mu)
            pred_band1 = ln_A_root(band[:1], mu)
            pred_band2 = ln_A_root(band[:1] if n == 7 else band[:2], mu)
            row = dict(mu=mu, band=band, nu_antisym=nu, exact_ln_A1_root=exact,
                       pred_antisym_nu1=pred_antisym,
                       pred_symband_1level=pred_band1,
                       pred_symband_all_levels=pred_band2)
            out[f'{n}_{q}'] = row
            print(f'n={n} q={q}: exact={exact:.3f} '
                  f'antisym(rigorous)={pred_antisym:.3f} '
                  f'symband(1 lvl)={pred_band1:.3f} '
                  f'symband(all lvls)={pred_band2:.3f}', flush=True)
    return out


def run_task4():
    """Extrapolation: iterate the root recursion to h=12 with a constant
    deep-level rate nu_inf(q), taken from the n=31 (q=2) / n=15 (q=3,4)
    symmetric-band second gap, mu from the same n. Predicted per-doubling
    ln A1(root) increment vs mu*v* and the observed (still-growing) n=7->15,
    15->31 increments."""
    rows = {}
    params = {2: dict(mu=0.3377, nu_inf=0.404, muv=2.187, obs=(1.867, 2.308)),
              3: dict(mu=0.5517, nu_inf=0.6522, muv=2.188, obs=(2.277, 2.128)),
              4: dict(mu=0.6716, nu_inf=0.7728, muv=2.248, obs=None)}
    for q, p in params.items():
        mu = p['mu']
        Tmax = min(650.0 / mu, 3000.0)
        dt = Tmax / 150000
        global T, DT
        T_saved, DT_saved = T, DT
        T = np.arange(0, Tmax, dt)
        DT = dt
        vals = [ln_A_root([p['nu_inf']] * h, mu) for h in range(1, 13)]
        T, DT = T_saved, DT_saved
        incr = np.diff(vals)
        rows[q] = dict(mu=mu, nu_inf=p['nu_inf'], ln_A_root_h1_12=vals,
                        increments=incr.tolist(), asymptotic_increment=float(incr[-1]),
                        mu_vstar=p['muv'], observed_increments=p['obs'])
        print(f'q={q}: asymptotic increment={incr[-1]:.4f} '
              f'(mu*v*={p["muv"]}, observed={p["obs"]})', flush=True)
    return rows


if __name__ == "__main__":
    cmd = sys.argv[1] if len(sys.argv) > 1 else 'demo'
    if cmd == 'task1':
        run_task1()
    elif cmd == 'task2':
        gaps = {}
        for n in (7, 15):
            for q in (2, 3, 4):
                path = os.path.join(RESULTS_DIR, f'level_gaps_n{n}_q{q}.json')
                gaps[f'{n}_{q}'] = json.load(open(path))
        r = run_task2(gaps)
        json.dump(r, open(os.path.join(RESULTS_DIR, 'task2_root_comparison.json'), 'w'), indent=1)
    elif cmd == 'task4':
        r = run_task4()
        json.dump(r, open(os.path.join(RESULTS_DIR, 'task4_extrapolation.json'), 'w'), indent=1)
    else:
        # hand-entered gaps from same_band.md (q=2); exact ln A1(root) = 0.869, 2.736, 5.044
        for name, mu, r in [("n7", .3443, [.78]), ("n15", .3331, [.78, .435]),
                            ("n31", .3377, [.78, .435, .42])]:
            print(name, round(ln_A_root(r, mu), 3))
