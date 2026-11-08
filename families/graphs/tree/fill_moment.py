#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
fill_moment: does a first-passage exponential moment reproduce
p_n = Qhat(S subset L), the QSD probability that the identity set sits
inside one root subtree?

Reuses dual_qsd.py's exact machinery (compute_qsd: the QSD Q of the dual
growth chain P's transient block, eigenvalue lam1) rather than
reimplementing it. All n=7/11/15 computation is exact dense/sparse linear
algebra on 2^n states (<=32768) -- fast, well under the 600s cap.

Exact identity derived (see fill_moment_tight.md for the writeup):
Let C = {nonempty S subset L} (transient states confined to L), Bc = the
other transient states (S has a vertex in R or at root), T = P restricted
to C x C (sub-stochastic: loses mass to both the empty set and to Bc),
U = P restricted to Bc x C (one-step flux INTO C from outside). Since Q is
the left QSD of the FULL transient block (Q P_T = lam1 Q), splitting the
balance equation over C/Bc gives exactly

    p_n = Qhat(C) = Q_Bc . U . (lam1 I - T)^{-1} . 1                  (*)

-- a last-exit decomposition: p_n is the QSD's flux into confinement,
propagated forward by the resolvent of the confined sub-chain evaluated at
the eigenvalue lam1. (lam1 I - T)^{-1} 1 (x) = lam1^{-1} sum_k z^k P_x(tau
> k), z = 1/lam1 > 1, so it is (an affine transform of) the confinement
generating function G(z)(x) = E_x[z^tau_exit], tau_exit = exit time from C
(to the empty set OR to Bc) -- the object the task calls E_L[e^{mu tau}].

Results -> results/fill_moment/*.json, running log -> fill_moment_notes.md
(both appended incrementally).
"""
import os
import sys
import json
import time

import numpy as np
import scipy.sparse as sp
from scipy.sparse.linalg import spsolve

_HERE = os.path.dirname(os.path.abspath(__file__))
_ROOT = os.path.dirname(os.path.dirname(os.path.dirname(_HERE)))
if _ROOT not in sys.path:
    sys.path.insert(0, _ROOT)

from families.graphs.tree.shape_lumped import build_tree, subtree_vertices   # noqa: E402
from families.graphs.tree.dual_qsd import compute_qsd, W1                     # noqa: E402
from families.graphs.tree.mu_ref import MU                                    # noqa: E402

RESULTS_DIR = os.path.join(_HERE, 'results', 'fill_moment')
os.makedirs(RESULTS_DIR, exist_ok=True)



def mask_of(vertices):
    m = 0
    for v in vertices:
        m |= (1 << v)
    return m


def root_subtrees(n):
    edge_list, children, parent = build_tree(n, 2)
    root = 0
    c0, c1 = children[root]
    L = subtree_vertices(children, c0)
    R = subtree_vertices(children, c1)
    return edge_list, mask_of(L), mask_of(R), root


def region_split(idx, region_mask):
    """idx: sorted array of transient state ints. Returns (C_states,
    Bc_states) with C = {s in idx : s subset region_mask, s != 0}."""
    in_region = (idx & ~region_mask) == 0
    C = idx[in_region]
    Bc = idx[~in_region]
    return C, Bc


def submatrix(P_csr, rows, cols):
    return P_csr[rows][:, cols]


def confinement_generating_fn(T, r, z):
    """G(z)(x) = E_x[z^tau_exit], tau_exit = exit time from C (to empty set
    or to Bc). Exact solve of (I - z T) G = z r."""
    nC = T.shape[0]
    A = sp.eye(nC, format='csc') - z * T.tocsc()
    G = spsolve(A, z * r)
    return np.asarray(G).ravel()


def resolvent_ones(T, lam1):
    """(lam1 I - T)^{-1} 1, the quantity appearing in the exact identity (*)."""
    nC = T.shape[0]
    A = (lam1 * sp.eye(nC, format='csc') - T.tocsc())
    ones = np.ones(nC)
    return np.asarray(spsolve(A, ones)).ravel()


def analyze_n(n, log):
    t0 = time.perf_counter()
    edge_list, L_mask, R_mask, root = root_subtrees(n)
    root_mask = 1 << root
    qsd = compute_qsd(n, edge_list, reflect=False)
    idx, q, lam1, P = qsd['idx'], qsd['q'], qsd['lam1'], qsd['P']

    # p_n = Qhat(S subset L), direct
    inL = (idx & ~L_mask) == 0
    p_n = float(np.sum(q[inL]))

    # --- exact identity (*) for region C = {S subset L, S != 0} ---
    # NOTE: P is the full 2^n x 2^n sparse matrix -- must index it by the
    # actual state integers (bitmasks), not by position within `idx`.
    C, Bc = region_split(idx, L_mask)
    posC = {int(s): i for i, s in enumerate(C)}

    T = submatrix(P, C, C)
    U = submatrix(P, Bc, C)
    q_Bc = q[np.searchsorted(idx, Bc)]

    res1 = resolvent_ones(T, lam1)
    p_n_check = float(q_Bc @ (U @ res1))
    rel_err_identity = abs(p_n_check - p_n) / p_n

    # generating function at z = 1/lam1 (exact eigenvalue) and z = exp(mu/(n-1))
    # (task's ring-time mu constant), both evaluated at x = L itself.
    posL = posC.get(L_mask)
    row_L = np.zeros(len(C)); row_L[posL] = 1.0
    r_exit = 1.0 - np.asarray(T.sum(axis=1)).ravel()  # prob leaving C in one step

    z_exact = 1.0 / lam1
    G_exact = confinement_generating_fn(T, r_exit, z_exact)
    GL_exact = G_exact[posL]

    q_val = 2  # tree is built at q=2 in dual_qsd (W1 = 1/(2^2+1))
    mu = MU[q_val]
    z_mu = float(np.exp(mu / (n - 1)))
    # z_mu must stay below 1/rho(T) for finiteness; rho(T) ~ lam1_T < lam1 usually
    G_mu = confinement_generating_fn(T, r_exit, z_mu)
    GL_mu = G_mu[posL]

    # "return-weighted": entry distribution ~ Q_Bc(s) * U(s, x), i.e. how the
    # exact identity (*) actually re-enters C, restricted+renormalised.
    entry_weight = q_Bc @ U          # a vector over C
    entry_weight = np.asarray(entry_weight).ravel()
    entry_weight = entry_weight / entry_weight.sum()
    G_ret_exact = float(entry_weight @ G_exact)
    G_ret_mu = float(entry_weight @ G_mu)

    # also L union root as an alternative starting region (region C')
    Lroot_mask = L_mask | root_mask
    Cp, Bcp = region_split(idx, Lroot_mask)
    posCp = {int(s): i for i, s in enumerate(Cp)}
    Tp = submatrix(P, Cp, Cp)
    r_exit_p = 1.0 - np.asarray(Tp.sum(axis=1)).ravel()
    G_exact_p = confinement_generating_fn(Tp, r_exit_p, z_exact)
    G_mu_p = confinement_generating_fn(Tp, r_exit_p, z_mu)
    GLroot_exact = G_exact_p[posCp[Lroot_mask]]
    GLroot_mu = G_mu_p[posCp[Lroot_mask]]

    out = dict(
        n=n, q=q_val, mu=mu, lam1=lam1, p_n=p_n, p_n_check=p_n_check,
        rel_err_identity=rel_err_identity,
        z_exact=z_exact, z_mu=z_mu,
        GL_exact=float(GL_exact), GL_mu=float(GL_mu),
        G_ret_exact=G_ret_exact, G_ret_mu=G_ret_mu,
        GLroot_exact=float(GLroot_exact), GLroot_mu=float(GLroot_mu),
        inv_GL_exact=1.0 / float(GL_exact), inv_GL_mu=1.0 / float(GL_mu),
        inv_GLroot_mu=1.0 / float(GLroot_mu),
        wall_s=time.perf_counter() - t0,
    )
    line = (f"n={n}: p_n={p_n:.6e}  identity check p_n_check={p_n_check:.6e} "
            f"(rel_err={rel_err_identity:.2e})  GL_exact={GL_exact:.4e} "
            f"GL_mu={GL_mu:.4e}  GLroot_mu={GLroot_mu:.4e}  "
            f"G_ret_mu={G_ret_mu:.4e}  [{out['wall_s']:.1f}s]")
    print(line)
    log.write(line + "\n"); log.flush()
    with open(os.path.join(RESULTS_DIR, f'exact_n{n}.json'), 'w') as f:
        json.dump(out, f, indent=1)
    return out


def main():
    log_path = os.path.join(_HERE, 'fill_moment_notes.md')
    with open(log_path, 'a') as log:
        log.write(f"\n## run at {time.strftime('%Y-%m-%d %H:%M:%S')}\n")
        log.write("Part (a): exact identity + candidate moments, n=7,11,15\n")
        results = {}
        for n in (7, 11, 15):
            results[n] = analyze_n(n, log)

        # cross-n comparison of candidates against p_n (up to a calibration const)
        log.write("\ncandidate * p_n products (should be ~constant if candidate "
                   "~ 1/p_n up to overall const):\n")
        for key in ('GL_exact', 'GL_mu', 'GLroot_mu', 'G_ret_mu', 'G_ret_exact'):
            vals = [results[n]['p_n'] * results[n][key] for n in (7, 11, 15)]
            ratios = [vals[i + 1] / vals[i] for i in range(len(vals) - 1)]
            line = f"  p_n*{key}: {vals}  consecutive ratios: {ratios}"
            print(line); log.write(line + "\n")
    return results



# ============================================================
# Part (d): Fleming-Viot / resampled-particle Monte Carlo of p_n
# ============================================================
def fv_estimate(n, q, nparticles=4000, nlayers=400000, burn_frac=0.5,
                 record_every=20, seed=0, log=None):
    """Fleming-Viot estimate of p_n = Qhat(S subset L) for the dual growth
    chain P (build_layer_operator/dual_kernel's forward rule): each layer,
    every surviving particle picks a uniform random edge; a boundary edge
    (exactly one endpoint in S) shrinks (removes the inside endpoint) w.p.
    w1 = 1/(q^2+1), else grows (adds the outside endpoint). Absorbed
    particles (S=0 or S=full) are instantly resampled from a uniformly
    chosen SURVIVING particle (standard FV resampling) -- the long-run
    empirical law of survivors is the QSD Q. Fully vectorised over
    particles with numpy int64 (n <= 63 fits in an int64 bitmask)."""
    rng = np.random.default_rng(seed)
    edge_list, L_mask, R_mask, root = root_subtrees(n)
    ne = len(edge_list)
    I = np.array([e[0] for e in edge_list], dtype=np.int64)
    J = np.array([e[1] for e in edge_list], dtype=np.int64)
    full_mask = (1 << n) - 1
    q2 = q * q
    w1 = 1.0 / (q2 + 1.0)

    # init: a middling nonempty proper subset (e.g. just the root) for all
    S = np.full(nparticles, 1 << root, dtype=np.int64)

    burn = int(nlayers * burn_frac)
    frac_series = []
    t0 = time.perf_counter()
    for layer in range(nlayers):
        e = rng.integers(0, ne, size=nparticles)
        ii, jj = I[e], J[e]
        bi = (S >> ii) & 1
        bj = (S >> jj) & 1
        boundary = bi != bj
        if boundary.any():
            r = rng.random(nparticles)
            shrink = boundary & (r < w1)
            grow = boundary & ~shrink
            inside_is_i = bi == 1
            # shrink: clear the inside endpoint's bit
            clr_idx = np.where(shrink, np.where(inside_is_i, ii, jj), 0)
            S = np.where(shrink, S & ~(np.int64(1) << clr_idx), S)
            # grow: set the outside endpoint's bit
            set_idx = np.where(grow, np.where(inside_is_i, jj, ii), 0)
            S = np.where(grow, S | (np.int64(1) << set_idx), S)

        absorbed = (S == 0) | (S == full_mask)
        nab = int(absorbed.sum())
        if nab > 0:
            survivors = np.where(~absorbed)[0]
            if survivors.size > 0:
                choice = survivors[rng.integers(0, survivors.size, size=nab)]
                S[absorbed] = S[choice]
            else:
                S[:] = 1 << root  # degenerate reset, should not happen for reasonable N

        if layer >= burn and (layer - burn) % record_every == 0:
            inL = (S & ~L_mask) == 0
            frac_series.append(float(np.mean(inL)))

        if time.perf_counter() - t0 > 560:
            if log:
                log.write(f"  [fv n={n} q={q}] time budget hit at layer {layer}/{nlayers}\n")
            break

    frac_series = np.array(frac_series)
    mean = float(frac_series.mean()) if len(frac_series) else float('nan')
    # crude block-bootstrap error bar (10 blocks) to account for autocorrelation
    nb = 10
    if len(frac_series) >= nb:
        blocks = np.array_split(frac_series, nb)
        block_means = np.array([b.mean() for b in blocks])
        se = float(block_means.std(ddof=1) / np.sqrt(nb))
    else:
        se = float('nan')
    wall = time.perf_counter() - t0
    return dict(n=n, q=q, nparticles=nparticles, nlayers_planned=nlayers,
                nlayers_done=layer + 1, mean=mean, se=se,
                nsamples=len(frac_series), wall_s=wall)


def run_mc_one(n, nparticles, nlayers, log_path):
    """One MC stage, run as its own process invocation so each stays under
    the 600s wall cap independently (fv_estimate also self-limits to 560s)."""
    with open(log_path, 'a') as log:
        log.write(f"\n## MC run at {time.strftime('%Y-%m-%d %H:%M:%S')} n={n}\n")
        res = fv_estimate(n, 2, nparticles=nparticles, nlayers=nlayers, log=log)
        line = (f"MC n={n}: p_n_hat={res['mean']:.4e} +/- {res['se']:.2e} "
                f"(nsamples={res['nsamples']}, N={res['nparticles']}, "
                f"layers={res['nlayers_done']}, {res['wall_s']:.1f}s)")
        print(line); log.write(line + "\n")
        with open(os.path.join(RESULTS_DIR, f'mc_n{n}.json'), 'w') as f:
            json.dump(res, f, indent=1)


if __name__ == '__main__':
    if len(sys.argv) > 1 and sys.argv[1] == 'mc':
        n_ = int(sys.argv[2]); npart_ = int(sys.argv[3]); nlay_ = int(sys.argv[4])
        run_mc_one(n_, npart_, nlay_, os.path.join(_HERE, 'fill_moment_notes.md'))
    else:
        main()
