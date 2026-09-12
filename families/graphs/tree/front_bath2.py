#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
Deeper-bath front chain: generalises front_bath.py's window of w spine
sites, each carrying an off-spine neighbour y_i with NO subtree of its own,
to a window where each off-spine neighbour carries its own subtree of
depth D (D=1 reproduces front_bath.py exactly; D=2 gives y_i two children,
D=3 gives it a full depth-3 binary subtree). Site i's local state is a
tuple of length 2^D: position 0 = spine bit s_i, positions 1..2^D-1 = the
off-spine subtree in heap order (root = position 1, children of local
index t at positions 1+2t+1, 1+2t+2). Every edge (spine-to-subtree-root,
and within the subtree) follows the same kernel as front_bath.py: (0,0) is
silent, else resample to (1,1) w.p. w0, (1,0)/(0,1) w.p. w1 each. The
window's far wall (depth w-1's spine continuation) keeps the rho closure
only (front_bath.py found vac traps at every depth, so it is not retried).
On an M-advance the new depth-0 site is fresh (subtree all 0, spine 1 by
construction: M+1 is pristine), and old depths 0..w-2 shift to 1..w-1;
depth w-1 is dropped (same lossy-window structure as front_bath.py).

Part 2 (single-edge phase-type law): build the SAME killed generator at
k=1 (absorption on the first M-advance) for the best-affordable (D, w).
Its restriction to non-absorbed states, T, is a sub-generator; T's
dominant left eigenvector (eigenvalue closest to 0, i.e. least negative)
is the quasi-stationary window distribution alpha reached by the chain
conditioned on not yet having advanced -- exactly "the window state at the
moment of arrival", since arrival at k is itself the T-chain's absorption
event. From (alpha, T) the crossing time is phase-type: mean = alpha
(-T)^{-1} 1, tail rate = -Re(dominant eigenvalue of T), and
phi_bath(s) = alpha (-T-sI)^{-1} t0, t0 = -T·1, for s < tail rate. v*_bath
follows by the same inf_s[ln2+ln phi(s)]/s as smoothing.py.
"""
import itertools
import os
import time
import numpy as np
import scipy.sparse as sp
import scipy.sparse.linalg as spla
from scipy.sparse.linalg import expm_multiply
from scipy.optimize import minimize_scalar

MU = {2: 0.3392, 3: 0.55237, 4: 0.67173, 8: 0.8497}
VSTAR_BARE = {2: 6.448, 8: 2.835}  # smoothing.py, r=infinity closed form
TREE_INCR = {2: 8.5, 8: 4.5}       # exact-tree leaf-probe per-doubling incr, n<=31


def rates(q):
    q2 = q * q
    w0 = (q2 - 1) / (q2 + 1)
    w1 = 1.0 / (q2 + 1)
    a = w0 + w1
    rho = (q2 - 1) / q2
    return w0, w1, a, rho


def site_edges(D):
    """Edges within one site's local tuple (len 2**D): (0,1) is
    spine-to-subtree-root; the rest are the subtree's own tree edges."""
    m = (1 << D) - 1
    edges = [(0, 1)]
    for t in range(m):
        for c in (2 * t + 1, 2 * t + 2):
            if c < m:
                edges.append((1 + t, 1 + c))
    return edges, 1 + m


def all_windows(w, site_len):
    for combo in itertools.product([0, 1], repeat=w * site_len):
        yield tuple(tuple(combo[i * site_len:(i + 1) * site_len])
                    for i in range(w))


def window_transitions(sites, w, site_len, edges, w0, w1, a, rho, closure):
    out = []

    if sites[0][0] == 1:
        fresh = (1,) + (0,) * (site_len - 1)

        def shifted(new_s0):
            if w == 1:
                return (fresh,)
            old0 = (new_s0,) + sites[0][1:]
            return (fresh, old0) + sites[1:w - 1]
        out.append((w0, +1, shifted(1)))
        out.append((w1, 0, sites))
        out.append((w1, +1, shifted(0)))

    for i in range(w - 1):
        si, si1 = sites[i][0], sites[i + 1][0]
        if si == 0 and si1 == 0:
            continue

        def upd(a_, b_, i=i):
            t = list(sites)
            t[i] = (a_,) + t[i][1:]
            t[i + 1] = (b_,) + t[i + 1][1:]
            return tuple(t)
        out.append((w0, 0, upd(1, 1)))
        out.append((w1, 0, upd(1, 0)))
        out.append((w1, 0, upd(0, 1)))

    for i in range(w):
        site = sites[i]
        for (pa, pb) in edges:
            va, vb = site[pa], site[pb]
            if va == 0 and vb == 0:
                continue

            def upd2(a_, b_, i=i, pa=pa, pb=pb):
                t = list(sites)
                s = list(t[i]); s[pa] = a_; s[pb] = b_
                t[i] = tuple(s)
                return tuple(t)
            out.append((w0, 0, upd2(1, 1)))
            out.append((w1, 0, upd2(1, 0)))
            out.append((w1, 0, upd2(0, 1)))

    reff = rho if closure == 'rho' else 0.0
    if sites[w - 1][0] == 1:
        def wall0():
            t = list(sites); t[w - 1] = (0,) + t[w - 1][1:]; return tuple(t)
        out.append((w1, 0, wall0()))
    elif reff > 0:
        def wall1():
            t = list(sites); t[w - 1] = (1,) + t[w - 1][1:]; return tuple(t)
        out.append((a * reff, 0, wall1()))

    return out


def build_Q_sparse(q, w, D, closure):
    w0, w1, a, rho = rates(q)
    edges, site_len = site_edges(D)
    states = list(all_windows(w, site_len))
    idx = {st: i for i, st in enumerate(states)}
    n = len(states)
    rows, cols, vals = [], [], []
    diag = np.zeros(n)
    for st in states:
        i = idx[st]
        for (rate, dl, ns) in window_transitions(st, w, site_len, edges, w0, w1, a, rho, closure):
            j = idx[ns]
            rows.append(i); cols.append(j); vals.append(rate)
            diag[i] -= rate
    Qoff = sp.coo_matrix((vals, (rows, cols)), shape=(n, n)).tocsr()
    Q = Qoff + sp.diags(diag)
    return Q, states, idx


def stationary_drift(q, w, D, closure):
    Q, states, idx = build_Q_sparse(q, w, D, closure)
    n = Q.shape[0]
    if n <= 2000:
        A = np.vstack([Q.T.toarray(), np.ones(n)])
        b = np.zeros(n + 1); b[-1] = 1.0
        pi, *_ = np.linalg.lstsq(A, b, rcond=None)
    else:
        # sparse stationary solve: replace one row with normalisation
        M = Q.T.tolil()
        M[0, :] = 1.0
        rhs = np.zeros(n); rhs[0] = 1.0
        pi = spla.spsolve(M.tocsr(), rhs)
    w0, w1, a, rho = rates(q)
    p_active = sum(pi[idx[st]] for st in states if st[0][0] == 1)
    return a * p_active


def build_killed_generator(q, w, D, k, closure):
    w0, w1, a, rho = rates(q)
    edges, site_len = site_edges(D)
    windows = list(all_windows(w, site_len))
    win_idx = {st: i for i, st in enumerate(windows)}
    nwin = len(windows)
    nstates = k * nwin

    def sidx(level, st):
        return level * nwin + win_idx[st]

    rows, cols, vals = [], [], []
    diag = np.zeros(nstates)
    for level in range(k):
        for st in windows:
            i = sidx(level, st)
            for (rate, dl, ns) in window_transitions(st, w, site_len, edges, w0, w1, a, rho, closure):
                nl = level + dl
                if nl >= k:
                    diag[i] -= rate
                    continue
                j = sidx(nl, ns)
                rows.append(i); cols.append(j); vals.append(rate)
                diag[i] -= rate
    Goff = sp.coo_matrix((vals, (rows, cols)), shape=(nstates, nstates)).tocsr()
    G = Goff + sp.diags(diag)
    return G, windows, win_idx, nwin


def fresh_window(w, site_len):
    """The window state right after an M-advance: depth 0 = fresh site
    (spine bit 1, subtree all 0), depths 1..w-1 = all-zero sites."""
    fresh = (1,) + (0,) * (site_len - 1)
    zero = (0,) * site_len
    return (fresh,) + (zero,) * (w - 1)


def dominant_left(G, p0=None, tmax0=200.0, tmax_max=6000.0):
    """Tail rate + quasi-stationary left eigenvector by DIRECT FORWARD
    PROPAGATION, not eigen-decomposition. Both ARPACK shift-invert and
    plain/shift-invert power iteration were tried first and FAILED on
    these killed generators: dense np.linalg.eigvals on a 120-state cross
    -check case shows the dominant eigenvalue -0.4456 with algebraic
    multiplicity >=10 (a Jordan-block, not a diagonalizable degeneracy --
    the k-level stacking makes the generator genuinely defective), so (a)
    ARPACK shift-invert at sigma in {-1e-6,-1e-3,-1e-2} each converged to
    a DIFFERENT spurious value (-0.35 to -0.39, 15-20% off), and (b) power
    iteration was still drifting logarithmically after 300+ iterations
    (residual ~ t^-1, not geometric decay).

    Direct propagation sidesteps this: p(t) = p0 @ expm(tG) decays as
    S(t) = sum p(t) ~ C t^m exp(lam t) for a degree-m Jordan block, so
    fitting ln S(t) = m ln t + lam t + c on the LATE tail (large t, where
    the ln t term is subdominant to the linear term but t is still small
    enough that S(t) has not underflowed past double precision) recovers
    lam directly with no eigenvector convergence issue at all -- verified
    against the dense truth above: -0.443 in <1s vs -0.4456 exact, a <1%
    error, where ARPACK's fastest attempt was >15% off. tmax auto-grows
    (doubling) until the fitted rate stabilizes to 1e-3 relative or
    tmax_max is hit. Returns (lam, alpha): lam = dominant eigenvalue of G
    (real, <=0; -lam is the tail rate), alpha = p(tmax) normalized (the
    quasi-stationary window law -- accurate even before the RATE fit has
    fully stabilized, since the leading eigenvector direction locks in
    long before the t^m prefactor stops moving the rate estimate)."""
    n = G.shape[0]
    GT = G.T.tocsc()
    if p0 is None:
        p0 = np.ones(n) / n
    tmax = tmax0
    coef = None
    vals = None
    while True:
        num = 151
        vals = expm_multiply(GT, p0, start=0, stop=tmax, num=num)
        tgrid = np.linspace(0, tmax, num)
        S = vals.sum(axis=1)
        mask = (S > 1e-280) & (tgrid >= 0.55 * tmax)
        if mask.sum() >= 10:
            X = np.vstack([np.log(np.maximum(tgrid[mask], 1e-9)),
                            tgrid[mask], np.ones(int(mask.sum()))]).T
            y = np.log(np.maximum(S[mask], 1e-300))
            new_coef, *_ = np.linalg.lstsq(X, y, rcond=None)
            if coef is not None and abs(new_coef[1] - coef[1]) < 1e-3 * abs(new_coef[1]):
                coef = new_coef
                break
            coef = new_coef
        if tmax >= tmax_max:
            break
        tmax *= 2.5
    lam = float(coef[1]) if coef is not None else float('nan')
    alpha = np.abs(vals[-1])
    ssum = alpha.sum()
    alpha = alpha / ssum if ssum > 0 else np.ones(n) / n
    return lam, alpha


def tail_rate_from_G(G, p0=None):
    lam, _ = dominant_left(G, p0=p0)
    return lam


def part1(qs=(2, 3, 4, 8), results_path=None):
    print("=== Part 1: bath depth D vs speed, tail rate ===")
    print(f"{'q':>2} {'D':>2} {'w':>2} {'nwin':>6} {'speed':>7} {'a-b':>6} {'tail':>7} {'mu(q)':>7} {'gap%':>6}")
    results = {}
    # D=2,w=3 (4096-wide window, 65536 killed states) was tried and found
    # too slow for the run budget (extrapolated >200s per q from the
    # nwin-scaling of the other rows) -- dropped, noted in the write-up as
    # "state count does not allow" at the given time budget.
    plan = [(1, [1, 2, 3, 4]), (2, [1, 2]), (3, [1])]
    for q in qs:
        w0, w1, a, rho = rates(q)
        for D, ws in plan:
            edges, site_len = site_edges(D)
            for w in ws:
                nwin = 2 ** (w * site_len)
                t0 = time.time()
                drift = stationary_drift(q, w, D, 'rho')
                k = 30 if nwin <= 64 else (24 if nwin <= 1024 else 16)
                G, windows, win_idx, nw = build_killed_generator(q, w, D, k, 'rho')
                fresh = fresh_window(w, site_len)
                p0 = np.zeros(G.shape[0]); p0[win_idx[fresh]] = 1.0
                try:
                    tr = abs(tail_rate_from_G(G, p0=p0))
                except Exception:
                    tr = float('nan')
                gap = 100 * (tr - MU[q]) / MU[q]
                results[(q, D, w)] = (drift, tr, nwin)
                line = f"{q:2d} {D:2d} {w:2d} {nwin:6d} {drift:7.4f} {a-w1:6.4f} {tr:7.4f} {MU[q]:7.4f} {gap:+5.1f}%  ({time.time()-t0:.1f}s)"
                print(line)
                if results_path:
                    with open(results_path, 'a') as f:
                        f.write(line + "\n")
    return results


def phase_type_from_T(G1, win_idx, fresh):
    """G1 is the k=1 killed generator (nwin x nwin): the single-edge
    sub-generator T. alpha (the quasi-stationary window law = 'window
    state at the moment of arrival') and the tail rate come from the same
    propagation-based `dominant_left` used in part 1 -- both ARPACK and
    power iteration were tried first and failed on these matrices (see
    dominant_left's docstring); a dense np.linalg.eig(T.T) cross-check
    agrees with the propagation answer to 3 digits for nwin<=256, where
    dense eig is affordable. Returns (alpha, T dense, t0, tail_rate)."""
    nwin = G1.shape[0]
    p0 = np.zeros(nwin)
    p0[win_idx[fresh]] = 1.0
    lam, alpha = dominant_left(G1, p0=p0)
    T = G1.toarray()
    t0 = -(T @ np.ones(nwin))
    return alpha, T, t0, -lam  # -lam = tail rate (positive)


def mean_and_mgf(alpha, T, t0, lam_bath, s_vals):
    n = T.shape[0]
    mean = alpha @ np.linalg.solve(-T, np.ones(n))
    phis = []
    for s in s_vals:
        M = -(T + s * np.eye(n))
        phis.append(alpha @ np.linalg.solve(M, t0))
    return mean, phis


def vstar_bath(alpha, T, t0, lam_bath):
    def phi(s):
        n = T.shape[0]
        M = -(T + s * np.eye(n))
        return alpha @ np.linalg.solve(M, t0)

    def g(s):
        val = phi(s)
        if not np.isfinite(val) or val <= 0:
            return np.inf
        return (np.log(2) + np.log(val)) / s
    res = minimize_scalar(g, bounds=(1e-6, lam_bath * 0.999999), method='bounded',
                           options={'xatol': 1e-10})
    return res.x, res.fun


# measured local slopes of T/(n-1) vs ln(1/eps), n=31 (task-supplied)
EPS_SLOPE_MEASURED = {2: {'additive': 0.309, 'relative': 0.336}}


def part2_3(best, qs=(2, 3, 4, 8), results_path=None):
    D, w = best
    edges, site_len = site_edges(D)
    fresh = fresh_window(w, site_len)
    print(f"\n=== Part 2/3: bath-corrected edge law, best chain D={D}, w={w} ===")
    hdr = f"{'q':>2} {'mean':>7} {'lam_bath':>9} {'mu(q)':>7} {'v*_bath':>8} {'v*_bare':>8} {'1/lam':>7} {'1/mu':>7}"
    print(hdr)
    if results_path:
        with open(results_path, 'a') as f:
            f.write(f"\n=== Part 2/3: D={D}, w={w} ===\n" + hdr + "\n")
    for q in qs:
        G1, windows, win_idx, nwin = build_killed_generator(q, w, D, 1, 'rho')
        alpha, T, t0, lam_bath = phase_type_from_T(G1, win_idx, fresh)
        mean, phi0 = mean_and_mgf(alpha, T, t0, lam_bath, [0.0])
        assert abs(phi0[0] - 1.0) < 1e-3, f"phi(0)={phi0[0]} != 1"
        s_star, v_b = vstar_bath(alpha, T, t0, lam_bath)
        v_bare = VSTAR_BARE.get(q, float('nan'))
        line = f"{q:2d} {mean:7.4f} {lam_bath:9.4f} {MU[q]:7.4f} {v_b:8.3f} {v_bare:8.3f} {1/lam_bath:7.3f} {1/MU[q]:7.3f}"
        print(line)
        extra = None
        if q in TREE_INCR:
            extra = f"    tree incr(q={q})={TREE_INCR[q]}  climb(mean)+v*_bath={v_b+mean:.3f}"
            print(extra)
        eps_line = None
        if q in EPS_SLOPE_MEASURED:
            m = EPS_SLOPE_MEASURED[q]
            eps_line = (f"    eps-slope: 1/lam_bath={1/lam_bath:.3f} vs 1/mu={1/MU[q]:.3f} "
                        f"vs measured additive={m['additive']:.3f} relative={m['relative']:.3f}")
            print(eps_line)
        if results_path:
            with open(results_path, 'a') as f:
                f.write(line + "\n")
                if extra:
                    f.write(extra + "\n")
                if eps_line:
                    f.write(eps_line + "\n")


if __name__ == "__main__":
    t_start = time.time()
    RESULTS_DIR = os.path.join(os.path.dirname(os.path.abspath(__file__)), 'results')
    os.makedirs(RESULTS_DIR, exist_ok=True)
    RESULTS = os.path.join(RESULTS_DIR, 'front_bath2_results.txt')
    open(RESULTS, 'w').close()
    part1(results_path=RESULTS)
    # best-affordable chain: deepest state space that stayed cheap in part 1
    # (D=3,w=1: 256 states, deepest per-site bath) -- see front_bath2_tight.md.
    part2_3((3, 1), results_path=RESULTS)
    print(f"\ntotal time: {time.time()-t_start:.1f}s")
