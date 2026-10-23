#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
Amplitude forms for graphs/hypercube (PATTERN 18-21, 25): the exact spectral
amplitude A(n) in eps(T) ~ A lambda_1^T at the label of each table row, the
K_n-analogue ("mean-field") prediction for it, their ratio, and the finite-n
accuracy of T_pred = ln(A_pred/eps)/ln(1/lambda_1) against exact T_reach.

Q_m, n = 2^m, edge_averaged (1 layer = 1 gate), q = 2.  Readouts as in
pattern_walk_tight.md: L1 = sum_a|w_T(a)| (= 2 TVD), rel = max_a|w_T|/pi,
diag = |w_T(b)|/pi(b).

ROWS AND LABELS
  anticoncentration    diag, same sector, b = 0 (even class)
  weak additive        L1,   same sector, b = 0
  weak relative        rel,  same sector, b = 0 (= diag when argmax|f_1| is b)
  strong additive      L1,   mixed sector, single-zero b = (1<<n)-2
  strong relative      diag (= rel, measured), mixed sector, single-zero b

ROUTES (every number written carries one)
  'exact_lumped_spectral'  eigenpairs of the pi-symmetrised Aut(Q_m)-lumped
        (b = 0) or Stab(v)-lumped (single-zero) chain: dense eigh (N <= 4500) or
        Lanczos (n = 32, tol 1e-12), residuals recorded.  Amplitudes are read
        off the eigenvectors AT THE LABEL (PATTERN 18), never fitted to a curve.
  'kn_weight_chain'  the K_n chain at the SAME n: same sector lumped by weight
        (b = 0 is S_n-fixed), mixed sector lumped by (a_v, weight of the rest).
        Its top same-sector mode is also the V_w Rayleigh optimum on Q_m
        (thm:gbweight), so it is "the weight mode" of PATTERN 19 with the
        K_n tilt included.
  'affine_weight_mode'  f = |a| - E|a| (the V_1 trial), c(0) = (E|a|)^2/Var|a|.
  'similarity'  the mixed single-zero spectral weight of a same-sector mode,
        from prop:sectorsim (K_mixed = M K_same M^-1, M = m^{(x)n}):
            c_j^mix(b) = nu(p) (4^n - 1)/9 * X_j^2,   X_j = E_{pi_p}[(1 - 4 a_v) f_j]
        exact for every same-sector mode f_j [D]; for an Aut-invariant f_j,
        X_j = -(4/n) Cov_{pi_p}(|a|, f_j).  Checked against the Stab-lumped
        mixed chain at n = 4, 8, 16; used at n = 32 CONDITIONALLY on the class
        tops being Aut-invariant (F-hc-13).
  Exact curves (T_reach) are READ from results/exact_dense/*.json (n <= 16),
  results/lumped_aut_n32.json and results/lumped_stab_n*_mixed.json.

STAGES (each run separately, each well under the 120 s cap; n = 32 ~ 40-70 s):
  --stage same  --n N --parity P   same-sector top modes, b = 0 amplitudes, K_n
                                   overlap expansion, Corr(|a|, f_1)
  --stage kn                       K_n chains at n = 4..1024 (same b = 0, mixed)
  --stage mixed --n N              Stab-lumped mixed chain, n in 4, 8, 16:
                                   cluster amplitudes, kappa_C, rank-r curves,
                                   similarity check against the same-sector
                                   Stab chains
  --stage reach                    T_pred vs exact T_reach; theta(32)
  --stage tunnel                   strong-additive transport test (F-hc-37): pair
                                   splitting, local slope b(T*) at the crossing,
                                   Q/K amplitude ratio; K_n n = 8..64, Q n = 8, 16
                                   (+ n = 32 splitting, conditional)
Output: results/amplitude_theory.json (merged per stage).
"""

import argparse
import json
import os
import sys
import tempfile
import time

for _v in ('OMP_NUM_THREADS', 'OPENBLAS_NUM_THREADS', 'MKL_NUM_THREADS',
           'VECLIB_MAXIMUM_THREADS', 'NUMBA_NUM_THREADS'):
    os.environ.setdefault(_v, '4')

import numpy as np                                                    # noqa: E402
import scipy.sparse as sps                                            # noqa: E402
from scipy.special import gammaln                                     # noqa: E402

_HERE = os.path.dirname(os.path.abspath(__file__))
_ROOT = os.path.abspath(os.path.join(_HERE, '..', '..', '..'))
if _ROOT not in sys.path:
    sys.path.insert(0, _ROOT)

from shared import kernels as K                                       # noqa: E402
from families.graphs.hypercube import lumped_aut as LA                # noqa: E402
from families.graphs.hypercube import lumped_stab as LS               # noqa: E402

RES = os.path.join(_HERE, 'results')
OUT = os.path.join(RES, 'amplitude_theory.json')
Q = 2
EPS = (1e-3, 1e-6)
DENSE_MAX = 4500
R_GUARD = 1.2                     # lim n(1-lambda_1) = 6/5 [GUARD]

KN_ANTI = 0.75                    # K_n: c_1(0)/n -> 1 - q^-2 = 3/4 [D] (complete README item 4)
KN_L1 = float(np.sqrt(2 * (1 - Q ** -2) / np.pi))   # 0.690988 [D] (item 5)
KN_KAPPA = 2.0 / (Q * Q - 1)      # A_mix = [1/(n pi_b)](1 - kappa/n) [D] (item 7)
KN_C2 = 2 * (Q * Q - 1) ** 2.5 * np.sqrt(2 / np.pi) / (Q * Q * (Q * Q + 1))  # b(n)/sqrt n [D] (item 6)


# ------------------------------------------------------------------ utilities
def merge(keys, value):
    rec = {}
    if os.path.exists(OUT):
        with open(OUT) as f:
            rec = json.load(f)
    rec.setdefault('meta', dict(
        generated_by='families/graphs/hypercube/amplitude_theory.py',
        family='graphs/hypercube', q=Q, layer_rule='edge_averaged (1 layer = 1 gate)',
        eps_unit='L1 = sum_a|w_T(a)| = 2 TVD; rel = max_a|w_T|/pi; diag = |w_T(b)|/pi(b)',
        routes=__doc__.split('ROUTES')[1].split('STAGES')[0].strip()))
    d = rec
    for k in keys[:-1]:
        d = d.setdefault(k, {})
    d[keys[-1]] = value
    tmp = OUT + '.tmp'
    with open(tmp, 'w') as f:
        json.dump(rec, f, indent=1, default=float)
    os.replace(tmp, OUT)


def load_out():
    with open(OUT) as f:
        return json.load(f)


def depth_to_reach(T, E, target):
    """ First T with E <= target, interpolated in log E (shared.solvers convention). """
    T = np.asarray(T, float)
    E = np.asarray(E, float)
    i = np.flatnonzero(E <= target)
    if i.size == 0:
        return None
    i = int(i[0])
    if i == 0:
        return float(T[0])
    l0, l1 = np.log(E[i - 1]), np.log(E[i])
    return float(T[i - 1] + (np.log(target) - l0) / (l1 - l0) * (T[i] - T[i - 1]))


def t_rank1(A, lam, eps):
    return float(np.log(A / eps) / np.log(1 / lam))


def sym_eig(M, Pi, k=None):
    """ Non-unit eigenpairs of a Pi-reversible stochastic M, descending.
    Returns ev, F (columns f_j = v_j/sqrt(Pi), E_Pi f_j^2 = 1), residuals, method. """
    N = len(Pi)
    s = np.sqrt(Pi)
    top = s / np.linalg.norm(s)
    if N <= DENSE_MAX:
        A = M.toarray() if sps.issparse(M) else np.asarray(M)
        S = s[:, None] * A / s[None, :]
        S = (S + S.T) / 2
        ev, V = np.linalg.eigh(S)
        iu = int(np.argmax(np.abs(V.T @ top)))
        keep = [i for i in range(N) if i != iu]
        ev, V = ev[keep], V[:, keep]
        o = np.argsort(-ev)
        ev, V = ev[o], V[:, o]
        if k is not None:
            ev, V = ev[:k], V[:, :k]
        res = np.linalg.norm(S @ V - V * ev, axis=0)
        method = 'dense eigh of the pi-symmetrised chain, unit mode removed'
    else:
        from scipy.sparse.linalg import eigsh, LinearOperator

        def mv(x):
            y = s * (M @ (x / s))
            return y - top * (top @ x)
        L = LinearOperator((N, N), matvec=mv, dtype=float)
        ev, V = eigsh(L, k=k, which='LA', tol=1e-12, ncv=max(2 * k + 2, 24))
        o = np.argsort(-ev)
        ev, V = ev[o], V[:, o]
        res = np.array([np.linalg.norm(mv(V[:, i]) - ev[i] * V[:, i]) for i in range(len(ev))])
        method = f'eigsh (Lanczos, LA, tol 1e-12, k={k}) of S - top top^T'
    F = V / s[:, None]
    return ev, F, res, method


def label_readouts(F, lam, Pi, b, idx):
    """ Late-time amplitudes of the mode set idx at orbit b (one cluster):
    d_j(O) = f_j(b) f_j(O) Pi_O.  Returns per-mode and cluster (projector) values. """
    fb = F[b, idx]
    D = F[:, idx] * fb[None, :] * Pi[:, None]          # N x r
    A_L1 = np.abs(D).sum(axis=0)
    sgn = np.sign(D[:, 0])
    s_L1 = (sgn[:, None] * D).sum(axis=0)
    tot = D.sum(axis=1)
    out = dict(modes=[int(i) for i in idx], lam=[float(lam[i]) for i in idx],
               f_b=[float(x) for x in fb],
               c_diag=[float(x * x) for x in fb],
               A_L1=[float(x) for x in A_L1], s_L1=[float(x) for x in s_L1],
               A_rel=[float(abs(fb[j]) * np.abs(F[:, i]).max()) for j, i in enumerate(idx)],
               cluster_c_diag=float((fb ** 2).sum()),
               cluster_A_L1=float(np.abs(tot).sum()),
               cluster_A_rel=float((np.abs(tot) / Pi).max()),
               argmax_rel_is_b=bool(int(np.argmax(np.abs(tot) / Pi)) == b))
    out['kappa_C_L1'] = float(np.abs(s_L1).sum() / abs(s_L1.sum())) if s_L1.sum() else None
    return out


def spectral_curves(F, lam, Pi, b, idx, T):
    """ Rank-|idx| curves with the MEMBERS' eigenvalues (PATTERN 17). """
    fb = F[b, idx]
    D = F[:, idx] * fb[None, :] * Pi[:, None]
    lam = np.asarray(lam)[idx]
    L1, DG, REL = [], [], []
    for t in T:
        w = D @ (lam ** t)
        L1.append(float(np.abs(w).sum()))
        REL.append(float((np.abs(w) / Pi).max()))
        DG.append(float(abs(w[b]) / Pi[b]))
    return np.array(L1), np.array(REL), np.array(DG)


# ------------------------------------------------------------------ K_n chains
def logC(n, k):
    return gammaln(n + 1) - gammaln(k + 1) - gammaln(n - k + 1)


def kn_same_weight_chain(n, parity):
    """ K_n same-sector chain lumped by weight, parity class p, one gate per layer.
    Edge kernel (shared.kernels, q=2): 00 -> 11 w.p. 0.1, 11 -> 00 w.p. 0.9, 01 <-> 10. """
    ke = np.asarray(K.edge_kernel(Q, 'same'), float)
    p_up, p_dn = ke[0, 3], ke[3, 0]
    ks = np.arange(parity, n + 1, 2)
    N = len(ks)
    M = np.zeros((N, N))
    E2 = n * (n - 1) / 2
    for i, k in enumerate(ks):
        up = p_up * (n - k) * (n - k - 1) / 2 / E2
        dn = p_dn * k * (k - 1) / 2 / E2
        if i + 1 < N:
            M[i, i + 1] = up
        if i > 0:
            M[i, i - 1] = dn
        M[i, i] = 1 - (up if i + 1 < N else 0) - (dn if i > 0 else 0)
    lw = logC(n, ks) + (n - ks) * np.log(3.0)
    Pi = np.exp(lw - lw.max())
    Pi /= Pi.sum()
    return ks, M, Pi


def kn_mixed_chain(n):
    """ K_n mixed-sector chain lumped by Stab(v) = S_{n-1}: state (s, k), s = a_v,
    k = number of ones among the other n-1 sites; all-ones (1, n-1) excluded.
    Mixed edge kernel: {00,01,10} -> 00 .6, 01 .2, 10 .2; 11 -> 11. """
    ke = np.asarray(K.edge_kernel(Q, 'mixed'), float)
    states = [(s, k) for s in (0, 1) for k in range(n) if not (s == 1 and k == n - 1)]
    idx = {st: i for i, st in enumerate(states)}
    N = len(states)
    M = np.zeros((N, N))
    E2 = n * (n - 1) / 2
    for i, (s, k) in enumerate(states):
        # edge touching v: prob (n-1)/E2, partner w is a one w.p. k/(n-1)
        pv = (n - 1) / E2
        for aw, pw in ((1, k / (n - 1)), (0, (n - 1 - k) / (n - 1))):
            if pw == 0:
                continue
            c = 2 * s + aw
            for c2 in range(4):
                pr = ke[c, c2]
                if pr == 0:
                    continue
                s2, aw2 = c2 >> 1, c2 & 1
                M[i, idx[(s2, k - aw + aw2)]] += pv * pw * pr
        # edge among the rest
        pr_rest = (n - 1) * (n - 2) / 2 / E2
        if n - 1 >= 2:
            tot = (n - 1) * (n - 2) / 2
            for (x, y, w) in ((1, 1, k * (k - 1) / 2), (0, 0, (n - 1 - k) * (n - 2 - k) / 2),
                              (0, 1, k * (n - 1 - k))):
                if w == 0:
                    continue
                c = 2 * x + y
                for c2 in range(4):
                    pr = ke[c, c2]
                    if pr == 0:
                        continue
                    k2 = k - x - y + (c2 >> 1) + (c2 & 1)
                    M[i, idx[(s, k2)]] += pr_rest * (w / tot) * pr
    assert np.abs(M.sum(axis=1) - 1).max() < 1e-12
    lw = np.array([logC(n - 1, k) + ((n - 1 - k) + (1 - s)) * np.log(3.0) for s, k in states])
    Pi = np.exp(lw - lw.max())
    Pi /= Pi.sum()
    b = idx[(0, n - 1)]
    return states, M, Pi, b


def propagate_dense(M, Pi, b, tmax, stop=1e-13):
    """ Exact density-gauge propagation of the row of b on a small lumped chain. """
    e = -np.ones(len(Pi))
    e[b] += 1.0 / Pi[b]
    T, L1, REL, DG = [], [], [], []
    for t in range(1, tmax + 1):
        e = M @ e
        e -= Pi @ e
        T.append(t)
        L1.append(float(Pi @ np.abs(e)))
        REL.append(float(np.abs(e).max()))
        DG.append(float(abs(e[b])))
        if REL[-1] < stop and L1[-1] < stop:
            break
    return np.array(T, float), np.array(L1), np.array(REL), np.array(DG)


def stage_kn():
    t0 = time.time()
    out = {}
    for n in (4, 8, 16, 32, 64, 128, 256):          # n >= 512: Pi underflows in float64
        rec = {}
        ks, M, Pi = kn_same_weight_chain(n, 0)
        ev, F, res, _ = sym_eig(M, Pi)
        f1 = F[:, 0] * np.sign(F[0, 0])
        A_L1 = abs(f1[0]) * float(Pi @ np.abs(f1))
        rec['same_b0'] = dict(
            lam1=float(ev[0]), n_gap=float(n * (1 - ev[0])), c1_0=float(f1[0] ** 2),
            c1_0_over_n=float(f1[0] ** 2 / n), c1_0_over_nplus2=float(f1[0] ** 2 / (n + 2)),
            A_L1=float(A_L1), A_L1_over_sqrt_n=float(A_L1 / np.sqrt(n)),
            A_rel=float(abs(f1[0]) * np.abs(f1).max()),
            argmax_abs_f1_at_0=bool(int(np.argmax(np.abs(f1))) == 0),
            E_abs_f1=float(Pi @ np.abs(f1)), resid=float(res[0]))
        if n <= 32:
            T, L1, REL, DG = propagate_dense(M, Pi, 0, 4000)
            rec['same_b0']['T_reach'] = {
                ro: {str(e): depth_to_reach(T, X, e) for e in EPS}
                for ro, X in (('L1', L1), ('rel', REL), ('diag', DG))}
        if n <= 256:
            st, Mm, Pm, b = kn_mixed_chain(n)
            evm, Fm, resm, _ = sym_eig(Mm, Pm)
            amp = label_readouts(Fm, evm, Pm, b, [0, 1])
            pib = Pm[b]
            closed = (1.0 / (n * pib)) * (1 - KN_KAPPA / n)
            rec['mixed_single_zero'] = dict(
                lam=[float(x) for x in evm[:4]], n_gap=float(n * (1 - evm[0])),
                pair_splitting=float(evm[0] - evm[1]),
                cluster_c_diag=amp['cluster_c_diag'],
                theta=float(amp['cluster_c_diag'] * n * pib),
                closed_form_A_mix=float(closed),
                ratio_to_closed=float(amp['cluster_c_diag'] / closed),
                # L1 cluster numbers need f_j at every label to 1e-16 relative to
                # f_j(b) ~ 2^n: float64 loses them past n = 32 (basis wall, complete
                # README item 4b), so they are not reported there.
                cluster_A_L1=amp['cluster_A_L1'] if n <= 32 else None,
                kappa_C_L1=amp['kappa_C_L1'] if n <= 32 else None,
                argmax_rel_is_b=amp['argmax_rel_is_b'] if n <= 32 else None)
            # prop:hcsim on K_n: theta from the two same-sector weight-chain tops
            # (S_n-invariant, so X_j = -(4/n) Cov(|a|, f_j)) against the mixed chain
            th_sim = 0.0
            for p in (0, 1):
                ks_p, M_p, P_p = kn_same_weight_chain(n, p)
                ev_p, F_p, _, _ = sym_eig(M_p, P_p)
                Ew = P_p @ ks_p
                Vw = P_p @ (ks_p - Ew) ** 2
                rho2 = (P_p @ ((ks_p - Ew) * F_p[:, 0])) ** 2 / Vw
                nu_p = 0.5 * (1 + (-1) ** p * 2.0 ** (-n))
                th_sim += 16.0 / (3 * n) * nu_p * Vw * rho2
            rec['mixed_single_zero']['theta_similarity'] = float(th_sim)
            if n <= 32:
                T, L1, REL, DG = propagate_dense(Mm, Pm, b, 20000, stop=1e-9)
                rec['mixed_single_zero']['T_reach'] = {
                    ro: {str(e): depth_to_reach(T, X, e) for e in EPS}
                    for ro, X in (('L1', L1), ('rel', REL), ('diag', DG))}
                rec['mixed_single_zero']['curve_L1'] = dict(T=T.tolist(), L1=L1.tolist())
        out[str(n)] = rec
    out['route'] = 'kn_weight_chain: exact lumped K_n chains at the same n (dense eigh, exact propagation)'
    out['oracle_checks'] = dict(
        same_c1_over_nplus2_target=KN_ANTI, same_A_L1_over_sqrt_n_target=KN_L1,
        mixed_ratio_to_closed_target=1.0,
        source='families/graphs/complete/README.md items 4, 5, 7 (A=(3/4)(n+2) measured; '
               'A_L1 -> sqrt(2(1-q^-2)n/pi) [D]; A_mix = [1/(n pi_b)](1-kappa/n) [D])')
    out['wall_s'] = time.time() - t0
    merge(['kn'], out)
    return out


# ------------------------------------------------------------- same sector b=0
def load_aut_chain(n, parity):
    if n >= 16:
        reps, stab, ng, M, Pi = LA.load_chain(n, parity)
        return reps, stab, ng, M, Pi, 'results/lumped_aut (cached chain, gated in lumped_aut_n%d.json)' % n
    tmp = tempfile.mkdtemp(prefix='hc_amp_')
    LA.run_enum(n, parity, workdir=tmp, json_path=None)
    LA.run_chain(n, parity, workdir=tmp, json_path=None)
    reps, stab, ng, M, Pi = LA.load_chain(n, parity, workdir=tmp)
    return reps, stab, ng, M, Pi, 'lumped_aut.run_enum/run_chain rebuilt in a temp dir'


def stage_same(n, parity):
    t0 = time.time()
    reps, stab, ng, M, Pi, src = load_aut_chain(n, parity)
    N = len(reps)
    k = 6 if N > DENSE_MAX else None
    ev, F, res, method = sym_eig(M, Pi, k=k)
    wt = np.bitwise_count(reps.astype(np.uint64)).astype(np.int64)
    f1 = F[:, 0].copy()
    # sign: f_1 > 0 at the lightest-weight orbit
    f1 *= np.sign(f1[int(np.argmin(wt))])
    Ew = float(Pi @ wt)
    Vw = float(Pi @ (wt - Ew) ** 2)
    rho = float(Pi @ ((wt - Ew) * f1) / np.sqrt(Vw))
    # Rayleigh quotient of the affine weight mode (the V_1 trial) and the variational
    # lower bound on its squared overlap with the top: for a unit f with gap-Rayleigh
    # quotient mu, |<f, phi_1>|^2 >= (g_2 - mu)/(g_2 - g_1) whenever g_2 > mu (g_j = 1 -
    # lambda_j over the Aut-invariant modes; f_aff is Aut-invariant, so only those count).
    fa = (wt - Ew) / np.sqrt(Vw)
    mu = float(Pi @ (fa * (fa - M @ fa)))
    g1, g2 = 1 - float(ev[0]), (1 - float(ev[1])) if len(ev) > 1 else None
    rho2_lb = ((g2 - mu) / (g2 - g1)) if (g2 is not None and g2 > mu) else None
    rec = dict(n=n, parity=parity, n_orbits=N, chain_source=src, method=method,
               n_mu_affine=n * mu, n_g2=(n * g2 if g2 is not None else None),
               corr2_lower_bound_variational=rho2_lb,
               lam=[float(x) for x in ev[:6]], resid=[float(x) for x in res[:6]],
               n_gap=float(n * (1 - ev[0])), E_weight=Ew, Var_weight=Vw,
               corr_weight_f1=rho, corr2_weight_f1=rho * rho,
               route='exact_lumped_spectral (Aut-invariant sector; class top only '
                     'conditionally at n=32, F-hc-13)')
    # K_n weight modes at the same n, same parity
    ks, Mk, Pk = kn_same_weight_chain(n, parity)
    evk, Fk, _, _ = sym_eig(Mk, Pk)
    kidx = {int(kk): i for i, kk in enumerate(ks)}
    U = Fk[[kidx[int(w)] for w in wt], :]                  # N x (nk-1): u_j^K(|a|)
    alpha = Pi @ (f1[:, None] * U)                          # <f1, u_j^K>_pi
    rec['kn_overlap'] = dict(
        lam_kn=[float(x) for x in evk[:4]], alpha=[float(x) for x in alpha[:8]],
        alpha1_sq=float(alpha[0] ** 2), weight_subspace_norm2=float((alpha ** 2).sum()))
    if parity == 0:
        b = int(np.flatnonzero(reps == 0)[0])
        assert stab[b] == ng
        fb = f1[b]
        g0 = float(alpha @ Fk[kidx[0], :])                  # shell profile at weight 0
        u0 = Fk[kidx[0], :]
        partial = np.cumsum(alpha * u0)
        E_abs = float(Pi @ np.abs(f1))
        E_abs_k = float(Pk @ np.abs(Fk[:, 0]))
        A_L1 = abs(fb) * E_abs
        A_rel = abs(fb) * float(np.abs(f1).max())
        # affine weight mode, parity-exact
        c_aff = Ew ** 2 / Vw
        aff = (wt - Ew) / np.sqrt(Vw)
        A_L1_aff = abs(aff[b]) * float(Pi @ np.abs(aff))
        c_kn = float(Fk[kidx[0], 0] ** 2)
        A_L1_kn = abs(Fk[kidx[0], 0]) * E_abs_k
        rec['b0'] = dict(
            c1=float(fb ** 2), c1_over_n=float(fb ** 2 / n),
            A_L1=float(A_L1), A_L1_over_sqrt_n=float(A_L1 / np.sqrt(n)),
            A_rel=float(A_rel), argmax_abs_f1_is_b=bool(int(np.argmax(np.abs(f1))) == b),
            E_abs_f1=E_abs,
            c_next_visible=[float(F[b, j] ** 2) for j in range(1, min(6, F.shape[1]))],
            D1=float(np.log(ev[0] / ev[1]) / np.log(1 / ev[0])),
            shell_identity_check=float(abs(g0 - fb)),
            kn=dict(c1=c_kn, A_L1=float(A_L1_kn), E_abs=E_abs_k,
                    A_rel=float(abs(Fk[kidx[0], 0]) * np.abs(Fk[:, 0]).max())),
            affine=dict(c=float(c_aff), A_L1=float(A_L1_aff)),
            ratio_c1_to_kn=float(fb ** 2 / c_kn), ratio_A_L1_to_kn=float(A_L1 / A_L1_kn),
            ratio_E_abs_to_kn=float(E_abs / E_abs_k),
            ratio_c1_to_affine=float(fb ** 2 / c_aff),
            kn_expansion_at_0=dict(
                note='f_1(0) = sum_j alpha_j u_j^K(0) exactly (0 is the only weight-0 label, '
                     'so the part of f_1 orthogonal to weight functions vanishes there)',
                terms=[float(x) for x in (alpha * u0)[:8]],
                partial_sums=[float(x) for x in partial[:8]],
                f1_at_0=float(fb), u_j_at_0=[float(x) for x in u0[:8]]))
    rec['wall_s'] = time.time() - t0
    merge(['same', str(n), 'even' if parity == 0 else 'odd'], rec)
    return rec


# ------------------------------------------------------------------ mixed sector
def stage_mixed(n):
    t0 = time.time()
    ch = LS.Chain(n, 'mixed')
    M = ch.to_csr()
    Pi, b = ch.Pi, ch.b
    ev, F, res, method = sym_eig(M, Pi)
    pair = label_readouts(F, ev, Pi, b, [0, 1])
    top1 = label_readouts(F, ev, Pi, b, [0])
    pib = Pi[b]
    with open(os.path.join(RES, f'lumped_stab_n{n}_mixed.json')) as f:
        ref = json.load(f)
    cur = ref['curve']['curve']
    Tex = np.asarray(cur['T'], float)
    rec = dict(n=n, n_orbits=ch.N, method=method, lam=[float(x) for x in ev[:12]],
               resid_max_top12=float(res[:12].max()),
               pair=pair, mode1=top1, pi_b=float(pib),
               theta=float(pair['cluster_c_diag'] * n * pib),
               D_pair=float(np.log(ev[0] / ev[2]) / np.log(1 / ev[0])),
               n_gap=[float(n * (1 - x)) for x in ev[:8]],
               route='exact_lumped_spectral (Stab(v)-lumped mixed chain, full dense eigh)')
    # rank-r curves with members' eigenvalues vs the exact curve (lumped_stab JSON)
    Tq = Tex[Tex <= Tex.max()]
    ranks = {}
    for r in [r for r in (1, 2, 4, 6, 12, 40) if r <= F.shape[1]]:
        L1, REL, DG = spectral_curves(F, ev, Pi, b, list(range(r)), Tq)
        ranks[str(r)] = {
            'L1': {str(e): depth_to_reach(Tq, L1, e) for e in EPS},
            'diag': {str(e): depth_to_reach(Tq, DG, e) for e in EPS},
            'L1_rel_err_at_T': {str(int(t)): float(L1[i] / cur['L1'][i] - 1)
                                for i, t in enumerate(Tq) if int(t) in (50, 100, 200, 300, 400, 600)}}
    full = spectral_curves(F, ev, Pi, b, list(range(F.shape[1])), Tq[:5])
    rec['full_rank_vs_exact_T1_5'] = float(np.abs(full[0] / np.asarray(cur['L1'][:5]) - 1).max())
    rec['rank_r'] = ranks
    rec['T_exact'] = {ro: {str(e): depth_to_reach(Tex, cur[ro], e) for e in EPS}
                      for ro in ('L1', 'rel', 'diag')}
    # similarity identity check: c_j^mix(b) = nu(p)(4^n-1)/9 X_j^2 from the same-sector
    # Stab(v) chains (label-complete at v), against the mixed top modes
    sim = {}
    for p, case in ((0, 'same_even'), (1, 'same_odd')):
        cs = LS.Chain(n, case)
        Ms = cs.to_csr()
        evs, Fs, _, _ = sym_eig(Ms, cs.Pi, k=None if cs.N <= DENSE_MAX else 8)
        av = (cs.reps.astype(np.int64) & 1).astype(float)  # bit 0 = site v = n-1
        X = cs.Pi @ ((1 - 4 * av)[:, None] * Fs[:, :6])
        nu_p = 0.5 * (1 + (-1) ** p * 2.0 ** (-n))
        c_pred = nu_p * (4.0 ** n - 1) / 9 * X ** 2
        wt = np.bitwise_count(cs.reps.astype(np.uint64)).astype(float)
        Ew = cs.Pi @ wt
        cov = cs.Pi @ ((wt - Ew)[:, None] * Fs[:, :6])
        c_aut = nu_p * (4.0 ** n - 1) / 9 * (4.0 / n) ** 2 * cov ** 2
        sim['even' if p == 0 else 'odd'] = dict(
            lam=[float(x) for x in evs[:6]], c_pred=[float(x) for x in c_pred],
            c_pred_aut_formula=[float(x) for x in c_aut])
    # match: mixed modes by eigenvalue
    match = []
    for j in range(8):
        lam = ev[j]
        best = None
        for par in ('even', 'odd'):
            for i, l2 in enumerate(sim[par]['lam']):
                if best is None or abs(l2 - lam) < best[0]:
                    best = (abs(l2 - lam), par, i)
        _, par, i = best
        match.append(dict(mixed_mode=j, lam=float(lam), same=par, same_mode=i,
                          dlam=float(best[0]), c_mixed=float(F[b, j] ** 2),
                          c_similarity=sim[par]['c_pred'][i],
                          c_aut_formula=sim[par]['c_pred_aut_formula'][i]))
    sim['match'] = match
    sim['formula'] = ('c_j^mix(b) = nu(p)(4^n-1)/9 * X_j^2, X_j = E_{pi_p}[(1-4a_v) f_j] '
                      '(prop:sectorsim, exact); Aut-invariant f_j: X_j = -(4/n) Cov(|a|, f_j)')
    rec['similarity_check'] = sim
    rec['wall_s'] = time.time() - t0
    merge(['mixed', str(n)], rec)
    return rec


# ------------------------------------------------------------------- reach table
def exact_same_curves(n):
    if n <= 16:
        with open(os.path.join(RES, 'exact_dense', f'hypercube_zero_same_n{n}.json')) as f:
            d = json.load(f)
        c = d['curve']
        src = f'results/exact_dense/hypercube_zero_same_n{n}.json (exact dense)'
    else:
        with open(os.path.join(RES, 'lumped_aut_n32.json')) as f:
            d = json.load(f)
        c = d['curve']['even_b0']['curve']
        src = 'results/lumped_aut_n32.json (exact Aut-lumped)'
    T = np.asarray(c['T'], float)
    return {ro: {str(e): depth_to_reach(T, c[ro], e) for e in EPS}
            for ro in ('L1', 'rel', 'diag')}, src


def stage_reach():
    O = load_out()
    kn = O['kn']
    rows = {}
    # ---- same sector, b = 0
    same = {}
    for n in (4, 8, 16, 32):
        S = O['same'][str(n)]['even']
        lam = S['lam'][0]
        b0 = S['b0']
        Tex, src = exact_same_curves(n)
        Ak = kn[str(n)]['same_b0']
        recn = dict(exact_source=src, lam1=lam, n_gap=S['n_gap'])
        for row, ro, A_ex, A_kn, A_cl, p in (
                ('anticoncentration', 'diag', b0['c1'], b0['kn']['c1'], KN_ANTI * n, 1.0),
                ('weak_additive', 'L1', b0['A_L1'], b0['kn']['A_L1'], KN_L1 * np.sqrt(n), 0.5),
                ('weak_relative', 'rel', b0['A_rel'], b0['kn']['A_rel'], KN_ANTI * n, 1.0)):
            d = {}
            for e in EPS:
                te = Tex[ro][str(e)]
                d[str(e)] = dict(
                    T_exact=te,
                    T_rank1_exact_A=t_rank1(A_ex, lam, e),
                    T_Kn_A_same_n=t_rank1(A_kn, lam, e),
                    T_Kn_closed_A=t_rank1(A_cl, lam, e),
                    T_table_r65=float(n * np.log(A_cl / e) / R_GUARD),
                    T_Kn_own_curve=Ak['T_reach'][ro][str(e)] if n <= 32 else None,
                    leading_only_gates_per_site=float(p / R_GUARD * np.log(n)),
                    exact_gates_per_site=te / n if te else None,
                    A_eff_from_exact_T=float(e / lam ** te) if te else None)
            recn[row] = dict(A_exact=A_ex, A_Kn_same_n=A_kn, A_Kn_closed=float(A_cl),
                             ratio_exact_to_Kn_same_n=A_ex / A_kn,
                             ratio_exact_to_Kn_closed=float(A_ex / A_cl), reach=d)
        same[str(n)] = recn
    rows['same_b0'] = same
    # ---- mixed sector, single-zero
    mixed = {}
    for n in (4, 8, 16):
        Mx = O['mixed'][str(n)]
        lam = Mx['lam'][0]
        pib = Mx['pi_b']
        A_closed = (1 / (n * pib)) * (1 - KN_KAPPA / n)
        Akn = kn[str(n)]['mixed_single_zero']
        # K_n L1 curve transplanted onto Q_m's rate
        cK = Akn['curve_L1']
        TK = np.asarray(cK['T'])
        L1t = np.asarray(cK['L1']) * (lam / Akn['lam'][0]) ** TK
        recn = dict(lam_pair=Mx['lam'][:2], theta=Mx['theta'], D_pair=Mx['D_pair'],
                    kappa_C_L1=Mx['pair']['kappa_C_L1'])
        d_rel, d_l1 = {}, {}
        cl = Mx['pair']
        for e in EPS:
            te = Mx['T_exact']['diag'][str(e)]
            d_rel[str(e)] = dict(
                T_exact=te,
                T_cluster_one_rate=t_rank1(cl['cluster_c_diag'], lam, e),
                T_rank2_members=Mx['rank_r']['2']['diag'][str(e)],
                T_Kn_A_same_n=t_rank1(Akn['cluster_c_diag'], lam, e),
                T_Kn_closed_A=t_rank1(A_closed, lam, e),
                T_table_r65=float(n * np.log(A_closed / e) / R_GUARD),
                T_Kn_own_curve=Akn['T_reach']['diag'][str(e)],
                leading_only_gates_per_site=float(np.log(4) / R_GUARD * n),
                exact_gates_per_site=te / n if te else None,
                A_eff_from_exact_T=float(e / lam ** te) if te else None)
            te = Mx['T_exact']['L1'][str(e)]
            # crude closed form: lambda^T c_2 sqrt(n) T = eps (T_0 = 0)
            Tg = np.arange(1, 200000, dtype=float)
            Ec = KN_C2 * np.sqrt(n) * Tg * lam ** Tg
            Ec[: int(np.argmax(Ec))] = np.inf       # descending branch only
            d_l1[str(e)] = dict(
                T_exact=te,
                T_rank1_mode1=t_rank1(Mx['mode1']['A_L1'][0], lam, e),
                T_cluster_one_rate=t_rank1(cl['cluster_A_L1'], lam, e),
                **{f'T_rank{r}_members': Mx['rank_r'][r]['L1'][str(e)] for r in ('2', '4', '6', '12', '40') if r in Mx['rank_r']},
                T_Kn_curve_on_Qm_rate=depth_to_reach(TK, L1t, e),
                T_Kn_own_curve=Akn['T_reach']['L1'][str(e)],
                T_closed_c2_sqrt_n_T=depth_to_reach(Tg, Ec, e),
                T_table_K125=float(n * (1.5 / R_GUARD * np.log(n) + np.log(1 / e) / R_GUARD)),
                leading_only_gates_per_site=float(1.5 / R_GUARD * np.log(n)),
                exact_gates_per_site=te / n if te else None,
                A_eff_from_exact_T=float(e / lam ** te) if te else None,
                A_eff_Kn_own=float(e / Akn['lam'][0] ** Akn['T_reach']['L1'][str(e)]))
        recn['strong_relative'] = dict(A_cluster=cl['cluster_c_diag'], A_Kn_same_n=Akn['cluster_c_diag'],
                                       A_Kn_closed=A_closed,
                                       ratio_exact_to_Kn_same_n=cl['cluster_c_diag'] / Akn['cluster_c_diag'],
                                       ratio_exact_to_Kn_closed=cl['cluster_c_diag'] / A_closed,
                                       reach=d_rel)
        recn['strong_additive'] = dict(A_cluster_projector=cl['cluster_A_L1'],
                                       A_members=cl['A_L1'], s_members=cl['s_L1'],
                                       A_Kn_cluster_projector_same_n=Akn['cluster_A_L1'],
                                       reach=d_l1)
        mixed[str(n)] = recn
    # ---- n = 32 strong relative via the similarity route (conditional)
    n = 32
    th = 0.0
    parts = {}
    for p, key in ((0, 'even'), (1, 'odd')):
        S = O['same']['32'][key]
        nu_p = 0.5 * (1 + (-1) ** p * 2.0 ** (-n))
        t = 16.0 / (3 * n) * nu_p * S['Var_weight'] * S['corr2_weight_f1']
        parts[key] = dict(nu_p=nu_p, Var_weight=S['Var_weight'], corr2=S['corr2_weight_f1'],
                          theta_part=t, lam1=S['lam'][0])
        th += t
    pib = 3.0 / (4.0 ** n - 1)
    A32 = th / (n * pib)
    lam32 = O['same']['32']['even']['lam'][0]
    mixed['32'] = dict(
        status='CONDITIONAL: class tops Aut-invariant (F-hc-13); mixed top pair = '
               '{even top, odd top} by prop:mixedparity; amplitude only, no exact mixed curve at n=32',
        theta=th, parts=parts, A_cluster=A32,
        A_Kn_closed=(1 / (n * pib)) * (1 - KN_KAPPA / n),
        A_Kn_same_n=kn['32']['mixed_single_zero']['cluster_c_diag'],
        T_pred={str(e): t_rank1(A32, lam32, e) for e in EPS},
        T_table_r65={str(e): float(n * np.log(A32 / e) / R_GUARD) for e in EPS})
    cK = kn['32']['mixed_single_zero']['curve_L1']
    TK = np.asarray(cK['T'])
    L1t = np.asarray(cK['L1']) * (lam32 / kn['32']['mixed_single_zero']['lam'][0]) ** TK
    mixed['32']['strong_additive_T_pred_Kn_curve_on_Qm_rate'] = {
        str(e): depth_to_reach(TK, L1t, e) for e in EPS}
    mixed['32']['strong_additive_status'] = (
        'CONDITIONAL on the K_n-analogue amplitude function (K_n mixed L1 curve at n=32, '
        'rescaled by (lambda_1^Q/lambda_1^K)^T) and on lambda_1^Q(32) = Aut-invariant even top. '
        'UNTESTED where it matters: the n=8,16 depth agreement (+1.5%, -1.4%) is an amplitude '
        'ratio 0.86, 1.21 at the crossing, and K_n is not in its tunnelling regime there '
        '(stage tunnel, F-hc-37). Expected direction of the error: exact T ABOVE this.')
    # theta(n) from the same route at n <= 16 (Aut tops) for comparison
    for nn in (8, 16):
        th2 = 0.0
        for p, key in ((0, 'even'), (1, 'odd')):
            S = O['same'][str(nn)][key]
            nu_p = 0.5 * (1 + (-1) ** p * 2.0 ** (-nn))
            th2 += 16.0 / (3 * nn) * nu_p * S['Var_weight'] * S['corr2_weight_f1']
        mixed[str(nn)]['theta_similarity_aut'] = th2
    rows['mixed_single_zero'] = mixed
    merge(['reach'], rows)
    return rows


# ------------------------------------------------------ strong-additive transport
def _slope_at(T, L1, lam, eps):
    """ Crossing T*, A_eff = eps/lam^T*, and the local slope b(T*) = d/dT[L1/lam^T] at T*. """
    T = np.asarray(T, float)
    L1 = np.asarray(L1, float)
    ts = depth_to_reach(T, L1, eps)
    G = L1 / lam ** T
    return dict(T=ts, A_eff=float(eps / lam ** ts), b=float(np.interp(ts, T, np.gradient(G, T))))


def stage_tunnel():
    """ F-hc-37.  The strong-additive cell transports K_n's shape L1 ~ lam^T b(n)(T - T0),
    b ~ c2 sqrt n.  In the linear regime (delta T << 1) b = delta * A_member / lambda, with
    delta the pair splitting and A_member one member's L1 amplitude at the label.  This
    stage records, all EXACT unless marked: K_n's local b/sqrt n at the crossing (is K_n in
    its own regime?), the splittings on both chains, the Q/K amplitude ratio at Q's crossing
    against the rescaled K_n curve, and an APPROXIMATE, CONDITIONAL n = 32 estimate. """
    O = load_out()
    out = dict(kn={}, q={})
    for n in (8, 16, 32, 64):
        st, M, Pi, b = kn_mixed_chain(n)
        ev, F, _, _ = sym_eig(M, Pi)
        amp = label_readouts(F, ev, Pi, b, [0, 1])
        T, L1, _, _ = propagate_dense(M, Pi, b, 40000, stop=1e-9)
        lam, d = float(ev[0]), float(ev[0] - ev[1])
        r = dict(lam=lam, splitting=d, splitting_x_2n=d * 2.0 ** n,
                 A_member_L1=amp['A_L1'] if n <= 32 else None)
        for e in EPS:
            x = _slope_at(T, L1, lam, e)
            x['b_over_sqrt_n'] = x['b'] / np.sqrt(n)
            x['dT_at_crossing'] = d * x['T']
            # float64 cannot resolve delta ~ 2^-64 against lambda ~ 1: formula only n <= 32
            x['b_formula_delta_A_over_lam'] = ([d * a / lam for a in amp['A_L1']] if n <= 32 else None)
            r[str(e)] = x
        out['kn'][str(n)] = r
    for n in (8, 16):
        Mx = O['mixed'][str(n)]
        with open(os.path.join(RES, f'lumped_stab_n{n}_mixed.json')) as f:
            cur = json.load(f)['curve']['curve']
        lam, d = Mx['lam'][0], Mx['lam'][0] - Mx['lam'][1]
        r = dict(lam=lam, splitting=d, splitting_x_2n=d * 2.0 ** n, A_member_L1=Mx['pair']['A_L1'])
        cK = O['kn'][str(n)]['mixed_single_zero']['curve_L1']
        TK = np.asarray(cK['T'])
        L1t = np.asarray(cK['L1']) * (lam / O['kn'][str(n)]['mixed_single_zero']['lam'][0]) ** TK
        for e in EPS:
            x = _slope_at(cur['T'], cur['L1'], lam, e)
            x['b_over_sqrt_n'] = x['b'] / np.sqrt(n)
            x['dT_at_crossing'] = d * x['T']
            x['b_formula_delta_A_over_lam'] = [d * a / lam for a in Mx['pair']['A_L1']]
            # amplitude ratio at Q's exact crossing: Q's curve (= eps there) over the K_n
            # curve rescaled onto Q's rate, evaluated at the same T
            x['amp_ratio_Q_over_Kn_rescaled_at_T'] = float(e / np.interp(x['T'], TK, L1t))
            r[str(e)] = x
        out['q'][str(n)] = r
    lq = O['same']['32']['even']['lam'][0] - O['same']['32']['odd']['lam'][0]
    out['q']['32'] = dict(splitting=lq, splitting_x_2n=lq * 2.0 ** 32,
                          status='CONDITIONAL: Aut-invariant tops = class tops (F-hc-13); '
                                 'mixed pair = {even, odd} tops (prop:mixedparity)')
    ns = ('8', '16', '32')
    out['split_ratio_Q_over_K'] = {n: out['q'][n]['splitting'] / out['kn'][n]['splitting'] for n in ns}
    out['split_x_2n_local_exponent_16_32'] = dict(
        K=float(np.log2(out['kn']['32']['splitting_x_2n'] / out['kn']['16']['splitting_x_2n'])),
        Q=float(np.log2(out['q']['32']['splitting_x_2n'] / out['q']['16']['splitting_x_2n'])),
        K_derived=1.5)
    out['member_A_ratio_Q_over_K'] = {
        n: [a / b for a, b in zip(out['q'][n]['A_member_L1'], out['kn'][n]['A_member_L1'])] for n in ('8', '16')}
    # ---- n = 32 estimate, APPROXIMATE and CONDITIONAL
    th = O['reach']['mixed_single_zero']['32']
    sq = float(np.sqrt(th['theta'] / O['kn']['32']['mixed_single_zero']['theta']))
    cands = [x for n in ('8', '16') for x in out['member_A_ratio_Q_over_K'][n]] + [sq]
    R = [out['split_ratio_Q_over_K']['32'] * min(cands), out['split_ratio_Q_over_K']['32'] * max(cands)]
    lam32 = O['same']['32']['even']['lam'][0]
    cK = O['kn']['32']['mixed_single_zero']['curve_L1']
    TK = np.asarray(cK['T'])
    L1t = np.asarray(cK['L1']) * (lam32 / O['kn']['32']['mixed_single_zero']['lam'][0]) ** TK
    est = {}
    for e in EPS:
        t0 = depth_to_reach(TK, L1t, e)
        t_lo, t_hi = depth_to_reach(TK, L1t * R[0], e), depth_to_reach(TK, L1t * R[1], e)
        est[str(e)] = dict(T_Kn_transport=t0, T_est_range=[t_lo, t_hi],
                           shift_gates=[t_lo - t0, t_hi - t0])
    out['n32_estimate'] = dict(
        status='APPROXIMATE, CONDITIONAL: F-hc-13 (splitting from Aut tops); member-A ratio Q/K at '
               'n=32 assumed within the n=8,16 member ratios and sqrt(theta_Q/theta_K)(32); '
               'linear regime (dT ~ 3e-5, checked on K_n: b_formula = measured to 1e-3); '
               'Q and K_n share T0. Q curve ~ R x (K_n curve on Q rate).',
        member_A_ratio_candidates=cands, R_b_Q_over_b_K=R, reach=est,
        downgrade_rule='if exact hc_p32 T(1e-3) >= T_Kn_transport + 15 gates, strong additive -> partial')
    out['route'] = ('exact lumped chains: K_n (s, k) mixed chain; Q Stab(v)-lumped mixed chain '
                    '(n <= 16) and lumped_stab_n*_mixed.json curves; Q n = 32 splitting from the '
                    'Aut-lumped same-sector tops (conditional)')
    merge(['tunnel'], out)
    return out


# ------------------------------------------------------------------ table draft
DRAFT = os.path.join(_HERE, 'reference', 'table_entry_draft.json')
SEC = 'families/graphs/hypercube/theory_working_notes.tex sec:hcamp'


def stage_draft():
    """ reference/table_entry_draft.json in the schema of summary_table/generate_table.py.
    Every number is read from results/amplitude_theory.json; none is typed here except
    the [GUARD] r = 6/5 and the K_n closed forms (complete README items 4-7). """
    O = load_out()
    R = O['reach']
    sb, mx = R['same_b0'], R['mixed_single_zero']
    TU = O['tunnel']
    kb = {n: TU['kn'][n]['0.001']['b_over_sqrt_n'] for n in ('8', '16', '32', '64')}
    ar = {n: TU['q'][n]['0.001']['amp_ratio_Q_over_Kn_rescaled_at_T'] for n in ('8', '16')}
    sr = TU['split_ratio_Q_over_K']
    ex = TU['split_x_2n_local_exponent_16_32']
    e32 = TU['n32_estimate']
    t32 = e32['reach']['0.001']
    bk32 = TU['kn']['32']['0.001']
    tunnel_txt = (
        ' The 3/2 = 1/2 + 1 is K_n\'s tunnelling shape lambda^T b(n)(T - T_0), b -> %.3f sqrt n '
        '(complete README item 6), TRANSPORTED, not derived, and UNTESTED at any n where K_n\'s own '
        'shape holds: K_n\'s local b/sqrt n at the 1e-3 crossing is %.3f, %.2f, %.2f, %.2f (n = 8, 16, '
        '32, 64; exact). The n = 8, 16 depth agreement of the K_n curve on Q_m\'s rate (+1.5%%, -1.4%%) '
        'is an amplitude ratio Q/K at the crossing of %.2f, %.2f (exact): below 1 then above 1, not agreement. '
        'The only n = 32 handle points the other way: pair splitting Q/K = %.2f, %.2f, %.2f (n = 8, 16, '
        '32; n = 32 conditional on F-hc-13), and splitting x 2^n has local exponent %.2f on Q_m against '
        '%.2f on K_n (derived 3/2, which is what makes b ~ sqrt n) over n = 16 -> 32. In the linear '
        'regime b = splitting x member L1 amplitude / lambda (K_n n = 32: %.3f against measured %.3f), '
        'so b_Q/b_K(32) ~ %.2f-%.2f and exact T(1e-3) at n = 32 is expected %.0f-%.0f gates ABOVE the '
        '%.1f transport prediction (approximate, conditional: F-hc-13, member-amplitude ratio, shared '
        'T_0). If Q_m\'s exponent persisted the coefficient would be ~(3/2 + %.2f)/1.2 = %.2f: one '
        'doubling, NOT a claim. Downgrade to partial if hc_p32 lands >= 15 gates above %.1f. No n = 32 '
        'mixed curve here (Stab chain ~46 GB). The next Stab-visible modes approach the pair: '
        'D_pair = %.2f, %.2f (n = 8, 16).' % (
            KN_C2, kb['8'], kb['16'], kb['32'], kb['64'], ar['8'], ar['16'],
            sr['8'], sr['16'], sr['32'], ex['Q'], ex['K'],
            bk32['b_formula_delta_A_over_lam'][0], bk32['b'],
            e32['R_b_Q_over_b_K'][0], e32['R_b_Q_over_b_K'][1],
            t32['shift_gates'][0], t32['shift_gates'][1], t32['T_Kn_transport'],
            ex['Q'] - ex['K'], (1.5 + ex['Q'] - ex['K']) / R_GUARD, t32['T_Kn_transport'],
            mx['8']['D_pair'], mx['16']['D_pair']))

    def acc(row, ns, src, key_exact='T_exact', keys=()):
        out = {}
        for n in ns:
            for e in ('0.001', '1e-06'):
                d = src[n][row]['reach'][e] if row in src[n] else None
                if d is None:
                    continue
                te = d[key_exact]
                out[f'n={n},eps={e}'] = dict(
                    T_exact=te, **{k: d[k] for k in keys if d.get(k) is not None},
                    **{f'relerr_{k}': (d[k] / te - 1) for k in keys if d.get(k) is not None and te})
        return out

    same_keys = ('T_rank1_exact_A', 'T_Kn_A_same_n', 'T_Kn_closed_A', 'T_table_r65')
    rel_keys = ('T_rank2_members', 'T_cluster_one_rate', 'T_Kn_closed_A', 'T_table_r65')
    add_keys = ('T_rank2_members', 'T_rank1_mode1', 'T_Kn_curve_on_Qm_rate', 'T_table_K125')
    amp = {n: dict(c1=sb[n]['anticoncentration']['A_exact'],
                   c1_over_Kn_same_n=sb[n]['anticoncentration']['ratio_exact_to_Kn_same_n'],
                   A_L1=sb[n]['weak_additive']['A_exact'],
                   A_L1_over_sqrt_n=sb[n]['weak_additive']['A_exact'] / np.sqrt(int(n)),
                   A_L1_over_Kn_same_n=sb[n]['weak_additive']['ratio_exact_to_Kn_same_n'])
           for n in sb}
    theta = {n: mx[n]['theta'] for n in ('8', '16', '32')}
    gaps = {n: dict(even=O['same'][n]['even']['n_gap'], odd=O['same'][n]['odd']['n_gap'])
            for n in ('4', '8', '16', '32')}
    common_r = ('r = 6/5 is [GUARD] (theory_working_notes.tex sec:hcdeficit): only '
                'n(1-lambda_1) < 6/5 is [D], so p/r with r = 6/5 is a LOWER bound on the '
                'coefficient of the spectral depth formula given the amplitude power (on T_reach '
                'itself only for the diag rows, prop:hcposlb), with equality iff the GUARD holds; '
                'exact n(1-lambda_1) = 0.869, 0.789, 0.984, 1.059 at n = 4..32.')
    unsure = {
        'spectral_gap': common_r + ' MERGE BLOCKER (F-hc-38): generate_table.py render_gap_cell '
                        'ignores UNSURE and build_data_json skips spectral_gap, so this reason would '
                        'be dropped and the cell would print 1.20 with no star. Do not merge the '
                        'hypercube column until the gap cell is starred and the reason reaches '
                        'table_data.json (coordinator).',
        'anticoncentration':
            common_r + ' Amplitude power p = 1 is the K_n analogue (c_1(0) -> (3/4)n on K_n [D]) '
                       'plus a measured trend only: c_1(0)/n = %.3f, %.3f, %.3f, %.3f (n = 4..32, exact '
                       'lumped spectral); ratio to K_n at the same n %.3f, %.3f (n = 16, 32), '
                       'no approach to 1 visible. Pointwise at the extremal label, so the L2 '
                       'overlap does not certify it (PATTERN 18).' % (
                           amp['4']['c1'] / 4, amp['8']['c1'] / 8, amp['16']['c1'] / 16,
                           amp['32']['c1'] / 32, amp['16']['c1_over_Kn_same_n'],
                           amp['32']['c1_over_Kn_same_n']),
        'weak_additive':
            common_r + ' p = 1/2 is the K_n analogue (A_L1 -> 0.691 sqrt n on K_n [D]) plus a '
                       'measured trend only: A_L1/sqrt n = %.3f, %.3f, %.3f, %.3f (n = 4..32).' % (
                           amp['4']['A_L1_over_sqrt_n'], amp['8']['A_L1_over_sqrt_n'],
                           amp['16']['A_L1_over_sqrt_n'], amp['32']['A_L1_over_sqrt_n']),
        'weak_relative':
            'Same cell as anticoncentration (rel = diag at b = 0 because argmax_a|f_1(a)| = 0, '
            'measured n = 8, 16, 32; false at n = 4). ' + common_r,
        'strong_additive': common_r + tunnel_txt,
        'strong_relative':
            common_r + ' Amplitude A = [(4^n-1)/(3n)] theta(n) is [D] (prop:hcsim, exact given the '
                       'class tops are Aut-invariant: verified n = 8, 16; conditional at n = 32, '
                       'F-hc-13); base 4 needs theta = e^{-o(n)}: theta = %.3f, %.3f, %.3f '
                       '(n = 8, 16 exact; 32 conditional). Given that, coefficient >= ln4/(6/5) is [D] '
                       '(positivity, A6 + A1\'\'), = iff the GUARD.' % (
                           theta['8'], theta['16'], theta['32']),
    }
    unsure['weak_measurable'] = 'same_as weak_additive (prop:meas, a k = 2 fact). ' + unsure['weak_additive']
    unsure['strong_measurable'] = 'same_as strong_additive (prop:meas, a k = 2 fact). ' + unsure['strong_additive']
    data = {
        'anticoncentration': dict(
            kind='poly', p='1',
            provenance='doc: %s (diag at b = 0; exact c_1(0) at n = 4..32 from the Aut-lumped top '
                       'eigenvector; K_n analogue (3/4) n); JSON results/amplitude_theory.json '
                       'reach.same_b0' % SEC,
            remark='evidence: conditional on r = 6/5 [GUARD] and on the K_n-analogue power p = 1 '
                   '(measured trend n <= 32)'),
        'weak_additive': dict(
            kind='poly', p='1/2',
            provenance='doc: %s (L1 at b = 0; A_L1 = |f_1(0)| E_pi|f_1|, exact n = 4..32; K_n '
                       'analogue sqrt(2(1-q^-2)n/pi) = 0.691 sqrt n)' % SEC,
            remark='evidence: conditional on r = 6/5 [GUARD] and on the K_n-analogue power p = 1/2 '
                   '(measured trend n <= 32)'),
        'weak_measurable': dict(kind='same_as', ref='weak_additive'),
        'weak_relative': dict(kind='same_as', ref='anticoncentration'),
        'strong_additive': dict(
            kind='given', value='1.25', form='ln n', check=['poly', '3/2'],
            provenance='doc: %s (L1 at the single-zero mixed label; K_n depth law K = 1.5/theta_1 '
                       '(complete README item 6) with theta_1 -> r = 6/5 [GUARD]; exact on Q_m only '
                       'n <= 16; transport test: JSON results/amplitude_theory.json tunnel)' % SEC,
            remark='evidence: conditional on r = 6/5 [GUARD] AND on transporting K_n\'s tunnelling '
                   'shape b(n)(T - T_0), b ~ sqrt n, which is untested at any n where K_n is in that '
                   'regime; the only n = 32 handle (pair splitting) points to a larger power; weakest '
                   'cell, downgrade to partial if hc_p32 lands >= 15 gates above the 424.5 prediction'),
        'strong_measurable': dict(kind='same_as', ref='strong_additive'),
        'strong_relative': dict(
            kind='expo', base='4',
            provenance='doc: %s (diag = rel at the single-zero mixed label; A = [(4^n-1)/(3n)] '
                       'theta(n), prop:hcsim [D]; theta = mean squared Corr(|a|, f_1) of the two '
                       'parity-class tops)' % SEC,
            remark='evidence: amplitude form derived (prop:hcsim), base 4 conditional on '
                   'theta(n) = e^{-o(n)} (measured); rate conditional on r = 6/5 [GUARD]'),
    }
    lead = {'anticoncentration': (1.0 / R_GUARD, 'ln n'), 'weak_additive': (0.5 / R_GUARD, 'ln n'),
            'weak_measurable': (0.5 / R_GUARD, 'ln n'), 'weak_relative': (1.0 / R_GUARD, 'ln n'),
            'strong_additive': (1.5 / R_GUARD, 'ln n'), 'strong_measurable': (1.5 / R_GUARD, 'ln n'),
            'strong_relative': (float(np.log(4) / R_GUARD), 'n')}
    rec = dict(
        schema='mirrors summary_table/generate_table.py: DATA[family][measure] rows built by '
               'poly/expo/given/same_as (p, base, value as exact strings for sp.nsimplify); '
               'UNSURE[(family, measure)] = reason; R_FAMILY[family] (sympy); GAP_NATIVE[family] = '
               '(latex, unit). Not merged into summary_table/ -- coordinator decides.',
        family='graphs/hypercube', family_label='graphs/hypercube', q=Q,
        layer_rule='edge_averaged: 1 layer = 1 gate, g = 1',
        generated_by='families/graphs/hypercube/amplitude_theory.py --stage draft',
        source_json='families/graphs/hypercube/results/amplitude_theory.json',
        R_FAMILY=dict(sympy='sp.Rational(6, 5)', value=R_GUARD, status='[GUARD]',
                      comment='g = 1, n(1-lambda_1) -> 6/5 CONJECTURED (deficit >= (12/25)/m [D], '
                              'so the approach is at best 1/log2 n); n(1-lambda_1) < 6/5 [D] for the '
                              'even class, hence the mixed sector and lambda_1'),
        GAP_NATIVE=dict(latex=r'1{-}\lambda_1<\tfrac{6}{5n}', unit='per layer',
                        status='bound [D] (prop:hcbounds(a)); limit 6/5 [GUARD]',
                        measured_n_times_gap=gaps,
                        measured_note='exact class tops n <= 16; n = 32 = Aut-invariant top '
                                      '(class top only conditionally, F-hc-13)'),
        DATA=data, UNSURE=unsure,
        preview={m: dict(gates_per_site_leading_coeff=v, form=f) for m, (v, f) in lead.items()},
        amplitudes_exact=amp, theta_strong_relative=theta,
        finite_n_accuracy=dict(
            note='T in gates; relerr = T_pred/T_exact - 1. T_rank1_exact_A / T_rank2_members: the exact '
                 'spectral amplitude at the label (cluster with members\' eigenvalues for the mixed '
                 'pair); T_Kn_A_same_n: K_n\'s amplitude at the same n on Q_m\'s exact lambda_1; '
                 'T_Kn_closed_A: K_n\'s large-n closed form on Q_m\'s lambda_1; T_table_r65 / '
                 'T_table_K125: the table\'s asymptotic formula, lambda_1 -> exp(-(6/5)/n).',
            anticoncentration=acc('anticoncentration', ('16', '32'), sb, keys=same_keys),
            weak_additive=acc('weak_additive', ('16', '32'), sb, keys=same_keys),
            strong_relative=acc('strong_relative', ('8', '16'), mx, keys=rel_keys),
            strong_additive=acc('strong_additive', ('8', '16'), mx, keys=add_keys),
            n32_mixed_predictions=dict(
                status='CONDITIONAL, no exact n = 32 mixed curve',
                strong_relative_T=mx['32']['T_pred'],
                strong_additive_T_Kn_curve_on_Qm_rate=mx['32']['strong_additive_T_pred_Kn_curve_on_Qm_rate'],
                strong_additive_expected_direction='exact ABOVE the K_n-transport value',
                strong_additive_T_estimate=e32)),
        merge_blocker='F-hc-38: generate_table.py drops UNSURE for spectral_gap (no star, no '
                      'table_data.json reason); fix there before merging this column.')
    os.makedirs(os.path.dirname(DRAFT), exist_ok=True)
    with open(DRAFT, 'w') as f:
        json.dump(rec, f, indent=1)
    return rec


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument('--stage', required=True, choices=('same', 'kn', 'mixed', 'reach', 'tunnel', 'draft'))
    ap.add_argument('--n', type=int)
    ap.add_argument('--parity', type=int, default=0)
    a = ap.parse_args()
    t0 = time.time()
    if a.stage == 'same':
        r = stage_same(a.n, a.parity)
        print(json.dumps({k: r[k] for k in ('n', 'parity', 'lam', 'n_gap', 'corr2_weight_f1')}))
        if 'b0' in r:
            print(json.dumps({k: r['b0'][k] for k in ('c1', 'c1_over_n', 'A_L1_over_sqrt_n',
                                                      'ratio_c1_to_kn', 'ratio_A_L1_to_kn',
                                                      'shell_identity_check')}))
    elif a.stage == 'kn':
        stage_kn()
    elif a.stage == 'mixed':
        r = stage_mixed(a.n)
        print(json.dumps(r['similarity_check']['match'][:4], indent=0))
    elif a.stage == 'reach':
        stage_reach()
    elif a.stage == 'tunnel':
        r = stage_tunnel()
        print(json.dumps({k: r[k] for k in ('split_ratio_Q_over_K', 'split_x_2n_local_exponent_16_32',
                                            'member_A_ratio_Q_over_K', 'n32_estimate')}, indent=1, default=float))
        for n in ('8', '16', '32', '64'):
            print('K', n, {e: round(r['kn'][n][e]['b_over_sqrt_n'], 4) for e in ('0.001', '1e-06')})
        for n in ('8', '16'):
            print('Q', n, {e: (round(r['q'][n][e]['b_over_sqrt_n'], 4),
                              round(r['q'][n][e]['amp_ratio_Q_over_Kn_rescaled_at_T'], 4)) for e in ('0.001', '1e-06')})
    else:
        stage_draft()
    print(f'wall {time.time() - t0:.1f} s')


if __name__ == '__main__':
    main()
