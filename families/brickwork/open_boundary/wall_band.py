#!/usr/bin/env python3
"""
Single-wall band for brickwork/open, same-sign sector, odd depth T (layers), even n.

    eps(T) = sum_{j odd, 1<=j<n/2} A_j * mu_j^(T-1) + O(eps^2),   mu_j = 2q/(q^2+1) cos(pi j/n)

A_j is the normalised mode-j eigenvector squared at the readout label (wall_band_notes.md).
Two ways to get A_j: `amps_gram` builds it from the Gram matrix of the one-wall states
(exact up to the band truncation); `amps_closed` is the closed form from the Mathematica
notebooks m01_08_alpha_simplification{,_collisions}.nb (drops O(q^-n)).

Run as a script: compares both against the exact compressed data (n=18..36 max over all
labels, n=44..52 label 0 and [1 0..0 1]) and the MPS points in results/overnight_2026-10-07 (n<=1536).
"""
import glob
import json
import os

import numpy as np
from scipy.optimize import brentq

_ROOT = os.path.dirname(os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__)))))
_CMP = os.path.join(_ROOT, 'families', 'brickwork', 'exact_results', 'compressed')
_ON = os.path.join(_ROOT, 'results', 'overnight_2026-10-07', 'brick_open')


def amps_gram(n, q, label):
    """label 'anti' (all overlaps equal: collision prob.) or 'leader' ([1 0..0 1]: ends antisym.)."""
    m = n // 2
    d = np.abs(np.subtract.outer(np.arange(m), np.arange(m)))
    G = q ** (-2.0 * d) + q ** (2.0 * d - n)          # <v_i|v_k>/2, v_k = S^{2k} I^{n-2k} + flip
    c = np.ones(m) if label == 'anti' else np.r_[1.0, -np.ones(m - 1)]
    e0 = np.eye(m)[0]
    haar = c[0] ** 2 / G[0, 0]
    j = np.arange(1, m)
    A = np.empty(m - 1)
    for i, jj in enumerate(j):
        a = np.r_[0.0, np.sin(np.pi * jj * np.arange(1, m) / m)]
        a -= (e0 @ G @ a) / G[0, 0] * e0               # HS-orthogonal to the Haar state
        A[i] = (c @ a) ** 2 / (a @ G @ a) / haar
    return A, 2 * q / (q * q + 1) * np.cos(np.pi * j / n)


def amps_closed(n, q, label):
    m = n / 2
    j = np.arange(1, n // 2, 2)
    w = 2 * np.pi * j / n
    den = m * (m * (q**8 - 1) - 2 * m * q * q * (q**4 - 1) * np.cos(w) - 2 * q**4 * (1 - np.cos(2 * w)))
    num = ((1 + q * q) ** 2 - 4 * q * q * np.cos(w)) ** 2 if label == 'leader' else (q * q - 1) ** 4
    return n * num / np.tan(w / 2) ** 2 / den, 2 * q / (q * q + 1) * np.cos(np.pi * j / n)


def eps_band(A, mu, T):
    return np.sum(A * mu ** (T - 1.0))


def T_band(A, mu, eps):
    ok = A > 0
    lA, lm = np.log(A[ok]), np.log(mu[ok])
    return brentq(lambda T: np.log(np.sum(np.exp(lA + (T - 1) * lm))) - np.log(eps), 1, 1e6)


def T_paper_banded(n, q, eps):
    """Paper's j=1 depth f plus alpha*ln B(n, f): one fixed-point step, <= 0.06 layers from the band."""
    A, mu = amps_closed(n, q, 'leader')
    f = T_band(A[:1], mu[:1], eps)
    j = np.arange(1, n // 2, 2)
    B = np.sum((np.cos(np.pi * j / n) / np.cos(np.pi / n)) ** (f - 1) / j**2)
    return f - np.log(B) / np.log(mu[0])


def phis(n, q):
    """Single-wall eigenfunctions, orthonormal under the Haar row pi, as linear forms in
    P_k(z) = prod_{p<k} z_p (z_p = +-1 the parity of A-pair p), k = 0..m-1."""
    m = n // 2
    d = np.abs(np.subtract.outer(np.arange(m), np.arange(m)))
    C = (q ** (-2.0 * d) + q ** (2.0 * d - n)) / (1 + q ** (-1.0 * n))   # E_pi[P_i P_k]
    j = np.arange(1, m)
    coef = np.zeros((m - 1, m))
    for i, jj in enumerate(j):
        a = np.r_[0.0, np.sin(np.pi * jj * np.arange(1, m) / m)]
        a[0] = -(C[0, 1:] @ a[1:])                 # E_pi[phi_j] = 0
        coef[i] = a / np.sqrt(a @ C @ a)
    return coef, 2 * q / (q * q + 1) * np.cos(np.pi * j / n)


def E_abs(g, q):
    """Exact E_pi |sum_k g_k P_k|: P a +-1 Markov chain, P_0 = 1, flip weight (q^2-1)/(q^2+1),
    bridged to P_m = +1 (even-parity labels). Meet in the middle, O(2^(m/2) log)."""
    m = len(g)
    rho = (q * q - 1) / (q * q + 1)
    h = max(1, (m - 1) // 2)
    val, wt, P = np.array([g[0]]), np.array([1.0]), np.array([1])
    for k in range(1, h + 1):
        val, wt, P = np.r_[val + g[k] * P, val - g[k] * P], np.r_[wt, wt * rho], np.r_[P, -P]
    tot = Z = 0.0
    for s in (1, -1):
        u, wl = val[P == s], wt[P == s]
        rv, rw, RP = np.array([0.0]), np.array([1.0]), np.array([s])
        for k in range(h + 1, m):
            rv, rw, RP = np.r_[rv + g[k] * RP, rv - g[k] * RP], np.r_[rw, rw * rho], np.r_[RP, -RP]
        rw = rw * np.where(RP == 1, 1.0, rho)
        o = np.argsort(rv)
        rv, rw = rv[o], rw[o]
        Wc, Vc = np.r_[0, np.cumsum(rw)], np.r_[0, np.cumsum(rw * rv)]
        i = np.searchsorted(rv, -u)
        tot += np.sum(wl * (u * (Wc[-1] - 2 * Wc[i]) + (Vc[-1] - 2 * Vc[i])))
        Z += wl.sum() * Wc[-1]
    return tot / Z


def eps_add_band(n, q, T, row='leader'):
    """additive_weak at row `row` ('leader' [1 0..0 1] or 'zero'): E_pi|f_b|, f_b = sum_j mu_j^(T-1)
    phi_j(b) phi_j(.). Returns (exact band L1, Gaussian closure sqrt(2/pi)*||f_b||_2)."""
    coef, mu = phis(n, q)
    m = n // 2
    phb = coef @ (np.r_[1.0, -np.ones(m - 1)] if row == 'leader' else np.ones(m))
    w = mu ** (T - 1.0)
    return E_abs((w * phb) @ coef, q), np.sqrt(2 / np.pi * np.sum(w**2 * phb**2))


def T_asym(n, q, eps):
    """n -> inf with ln(1/eps) << n^2: band sum pi^2/8 times the j=1 amplitude, plus sqrt(T)/n."""
    r = np.log((q * q + 1) / (2 * q))
    T0 = (np.log(n / eps) + np.log((q * q - 1) / (4 * q))) / r
    return T0 - 2 * np.sqrt(2 / np.pi) * np.sqrt(T0) / (n * r)


def bstar_strong(n, q, Tlist):
    """Mixed sector, row b* = 1^(n-1)0, odd T: exact (relative, additive) = (f(b*), E_pi|f|).
    After layer 1 the deviation is one L-wall at bond n-2; p_k = c_k E_pi[lambda_k]/x_H is a
    stochastic walk (Doob transform of the symmetric hop), absorbed at bond 0.  No truncation."""
    from scipy.special import logsumexp
    m, h, L = n // 2, q / (q * q + 1), np.log(q)
    k = np.arange(1, m)
    lg = np.log1p(-q ** (-2.0 * n))
    loge = -2 * k * L + np.log1p(-np.exp((4 * k - 2 * n) * L)) - lg       # log E_pi[lambda_k]
    logr = 2 * k * L - loge
    ll = np.arange(n)
    logPl = -2 * ll * L + np.log1p(-q ** -2.0) - lg                       # P(leading ones = l)
    up, dn = np.exp(loge[1:] - loge[:-1]), np.exp(loge[:-1] - loge[1:])
    p, ls, out, want = np.r_[np.zeros(m - 2), 1.0], 0.0, {}, set(Tlist)
    for tau in range((max(Tlist) - 1) // 2 + 1):
        T = 1 + 2 * tau
        if T in want:
            with np.errstate(divide='ignore'):
                lp = np.log(p) + ls
            P = np.exp(logsumexp(lp))
            cum = np.logaddexp.accumulate(lp + logr)
            t = ll // 2
            A = np.where(t >= 1, np.exp(cum[np.maximum(t - 1, 0)] + logPl), 0.0)
            out[T] = (np.exp(logsumexp(lp + logr)) - P, np.sum(np.abs(A - P * np.exp(logPl))))
        nxt = 2 * p
        nxt[1:] += up * p[:-1]
        nxt[:-1] += dn * p[1:]
        p = h * h * nxt
        s = p.max()
        p, ls = p / s, ls + np.log(s)
    return out


def eps_rs_modes(n, q, T):
    """relative_strong as a mode sum, rank-2 per j reduced to the left wall: sum_j A_j mu_j^(T-1)."""
    j = np.arange(1, n // 2)
    th = 2 * np.pi * j / n
    lA = (2 * n + 4) * np.log(q) + np.log(4 * np.sin(th) ** 2 / (n * (q**4 - 1) * (q**4 - 2 * q * q * np.cos(th) + 1)))
    from scipy.special import logsumexp
    return np.exp(logsumexp(lA + (T - 1) * np.log(2 * q / (q * q + 1) * np.cos(np.pi * j / n))))


def T_rs_W(n, q, eps):
    """T << n^2 limit: eps = A_rs q^(2n) (T-1)^(-3/2) mu_inf^(T-1), solved by Lambert W."""
    from scipy.special import lambertw
    r = np.log((q * q + 1) / (2 * q))
    LA = np.log(8 * np.sqrt(2 / np.pi) * q**4 / ((q * q + 1) * (q * q - 1) ** 3)) + 2 * n * np.log(q) - np.log(eps)
    return 1 + 1.5 / r * np.real(lambertw(2 * r / 3 * np.exp(2 * LA / 3)))


def T_as_fp(n, q, eps):
    """1 + smallest t with 2 P(tau_{n-2} > t) <= eps; tau_D the first passage of a +-1 walk,
    P(+1) = q^2/(q^2+1), via the hitting-time theorem.  Real-valued by log-interpolation."""
    from scipy.special import gammaln, logsumexp
    pp, D = q * q / (q * q + 1), n - 2
    s = np.arange(D, 200 * n, 2)
    lpmf = (np.log(D / s) + gammaln(s + 1) - gammaln((s + D) / 2 + 1) - gammaln((s - D) / 2 + 1)
            + (s + D) / 2 * np.log(pp) + (s - D) / 2 * np.log(1 - pp))
    tail = np.logaddexp.accumulate(lpmf[::-1])[::-1]                         # log P(tau >= s)
    lsurv = np.r_[tail[1:], -np.inf] + np.log(2)                             # log 2P(tau > s)
    i = np.argmax(lsurv < np.log(eps))
    return 1 + s[i - 1] + (np.log(eps) - lsurv[i - 1]) / (lsurv[i] - lsurv[i - 1]) * 2


def summary_rows(q):
    """Section 1 constants (n -> inf along ln(1/eps) = o(n^2)); theory.tex copies these."""
    r = np.log((q * q + 1) / (2 * q))
    A_rs = 8 * np.sqrt(2 / np.pi) * q**4 / ((q * q + 1) * (q * q - 1) ** 3)
    kappa = 2 * np.log(q) / r
    return {
        'A_rs_over_q2n': A_rs,
        'rs_slope_layers_per_site': kappa,
        'rs_logn_coef': 1.5 / r,
        'K_rs': A_rs * np.exp(r) * kappa ** -1.5,
        'as_slope_layers_per_site': (q * q + 1) / (q * q - 1),
        'as_sqrt_coef': 2 * q * np.sqrt(q * q + 1) / (q * q - 1) ** 1.5,
        'q': q,
        'lambda_inf_per_period': (2 * q / (q * q + 1)) ** 2,
        'C_layers': 1 / r,
        'K_anti_rel': (q * q - 1) / (4 * q),
        'K_add': np.sqrt((q**4 - 1) / (4 * np.pi * q * q)),
        'rel_minus_anti_coef': 32 * q * q * np.sqrt(2 / np.pi) / ((q * q - 1) ** 2 * np.sqrt(r)),
        'K_anti_rel_j1_limit': 2 * (q * q - 1) / (np.pi**2 * q),
    }


if __name__ == '__main__':
    with open(os.path.join(os.path.dirname(os.path.abspath(__file__)), 'reference', 'asymptotics.json'), 'w') as fh:
        json.dump({str(q): summary_rows(q) for q in (2, 3)}, fh, indent=1)
    q = 2
    print('exact compressed, max over all labels, odd T: data / band  (data / j=1 only)')
    for n in range(18, 38, 2):
        f = os.path.join(_CMP, f'merged_open_n{n}_same.json')
        if not os.path.exists(f):
            continue
        A, mu = amps_gram(n, q, 'leader')
        rows = [r for r in json.load(open(f))['curve'] if r['T'] % 2 and r['T'] >= 41]
        r = rows[-1]
        rb = [x['relative'] / eps_band(A, mu, x['T']) - 1 for x in rows]
        print(f"n={n}  T=41..{r['T']}: max|data/band-1|={max(map(abs, rb)):.1e}"
              f"   at T={r['T']}: data/j1={r['relative'] / eps_band(A[:1], mu[:1], r['T']):.4f}")
    print('\novernight MPS (continuous T): data - band, data - j1, data - T_asym   [eps=1e-6]')
    for f in sorted(glob.glob(os.path.join(_ON, '*.json')), key=lambda f: (json.load(open(f))['q'], json.load(open(f))['n'])):
        d = json.load(open(f))
        n, q = d['n'], d['q']
        s = []
        for lab, key in (('anti', 'T_anti'), ('leader', 'T_leader')):
            A, mu = amps_closed(n, q, lab)
            Td = d[key]['1e-06']
            s.append(f"{lab}: {Td - T_band(A, mu, 1e-6):+.4f} {Td - T_band(A[:1], mu[:1], 1e-6):+.3f} "
                     f"{Td - T_asym(n, q, 1e-6):+.3f}")
        print(f'q={q} n={n:5d}  ' + '  |  '.join(s))
    q = 2
    print('\nadditive_weak: exact compressed max over rows / band L1   (/ Gaussian closure)')
    for n in range(18, 38, 6):
        cur = {r['T']: r for r in json.load(open(os.path.join(_CMP, f'merged_open_n{n}_same.json')))['curve']}
        s = []
        for T in (41, 81):
            a, c = eps_add_band(n, q, T)
            s.append(f"T={T}: {cur[T]['additive'] / a:.6f} ({cur[T]['additive'] / c:.4f})")
        print(f'n={n}  ' + '  '.join(s))
    for n in (44, 52):
        cur = {r['T']: r for r in json.load(open(os.path.join(_CMP, f'single_open_n{n}.json')))['curve']}
        a0, _ = eps_add_band(n, q, 41, 'zero')
        aL, _ = eps_add_band(n, q, 41, 'leader')
        print(f"n={n}  T=41: label-0 row {cur[41]['additive'][0] / a0:.6f}   leader row {cur[41]['additive'][1] / aL:.6f}")
    print('\nstrong (mixed sector), row 1^(n-1)0: exact data / single-wall walk, odd T, above the float floor')
    for n in range(18, 36, 4):
        cur = {r['T']: r for r in json.load(open(os.path.join(_CMP, f'merged_open_n{n}_mixed.json')))['curve']}
        Ts = [T for T in cur if T % 2 and T >= 3 and cur[T]['additive'] > 1e-10]
        res = bstar_strong(n, 2, Ts)
        print(f"n={n}  relative max|dev| {max(abs(cur[T]['relative'] / res[T][0] - 1) for T in Ts):.1e}"
              f"  additive max|dev| {max(abs(cur[T]['additive'] / res[T][1] - 1) for T in Ts):.1e}"
              f"  mode sum (11) vs walk {max(abs(eps_rs_modes(n, 2, T) / res[T][0] - 1) for T in Ts if T > 41):.1e}")
    print('\npaper f + alpha ln B vs band, q=2, eps=1e-2..1e-10: max |error| (layers)')
    for n in (16, 50, 256, 1024):
        A, mu = amps_closed(n, q, 'leader')
        print(f'n={n}: {max(abs(T_paper_banded(n, q, e) - T_band(A, mu, e)) for e in 10.0 ** -np.arange(2, 11)):.4f}')
