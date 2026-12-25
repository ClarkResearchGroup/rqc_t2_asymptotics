#!/usr/bin/env python3
"""
Two-wall picture for brickwork/periodic, even n, m = n/2.

Same-sign sector: a translation-invariant row (label 0, the measured argmax) sees only the
zero-momentum two-wall modes.  Their wall separation d (pairs) does per LAYER what the open
family's single wall does per period, so

    eps_ac(T) = eps_rw(T) = sum_{j odd < m} C_j mu_j^(2T) + O(eps^2),
    C_j = (q^2-1)^2 / (4 q^2 sin^2(j pi/n)),   mu_j = 2q/(q^2+1) cos(j pi/n),

exact in the amplitudes (no O(q^-n) remainder found).  additive_weak = E_pi|f_0|, a
quadratic form in the pair-parity chain P; its closure constant tends to the chi^2_1 value
kappa = 2 e^{-1/2}/sqrt(pi).

Mixed sector: the row 1^(n-1)0 is one I-arc of one pair after layer 1; its two walls hop
independently (weight h per side per layer), killed on meeting (Omega^n), absorbed into the
Haar state when the arc covers the ring.  `bhat_strong` evaluates that exactly.

Run as a script: checks against the exact compressed data and writes reference/asymptotics.json.
"""
import json
import os

import numpy as np
from scipy.optimize import brentq
from scipy.special import gammaln, lambertw, logsumexp

_HERE = os.path.dirname(os.path.abspath(__file__))
_CMP = os.path.join(_HERE, '..', 'exact_results', 'compressed')
KAPPA = 2 * np.exp(-0.5) / np.sqrt(np.pi)


def band(n, q):
    j = np.arange(1, n // 2, 2)
    return (q * q - 1) ** 2 / (4 * q * q * np.sin(np.pi * j / n) ** 2), 2 * q / (q * q + 1) * np.cos(np.pi * j / n)


def T_band(n, q, eps):
    C, mu = band(n, q)
    return brentq(lambda T: logsumexp(np.log(C) + 2 * T * np.log(mu)) - np.log(eps), 0, 1e7)


def T_ac_box(n, q, eps):
    """One fixed-point step: T_1 + ln B_n(T_1) / (2 ln(1/mu_1))."""
    C, mu = band(n, q)
    L = 2 * np.log(1 / mu[0])
    T1 = np.log(C[0] / eps) / L
    return T1 + logsumexp(np.log(C / C[0]) + 2 * T1 * np.log(mu / mu[0])) / L


def T_aw_box(n, q, eps):
    return 0.5 * (1 + T_ac_box(n, q, eps * eps / KAPPA ** 2))


def same_modes_exact(n, q):
    """Zero-momentum modes on every even-parity pair pattern z (m <= ~20): returns pi, [(mu, u0, u, N)]."""
    m = n // 2
    zz = np.arange(1 << m, dtype=np.int64)
    bits = ((zz[:, None] >> np.arange(m)) & 1).astype(np.int8)
    keep = bits.sum(1) % 2 == 0
    bits = bits[keep]
    pop = bits.sum(1)
    P = 1 - 2 * ((np.cumsum(bits, axis=1) - bits) % 2)                 # P_x = prod_{p<x} z_p
    rho = (q * q - 1) / (2 * q * q)
    pi = rho ** pop * (1 - rho) ** (m - pop)
    pi /= pi.sum()
    Ph2 = np.abs(np.fft.fft(P.astype(float), axis=1)) ** 2
    dd = np.arange(1, m)
    out = []
    for j in range(1, m, 2):
        th = 2 * np.pi * j / n
        den = q ** 4 - 2 * q * q * np.cos(th) + 1
        quad = Ph2 @ np.real(np.fft.fft(np.r_[0.0, np.sin(np.pi * j * dd / m)])) / m
        u = quad - 2 * m * q * q * np.sin(th) / den
        out.append((2 * q / (q * q + 1) * np.cos(np.pi * j / n), u[0], u, m * m * (q**4 - 1) ** 2 / den ** 2))
    return pi, out


def bhat_strong(n, q, Tlist, additive=True):
    """Mixed sector, row 1^(n-1)0, odd T: exact (relative, additive, tilted survival mass)."""
    m, h = n // 2, q / (q * q + 1)
    c = np.zeros((n, m))
    c[n - 2, 1] = q ** (1.0 - n) * h                                    # I-arc = last pair
    xH = (q * q - 1) / (q ** (2.0 * n) - 1)
    L = m - np.arange(m)
    e = q ** (2.0 * L) * (q ** (-4.0 * L) - q ** (-4.0 * m)) / (1 - q ** (-4.0 * m))
    if additive:
        Z = np.arange((1 << m) - 1, dtype=np.int64)                     # pair-AND patterns, not all 11
        pop = np.array([bin(z).count('1') for z in Z])
        wz = q ** (-4.0 * pop) * (1 - q ** -4.0) ** (m - pop)
        wz /= wz.sum()
    x1p = np.arange(n) // 2
    cov = ((m - 1 - x1p[:, None]) % m) < np.arange(m)[None, :]
    out = {}
    for T in range(1, max(Tlist) + 1):
        if T > 1:
            new = np.zeros_like(c)
            for s1 in (-1, 1):
                sh = np.roll(c, s1, axis=0)
                new += sh                                               # s2 = s1: separation unchanged
                if s1 == -1:
                    new[:, 1:] += sh[:, :-1]                            # separation +1 pair; d = m -> Haar
                else:
                    new[:, :-1] += sh[:, 1:]                            # separation -1 pair; d = 0 -> killed
            new[:, 0] = 0
            c = h * h * new
        if T in Tlist and T % 2:
            M = (c * e).sum()
            rel = ((c * q ** (2.0 * L)) * cov).sum() - M
            add = None
            if additive:
                f = np.zeros(len(Z))
                for X1 in range(0, n, 2):
                    for d in range(1, m):
                        if c[X1, d]:
                            st, Lp = (X1 // 2 + d) % m, m - d
                            mask = sum(1 << ((st + k) % m) for k in range(Lp))
                            f += c[X1, d] * q ** (2.0 * Lp) * ((Z & mask) == mask)
                add = wz @ np.abs(f - M) / xH
            out[T] = (rel / xH, add, M / xH)
    return out


def T_rs_W(n, q, eps):
    """eps = A_rs q^(2n) (T-1)^-2 mu_inf^(2(T-1)), solved by Lambert W."""
    r = np.log((q * q + 1) / (2 * q))
    A = 8 * q**4 / (np.pi * (q * q - 1) ** 4)
    return 1 + np.real(lambertw(r * np.exp(0.5 * (np.log(A) + 2 * n * np.log(q) - np.log(eps))))) / r


def T_as_fp(n, q, eps):
    """1 + t/2 with 2 P(tau_{n-2} > t) = eps: first passage of a +-1 walk, P(+1) = q^2/(q^2+1),
    two wall-steps per layer."""
    pp, D = q * q / (q * q + 1), n - 2
    s = np.arange(D, 200 * n, 2)
    lpmf = (np.log(D / s) + gammaln(s + 1) - gammaln((s + D) / 2 + 1) - gammaln((s - D) / 2 + 1)
            + (s + D) / 2 * np.log(pp) + (s - D) / 2 * np.log(1 - pp))
    lsurv = np.r_[np.logaddexp.accumulate(lpmf[::-1])[::-1][1:], -np.inf] + np.log(2)
    i = np.argmax(lsurv < np.log(eps))
    t = s[i - 1] + (np.log(eps) - lsurv[i - 1]) / (lsurv[i] - lsurv[i - 1]) * 2
    return 1 + t / 2


def summary_rows(q):
    """Section 1 constants; theory.tex copies these."""
    r = np.log((q * q + 1) / (2 * q))
    A_rs = 8 * q**4 / (np.pi * (q * q - 1) ** 4)
    v = (q * q - 1) / (q * q + 1)
    return {
        'q': q,
        'lambda_inf_per_period': (2 * q / (q * q + 1)) ** 4,
        'C_layers': 1 / (2 * r),
        'K_ac_rw': (q * q - 1) ** 2 / (32 * q * q),
        'K_ac_rw_j1_limit': (q * q - 1) ** 2 / (4 * np.pi**2 * q * q),
        'kappa_chi2': KAPPA,
        'K_aw': KAPPA * (q**4 - 1) / (8 * np.sqrt(2) * q * q),
        'K_aw_j1_limit': KAPPA * (q**4 - 1) / (8 * np.sqrt(2) * q * q) * np.sqrt(8) / np.pi,
        'A_rs_over_q2n': A_rs,
        'K_rs': A_rs * np.exp(2 * r) * (np.log(q) / r) ** -2,
        'rs_slope_layers_per_site': np.log(q) / r,
        'as_slope_layers_per_site': 1 / (2 * v),
        'as_sqrt_coef': 0.5 * np.sqrt((1 - v * v) / v**3),
    }


if __name__ == '__main__':
    with open(os.path.join(_HERE, 'reference', 'asymptotics.json'), 'w') as fh:
        json.dump({str(q): summary_rows(q) for q in (2, 3)}, fh, indent=1)
    q = 2
    print('same-sign: exact data / zero-momentum two-wall model (relative, additive), odd T')
    for n in (18, 26, 34):
        cur = {r['T']: r for r in json.load(open(os.path.join(_CMP, f'merged_periodic_n{n}_same.json')))['curve']}
        pi, modes = same_modes_exact(n, q)
        s = []
        for T in (21, 31, 41):
            rel = sum(mu ** (2 * (T - 1)) * u0 * u0 / N for mu, u0, u, N in modes)
            f = sum(mu ** (2 * (T - 1)) * u0 * u / N for mu, u0, u, N in modes)
            C, mu = band(n, q)
            s.append(f"T={T}: {cur[T]['relative'] / rel:.6f} {cur[T]['additive'] / (pi @ np.abs(f)):.6f}"
                     f" band {np.sum(C * mu ** (2 * T)) / rel:.10f}")
        print(f'n={n}  ' + ' | '.join(s))
    print('\nmixed: exact data / single-zero row walk (relative, additive), odd T')
    for n in (18, 26):
        cur = {r['T']: r for r in json.load(open(os.path.join(_CMP, f'merged_periodic_n{n}_mixed.json')))['curve']}
        Ts = [T for T in (3, 21, 41, 61) if T in cur]
        res = bhat_strong(n, q, Ts)
        print(f'n={n}  ' + ' | '.join(f"T={T}: {cur[T]['relative'] / res[T][0]:.6f} {cur[T]['additive'] / res[T][1]:.6f}" for T in Ts))
    print('\nboxes (layers): ac/rw one-step - band; aw box; rs W-form; as first passage')
    for n in (64, 256):
        print(f'n={n}  ' + '  '.join(f'eps={e:.0e}: {T_ac_box(n, q, e) - T_band(n, q, e):+.4f} '
                                      f'aw {T_aw_box(n, q, e):.1f} rs {T_rs_W(n, q, e):.1f} as {T_as_fp(n, q, e):.1f}'
                                      for e in (1e-2, 1e-6)))
