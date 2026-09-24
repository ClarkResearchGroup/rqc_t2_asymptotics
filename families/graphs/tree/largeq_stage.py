#!/usr/bin/env python3
"""
largeq_stage.py -- fit-free test of the stage formula at large q (largeq_tight.md,
"fit-free stage test").  No amplitude data enter the prediction; the exact
ln A1(root) from results/largeq/exact.jsonl is used only for comparison.

Construction (stage_model.py, unchanged): stage rates = consecutive gaps of the
fully Aut-symmetric sector of the exact spectrum; A1(root) = E[exp(mu * max(tau,
tau'))], tau = X_top + max(tau_below, tau_below'), X_k ~ Exp(nu_k).

RULE, fixed before any comparison was run:
  mu = smallest nonzero symmetric-sector gap (the root pair's slow member);
  stage rates, leaf level first = the h-1 smallest symmetric-sector gaps strictly
  above mu, ascending -- exactly stage_model.py's symmetric_band + ln_A_root.
  Justification (large-q mechanism, largeq_tight.md sec. 2): the stages are the
  non-slow rate-1 single-wall states, one per sub-root level; they sit at
  1 - O(p^2), below the root pair's fast partner (1 + p), so the partner is
  excluded automatically and the root edge is not a stage.
Expectation stated beforehand: at leading order the construction gives
(h-1)[ln 2 + ln(1/p)], the derived exact form is (h-1) ln(1/p) + h ln 2, so the
absolute residual should tend to -ln 2 (the stage model omits the factor 2 =
TV norm x two sides x pair residue 1/2); the 7->15 increment is the real O(p)
test, since that constant cancels.

E[exp(s tau)] is evaluated in closed form (survival functions as exponential
sums, mpmath 50 digits), not on a time grid: at q >= 32 the integrand decays
like exp(-p t) and stage_model.py's t <= 250 grid would truncate it.
"""
import sys
import json
import numpy as np
import mpmath as mp
import scipy.sparse as sp

import largeq

mp.mp.dps = 50


def orbit_ids(h):
    n = (1 << (h + 1)) - 1
    N = 1 << n
    table = {}
    ids = np.zeros(N, dtype=np.int64)
    for b in range(N):
        code = {}
        for v in range(n - 1, -1, -1):
            bit = (b >> v) & 1
            c1, c2 = 2 * v + 1, 2 * v + 2
            key = (bit,) if c1 >= n else (bit,) + tuple(sorted((code[c1], code[c2])))
            if key not in table:
                table[key] = len(table)
            code[v] = table[key]
        ids[b] = code[0]
    return ids


def symmetric_gaps(q, h):
    n, edges = largeq.tree(h)
    N = 1 << n
    full = N - 1
    G = largeq.generator(n, edges, q)
    zeros = n - np.array([bin(x).count('1') for x in range(N)])
    lpi = zeros * np.log(q * q - 1.0)
    idx = np.arange(full)
    lpi = lpi[idx] - np.log(np.sum(np.exp(lpi[idx])))
    s = np.exp(0.5 * lpi)
    S = sp.diags(s) @ G[idx][:, idx] @ sp.diags(1.0 / s)
    S = 0.5 * (S + S.T)
    oid = orbit_ids(h)[idx]
    u, inv = np.unique(oid, return_inverse=True)
    B = sp.coo_matrix((np.ones(full), (np.arange(full), inv)), shape=(full, len(u))).tocsc()
    B = B @ sp.diags(1.0 / np.sqrt(np.asarray(B.sum(0)).ravel()))
    So = (B.T @ S @ B).toarray()
    ev = np.sort(-np.linalg.eigvalsh(0.5 * (So + So.T)))
    return ev[ev > 1e-9]


def mgf_root(stage_rates, mu):
    """E[exp(mu max(tau, tau'))], tau built leaf level first."""
    s = mp.mpf(mu)

    def maxsq(terms):                      # survival 2G - G^2
        out = {}
        for lam, c in terms.items():
            out[lam] = out.get(lam, 0) + 2 * c
        for l1, c1 in terms.items():
            for l2, c2 in terms.items():
                out[l1 + l2] = out.get(l1 + l2, 0) - c1 * c2
        return out

    def conv(terms, nu):                   # survival of Exp(nu) + Y
        nu = mp.mpf(nu)
        out = {}
        for lam, c in terms.items():
            out[lam] = out.get(lam, 0) + c * nu / (nu - lam)
            out[nu] = out.get(nu, 0) - c * lam / (nu - lam)
        return out

    G = {mp.mpf(stage_rates[0]): mp.mpf(1)}
    for nu in stage_rates[1:]:
        G = conv(maxsq(G), nu)
    M = maxsq(G)
    return 1 + s * mp.fsum(c / (lam - s) for lam, c in M.items())


if __name__ == '__main__':
    qs = [float(x) for x in sys.argv[1].split(',')] if len(sys.argv) > 1 else [8, 12, 16, 32, 64]
    for h in (2, 3):
        for q in qs:
            g = symmetric_gaps(q, h)
            mu, band = g[0], g[1:]
            rates = list(band[:h - 1])
            lnA = float(mp.log(mgf_root(rates, mu)))
            print(json.dumps(dict(q=q, h=h, mu=float(mu), stages=[float(r) for r in rates],
                                  next=[float(x) for x in band[:6]], lnA_stage=lnA)), flush=True)
