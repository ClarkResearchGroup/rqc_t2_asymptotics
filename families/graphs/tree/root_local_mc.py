#!/usr/bin/env python3
"""
root_local_mc.py -- E_pi|f1| for the root bound state from a root_local snapshot.

f1 = tau_2 G on the even class (root_local.py), so E|f1| = E_pi|G| with
G(b) = sum_A F~_A psi_A(b) local and E_pi G^2 = sum F~^2 = 1.  Monte Carlo over the
product measure pi (b_v ~ Bernoulli(theta) i.i.d.), evaluating G(b) exactly from the
lumped snapshot: F~_A = y_O / sqrt(rho_O) for every A in orbit O, and the orbit sum
    S_O(b) = psi_1^[1 in A] * Gam_{e(2)}(2) * Gam_{e(3)}(3),
    Gam_e(u) = Phi_{e>>1}(u) * psi_u^(e&1),
    Phi_c(v) = Gam_{e1}(2v) Gam_{e2}(2v+1) + [e1 != e2] Gam_{e2}(2v) Gam_{e1}(2v+1),
with (e1, e2) = pairs[c] and Phi_0 = 1, computed bottom-up for whole depth levels at once.
psi(0) = x, psi(1) = -1/x.

Control variates G and G^2 (exact means F~_empty and sum y^2) reduce the variance.
Depth cut Dmc: only orbits with every member at depth <= Dmc are kept; the dropped L2 mass
m bounds the change of E|G| by sqrt(m) (|E|G| - E|G'|| <= ||G - G'||_2) [RIGOROUS given y].
Usage: python root_local_mc.py snap.npz [Nsamples] [Dmc] [seed]
"""
import sys, json, math, time
import numpy as np
import scipy.sparse as sp
from root_local import params


def evaluate_setup(snap, Dmc=None):
    keys, y, rho, npart, dmax = (snap[k] for k in ('keys', 'y', 'rho', 'npart', 'dmax'))
    pairs = snap['pairs']
    keep = np.ones(len(y), bool) if Dmc is None else dmax <= Dmc
    dropped = float(np.sum(y[~keep] ** 2))
    keys, y, rho, npart, dmax = keys[keep], y[keep], rho[keep], npart[keep], dmax[keep]
    coef = y / np.sqrt(rho)
    D = int(max(dmax.max(), 1))
    # codes needed per depth (depth of the vertex the code sits at)
    need = {1: set((keys[:, 0] >> 1).tolist()) | set((keys[:, 1] >> 1).tolist())}
    need[1].discard(0)
    for d in range(1, D + 1):
        nx = set()
        for c in need[d]:
            e1, e2 = pairs[c]
            nx.add(int(e1) >> 1); nx.add(int(e2) >> 1)
        nx.discard(0)
        need[d + 1] = nx
    return dict(keys=keys, y=y, coef=coef, D=D, need=need, pairs=pairs, dropped=dropped,
                norm2=float(np.sum(y ** 2)), n=len(y))


def eval_batch(S, b, x):
    """b: list over depth d of (2^d, B) arrays of bits.  Returns G (B,)."""
    D, need, pairs = S['D'], S['need'], S['pairs']
    psi = [np.where(bd, -1.0 / x, x) for bd in b]
    B = psi[0].shape[1]
    Phi_next = {}                                         # codes at depth d+1
    for d in range(D, 0, -1):
        Phi = {}
        if need.get(d):
            pn = psi[d + 1] if d + 1 < len(psi) else None
            for c in need[d]:
                e1, e2 = int(pairs[c][0]), int(pairs[c][1])
                g = []
                for e in (e1, e2):
                    a = Phi_next[e >> 1] if e >> 1 else None
                    if e & 1:
                        a = pn if a is None else a * pn
                    g.append(a)                            # None = all ones
                gl1, gr1 = (None if g[0] is None else g[0][0::2]), (None if g[0] is None else g[0][1::2])
                gl2, gr2 = (None if g[1] is None else g[1][0::2]), (None if g[1] is None else g[1][1::2])

                def mul(p, r):
                    if p is None:
                        return np.ones((1 << d, B)) if r is None else r.copy()
                    return p.copy() if r is None else p * r
                v = mul(gl1, gr2)
                if e1 != e2:
                    v += mul(gl2, gr1)
                Phi[c] = v
        Phi_next = Phi
    # top level: vertices 2 (row 0) and 3 (row 1) at depth 1
    keys, coef = S['keys'], S['coef']
    G = np.zeros(B)
    ue2, i2 = np.unique(keys[:, 0], return_inverse=True)
    ue3, i3 = np.unique(keys[:, 1], return_inverse=True)

    def gam(e, row):
        a = Phi_next[e >> 1][row] if e >> 1 else np.ones(B)
        return a * psi[1][row] if e & 1 else a
    GL = np.array([gam(int(e), 0) for e in ue2])
    GR = np.array([gam(int(e), 1) for e in ue3])
    for r in (0, 1):
        m = keys[:, 2] == r
        if not m.any():
            continue
        C = sp.csr_matrix((coef[m], (i2[m], i3[m])), shape=(len(ue2), len(ue3)))
        val = np.sum(GL * (C @ GR), axis=0)
        G += val * (psi[0][0] if r else 1.0)
    return G


def mc(snap, N=1 << 17, Dmc=None, seed=0, B=None, tmax=500):
    t0 = time.time()
    P = params(float(snap['q']))
    th, x = P['theta'], P['x']
    S = evaluate_setup(snap, Dmc)
    D = S['D']
    if B is None:
        cells = sum(len(S['need'].get(d, ())) << d for d in range(1, D + 1))
        B = int(max(16, min(4096, 3e7 / max(cells, 1))))
    rng = np.random.default_rng(seed)
    # G(0) check
    zero = [np.zeros((1 << d, 1), bool) for d in range(D + 2)]
    G0 = float(eval_batch(S, zero, x)[0])
    vals = []
    done = 0
    while done < N and time.time() - t0 < tmax:
        Bb = min(B, N - done)
        b = [rng.random((1 << d, Bb)) < th for d in range(D + 2)]
        vals.append(eval_batch(S, b, x))
        done += Bb
    G = np.concatenate(vals)
    a = np.abs(G)
    # control variates: E G = coef(empty), E G^2 = norm2
    keys = S['keys']
    emp = np.flatnonzero((keys[:, 0] == 0) & (keys[:, 1] == 0) & (keys[:, 2] == 0))
    EG = float(S['y'][emp[0]]) if emp.size else 0.0
    Xc = np.stack([G - EG, G * G - S['norm2']], 1)
    beta = np.linalg.lstsq(Xc - Xc.mean(0), a - a.mean(), rcond=None)[0]
    adj = a - Xc @ beta
    return dict(N=int(len(G)), Dmc=Dmc, D=D, n_orbits=S['n'], dropped_mass=S['dropped'],
                l1_bound=math.sqrt(S['dropped']), norm2=S['norm2'], G0=G0, w=G0 ** 2,
                E_abs_raw=float(a.mean()), se_raw=float(a.std() / math.sqrt(len(a))),
                E_abs=float(adj.mean()), se=float(adj.std() / math.sqrt(len(a))),
                E_G=float(G.mean()), E_G_exact=EG, E_G2=float((G * G).mean()),
                batch=B, t=round(time.time() - t0, 1))


if __name__ == '__main__':
    fn = sys.argv[1]
    N = int(float(sys.argv[2])) if len(sys.argv) > 2 else 1 << 17
    Dmc = None if len(sys.argv) <= 3 or sys.argv[3] == 'all' else int(sys.argv[3])
    seed = int(sys.argv[4]) if len(sys.argv) > 4 else 0
    snap = np.load(fn)
    r = mc(snap, N, Dmc, seed)
    r['snap'] = fn
    print(json.dumps(r), flush=True)
