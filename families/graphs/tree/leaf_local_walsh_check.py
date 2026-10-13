#!/usr/bin/env python3
"""
leaf_local_walsh_check.py -- validate the Walsh (particle) form of the same-sign
generator against weak_anatomy.py on complete binary trees (n = 7, 15), full cube.

Same-sign edge kernel = heat-bath resampling of (b_i, b_j) from pi conditioned on
s_e = b_i xor b_j, pi = product Bernoulli(theta) (restricted to the parity class),
theta/(1-theta) = t = sqrt((1-2p)/(1+2p)), p = q/(q^2+1).  In the orthonormal
Walsh basis chi_A, chi(b) = (b-theta)/sqrt(theta(1-theta)), and the gauge
psi_A = (-1)^|A| chi_A, H = sum_e (1 - Pi_e) is a symmetric matrix with
nonpositive off-diagonals (see leaf_local.py docstring).  f(0) = sum_A f~_A x^|A|,
x = sqrt(t).  This script builds H on all 2^n subsets, transforms eigenvectors to
label space, keeps even-parity-supported ones, and prints gap, w = f(0)^2/E_pi f^2
and E_pi|f| (pi = even-class measure), to compare with results/weak/anatomy_*.json.
"""
import sys, json
import numpy as np
import scipy.sparse as sp
import scipy.sparse.linalg as sla


def params(q):
    p = q / (q * q + 1.0)
    t = np.sqrt((1 - 2 * p) / (1 + 2 * p))
    a2 = (1 - t) ** 2 * (1 + 2 * p) / 4
    b2 = t * (1 + 2 * p)
    return p, t, a2, b2, np.sqrt(t)


def full_H(n, q):
    p, t, a2, b2, x = params(q)
    ab = np.sqrt(a2 * b2)
    N = 1 << n
    A = np.arange(N, dtype=np.int64)
    diag = np.zeros(N)
    R, C, V = [], [], []
    for c in range(2, n + 1):
        i, j = c // 2 - 1, c - 1                       # bit positions of parent, child
        bi, bj = (A >> i) & 1, (A >> j) & 1
        one = (bi ^ bj) == 1
        both = (bi & bj) == 1
        diag += np.where(one, 1 - a2, 0) + np.where(both, 1 - b2, 0)
        s = A[one]
        R += [s, s]; C += [s ^ (1 << i) ^ (1 << j), s | (1 << i) | (1 << j)]
        V += [np.full(len(s), -a2), np.full(len(s), -ab)]
        s = A[both]
        R += [s, s]; C += [s & ~(1 << i), s & ~(1 << j)]
        V += [np.full(len(s), -ab)] * 2
    R, C, V = map(np.concatenate, (R, C, V))
    H = sp.csr_matrix((V, (R, C)), shape=(N, N)) + sp.diags(diag)
    return H[1:, 1:], (p, t, a2, b2, x)


def to_labels(ft, n, x):
    """f(b) from psi-coefficients ft (index = subset bitmask, vertex k <-> bit k)."""
    M = np.array([[1.0, x], [1.0, -1.0 / x]])        # [b, a]
    T = ft.reshape([2] * n)                           # axis 0 = bit n-1
    for ax in range(n):
        T = np.moveaxis(np.tensordot(M, T, axes=([1], [ax])), 0, ax)
    return T.reshape(-1)


def run(n, q, k=30):
    H, (p, t, a2, b2, x) = full_H(n, q)
    assert abs(H - H.T).max() < 1e-14
    th = t / (1 + t)
    N = 1 << n
    A = np.arange(N)
    pop = np.array([bin(a).count('1') for a in A])
    pi = th ** pop * (1 - th) ** (n - pop)
    even = pop % 2 == 0
    pie = np.where(even, pi, 0); pie /= pie.sum()
    w, V = sla.eigsh(H, k=k, which='SA', tol=1e-12)
    out = []
    for lam, v in sorted(zip(w, V.T), key=lambda z: z[0]):
        f = to_labels(np.concatenate([[0.0], v]), n, x)
        oddfrac = np.sum(pi[~even] * f[~even] ** 2) / np.sum(pi * f ** 2)
        if oddfrac > 1e-6:
            continue
        nrm = np.sum(pie * f * f)
        if nrm < 1e-20:
            continue
        f = f / np.sqrt(nrm)
        out.append((lam, f[0] ** 2, np.sum(pie * np.abs(f))))
    return out


if __name__ == '__main__':
    q = float(sys.argv[1]); ns = [int(a) for a in sys.argv[2:]]
    for n in ns:
        for lam, w, e1 in run(n, q)[:8]:
            print(f'n={n} q={q} gap={lam:.4f} w={w:.4f} E|f|={e1:.3f}')
