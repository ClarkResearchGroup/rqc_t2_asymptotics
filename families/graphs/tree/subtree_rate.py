"""Decay rate of the mixed-sector chain confined to one bottom subtree (q = 2).

Used for the lower bound on the strong relative depth of the binary tree at fixed
eps (theory.tex, sec:relstrong).  The chain acts on the set of sites carrying a
non-identity Pauli.  A gate on an edge touching that set redraws the edge as
(1,0), (0,1), (1,1) with probabilities 1/5, 1/5, 3/5.  Take a complete subtree
of m = 2^(L+1) - 1 sites at the bottom of the tree.  Its root has one edge to the
rest of the tree, and a gate there keeps the set inside with probability 1/5
when the root is occupied.  Discarding histories that leave gives a
sub-stochastic matrix 1 - R/(n-1), and

    rho_m = smallest eigenvalue of R,   lim T/n^2 >= ln 4 / rho_m.

States are lumped by the subtree's automorphisms: an orbit is a root bit and an
unordered pair of child orbits (6, 42, 1806, 3263442 orbits for m = 3, 7, 15, 31).

    python -m families.graphs.tree.subtree_rate        # m = 3, 7, 15 (under 1 s)
    python -m families.graphs.tree.subtree_rate 4      # adds m = 31 (about 40 s)
"""
import sys

import numpy as np
import scipy.sparse as sp
from scipy.sparse.linalg import LinearOperator, eigsh

EXIT_LOSS = 4 / 5


def generator(level):
    """Symmetrised sum over internal edges of (G_e - 1), root-occupied mask, orbit weights.

    Orbits are ordered so that index i and i + half differ only in the root bit.
    """
    if level == 0:
        return sp.csr_matrix((2, 2)), np.array([False, True]), np.array([1.0, 3.0])
    child, _, w = generator(level - 1)
    size, half = len(w), len(w) // 2
    i, j = np.triu_indices(size)
    pairs = len(i)
    index = np.empty((size, size), int)
    index[i, j] = index[j, i] = np.arange(pairs)
    multiplicity = np.where(i == j, 1, 2)
    weight = np.concatenate([w[i] * w[j] * multiplicity, 3 * w[i] * w[j] * multiplicity])
    rates = (sp.diags(1 / np.sqrt(w)) @ child @ sp.diags(np.sqrt(w))).tocsr()

    rows, cols, vals = [], [], []

    def add(r, c, v):
        rows.append(r)
        cols.append(c)
        vals.append(v)

    for moved, fixed in ((i, j), (j, i)):
        inside = rates[moved].tocoo()                      # gates inside one child
        target = index[inside.col, fixed[inside.row]]
        without = moved % half
        for root in (0, 1):
            add(inside.row + root * pairs, target + root * pairs, inside.data)
            active = np.where((root == 1) | (moved >= half))[0]   # gate on the root-child edge
            for new_root, new_child, p in ((1, 0, 0.2), (0, 1, 0.2), (1, 1, 0.6)):
                to = index[(without + new_child * half)[active], fixed[active]]
                add(active + root * pairs, to + new_root * pairs, np.full(len(active), p))
            add(active + root * pairs, active + root * pairs, np.full(len(active), -1.0))

    shape = (2 * pairs, 2 * pairs)
    p = sp.coo_matrix((np.concatenate(vals), (np.concatenate(rows), np.concatenate(cols))),
                      shape=shape).tocsr()
    s = np.sqrt(weight)
    sym = (sp.diags(s) @ p @ sp.diags(1 / s)).tocsr()
    return sym, np.arange(2 * pairs) >= pairs, weight


def confined_rate(level):
    """rho_m for the subtree of m = 2^(level+1) - 1 sites."""
    sym, occupied, weight = generator(level)
    r = sp.diags(np.where(occupied, EXIT_LOSS, 0.0)) - sym
    empty = int(np.where(weight == 1)[0][0])

    def matvec(x):
        x = np.ravel(x)
        y = r @ x
        y[empty] = 50 * x[empty]        # push the empty set out of the way
        return y

    op = LinearOperator(r.shape, matvec=matvec, dtype=float)
    return float(eigsh(op, k=1, which='SA', tol=1e-9)[0][0])


if __name__ == '__main__':
    top = int(sys.argv[1]) if len(sys.argv) > 1 else 3
    print('  m      rho_m      ln4/rho_m')
    for lev in range(1, top + 1):
        rho = confined_rate(lev)
        print(f'{2 ** (lev + 1) - 1:3d}   {rho:.6f}   {np.log(4) / rho:.4f}')
