#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
An INDEPENDENT construction of the k=2 label kernel, for gating `shared/`.

`CONVENTIONS.md` section 6 tier 1 asks for an exact oracle at small `n`, from
the definitions, by a route that shares nothing with production.  This is that
route, and its entire value is that it shares nothing:

  * it builds the explicit 2-copy operator space (dimension `q^{2n}`), not a
    label-space closed form;
  * it applies a gate's Haar twirl as the exact Hilbert-Schmidt projection onto
    the commutant of `{U^ox2}` (same-sign) resp. `{U ox Ubar}` (mixed), solved
    from the Gram matrix of that commutant -- no Weingarten coefficients, no
    `gate_weights`, no per-edge kernel;
  * it reads `K(b,a) = Tr[Pi_a Phi(Pi_b)] / Tr Pi_b` from the definition;
  * it gets the Haar reference from the exact GLOBAL twirl on all `n` sites,
    not from a stationary-measure formula.

**IT MUST NEVER IMPORT FROM `shared/`.**  Any refactor that lets it share a
helper, a constant, or a closed form with production destroys the only property
it has.  That includes "obvious" wins: see `auditor_suggestions.md` on why the
PM-mixture prefix-sharing optimisation was recommended against for the other
oracle.  If this file ever needs to be faster, make `n` smaller.

REACH.  Memory is `q^{2n}` per operator and it stores one per label, so `n = 5`
is comfortable, `n = 6` is not.  That is the point: it is meant to be obviously
correct, not fast.

Gated against `shared/kernels.py` at `n = 4, 5`, both sectors, agreeing to
1.1e-15.  Adam Auditor, 2026-08-29/30.
"""
import numpy as np
import itertools

def site_ops(q, sector):
    """Per-site projectors Pi_0, Pi_1 as (q,q,q,q) arrays [a,b,a',b']
    a = copy0 row, b = copy1 row, primes = column."""
    I = np.einsum('ac,bd->abcd', np.eye(q), np.eye(q))
    if sector == 'same':
        S = np.einsum('ad,bc->abcd', np.eye(q), np.eye(q))   # swap the two copies
        return [(I+S)/2, (I-S)/2]
    elif sector == 'mixed':
        # |Om> = (1/sqrt q) sum_k |k>|k>;  P = |Om><Om|
        P = np.zeros((q,q,q,q))
        for a in range(q):
            for c in range(q):
                P[a,a,c,c] = 1.0/q
        return [I-P, P]
    raise ValueError(sector)

def commutant_basis(q, m, sector):
    """Basis {C1=I, C2} of the commutant on m sites (2-copy), as dsub x dsub
    matrices with dsub = q^(2m); d = q^m."""
    d = q**m
    dsub = d*d
    I = np.eye(dsub)
    if sector == 'same':
        # S: |x>_c0 |y>_c1 -> |y>_c0 |x>_c1  (x,y multi-indices of dim d)
        C2 = np.zeros((dsub, dsub))
        for x in range(d):
            for y in range(d):
                C2[x*d+y, y*d+x] = 1.0
    else:
        # P = |Om><Om|, |Om> = (1/sqrt d) sum_x |x>|x>
        v = np.zeros(dsub)
        for x in range(d):
            v[x*d+x] = 1.0/np.sqrt(d)
        C2 = np.outer(v, v)
    return I, C2, d

def build_pi(a, q, n, sector):
    """Pi_a as ndarray with axes (c0s0..c0s_{n-1}, c1s0.., c0s0'.., c1s0'..)."""
    ops = site_ops(q, sector)
    letters = 'abcdefghijklmnopqrstuvwxyz'
    subs = []
    for k in range(n):
        subs.append(letters[4*k:4*k+4])
    out = ''.join(s[0] for s in subs) + ''.join(s[1] for s in subs) + \
          ''.join(s[2] for s in subs) + ''.join(s[3] for s in subs)
    expr = ','.join(subs) + '->' + out
    return np.einsum(expr, *[ops[a[k]] for k in range(n)])

class Twirl:
    """Exact Haar twirl on a set of sites, acting on the 2-copy operator."""
    def __init__(self, sites, q, n, sector):
        self.sites = list(sites); self.q=q; self.n=n
        m = len(sites)
        I, C2, d = commutant_basis(q, m, sector)
        self.C2 = C2
        # Gram matrix G_ij = Tr[C_i C_j] (all C_i self-adjoint)
        G = np.array([[np.trace(I@I), np.trace(I@C2)],
                      [np.trace(C2@I), np.trace(C2@C2)]])
        self.Ginv = np.linalg.inv(G)
        self.dsub = d*d
        self.drest = q**(2*(n-m))
        # axis order: rows [c0 s0..s_{n-1}, c1 s0..], cols likewise
        rs = [sites[i] for i in range(m)] + [n+s for s in sites]
        cs = [2*n+x for x in rs]
        allax = list(range(4*n))
        self.rest_r = [x for x in range(2*n) if x not in rs]
        self.rest_c = [x for x in range(2*n,4*n) if x not in cs]
        self.perm = rs + cs + self.rest_r + self.rest_c
        self.inv = np.argsort(self.perm)
    def __call__(self, X):
        q, n = self.q, self.n
        Y = np.transpose(X, self.perm).reshape(self.dsub, self.dsub,
                                               self.drest, self.drest)
        x1 = np.einsum('aajk->jk', Y)
        x2 = np.einsum('ab,bajk->jk', self.C2, Y)
        A = self.Ginv[0,0]*x1 + self.Ginv[0,1]*x2
        B = self.Ginv[1,0]*x1 + self.Ginv[1,1]*x2
        Z = (np.einsum('ab,jk->abjk', np.eye(self.dsub), A)
             + np.einsum('ab,jk->abjk', self.C2, B))
        Z = Z.reshape([q]*(4*n))
        return np.transpose(Z, self.inv)

def kernel(n, q, sector, layer_edgesets):
    """One-layer label kernel K(b,a); layer_edgesets is a list of edge sets,
    the layer being the uniform mixture over them."""
    labels = list(itertools.product([0,1], repeat=n))
    tw = {}
    for es in layer_edgesets:
        for e in es:
            if e not in tw: tw[e] = Twirl(e, q, n, sector)
    K = np.zeros((2**n, 2**n))
    tr = np.zeros(2**n)
    Pis = [build_pi(a,q,n,sector) for a in labels]
    for bi,b in enumerate(labels):
        X = Pis[bi]
        tr[bi] = np.einsum('...->', np.einsum(_tr_expr(n), X))
        out = np.zeros_like(X)
        for es in layer_edgesets:
            Y = X.copy()
            for e in es:
                Y = tw[e](Y)
            out += Y/len(layer_edgesets)
        for ai,a in enumerate(labels):
            K[bi,ai] = _hs(Pis[ai], out)/tr[bi]
    return K, tr, labels

def _tr_expr(n):
    letters='abcdefghijklmnopqrstuvwxyz'
    s=''.join(letters[i] for i in range(2*n))
    return s+s+'->'

def _hs(A,B):
    """Tr[A B] for operators in tensor form (A self-adjoint real here)."""
    n4=A.ndim//2
    Af=A.reshape(int(np.prod(A.shape[:n4])),-1)
    Bf=B.reshape(Af.shape)
    return float(np.sum(Af*Bf.T))

def haar_kernel(n,q,sector):
    """K_Haar(b,a) via the exact global twirl on all n sites."""
    labels=list(itertools.product([0,1],repeat=n))
    T=Twirl(list(range(n)),q,n,sector)
    Pis=[build_pi(a,q,n,sector) for a in labels]
    K=np.zeros((2**n,2**n))
    for bi in range(len(labels)):
        trb=np.einsum(_tr_expr(n), Pis[bi]).item() if False else float(np.einsum(_tr_expr(n),Pis[bi]))
        out=T(Pis[bi])
        for ai in range(len(labels)):
            K[bi,ai]=_hs(Pis[ai],out)/trb
    return K,labels
