# Dual quasi-stationary-distribution picture of the mixed-sector slow mode

Script: `dual_qsd.py`, reusing `shape_lumped.build_tree` and
`eigfn_anatomy.build_M_sector` (mixed sector). w1 = 1/(q^2+1) = 1/5, q=2.

## Claim 1: exact

Every edge, every S, n=4,5,6, full 2^n label space: **max residual = 0**
(bitwise exact) for `K_e x_S` = the stated mixture on a boundary edge, `x_S`
otherwise.

The layer-level consequence needs a transpose the task's phrasing skipped:
a coefficient vector c (f=sum c_S x_S) transforms by **P^T**, not P:
`M @ T^T == T^T @ P^T` (residual 1.1e-16) vs `T^T @ P` (residual 1.6, wrong).
Standard function/measure duality: matches Claim 2's "c is a LEFT
eigenvector of P."

## Claim 2: exact match

lambda_1 from P's transient block matches eigfn_anatomy's stored values to
6 digits at n=7,11,15; f(b)=Q(S⊆I(b))−phi_0 ∝ direct f_1 to **1e-8–1e-11
relative deviation** (ARPACK tolerance). Q is positive (min component 0 to
machine precision), all n.

**Path caveat (found, not assumed):** the path's mirror symmetry makes P's
top eigenvalue *doubly degenerate* (a "prefix"/"suffix" sub-chain, each
closed under P); raw ARPACK output is an arbitrary signed mix, not a QSD.
Fixed by symmetrizing the top-2 eigenvectors via bit-reversal (M's lambda_1
is degenerate the same way; f_1 symmetrized identically).

## (a) Core numbers, tree

| n | phi_0 | ln(1/phi_0) | N=sqrt(E_pi[f^2]) | E_pi\|f_1\| |
|---|---|---|---|---|
| 7  | 7.75194e-3 | 4.860 | 2.3506e-2 | 0.3552 |
| 11 | 4.88043e-4 | 7.625 | 2.2061e-3 | 0.2338 |
| 15 | 3.05167e-5 | 10.397 | 2.8050e-4 | 0.1029 |

**phi_0 = 1/(2^n+1) exactly** (checked to 1e-17 on tree/star/path alike —
topology-independent; follows from E_pi[f_1]=0 plus pi_mixed depending on
labels only through Hamming weight).

## (b) Amplitude, complete trees

A(v) = (Q(v∉S) − phi_0)/N · E_pi|f_1|:

| n | depth | Q(v∉S) | A(v) | ln A |
|---|---|---|---|---|
| 7  | 0/1/2   | 0.166/0.242/0.383 | 2.39/3.54/5.67 | 0.87/1.26/1.74 |
| 15 | 0/1/2/3 | 0.042/0.068/0.141/0.227 | 15.4/24.9/51.7/83.3 | 2.74/3.21/3.95/4.42 |

Matches eigfn_anatomy.md's ln A (0.87/1.27/1.74, 2.74/3.21/3.95/4.42).
**1/N carries the n-growth**: ln(1/N) rises 3.75→8.18 (Δ4.43) from n=7→15,
while Q(v∉S) *shrinks* and E_pi|f_1| shrinks mildly (Δln −1.24); phi_0
barely enters (≪Q(v∉S) always) despite its own steep growth.

## (c) QSD by |S| / walls (n=15, tree)

Q(#walls=k), k=1..6: 0.664, 0.266, 0.057, 0.012, 1.1e-3, 1.4e-4 — low wall
count dominates but not purely walls=1 (contrast path, below). Walls=1
subtree/complement pairs by root depth: depth1 0.0109/0.0218; depth2
9.0e-5/0.0463; depth3 6.3e-6/0.0517 — complements dominate over subtrees,
shifting toward deeper roots.

## (d) Absorption flux (n=15, tree)

Into empty (|S|=1): deepest leaves dominate (flux 9.0e-8 each vs root's
2.1e-9). Into V (|S|=n−1): also deepest leaves dominate (2.95e-3 each vs
root's 6.8e-5) — a missing deep leaf is the likeliest near-saturation state.

## (e) Path (n=7, 15)

phi_0 identical to the tree (universal). Q by walls: **walls=1 carries
1.0000** of the mass (lives entirely on prefix/suffix intervals — sharp
contrast to the tree's spread). Q(v∉S): end sites exactly **0.5** (both n);
middle site 0.147 (n=7), 0.0187 (n=15) — falls fast with n (middle sites
have 2 boundary edges vs an end's 1, so decay faster).

## Summary

The QSD is real and positive, but on the path it must be built by hand from
a degenerate eigenspace ARPACK won't hand you straight. It concentrates on
low-wall-count subsets — sharply on the tree's deep subtree/complement
pairs, almost entirely on the path's two boundary intervals. The single
number setting the amplitude's n-growth is N=sqrt(E_pi[f^2]): it shrinks
fast (Q's mass piling near-empty/near-full keeps E_pi[f^2] small) while
everything else in the amplitude formula is flat or shrinking.
