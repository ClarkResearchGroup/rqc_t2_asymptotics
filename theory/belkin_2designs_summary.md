# Belkin, Allen and Clark, arXiv:2510.23726: what this repository uses

A. Belkin, J. Allen and B. K. Clark, *"Apparent Universal Behavior in 2nd
Moments of Random Quantum Circuits"*, [arXiv:2510.23726](https://arxiv.org/abs/2510.23726).

This page is a finding aid, not a summary of the paper. It lists the results the
repository relies on, where they are in the paper, and what the paper does not
cover.

The central result collapses the supremum over all experiments to a maximum over
the `2^n` product labels `a` in `{0,1}^n` (Theorem 1). This is what makes the
computations here possible; it is the general form of the *dominant-label
approximation*. It rests on two hypotheses, local invariance and a
positive-semidefinite (PSD) vectorization of the moment operator, and the paper
proves the second architecture by architecture in an appendix.

The paper treats relative (multiplicative) error. Additive, measurable and
strong error are outside its scope.

| Result | Where in the paper | Used here for |
|---|---|---|
| Theorem 1: the relative error is attained on a product label | "Constraining the Optimal Experiment" | the dominant-label reduction |
| PSD vectorization, per architecture | appendix on when `vec(Phi - Phi_Haar)` is PSD | assumption A1'' |
| Diagonal dominance: PSD collapses the maximum over label pairs to `a = b` | appendix "Diagonal dominance" | relative error as a diagonal; the parity split |
| Error as a sum over eigenspaces | "Error vs. Circuit Size"; appendix "Scaling the depth" | the dominant-eigenvector approximation |
| Why bounds from the gap alone are loose | "Error vs. Circuit Size" | the reason amplitudes are computed here |
| Anticoncentration is the label `a = 0` | "Anticoncentration vs. 2-designs" | its relation to the other measures |
| Permutation-basis form for numerics | "Explicit Form for Numerics" | the basis the code works in |
| Lower bounds via anticoncentration | appendix "Known lower bounds via anticoncentration" | a floor for depth claims (see below) |

## Theorem 1

For a locally invariant ensemble with PSD vectorization, the relative error is

```
M(Phi_eps, Phi_Haar) = max_{a in {0,1}^n}  Tr[rho_a Phi_eps(rho_a)] / Tr[rho_a Phi_Haar(rho_a)]  -  1
```

where `rho_a` is the product over sites of `|psi(a_i)><psi(a_i)|`, with
`|psi(0)> = |00>` and `|psi(1)> = (|01> - |10>)/sqrt2` on the two copies of a
site. The proof is in the appendix "Multiplicative errors at t = 2".

PSD vectorization does not hold for arbitrary circuits. Any locally invariant
ensemble `E` can be made to satisfy it by sampling `U V†` with `U`, `V` drawn
independently from `E`. The hypothesis is sufficient and not known to be
necessary; `convergence_notions.tex`, Section 3, records where the collapse
survives without it and where it fails.

## PSD vectorization by architecture

PSD implies Hermitian, so this is also where Hermiticity of the moment operator
is established.

| Architecture | Argument | Holds |
|---|---|---|
| Graphs (any) | a single gate's moment operator is an orthogonal projector, and a layer is a convex combination of these | always |
| Brickwork | each layer is an orthogonal projector; an odd number of layers can be written as `X†X` | at an odd number of layers |
| PCG (the perfect-matching family here) | a layer is a convex combination of tensor products of projectors; depth is a power of it | always |
| PBFE | built from independent 3-layer blocks, each PSD | yes |
| PB (permuted brickwork) | layers are not independent; condition on the middle layer of an odd-depth circuit | yes, by a separate argument |

Depth here counts layers, not brickwork cycles (see
`convergence_reductions.tex`, `lem:period`). So an argument that uses PSD for
brickwork applies at odd layer number only. Permuted brickwork has PSD
vectorization but not i.i.d. layers (assumption A2).

## Diagonal dominance and the eigenspace sum

The largest element of a PSD matrix is on its diagonal. The error is a ratio, so
the paper first splits into labels of even and odd Hamming weight, applies this
within each, and takes the larger.

With `lambda_i` the eigenvalues of `vec(Phi_eps)` and `P_i` the eigenspace
projectors, at circuit size `s`,

```
M  =  max_a  sum_{i>0}  ( ||P_i vec(rho_a)||^2 / ||P_0 vec(rho_a)||^2 )  lambda_i^s
```

At large depth only `lambda_1` survives, and the amplitude is the norm of the
optimal label's projection onto the dominant eigenspace. Using the gap alone
amounts to assuming that the optimal experiment lies entirely in that
eigenspace, which removes the large, fast initial drop from the error curve.

## Anticoncentration

Anticoncentration (the collision probability) is the label `a = 0`. The paper
reports loose trends from numerics, to be read as observations rather than
results:

- At early depth, highly entangled experiments dominate. At depth 0 the optimal
  label is `a = 1`, with relative error about `3^n` times the collisional error
  at `q = 2`.
- At late depth, labels of even Hamming weight decay at a common rate and labels
  of odd weight decay faster, because for odd weight `vec(rho_a)` is orthogonal
  to the dominant eigenspace.
- The collision probability dominates for `n >= 7` and at least 2 gates per site.
  For small systems and shallow circuits there is no general pattern.

So the dominant label changes with depth, and any dominant-label claim has to
state its depth regime.

## Numerical form

Local invariance projects each site onto the `U(q)` commutant, spanned at `t = 2`
by identity and swap, which is why labels are bit strings. With `H` the moment
operator in the permutation basis and `v(a)` the tensor product over sites of
`[1, (-1)^{a_i}]`, the error is an explicit prefactor times
`max_a v(a)^T H v(a)`. `H` is not symmetric in this basis although it comes from
a Hermitian operator, because the permutation basis is not orthogonal.

## Lower bound from anticoncentration

Theorem 4 of Dalzell, Hunter-Jones and Brandão
([arXiv:2011.12277](https://arxiv.org/abs/2011.12277)) gives, for any
architecture of Haar-random two-site gates with `s` gates forming an
`eps`-approximate 2-design,

```
2s/n  >=  [ ln n - ln( (q+1) ln(2(1+eps)) / ln q ) ] / ln(q^2+1)
```

which at `q = 2` and `eps -> 0` is `log_5 n - 0.68`. The corresponding brickwork
bound (their Theorem 5) is non-trivial only for `n` of order `10^6` and above.

## Conjectures in the paper

The paper conjectures that the complete graph needs the fewest gates
(`Theta(n log n)`) and the path the most connections (`Theta(log n)`). Neither is
used here.

## Not covered by the paper

- Additive, measurable and strong error. For `k = 2`, additive and measurable
  error coincide and both are computed from the same label kernel
  (`convergence_notions.tex`, Sections 2 and 3).
- The mixed `(1,1)` sector. Every statement in the paper concerns the same-sign
  `(2,0)` sector.
- `t > 2`. The reduction to a 2-dimensional local commutant is specific to
  `t = 2`.
- Asymptotic formulas for individual circuit families.
