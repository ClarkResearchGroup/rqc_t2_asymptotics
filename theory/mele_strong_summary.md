# Parella-Dilme et al., arXiv:2608.13491: what this repository uses

Parella-Dilme, Barbera-Rodriguez, Oliviero and Mele, *"Strong unitary designs
in optimal depth and space"*,
[arXiv:2608.13491](https://arxiv.org/abs/2608.13491).

This page is a finding aid. The paper constructs strong approximate unitary
`k`-designs in `Theta(log n)` all-to-all depth on the `n` system qubits. Its new
ingredient is a logarithmic-depth Pauli-mixing bound for the perfect-matching
ensemble, the ensemble of `families/perfect_matching/`. This repository does not
rely on the construction theorems: it computes convergence rates, it does not
build designs.

It matters here for three things: the mixed-query reduction, the reason to study
measurable error, and the depth lower bound.

| Result (name in the paper) | Used here for |
|---|---|
| Mixed-query reduction (proposition; adapted from Prop. 2 of Schuster et al.) | the mixed sector and the Pauli-support chain |
| Pauli transition distribution and its Haar target (definition) | the object the mixed sector computes |
| Markov-chain reduction of the perfect-matching ensemble (lemma) | depth `T` is the `T`-th power of one layer |
| Relative error excludes logarithmic depth (discussion of Prop. 3 of Schuster et al.) | why measurable error is studied |
| Depth lower bound `Omega(log n + log k)` (proposition) | a floor for depth claims |
| Composition of the two query sectors (Lemma 19 of Folkertsma et al.) | combining same-sign and mixed bounds |
| Same-sign error bounded by `2 eps_2` (Lemma 6 of Schuster et al.) | the same-sign half of that combination |

Here "Schuster et al." is Schuster, Ma, Lombardi, Brandão and Huang,
[arXiv:2509.26310](https://arxiv.org/abs/2509.26310).

## Mixed-query reduction

For non-identity Pauli strings `P`, `Q`, the Pauli transition distribution is

```
p_E(Q | P) = (1/D^2) E_{U~E} |Tr(Q U P U†)|^2 ,     D = 2^n
```

Under Haar it is uniform over non-identity strings, `1/(4^n - 1)`, independent of
`P`.

> For an ensemble invariant under conjugation, transposition, and random
> single-qubit Pauli rotations at the input and output layers, the measurable
> error in half trace distance, for any experiment querying one of `U`, `U^T` and
> one of `U*`, `U†`, is `max_{P != I} TVD( p_E(·|P), p_Haar(·|P) )`.

It is an equality, and it reduces the mixed sector to Markov-chain mixing.
Transposition invariance is assumption A1 of `convergence_reductions.tex`. The
Pauli-rotation condition is a requirement on the first and last layers.

`convergence_notions.tex` states that measurable and additive error coincide at
`k = 2` for any locally invariant ensemble, in both sectors (`prop:meas`). That
statement does not need the Pauli-rotation hypothesis, and the proposition above
is its mixed-sector instance.

## Perfect-matching Markov chain

For `T` independent perfect-matching layers, `p(Q|P) = K_n^T(P,Q)`, where `K_n`
is the one-layer kernel. The proof uses independence of the layers (assumption
A2). Per gate, at `q = 2`, the rule is `(3/5, 1/5, 1/5)`.

## Why measurable error

- Circuits of independent Haar-random local gates need depth `Omega(n)` to form
  a strong 2-design in relative error, for every geometry including all-to-all.
  Logarithmic depth is impossible in that measure.
- Any all-to-all ensemble forming a strong `eps`-approximate `k`-design with
  `eps < 1/4` needs depth `Omega(log n + log k)`, even with arbitrary ancillas.

So `Theta(log n)` depth in measurable error is optimal.

## Composing the two sectors

- Same-sign queries reduce to the ordinary two-copy moment channel, and the
  measurable error (full trace norm) is at most `2 eps_2`, with `eps_2` the weak
  relative error.
  The bound holds for adaptive experiments.
- Mixed-sign queries are handled by the reduction above.
- If `mu_1` has measurable error `eps_1` against mixed-sign adversaries and
  `mu_2` is a weak `eps_2`-approximate relative-error 2-design, then
  `mu_1 * mu_2` is a strong 2-design with measurable error
  `max(eps_1, 2 eps_2)`.

## Not covered by the paper

- Rates of convergence with explicit constants and the shape of the error curve.
- A separate analysis of the same-sign `(2,0)` sector, which is bounded through
  the composition lemma.
- Anticoncentration, spectral gap and additive error as separate measures.
- Other circuit families.
