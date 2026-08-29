# Mele et al. — finding aid

*"Strong unitary designs in optimal depth and space"*, Teodor Parella-Dilmé et
al. (the source file is `mele_strong.tex`, ~2715 lines).

> **Third-party work. Cite, do not copy.** The full text is **not** in
> `theory/sources/` and deliberately so — see `theory/sources/README.md`. It
> lives only in the read-only sibling repo at
> `../graph_t2_simplified/theory/mele_strong.tex`. This summary is the only
> representation of it inside our repo.
>
> Line numbers below are into that upstream file and are given because the
> upstream notes cite them; they will drift and are a convenience, not a
> contract. Prefer the named results.

**Why we have a summary of a paper we do not copy:** the upstream PCG work
builds directly on two of its results, and from inside our repo that dependency
would otherwise be invisible. Anyone tracing where the mixed-sector machinery
comes from needs this page.

---

## The 60-second version

The paper constructs **strong** approximate unitary $k$-designs in optimal
$\Theta(\log n)$ all-to-all depth using only the $n$ system qubits. Its new
ingredient is a logarithmic-depth **Pauli-mixing bound for the perfect-matching
ensemble** — the same ensemble as our `families/perfect_matching/`.

For us the paper matters for three things, in descending order:

1. **The mixed-query reduction** — an *equality* turning a quantum
   distinguishability problem into classical Markov-chain mixing. This is the
   origin of the mixed `(1,1)` sector and its support chain.
2. **Why measurable error is the notion of interest at all** — relative error
   provably cannot be achieved in logarithmic depth. This is the reason the
   current phase targets measurable error rather than the relative error the
   Belkin paper works in.
3. **The depth lower bound** $\Omega(\log n + \log k)$, against which any
   construction is measured.

We do **not** rely on its main theorems. Those are construction results; we are
doing asymptotics of convergence rates, not building designs.

---

## What we rely on, and where it is

| # | Result | Where (upstream line) | We use it for |
|---|---|---|---|
| 1 | **Mixed-query reduction** — `Err_2(E) = max_P TVD(...)`, an equality | Prop., **line 535**, `pro:mixed_query_reduction`; adapted from Prop. 2 of Schuster et al. | The mixed sector; the support chain |
| 2 | **Pauli transition distribution** and its Haar target | Def., **line ~512**, `def:pauli-dist` | Defines the object the mixed sector computes |
| 3 | **Markov chain reduction of the perfect-matching ensemble** | Lemma, **line 1135**, `lem:pauli-chain-reduction` | Why depth-`T` is `K^T` for our family |
| 4 | **Relative error rules out log depth** (Prop. 3 of Schuster et al., discussed) | **line ~570** | Why the phase targets measurable error |
| 5 | **Depth lower bound** `Omega(log n + log k)` | Prop., **line 556**, `pro:lower_bound` | Sanity floor for any depth claim |
| 6 | **Composition of the two query sectors** (Lemma 19 of Folkertsma et al.) | Lemma, **line 486**, `lem:composition` | How same-sign and mixed combine |
| 7 | **Same-sign bounded by `2 eps_2`** (Lemma 6 of Schuster et al.) | **line ~485** | The same-sign half of the squeeze argument |

---

## 1. The mixed-query reduction — the one that matters (line 535)

For `P, Q` non-identity Pauli strings, the **Pauli transition distribution** is

```
p_E(Q | P) = (1/D^2) E_{U~E} |Tr(Q U P U†)|^2 ,     D = 2^n
```

a probability distribution over non-identity Pauli strings for each `P`.
Conjugation by a random circuit turns operator spreading into a classical
distribution. Under Haar, `p_Haar(Q|P) = 1/(4^n - 1) =: pi(Q)`, uniform and
independent of `P`.

> **Proposition (mixed-query reduction).** For an ensemble invariant under
> conjugation, **transposition**, and random single-qubit Pauli rotations at the
> input and output layers, the measurable error in half trace distance is
> ```
> Err_2(E) = max_{P != I}  TVD( p_E(·|P), p_Haar(·|P) )
> ```
> in any experiment querying one of `U, U^T` and one of `U*, U†`.

**An equality, not a bound.** This is what reduces the mixed-sign sector to
Markov-chain mixing, and it is the ancestor of everything the upstream
`strong_designs_code` computes in the mixed sector.

**Its hypotheses are our assumptions.** Transposition invariance here *is*
assumption A1 in `convergence_reductions.tex` — this proposition is where that
assumption earns its keep. The Pauli-rotation condition is a boundary
requirement on the first and last layers, and is easy to overlook.

**Relation to our framework.** Our Prop. 3 (measurable = additive at `k=2`,
`convergence_notions.tex`) is *stronger and more general*: it holds for any
locally invariant ensemble at any depth, in both sectors, and needs neither this
proposition nor its Pauli-rotation hypothesis. The upstream notes record that
this proposition is the mixed-sector instance of the more general result, which
explains an agreement that would otherwise look coincidental. **Cite ours for the
general claim; cite this for the historical route and as an independent check.**

## 2. The perfect-matching Markov chain (line 1135)

> **Lemma.** For `E_PM^(T)` the ensemble of `T` independent perfect-matching
> layers, `p_{E_PM^(T)}(Q|P) = K_n^T(P,Q)`.

The depth-`T` Pauli transition law is the `T`-th power of the one-layer kernel.
The proof is the direct expansion, using **independence of the layers** — i.e.
our assumption A2. This is the paper's version of "depth is a power", and it is
exactly why the family that fails A2 (permuted brickwork) gets no such lemma.

The per-edge rule this induces is the familiar `(3/5, 1/5, 1/5)` at `q = 2`,
which the upstream code derives independently from a Weingarten moment tensor
and checks against this paper — genuine cross-validation, not a restatement.

## 3. Why measurable error, and not relative (line ~570)

Worth understanding, because it explains the whole shape of the current phase:

- **Relative error is too strong.** Circuits built from independent local
  Haar-random gates need depth `Omega(n)` to form a strong 2-design in relative
  error, *irrespective of geometry, including all-to-all* (Prop. 3 of Schuster
  et al.). Logarithmic depth is impossible in that notion for this class.
- **Measurable error is the strongest notion not excluded** by the known lower
  bound.
- **The lower bound** (Prop., line 556): any all-to-all ensemble forming a
  strong `eps`-approximate `k`-design with `eps < 1/4` needs depth
  `Omega(log n + log k)`, even with arbitrary ancillas.

So `Theta(log n)` in measurable error is optimal, and the notion is chosen to sit
exactly at the edge of what is achievable. **This is a real relation between two
of our notions** — an achievability separation rather than a conversion — and it
belongs in the reader's head alongside the conversion formulas.

## 4. The composition structure (line 486)

The paper splits the supremum over orientation words into same-sign and
mixed-sign classes and handles them separately:

- **Same-sign words** reduce to the ordinary two-copy moment channel; Lemma 6 of
  Schuster et al. bounds the full trace-norm measurable error by `2 eps_2` with
  `eps_2` the weak relative error. An inequality, but adaptive-proof.
- **Mixed-sign words** are the hard part, handled by §1 above.
- **Composition** (Lemma 19 of Folkertsma et al.): if `mu_1` is secure with
  measurable error `eps_1` against mixed-sign adversaries and `mu_2` is a weak
  `eps_2`-approximate relative-error 2-design, then `mu_1 * mu_2` is a strong
  2-design with measurable error `max(eps_1, 2 eps_2)`.

The same-sign bound is the ingredient in the upstream *squeeze* argument, which
concludes strong measurable = strong additive for PCG past a few layers without
needing the adaptive collapse. Our Prop. 3 supersedes the squeeze, but the
squeeze routes around Prop. 3 entirely and is worth keeping as an independent
cross-check.

---

## What it does **not** cover

- **Asymptotic convergence *rates* and their functional forms.** The paper proves
  `O(log n)` depth with universal constants; it does not produce the constants
  or the shape of the error curve. That is our project's entire subject.
- **The same-sign `(2,0)` sector in its own right.** It is bounded and set aside
  via the composition lemma, not analysed.
- **Anticoncentration, spectral gap, additive error.** Not treated as notions.
- **Any of our other families.** The Pauli-mixing result is specific to the
  perfect-matching ensemble.

## Provenance and handling

**Third-party.** Do not copy the source into our repo; do not reproduce
substantial passages. Cite by result name. If a formal citation is ever needed,
get the published reference from the user rather than constructing one from the
draft.

The upstream repo references it in only two places (its README's file table, and
a workplan preamble naming it as one of two source papers), so the dependency is
under-documented there too. **No summary of it existed anywhere before this
one** (checked 2026-08-29).

*Finding aid maintained by the Archivist.*
