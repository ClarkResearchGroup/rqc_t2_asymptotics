# `belkin_2designs.tex` — finding aid

*"Apparent Universal Behavior in 2nd Moments of Random Quantum Circuits"*,
Belkin, Allen & Clark. Full text: `theory/sources/belkin_2designs.tex` (1141
lines). **The user's own work.**

This is a **finding aid, not a summary of the paper**. Most of the paper is
about questions this project does not ask — graph searches, connection counts,
brickwork prior work, conjectures about which graph is fastest. What follows is
only what *we* rely on, where to find it, and what it does not cover. If a row
below answers your question, you do not need to open the paper.

Line numbers are into `theory/sources/belkin_2designs.tex` and are the fastest
way in; section and equation labels are given too, since line numbers drift.

---

## The 60-second version

The paper's central move is to **collapse a supremum over all possible
experiments down to a maximum over `2^n` product labels** `a ∈ {0,1}^n`
(Theorem 1). That collapse is what makes everything in this project computable,
and it is the general-form statement of the **dominant-label approximation**.

It rests on two hypotheses — **local invariance** and a **PSD vectorization** of
the moment operator. The second is our project-wide time-reversal-symmetry
assumption in its actual technical form, and the paper proves it **separately
for each architecture** in an appendix. That appendix is the single most
load-bearing part of the paper for us, and it is not where you would look for it.

The paper also gives the **dominant-eigenvector approximation** in general form
(`eq:mult_error_over_depth`): the error is a sum over eigenspaces, and at large
depth the amplitude is the norm of the optimal label's projection onto the
dominant eigenspace.

It covers **multiplicative (relative) error only.** Additive, measurable, strong,
and sector-based notions are all outside it — it explicitly leaves the additive
and measurable question open, and that question is answered elsewhere (see
"What it does not cover").

---

## What we rely on, and where it is

| # | Result | Where | We use it for |
|---|---|---|---|
| 1 | **Theorem 1** — multiplicative error is saturated by a product label `a ∈ {0,1}^n` | §2.2 "Constraining the Optimal Experiment", **line 139**; `thm:multerr_expdef`; statement at `eq:experimental_multerr_hermitian` (line 154) | The dominant-label reduction, general form |
| 2 | **PSD vectorization, proved per architecture** | Appendix, **line 879**, `app:psd_circuits` | Assumption A1 (TRS / Hermiticity) — the per-family audit |
| 3 | **Diagonal dominance** — PSD ⇒ the max over label *pairs* collapses to `a = b` | Appendix, **line 908** | Why the relative error is a diagonal, and the parity split |
| 4 | **Error as a sum over eigenspaces** | §3.2, **line ~219**, `eq:mult_error_over_depth`; derived in appendix `app:scaling_depth`, **line 994** | The dominant-eigenvector approximation, general form |
| 5 | **Why gap-only bounds are loose** | §3.2, **lines 225–230** | Justifies bothering with amplitudes at all |
| 6 | **Anticoncentration = the `a = 0` label** | §6, **line 516**, `sec:anticoncentration` | Notion (1); its relation to the other notions |
| 7 | **Permutation-basis numerical form** `v(a)^T H v(a)` | §2.3 "Explicit Form for Numerics", **line 161** | The Hadamard/domain-wall basis our code works in |
| 8 | **Known lower bounds** (Dalzell et al., restated in our notation) | Appendix `app:dalzell_bounds`, **line 1001** | Sanity floor for any depth claim |

---

## 1. Theorem 1 — the dominant-label reduction (line 139)

For a locally invariant ensemble with PSD vectorization, the multiplicative
error equals

```
M(Phi_eps, Phi_Haar) = max_{a in {0,1}^n}  Tr[rho_a Phi_eps(rho_a)] / Tr[rho_a Phi_Haar(rho_a)]  -  1
```

with `rho_a = ⊗_i |psi(a_i)><psi(a_i)|`, `|psi(0)> = |00>` and
`|psi(1)> = (|01> - |10>)/sqrt2` — product of per-site symmetric or singlet
states. Proof in Appendix `app:multiplicative_errors` (line 670).

**Two hypotheses, and the second is the interesting one:**
1. **Local invariance** — invariance under single-site unitaries.
2. **PSD vectorization** — `vec(Phi_eps) >= 0`.

The paper notes (line 137) that hypothesis 2 "doesn't hold for arbitrary
circuits", and that any locally invariant `E` can be forced into compliance by
sampling `U V†` with `U, V` i.i.d. from `E`.

> **Naming trap.** The equation label is `eq:experimental_multerr_hermitian`,
> but **this is not a theorem about Hermiticity.** The "hermitian" in the label
> refers to the quadratic-form shape `v(a)^T H v(a)` of the numeric version. The
> actual Hermiticity content is item 2 below. Do not cite this label as the TRS
> proof.

**Sharpened elsewhere.** `../graph_t2_simplified/ideas/eight_notions_plan.md`
§1.3 restates this theorem more usefully than the paper does: it names hypothesis
(ii) explicitly, shows it is *sufficient but not necessary* (the collapse
survives in the same-sign sector even where (ii) fails), and exhibits a
locally invariant ensemble where the collapse **fails in the mixed sector** —
off-diagonal beating diagonal by 5.7x. If you are deciding whether the collapse
is safe for a given ensemble, read that section, not this theorem.

## 2. PSD per architecture — our time-reversal-symmetry anchor (line 879)

**This is the most load-bearing appendix for us, and the least discoverable.**
`app:psd_circuits` proves `vec(Phi_eps - Phi_Haar) >= 0` architecture by
architecture. PSD implies Hermitian, so this is where "the moment operator is
Hermitian" is actually established.

| Architecture | Argument | Holds? |
|---|---|---|
| **Graphs** (any) | Single-gate moment operator is an orthogonal projector into the single-site commutant, hence PSD; tensoring with identity preserves PSD; the architecture is a convex combination of these | **Yes, unconditionally** |
| **Brickwork** | `(L_O L_E)^d` with each layer an orthogonal projector; at `d = 2k+1` it rearranges to `X†X` | **Only at odd depths** (odd *layer* count — see the correction note below) |
| **PCG / perfect matching** | Same as graphs — one layer is a convex combination of tensor products of projectors; depth is a power of it | **Yes, unconditionally** |
| **PBFE** | Duplicate each even layer into 3-layer blocks, each a convex combination of 3-layer brickworks; blocks sampled independently | **Yes** |
| **PB (permuted brickwork)** | Layers are *not* independent. Condition on the middle layer of an odd-depth periodic brickwork; the two halves become independent and inversion-related, giving `E_mid[ A† Phi_mid A ]` | **Yes — but by a separate argument** |

**Correction to the brickwork row, recorded (Theorist, T14).** The paper's
displayed chain drops a letter: `(L_O L_E)^{2k+1}` is `4k+2` layers, while the
operator it actually exhibits as `X†X` is `(L_O L_E)^{2k} L_O`, which is `4k+1`
layers. The **conclusion is right** — PSD at an odd *layer* count — and is
re-derived independently as `convergence_reductions.tex` Lemma `lem:period`
(a period-2 layer word is palindromic exactly at odd length). Quote the
conclusion, not the display, and note that "odd depth" counts **layers, not
brickwork cycles**: every cycle count is an even layer count, i.e. the half
where A1'' fails.

**Two consequences worth carrying into the assumption audit
(`convergence_notions.tex` §4):**

- **Brickwork gets A1 only at odd depth.** Our taxonomy has
  `families/brickwork/{open,periodic}_boundary/`. Any strong notion computed
  there at even depth is outside the proved region. This is a real restriction,
  not a technicality.
- **PB is not a counterexample to A1.** It is the case where A1 does *not* follow
  from i.i.d. layers — and the paper supplies a different proof anyway. The
  useful statement is: *A1 comes free when layers are i.i.d.; where they are
  not, it needs its own argument, and for PB that argument exists here at line
  ~900.* PB remains the standing counterexample to **A2** (i.i.d. layers), which
  is a different assumption.

## 3. Diagonal dominance (line 908)

Given PSD, the max over label *pairs* `(a, b)` collapses to `a = b`. The
argument needs care: the largest element of a PSD matrix is on the diagonal, but
the error is a *ratio* of elements, so the paper first splits into even and odd
Hamming-weight sectors, applies the fact within each, then takes
`eps = max(eps_even, eps_odd)`. Theorem 1 follows from this plus normalization.

This parity split is why our code has parity blocks at all.

## 4. The dominant-eigenvector approximation, general form (line ~219, derived line 994)

With `lambda_i` the eigenvalues of `vec(Phi_eps)` and `P_i` the eigenspace
projectors, at circuit size `s`:

```
M  =  max_a  sum_{i>0}  ( ||P_i vec(rho_a)||^2 / ||P_0 vec(rho_a)||^2 )  lambda_i^s
```

At large depth only `lambda_1` survives, giving
`log M ≈ s log lambda_1 + max_a log( ||P_1 vec(rho_a)||^2 / ||P_0 vec(rho_a)||^2 )`.

**The amplitude is a projection norm onto the dominant eigenspace.** That is the
general statement our family-specific Koenigs-linearizer machinery computes in
closed form for the perfect-matching family.

**Why gap-only estimates are loose (lines 225–230):** using only the spectral gap
amounts to assuming the optimal experiment lies *entirely* in the dominant
eigenspace. Geometrically this straightens the "elbows" — the rapid early drop —
out of the error curve. The paper observes the drops are large and fast, meaning
most of the dominant irrep's norm sits in eigenspaces with eigenvalues far below
`lambda_1`. **This is the paper's own argument for why the dominant-eigenvector
approximation is worth the trouble over a gap bound**, and it is the cleanest
justification of this project's whole premise. Worth quoting when anyone asks.

## 5. Anticoncentration (line 516)

Anticoncentration is the `a = 0` label — the collision probability — so it is one
entry of the same object every other notion reads. That is the relation our
`convergence_notions.tex` §3 needs.

The section asks whether the collision probability is *generic*, i.e. whether the
whole diagonal converges at the same rate. Its answer is a warning, and should
be read before anyone assumes the dominant label is stable:

- **Early depth: highly entangled experiments dominate.** At depth 0 the optimal
  label is `a = 1`, with multiplicative error `~3^n` times the collisional error
  at `q = 2`.
- **Late depth: even Hamming weight decays at the common rate; odd decays
  faster** — because for odd `sum_i a_i`, `vec(rho_a)` is orthogonal to the
  dominant eigenspace. This is the mechanism behind the parity split.
- **Collision probability dominates only for `n >= 7` and `>= 2` gates per site.**
- Below that: the paper's own words are that there is "no general pattern" and,
  for small systems and shallow circuits, "only anarchy" (line ~553).

Figure `fig:complete_anticoncentration` shows the crossover concretely: on 5
qubits singlets always win; on 10 qubits singlets win below circuit size 20 and
the collision probability wins above it.

**Take-away for us:** the dominant label is depth-dependent and changes identity
at a crossover. Any dominant-label claim must state its depth regime — which is
exactly the domain-of-validity caveat recorded for the perfect-matching family.

## 6. Numerical form (line 161)

By Schur–Weyl, local invariance projects each site onto the `U(q)` commutant,
spanned at `t = 2` by identity and swap — a **2-dimensional local commutant**,
which is why labels are bit strings. Writing `H` for the moment operator in the
permutation basis and `v(a) = ⊗_i [1, (-1)^{a_i}]^T`, the error is an explicit
prefactor times `max_a v(a)^T H v(a)`. At `q = 2`, dropping `e^{-O(n)}` terms,
the structure is `(2/3)^n max_a [ 3^{sum a_i} v(a)^T H v(a) ]`.

Note (line 1114): `H` is **not symmetric** in this basis even though it comes
from a Hermitian operator — the permutation basis is non-orthogonal. A recorded
trap; it has bitten before.

## 7. Conjectures and bounds — context, not dependencies

Two conjectures (line 378): the complete graph needs the fewest gates
(`Theta(n log n)`) and the linear graph the most connections (`Theta(log n)`).
Both are explicitly speculative — not every graph tested, `t > 2` untested. **We
do not rely on either.** Listed so nobody re-derives them thinking they are open.

`app:dalzell_bounds` (line 1001) restates two lower bounds from Dalzell et al.
in the paper's notation. The paper's own caveat: the brickwork bound is only
nontrivial above `n ~ 10^6`.

> **Known erratum — do not use this appendix as a sanity floor without the fix.**
> `../graph_t2_simplified/WORKING_NOTES.md` (section "The Dalzell
> anticoncentration bound: `app:dalzell_bounds` needs fixing", and `TODO.md`
> item 14) re-derives Dalzell Theorem 4 and identifies **two mis-transcriptions**
> in this appendix: `log(1 + 2 eps)` where the theorem gives `log(2(1 + eps))`,
> and `log(q+1)` where the theorem gives `log q`. Net effect: the restated bound
> is **about 2x too strong** — 2.71x at `n = 32`. Their assessment is that this
> "changes no conclusion" of the paper, and we have not independently checked
> either the erratum or that assessment.
>
> This is the one place where our own repo knows something the paper does not.
> It is worth surfacing here precisely because the appendix looks like a safe
> thing to cite. A lower bound quoted 2x too strong would silently invalidate
> any "our depth beats the floor" claim.

---

## What the paper does **not** cover

Important for a finding aid — this is the half that stops people searching.

- **Additive, measurable, and strong error notions.** The paper is about
  multiplicative (relative) error throughout. It explicitly leaves open "whether
  similar formulas exist for additive or measurable error". **That question is
  answered** — at `k = 2`, additive = measurable, and both are computable from
  the same object — in `../graph_t2_simplified/ideas/eight_notions_plan.md`
  §1.2–1.4. See our `convergence_notions.tex` §2–3; do not go looking here.
- **The two-sector / orientation-word structure.** The mixed `(1,1)` sector does
  not appear in this paper at all. Everything the paper says is a same-sign
  `(2,0)` statement. Its Theorem 1 is untouched by the mixed-sector results —
  it is a statement about the two-copy channel, not about the `(1,1)` pairing —
  but it also does not extend to it.
- **`t > 2`.** The `t = 2` reduction to a 2-dimensional local commutant is what
  makes the whole thing work.
- **Asymptotic functional forms per family.** The paper gives the framework and
  the eigenspace decomposition; the closed forms are family work.

## Provenance and status

The user's own paper, safe to quote and build on. Sections we depend on are
theorem-and-proof, not empirical, except §6 (anticoncentration trends) which is
explicitly labelled as loose trends from numerics — treat those three bullets as
observations, not results.

The paper is *not* superseded by the newer source-repo notes; it is extended by
them. Where the two overlap — Theorem 1 and its hypotheses — the newer
`eight_notions_plan.md` treatment is sharper and should be cited alongside.

**If you need the paper's figures rather than its results:**
`../graph_t2_simplified/plots_for_paper/FIG_REPRODUCTION_STATUS.md` is a
complete figure-by-figure index — every published figure with a
reproduced/not-attempted/skipped verdict and the script that rebuilds it. It is
the only other finding aid into this paper that exists anywhere, and it covers a
different axis from this one.

**Checked, 2026-08-29:** no summary of this paper existed in
`../graph_t2_simplified` — every reference there is a targeted citation in
service of a code claim, never an overview. This document is not duplicating
one.

*Finding aid maintained by the Archivist. Full text in `theory/sources/`.*
