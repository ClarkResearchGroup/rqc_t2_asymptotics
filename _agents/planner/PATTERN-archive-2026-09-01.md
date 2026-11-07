# Map from this archive's section numbers to the current PATTERN.md steps

*Added 2026-11-07, when `PATTERN.md` became steps S1–S9. The intermediate 25-bullet version
is `_agents/planner/PATTERN-archive-2026-11-07.md`.*

`0.1`→S1 · `0.2`→S3 · `0.3`→S5, S6 · `0.5`→S3, S9 · `0.6`→S1, S2 · `0.7`, `1.1`–`1.3`→S2 ·
`2.1`, `2.2`→S3 · `2.3`–`2.5b`→S5, S6 · `2.6`, `2.7`→S4, S5 · `2.8`, `2.9`, `3`→S9 ·
`A`–`D`→`theory/approximations.tex` `sec:othernotions` · rules 1, 11→S3 · rule 2→S9 ·
rule 6→S6 · rules 4, 15, 21→`CONVENTIONS.md` §11 · other rules: this archive only.
`0.4` (sign rule) is `approximations.tex` `prop:signrule`. `0.8` and `Phase 0`/`0b` are in
`theory/README.md` and `CONVENTIONS.md` §11.

---

# PATTERN — how to work a (family, notion) cell

*Living document. A procedural playbook: the order to run numerical
experiments in, the order to introduce approximations in, and how to tell at
each step whether it worked. Layout, naming and data formats are in
`CONVENTIONS.md`.*

**This document is written to be self-sufficient.** Where a step depends on a
theoretical fact, the fact is stated here rather than cited. You should be able
to work a cell end to end without opening anything in `theory/`. That inverts
this repo's usual cite-don't-restate rule, deliberately and only here — the
reading has been done for you. Citations are given for going *deeper*, never
for facts you need to proceed.

Status: **weak relative error is written in full; the other eight notions are
written as departures from it.** The coverage table below says how far each one
goes and what is genuinely open in it. A named gap is fine; a papered-over one
is not.

---

## 0. Facts you need before you start

**Where the general rules live**, because they are in four places and the places
are not interchangeable. Read this once and you will know which to open:

| | what is in it | when you want it |
|---|---|---|
| **§0.6** — seven conventions | facts about the object and the arithmetic that, gotten wrong, **produce a wrong number** that looks fine | while writing code |
| **§0.8** — five failures | ways a **right** number gets used wrongly, and checks that do not check | while quoting a number, or trusting a check |
| **§A–D head** — assumption table | which assumptions each **scheme step** needs, by label | before applying a scheme to a family |
| **end of document** — the rules list | a numbered recap of everything above, nothing new | when re-checking finished work |

Only the first two carry content; the third is a lookup table and the fourth is
an index. If you are looking for a rule and do not know which, the index at the
end is the entry point.

### 0.1 There is one object, and every notion is a readout on it

The **label kernel**

```
K(b, a)  =  Tr[ Pi_a Phi(Pi_b) ] / Tr Pi_b
```

is a row-stochastic `2^n x 2^n` Markov kernel on **labels** — bit strings
`a in {0,1}^n`. Labels are bit strings because at `t = 2` the per-site
commutant is 2-dimensional, spanned by identity and swap (Schur–Weyl).

Write `R_b = K^T(b, .)` for a row at depth `T`, and `pi_b = K_Haar(b, .)` for
its Haar reference row.

Two **sectors** at `k = 2`:

- **same-sign** `(2,0)`: `Pi_0 = (I+S)/2`, `Pi_1 = (I-S)/2` per site.
- **mixed** `(1,1)`: `Pi_1 = |Om><Om|` (rank one), `Pi_0 = I - Pi_1`.

**Weak** means the same-sign sector alone. **Strong** means the worse of the
two. Weak notions are blind to the mixed sector.

Two consequences that shape everything below:

- **`A7` — say which `pi` you mean. There is never just one.** Each sector's
  label kernel is reducible into **exactly two closed classes**, and the Haar
  limit is the rank-2 projector onto them. So `pi_b` always means *the Haar
  reference row of `b`'s own class*, and the bare phrase "the stationary
  measure" does not denote. The two classes are **different objects in the two
  sectors**, which is what makes this worth a label rather than a reminder:

  | sector | the two closed classes | Haar row of each |
  |---|---|---|
  | same-sign | the two **parity blocks of the Hamming weight of `a`** | that block's stationary measure |
  | mixed | the **absorbing all-ones label** (the identity Pauli, which the global twirl fixes) / **its complement** | `delta_b` — *not* the support measure (§0.6 item 5) / the support measure `pi(a) ~ (q^2-1)^#{i : a_i = 0}`, independent of `b` |

  **Assert it; do not remember it.** One line does it: `rank K_Haar = 2`, with
  `K_Haar^2 = K_Haar` and `K K_Haar = K_Haar K = K_Haar`. Verified to `2e-16` at
  `q = 2`, `n = 4, 5`, both sectors, for `perfect_matching`, `graphs/complete`
  and `brickwork/*`.

  **Why this one is an assumption and not a background fact**, which is also why
  it keeps recurring: what it guards against is not "the decomposition is false"
  — it is **using the right property with the wrong witness**. That failure
  passes every identity check, because the identities are true; they are just
  being checked against the wrong measure. It is the project's most-repeated
  error class, now on its **fourth** sighting, and in the worked case every
  identity held to `1e-15` against the wrong measure while the error curve sat
  pinned flat at every depth. Two immediate consequences you will meet below:
  the subdominant eigenvalue of the *unrestricted* kernel is `1` in **both**
  sectors, not the gap (§A G1, §2.4) — in the indexing of §0.6 item 7,
  `lambda_1 = 1` there; and a closed form returning the support measure at the
  mixed all-ones label is wrong by exactly `1.0` (§0.6 item 5).

  *(This implementer-facing statement of `A7` is the Planner's compression of
  `convergence_reductions.tex` §3's `A7`, written here because the playbook was
  citing the assumption's content in four places without ever naming it.
  **Pending the Theorist's review** — the wording is mine, the content is his.)*
- **A bug in `K` is a bug in all nine notions at once, and in a correlated
  way.** So cross-checking one notion against another certifies almost nothing.
  The kernel must be gated against an *independent* construction — one that
  **shares none of the closed forms, the factorisation, or the Haar reference.**

  **It may share the definition of the object**: the moment tensor, the
  sector superoperator and the minimal projectors. Those three *are* the
  definition, and an oracle that redefined them would be testing different
  physics rather than the same physics twice. **It must share nothing built on
  them.** Say it that way round, because the stricter reading — "independent
  means write your own Weingarten calculus" — is a large piece of work aimed at
  the wrong target, and the text alone does not rule it out.

  The exclusion of **the factorisation** is the item that does the most work,
  so do not soften it: it is what forces the oracle to propagate the full
  two-replica operator rather than a label vector, which is what makes a
  depth-`2` comparison a real test of Markovianity instead of a restatement of
  it. An oracle that reduces to label space early agrees with production for
  the same reason production is wrong when it is wrong.

### 0.2 Weak relative error, precisely

```
eps_r  =  max over b, a  | R_b(a) / pi_b(a)  -  1 |,     same-sign sector
```

**Where it is licensed, it collapses to the diagonal `a = b`**, and what you
actually evaluate is

```
eps_r  =  max over b  | K^T(b,b) / pi_b(b)  -  1 |     [licensed: A1'' + A6 + A7]
```

**Check the licence before you take that route — it is not automatic in the
same-sign sector.** The collapse needs `A1''` (PSD vectorization of the moment
operator), `A6` (reversibility, for the expansion the collapse argument runs on)
and `A7` (which parity class's `pi_b` you mean, §0.1), applied within each parity
class. Where all three hold this is an equality; where any fails, the diagonal is
a subset of the pairs and the diagonal route is a **lower bound of unknown
tightness** — the direction that certifies a design which has not been certified.

> **The collapse is a statement about the GLOBAL max, not about any row. If you
> are about to test it, test the right thing.** The theorem is
> `max over (b,a) = max over b on the diagonal`. The *rowwise* version — each
> row's max lying on its own diagonal — is a different and **false** claim:
> measured false by up to `0.19` at `n = 4` on `perfect_matching`, where the
> global equality holds to `1.2e-15`. The line that controls this is §0.4's
> Cauchy–Schwarz step, `|K^T(b,a)/pi(a) - 1| <= sqrt(D(a) D(b)) <= max_b D(b)`,
> which bounds the global max and says **nothing** about any individual row —
> and nothing in §0.4's title ("the sign rule — a free correctness proof")
> advertises that it is also where the collapse is justified. **Go read that line
> before writing the test.**

*A measurement that does not overturn the warning, recorded so it is not read as
one.* On `graphs/cycle` the same-sign collapse is numerically **exact** —
`pair/diag = 1.000000` at every `n = 4..10`, every depth, both parity blocks.
That is an observation on one family; "same-sign, therefore collapsed" is still
not a licence, and the brickwork rider below is the reason why a small-`n`
observation of exactness is specifically untrustworthy here.

Three riders, and they do not all point the same way.

- **`A1''` is sufficient but not necessary in same-sign.** On a non-PCG witness
  ensemble the collapse survives at odd `T` where the vectorized operator has a
  negative eigenvalue. That is one ensemble and a handful of depths, and there
  is no proof of the same-sign collapse without `A1''` — **do not treat one as
  available.** In particular, "same-sign, therefore collapsed" is not a licence.
- **In the mixed sector it genuinely fails.** On that same ensemble the
  off-diagonal beats the diagonal by `5.7x` at `T = 1` and `5.1x` at `T = 3`.
  That is a strong-notion problem, not yours — but **never carry the collapse
  across sectors.**
- **Brickwork is the family to watch.** `A1''` is proved at **odd depth only**,
  so the diagonal route is unlicensed there at even depth — and `A6` fails there
  too (the layer word is not a palindrome, §0.6 item 4), so two of the three
  conditions are gone at once. **A small-`n` verification is therefore actively
  misleading, and the measurement is now broader than the rider used to
  admit:** the collapse is numerically **exact at every depth of both parities in
  both brickwork cells** — including the even depths where `A1''` and `A6` fail
  and it is formally unlicensed. Checked as the **global** statement (max over
  `b`) and explicitly **not** row by row, which is the distinction §0.4's line
  makes and the one a verifier most often skips. And the max there is attained by
  a diagonal/off-diagonal **tie** rather than by the diagonal dominating, so any
  collapse argmax needs a tie count beside it.

  > **An unlicensed thing being exact everywhere you can measure is the worst
  > available evidential situation**, not a reassurance: the licence is what you
  > would need in order to extrapolate, and the numbers are precisely what cannot
  > supply it. Record the exactness as a measurement with its range, and keep the
  > licence question open.

An equivalent form you will meet in the paper: with
`rho_a = (x)_i |psi(a_i)><psi(a_i)|`, `|psi(0)> = |00>`,
`|psi(1)> = (|01> - |10>)/sqrt2`,

```
M  =  max_a  Tr[rho_a Phi_eps(rho_a)] / Tr[rho_a Phi_Haar(rho_a)]  -  1
```

**Parity, and why it comes first.** For labels of **odd** Hamming weight,
`vec(rho_a)` is orthogonal to the dominant eigenspace, so odd labels decay
strictly faster. The diagonal-dominance argument is applied within each parity
class and only then combined: `eps = max(eps_even, eps_odd)`. **Split parity
before you go looking for a dominant label**, or you will find an "odd dominant
label" that is an artifact of not having split.

### 0.3 The spectral sum, and the rank you truncate at

With `lambda_i` the eigenvalues of `vec(Phi)` and `P_i` the eigenspace
projectors, and `c_i(a) = ||P_i vec(rho_a)||^2 / ||P_0 vec(rho_a)||^2`,

```
M  =  max_a  sum_{i>=1}  c_i(a) lambda_i^s     [DERIVED under A2 + A5 + A3]
```

That is an identity, not an approximation — but not an unconditional one. It
needs `A2`, `A5` and `A3` for there to be a single kernel `K` raised to a power
at all; without them there is a **product** of layer kernels and no `lambda_i^s`
to sum. Two separate non-negativity facts then sit on top of it, and only one is
free:

- The `c_i` are non-negative **unconditionally**, being ratios of squared norms.
- The `lambda_i` are non-negative **only under `A1''`** — the PSD vectorization,
  the same assumption that licensed the diagonal collapse in §0.2, doing a
  second job here. This is a hypothesis, not an observation about the operator.
  Where `A1''` fails — brickwork at even depth — the eigenvalues may be signed,
  and everything §0.4 builds on their sign goes with it.

**Say which of the two you are leaning on when you quote this sum**, because
"the terms are non-negative" is true for two different reasons with two
different licences, and the conditional one is the one that fails.

The approximation **truncates the sum at some rank `r`**, and the whole
question is what `r` is. Write, for the top-`r` block,

```
g_in(r)  = 1 - lambda_r     / lambda_1     the splitting *inside* the block
g_out(r) = 1 - lambda_{r+1} / lambda_1     the gap *below the cut*
```

Then `M_r = sum_{i<=r} c_i lambda_i^s` satisfies `M_r <= M` and

```
M / M_r  <=  1 + R_r ((1 - g_out)/(1 - g_in))^s ,     R_r = sum_{i>r} c_i / sum_{i<=r} c_i
```

**Both of those lines assume `c_i >= 0`, which is a property of the READOUT and
not of the family** — true for a quadratic amplitude `c_i = u_i(b)^2`, false for
an `l1` or signed-linear one. Where it fails, `M_r <= M` is not a bound and
`R_r` is not a ratio of the size it looks like; §2.4's `kappa_C` is what
replaces it, and §C carries the consequences for the additive notions.

> **Truncating at rank `r` replaces the inner gap by the outer one in the error
> exponent.** Choosing `r` is choosing where to cut, and the only sensible place
> is at a large gap.

**Quote the handover depth, not "valid at large depth".** The truncation is
inside a tolerance `eta` once

```
s  >~  ln(R_r / eta) / ln( lambda_1 / lambda_{r+1} )
```

**Use that denominator, not `g_out(r)`.** The two agree only as
`g_out -> 0`, since `ln(lambda_1/lambda_{r+1}) = -ln(1 - g_out(r))`, and the
small-gap limit is the *clustered* case — precisely the case this section is
warning you about. In the **isolated** case, which is where the same-sign sector
lives, they differ enough to matter: at the measured `g_out = 0.20`–`0.24` the
true denominator is `0.223`–`0.274`, so substituting `g_out` runs it `10`–`14%`
low and the handover depth correspondingly high. §2.5 asks you to quote that
depth in a deliverable, so the substitution reaches a reported number.

`R_r` is large in practice — that *is* the "elbow", the rapid early drop before
the asymptotic decay, and it is large because most of the optimal label's norm
sits in eigenspaces with eigenvalues far below `lambda_1`. An unquantified
"large depth" is what lets a fit be taken inside the elbow, and worse, it hides
the case where "large" means `q^n`.

**Rank one is a claim about the spectrum *and about the label*, not a default.**
If `lambda_2/lambda_1 = 1 - Theta(q^-n)` the handover depth is `Theta(q^n)` and
every rank-1 statement is true and vacuous at every depth anyone will compute.
This is not hypothetical. In the **mixed** sector of `perfect_matching` the top
two eigenvalues are separated by `1.48e-2` at `n=16`, `3.96e-6` at `n=32`,
`1.00e-14` at `n=64` and `8.66e-24` at `n=96` — exact rational arithmetic to 40
digits, `[VERIFIED]` for `16 <= n <= 96` at `q = 2` — while the gap from that
*pair* down to the rest of the spectrum sits at `0.20`–`0.24` and does not move
with `n`.

*(Quote those digits as they stand. The nearby `float64` measurements of the
same gap read `~1e-14` at `n=64` too, which is what makes them easy to
interchange, and an exact-arithmetic label over a `float64` number is the error
this project has already made in the other direction — see the note on
provenance in §0.8.)* Measured cost of taking `r = 1` there: `+1.99`, `+11.51`,
`+22.31`, `+33.41` layers at `n = 16, 32, 48, 64`. That grows linearly in `n`,
so **it cannot be absorbed into a fitted constant** — it is a structural defect,
not a calibration one. Rank 2 is `-0.01` layers, flat over the same range.

**Rank 3 — cutting *inside* the second pair — costs a different amount on
different readouts, and the difference is the whole point of the rule.**

- On a **quadratic** readout, the kind this section's `M` is, cutting inside a
  cluster is *merely loose*: the bound above still applies, the estimate is
  still a lower bound by §0.4's sign rule, and the deficit is at most the factor
  `1 + R_r`. Nothing blows up.
- On an **`l1` or signed-linear** readout the bound does not apply at all and
  cutting inside is **catastrophic**: two modes with nearly equal eigenvalues
  and nearly opposite coefficients have a small sum and large parts, so
  discarding one leaves an object too big by the cancellation ratio. **Measured
  there — mixed sector, strong *additive* error — rank 3 is wrong by `3.9e5`
  relative at `n = 64`**, against rank 2's `-0.01` layers.

Read that figure with its readout attached. It is not what a quadratic readout
does, and it *cannot* be: a `3.9e5` relative error on `M` would contradict both
§0.4's sign rule and `M_r <= M` above. §C is where it belongs and where it
governs.

> **Truncate by clusters, never inside one.** On every readout — but for two
> different reasons, and only one of them is survivable.

**Which rank is legal is decided by two facts about two different objects, and
`g_out(1)` is neither of them.**

- **the spectrum** — the modes below the cut must decay faster than the survivor
  *relative to the timescale the deliverable is quoted on*;
- **the amplitudes** — those modes must actually be **present at the label you
  propagate**. A mode with `c_i(a*) = 0` contaminates nothing, whatever its
  eigenvalue.

Both halves have been got wrong here, on four families, and the first was got
wrong by the document itself.

#### The spectral half — a scale-free ratio, never `g_out(1)`

```
D(r)  =  ln( lambda_r / lambda_next ) / ln( 1 / lambda_1 )
```

`lambda_next` is the largest eigenvalue below the block **that has non-zero
amplitude at the label you propagate** — with no symmetry in play, `lambda_{r+1}`
(the amplitude half is below). `D` is how much faster the first live discarded
mode decays **per
relaxation time of the survivor**, so it is the exponent by which the truncation
residual sits below the tolerance at the depth where the leading term reaches it:

```
residual / leading  ~  (c_next / c_1) * eps^{D}     at T_reach(eps)     [DERIVED]
```

> **Rank `r` is legal iff `D(r) = Theta(1)`.** `D >= 1` puts the first discarded
> mode below the tolerance itself. `D -> 0` means it is not suppressed at any
> depth anyone will quote, however healthy `g_out` looks.

**There is a difference form, and it is the small-gap limit — do not
interchange them.** As the gap closes,

```
D(1)  ->  (lambda_1 - lambda_2) / (1 - lambda_1)
```

and that is the form worth quoting **where the gap is closing**, which is most of
this grid. **It is not equal to `D` where the gap is `O(1)`**: at
`perfect_matching` same-sign `n = 4` the difference form reads `0.706` and `D`
itself reads `1.458` — a factor of two, both plausible, neither erroring. This is
the same trap §0.3 already flags one paragraph up between `ln(lambda_1/
lambda_{r+1})` and `g_out(r)`, and it bites in the same place, so: **the
difference form is a convenience for a closing gap; the log form is the
definition.** Only the log form carries the depth-unit invariance below, so when
you compare across families or across layer rules, compare `D`.

**`g_out(1)` cannot separate the cases it is asked to separate, and that is
arithmetic rather than bad luck.** It is a **per-layer** ratio, while the gap
`1 - lambda_1` is `Theta(1/n)` across most of this grid — so **every family with
a closing gap has a decaying `g_out(1)`.** Measured decaying on `graphs/path`,
`graphs/cycle`, `graphs/star` and `graphs/complete` alike, of which two are
rank-1-**legal** and two are not. A `g_out` quoted without the gap it sits on is
not a fact.

`D` is **exactly invariant under a change of the depth unit** — sending every
`lambda_i -> lambda_i^alpha` leaves a ratio of logarithms alone — which is what
makes it comparable across the grid, where a `graphs/*` layer applies **one**
gate and a perfect-matching layer applies `n/2` (§0.7). That invariance is the
same repair as dividing `g_out` by the gates per layer, obtained without having
to know the factor: `graphs/complete`'s `g_out` **per gate** is `0.19`–`0.34`
against `perfect_matching`'s `0.20`–`0.24` — one isolated top seen through two
layer rules — while their raw per-layer `g_out(1)` look nothing alike.

#### The amplitude half — the label's stabiliser

**The subleading eigenvector can be annihilated exactly by the symmetry of the
label being propagated, and then the gap that governs truncation is not the
spectral gap.** Three families reached this independently, from three different
groups:

| family | symmetry | what `lambda_2` carries | the label | `c_2(a*)` |
|---|---|---|---|---|
| `graphs/star` | `S_{n-1}` on the leaves | the **standard representation**, `(n-2)`-fold | any leaf-symmetric label | `0` |
| `graphs/cycle` | `Z_n` rotation | momentum `+-2pi/n`, 4-fold | all-zeros, rotation-invariant | `0`; measured mass on momentum-carrying modes `2.2e-30` to `6.2e-26`, `n = 6..12` |
| `graphs/path` | reflection | `sin(k pi (j+1)/n)`, antisymmetric at even `k` | `10...01`, reflection-symmetric | `0`; `abs(u_2(b*)) = 8.7e-15` against `abs(u_1(b*)) = 2.08`, `c_2/c_1 ~ 1e-29`, `n = 6..12` |

Symmetric group, cyclic group, reflection group: one mechanism. **A mode whose
eigenvector is not fixed by the stabiliser of `a*` has exactly zero amplitude
there** — zero, not small — so it cannot be what limits the truncation.

> **The legal rank depends on the label's stabiliser, not on the spectrum
> alone.** Two families whose `lambda_2` sits at the same distance behave
> differently according to whether the label being propagated is fixed by the
> symmetry that carries `lambda_2`.

**The filter rescues, or it does not, and that is a second question with its own
answer.** It says *which* modes are live; the spacing among the live ones still
has to give `D = Theta(1)`. Three outcomes, all measured:

- **Rescued.** `graphs/star`: the `(n-2)`-fold multiplet is invisible, the live
  competitor gives `D -> 1`, and rank 1 is legal — while the raw `g_out(1)` of
  the same block falls `1.24e-1 -> 3.79e-3` over `n = 4..18` and would have
  condemned it.
- **Not rescued.** `graphs/path`: removing every even `k` leaves `k = 3`, and the
  odd-`k` levels are as continuous as the whole set was. The filter changes the
  competitor's identity and not the verdict — but it changes the *residual* by
  `1e3`, which is what was actually filed wrong.
- **Partly.** `graphs/cycle`: the filter doubles the governing gap **exactly**
  (`g_eff = 2 g_out(1)`, factor `2.0000` at every `n = 6..18`, both `q`) without
  lifting `D` to `Theta(1)`. Every handover depth on that family moves by a
  factor of 2, and the spectral verdict still says no legal rank while the exact
  curve is a single exponential to `8e-4` — see the fourth row below.

**Measure `c_i(a*)`; do not infer it from the group theory.** The group theory
tells you what to expect and gives you the mechanism to report; the measurement
is a projection the eigensolve already affords. Where the amplitude comes back as
a floor value rather than an exact zero — the `1e-25` and `1e-29` above — quote
the number, because `0` and `1e-25` license different claims.

#### The four cases

| top of the spectrum | live `D(1)` | handover | what to do | worked instance |
|---|---|---|---|---|
| **isolated** | `Theta(1)` | `O(1)` relaxation times | `r = 1` | PM same-sign, `D = 1.46` at `n = 4` (`0.71` in the difference form — its gap is `O(1)`, so the two forms differ); `graphs/complete`, `~1/3` and flat to `n = 80` |
| **symmetry-protected** | `Theta(1)` *after* the stabiliser filter, while the raw ratio decays | `O(1)` | `r = 1`, and **record the stabiliser as part of the claim** — it is a claim about the label, so it does not transfer to another label | `graphs/star`, `-> 1` (`0.9992` at `n = 1024`, and `0.9992/0.9997/0.9999/0.9999` at `q = 2..5`), trivial isotypic |
| **tight, isolated cluster** | `-> 0` at `r = 1`, `Theta(1)` at `r = 2` | `Theta(q^n)` at `r = 1` | `r = 2`, cutting at the cluster boundary | PM mixed; `graphs/complete` mixed, where `lambda_1(mixed) = lambda_1(same,even)` and `lambda_2(mixed) = lambda_1(same,odd)` **exactly at every `n`**, so the inner gap *is* the parity-block splitting: `3.64e-2` at `n=8`, `5.40e-6` at `24`, `7.85e-13` at `48` |
| **continuum** | `-> 0` at every `r`, live modes included | `Theta(n^3)` against a depth-to-reach `Theta(n)` | **no legal rank.** See below | `graphs/path`, `~29.6/n^2` — `0.30` at `n = 10` and shrinking |

**The third case is not a tighter version of the fourth, and its remedy does not
transfer.** In PM's mixed sector the near-degenerate pair is *isolated* from
everything under it, which is what makes `r = 2` a cut rather than a guess. On
the path there is **no cluster boundary anywhere**: `lambda_3` is as close to
`lambda_2` as `lambda_2` is to `lambda_1`, all the way down, because a 1D chain's
spectral density is continuous at the top — level spacing `O(n^-3)` against a gap
of `O(n^-1)`. "Truncate by clusters, never inside one" therefore admits no legal
cut below `r ~ n`, and rank 1 is *true* and, at the depths any deliverable is
quoted at, **vacuous** — the same hazard as case 3 in polynomial rather than
exponential form, which is why it is easy to read past.

*Two riders on the third case's numbers, both measured.* `graphs/complete`'s
mixed splitting is verified to `n <= 48`; at `n = 56, 64, 80` it reads `2.8e-15`,
`3.7e-15`, `-6.7e-16` — the float64 floor, with the sign gone negative. That is
**dynamic range**, the resource neither the time cap nor the memory ceiling
names, arriving early and quietly. And the mixed-sector mechanism §2.4 calls a
*candidate* with one family checked now has its second family and confirms.

> **When the top of the spectrum is a continuum, the answer is not a sum of a
> few exponentials, and fitting one is the error — not a loose fit, the wrong
> functional form.** Rank selection is the wrong question; there is no rank.
> What the deliverable wants is a **scaling collapse** in the natural variable
> of the continuum (for a 1D chain, `j pi / n`), not an amplitude times
> `lambda_1^T`. §2.7 assumes the "amplitude x eigenvalue^T" shape and does not
> supply this branch — see the note there. This is `PATTERN.md`'s largest known
> gap, and it is open.

**That blockquote is a statement about the spectrum, and on one family it is
already too strong about the readout.** `graphs/cycle` has a derived continuum
(`g_out ~ 8 pi^2 c / n^3`, closed form, no eigensolve) and **its exact curve is a
single exponential to `8e-4`** — local rate flat to `1.0001`–`1.0008` over a
55–95 depth window at `n = 7..10`. The stabiliser is why: what survives at `a*`
decays at `~0.932`/layer where `lambda_2/lambda_1 = 0.9695`, so the modes at the
top of the continuum are not the modes present at the label. Record that case as
it stands — **no legal rank by the spectral test; rank 1 empirically sufficient
to `8e-4` over `n = 7..10`; mechanism identified, not proved** — and do not
upgrade either half into the other.

**Which case you are in is decided by two independent inputs, and you must check
both.** *Connectivity* fixes the **spectral density**: low-dimensional and
locally connected gives a continuum at the top, which is why `graphs/path` and
`graphs/cycle` have one and `graphs/star` and `graphs/complete` do not. The star
settles that a decaying raw `g_out` is not *itself* evidence of a continuum — not
that connectivity stopped being the mechanism. *The label's stabiliser* then
fixes **which of that density is live.** Both brickwork cells remain a standing
prediction for a continuum, unchecked.

**So the rank is an input your family must supply — per sector, and per the label
whose stabiliser you are relying on.** `r = 1` is a claim and not a default, §2.4
is the step that determines it, including determining that no `r` exists, and a
rank recorded without the label it was established for is not reusable at another
label.

**"Degenerate" is the wrong word and it misdirects the fix.** The gap is
strictly positive at every finite `n`, so the dominant eigenvalue is simple and
there is no eigenspace to choose a basis in. What is true is a *conditioning*
statement: at `1e-13` relative perturbation and `n=64`, the eigenvector `u_1`
rotates by `3.0e-2` while the projector onto the top pair moves by `7.4e-14` —
flat in `n` at the size of the perturbation. Individual eigenvectors are
conditioned by `1/g_in`; the cluster projector by `1/g_out`. So rank-`r`
truncation is right twice over: better approximation *and* better-conditioned
computation, by the same substitution of `g_out` for `g_in`. **At `r > 1`,
compute the projector; never two amplitudes and a difference** — at `n=64` the
two modes' contributions are `1.05e12` each and `8.7e-2` together.

**That rule settles the amplitude. It does not settle the depth curve, and on an
`l1` readout the difference it discards is the answer.** The projector's column
at your label, `sum_{i<=r} u_i(b) u_i`, is basis-independent whenever the cut
closes its multiplets, so an amplitude built from it is a real number — that is
what the rule buys, and it is the whole of what a sum-of-squares readout needs.
What a projector cannot carry is the members' **eigenvalues**: collapsing the
cluster to one rate sets `lambda_i^T` equal across it, and where the members
nearly cancel at your label the splitting is not a correction to the leading
term, it **is** the leading term. The observable is then `lambda_1^T` times a
factor **linear in `T`** rather than a constant amplitude, and no projector
produces that shape. Measured on `graphs/complete`'s mixed sector: summing
`sum_{i<=2} lambda_i^T u_i(a) u_i(b)` in `l1` — the two rates kept separate —
reproduces the exact `additive_strong` curve to `1.0000` at every `(n, T)`
tested, while `eps_a / lambda_1^T` covers a factor `2.34` across the window a
constant amplitude would be fitted on. **So carry the projector for the
amplitude and the members' eigenvalues for the curve.** **Where those
eigenvalues come from is §2.5b's `r > 1` branch, which derives the splitting
from the canonical basis** — twice a single matrix element at a localized/smooth
pair — and gets it at sizes where `eigh` returns `0.0`. §2.4's `kappa_C` is the
number that says which of the two situations you are in — compute it before
treating any cluster as one rate — and §C is where the `l1` readout's
consequences are worked.

**The amplitude is the eigenvector squared at one label.** Under reversibility
(`A6`) *and* `A7` — the expansion is around `b`'s own class's `pi`, and needs
`lambda_0 = 1` to be simple there —
`K^T(b,a)/pi(a) - 1 = sum_{i>=1} lambda_i^T u_i(a) u_i(b)`, so on the
diagonal `c_i(b) = u_i(b)^2`. This is worth knowing for a reason that is not
convenience: **an `L2`-accurate eigenvector does not give an accurate
amplitude.** If `sigma(b) = c_1(b) pi(b)` is the share of the norm carried at
label `b`, an eigenvector accurate to relative `eta` in `L2(pi)` pins the
amplitude only to relative `2 eta / sqrt(sigma(b))`. The worst label is by
construction in the *tail* of `pi`, so `sigma` is exponentially small there. For
`perfect_matching` the Koenigs profile matches the exact eigenvector to
`~0.16/N`, and the mixed sector's extremal configuration carries `sigma ~ 1e-29`
— which permits a relative amplitude error of `1e13`, the same order as the
cancellation actually observed. **Davis–Kahan, Rayleigh quotients and residual
enclosures all bound `L2` quantities and are therefore structurally unable to
certify an amplitude.** "The eigenvector is accurate to `1e-3`" is not evidence
for an amplitude and must never be quoted as though it were. A closed-form
amplitude has to come from a *pointwise* asymptotic valid down to the extremal
label.

**Why the amplitude is worth the trouble at all** (this is the project's entire
premise, so it is worth being able to state): using only the spectral gap
amounts to assuming the optimal experiment lies *entirely* in the dominant
eigenspace, which straightens the elbow out of the error curve. Sharper still:
converting a gap to a TVD costs `sqrt(1/pi_min)`, which is `~2^n`, so a constant
spectral gap only certifies `T = O(n)`. **The `O(log n)` truth lives in the
amplitude, not the gap.**

### 0.4 The sign rule — a free correctness proof, on some notions only

Both approximations **under-report**, and under-reporting is the direction that
certifies a design which has not been certified. Restricting a max to one label
is a lower bound with no hypothesis at all. Truncating the sum is a lower bound
because the discarded terms are non-negative — which needs `A1''`, and needs the
readout to be a non-negative spectral sum in the first place.

> **On a quadratic readout, no truncation can exceed the truth. So an estimate
> that comes in *above* the exact answer is not a bad approximation — it is a
> proof that the amplitude is not of that form.**

That is a type error, not a numerical one, and no improvement to the eigenvector
will fix it: look at the applier direction, the reference row, or the sign
convention. It costs nothing to check and it is strictly stronger than "the
residual is too big".

**It is not available on every notion, and the split is not cosmetic:**

| notion | readout | non-negative spectral sum? |
|---|---|---|
| `anticoncentration`, `relative_weak` | one diagonal ratio / max of them | **yes**, under `A1''` |
| `relative_strong` | max over label *pairs* | **only on the diagonal** — off-diagonal coefficients are products `u_i(a) u_i(b)` and are signed |
| `additive_*`, `measurable_*` | `l1` row functional, or a signed linear functional | **no** — there is no expansion `sum_i c_i lambda_i^T` with any signs at all |
| `spectral_gap_*` | no readout | n/a |

The diagonal is exactly the locus on which the coefficients are squares, which
is why the diagonal collapse and the sign rule are one fact rather than two:
Cauchy–Schwarz on the expansion above gives
`|K^T(b,a)/pi(a) - 1| <= sqrt(D(a) D(b)) <= max_b D(b)`, and the step is legal
precisely because `A1''` makes the weights `lambda_i^T` non-negative.

For the `l1` notions the *magnitude* of the error is still controlled by the
same outer gap — what is lost is the direction, and with it this check. The
additive playbook below says what to report in its place.

### 0.5 The two approximations are not symmetric — treat them differently

| | dominant-eigenspace | dominant-label |
|---|---|---|
| what it is | a **truncation** of a spectral sum | an **optimisation** over `2^n` labels |
| error | controlled by a spectral ratio, `g_out(r)` | zero or unbounded; no small parameter |
| shared | the whole pipeline: mean map -> Koenigs/Schröder linearizer -> amplitude -> readout | only the *shape* of the argument |
| family | the mean map (or the operator), **and the rank, per sector** | the claim, its proof, its verified range, its exceptions |
| known failures | rank 1 assumed where the top is clustered: `+33` layers at `n=64` and growing | changes identity at a crossover; false at large depth for at least one family; verified only to `N <= 24` for another |

That one is a truncation and the other an optimisation is the whole explanation
of why they behave so differently, and the asymmetry is **permanent**:
truncation is defined for every operator and its error is a spectral ratio;
optimisation over `2^n` elements has no general method and no general error
term. No amount of shared engineering turns the label step into a method,
because the missing object is a proof about a specific function.

**The order is forced, not conventional.** Apply the eigenspace step first and
the label step second, with the label claim stated about the *amplitude*
(`argmax_a c_1(a)`, depth-independent) rather than about the *curve*
(`argmax_a sum_i c_i(a) lambda_i^s`, which moves with depth). Doing it the other
way needs a strictly stronger and more fragile input for a strictly worse bound.
Recording which of the two claims you hold matters: **a verified range
established for one does not transfer to the other.**

**The total error then factorises**, multiplicatively, into a label deficit
`max_a c_1(a) / c_1(a*)` and a truncation deficit `1 + R_r (1-g_out)^s`, with no
cross term. So a discrepancy is attributable: **shrinking geometrically in depth
means the truncation; flat in depth means the label.** One caveat that inverts
the test — with an unresolved cluster the truncation deficit does *not* decay,
so it looks flat and would be misread as a label error. §2.4's local-rate
diagnostic is what tells them apart.

**The operational consequence.** Shared code may compute argmax tables, handover
depths and claim records — the machinery to *state and check* a dominant-label
claim. It never supplies the claim. **Nor does it supply the rank.** Those are
the two inputs a shared implementation must ask each family for and refuse to
default: the label claim because no method can supply it, the rank because it is
a fact about the spectrum **and the label** — differing between two sectors of
one family, and between two labels of one sector whenever a symmetry annihilates
a top mode (§0.3, §2.4). A shared
route that silently defaults either one is not making a simplifying assumption;
it is making an unrecorded family claim. A family opts in with a claim, and the
call **refuses outside that claim's verified range** rather than extrapolating.

### 0.6 Seven conventions that silently produce wrong numbers

None of these is conditional on any assumption — except items 4, 6 and 7, which
say so explicitly. Every one has produced a wrong number in the source work.

1. **Direction — and, underneath it, diagonal blindness, which has more than one
   mechanism.** Rows carry probability; columns do not. The transfer acts on the
   right of a row vector: `R_{t+1} = R_t K`. A transposed applier propagates
   columns, which are *not* probability vectors. A TVD taken against the wrong
   one is not inaccurate, it is **meaningless**. Name any applier for the
   direction it carries.

   Every **diagonal** readout is blind to the difference —
   `diag(M^t) = diag((M^T)^t)`, an identity — so it first appears the moment you
   keep a whole row. Measured, full kernel against diagonal:

   | family | full kernel moves by | diagonal moves by |
   |---|---|---|
   | `perfect_matching`, `n=4`, `T=4` | `6.2e-1` | `7.8e-16` |
   | `graphs/cycle` | — | **exactly `0.00e+00` on 22 of 24 rows** (`2.22e-16` on the other two) |
   | `graphs/complete` | — | **exactly `0.0` at `n = 6` and `n = 8`** (`4.4e-16` at `n = 4`) |
   | `graphs/star` | — | **exactly `0.0` at `n = 6` and `n = 8`** |

   **So the honest statement is stronger than "no tolerance will catch it": on
   three families there is nothing to catch.** The PM figure at machine epsilon
   is the *weak* form of this fact, not the general one.

   **A second, structurally different corruption lives in the same blind spot,
   and only one family can exhibit it.** A `wrong_cycle_phase` on brickwork —
   starting on the odd half-layer, `t0 = 1` — moves the full kernel by
   `1.5e-1`–`6.5e-1` at **even** depth and the diagonal by **exactly `0.0`**.
   Mechanism: at even depth the two words are `(K_e K_o)^{T/2}` and
   `(K_o K_e)^{T/2}`, which are conjugate. Verified `n = 4, 6, 8`, `q = 2`,
   `T = 2, 4`, both sectors. At **odd** depth the diagonal does see it
   (`4.3e-2`–`9.6e-1`), so the blindness is depth-parity-dependent — and
   **`brickwork/*` is the only cell with a phase to get wrong**, which is why
   nobody else will find this and why the shared conclusion has to be carried
   rather than rediscovered.

   > **Do not read this item as "transposition is the mechanism". It is one
   > mechanism of at least two.** The diagonal is a lossy readout with a whole
   > kernel of corruptions in it, and the two known members are not variants of
   > each other. **"The diagonal check caught nothing" is never evidence about
   > the kernel** — it is evidence only that whatever went wrong, if anything,
   > was of a kind the diagonal cannot see. The gate has to be on the full
   > object (Phase 0b records both columns for exactly this reason).

2. **Support — two questions, not one. *Provenance* decides which test;
   *dynamic range* decides whether that test still means anything at the `n` you
   are at.** Form ratios only where `pi_b(a) > 0`. Collapsing the two questions
   into one is what makes the table below look like the whole answer.

   *First question — which test.* Decided at the point of use, by where the
   reference row came from, and the two choices fail in *opposite directions*:

   | your reference is | use | because the other one |
   |---|---|---|
   | **computed** — from traces, a propagation, any float arithmetic | a **relative tolerance** | a bare `> 0` admits exact zeros sitting at `+/-1e-17` and the ratio is noise. Upstream: a spurious `eps_r = 1.078` on an ensemble whose true value is exactly `0` |
   | **closed form** | an **exact-zero test** | a relative tolerance *rejects genuine support* once the reference's dynamic range drops below it, and then under-reports |

   **Every mask has two walls, and the gap between them is not a property of
   the mask.** The **support-set wall** is the `n` at which the mask first drops
   a state the reference genuinely supports. The **answer wall** is the `n` at
   which it drops **the argmax**, and it is the one that changes a number.
   **What sets the gap between them is which coordinate the reference is indexed
   by, and the gap collapses to zero whenever the mask's cut quantity and the
   argmax's identity are the same object.**

   *Per-label reference, `SUPPORT_TOL` — the two walls coincide, and there is no
   margin.* On a
   per-label `pi`, the argmax of a row's ratio **is that row's own home label**,
   and `SUPPORT_TOL` cuts on `pi(a)/pi_max` — **the same quantity**. The mask
   therefore reaches the argmax at the instant it reaches the support set.
   Measured on `kernels.haar_kernel(n, 3, 'mixed')`:

   | reference | mask | support-set wall | **answer wall** |
   |---|---|---|---|
   | **per-label** `pi(a)` | `SUPPORT_TOL` | **15** | **15** |

   Generic, not a coincidence of one `(q, tol)`: scaling the tolerance, mixed is
   **exactly equal** at every `(q, tol)`, and same-sign **exactly one larger**,
   by parity. **Ratio `1.00`–`1.13`, not four to five.** At `n = 15` the
   `h = 14` row's own argmax is deleted and its `eps_r` falls
   `2.2648e13 -> 2.4511e10` — **924x low** — with the outer max over rows `9.08x`
   low, rising to `57.8x` at `T = 16`.

   **The scope of that row, since scope is the whole lesson of this item:**
   `q in {2,3,4}`, `n <= 15`, `T <= 16`, two layer rules, **one query row per
   weight** — not all `2^n` rows, no `q >= 5`, no brickwork even depth, no
   lumped or class reference at `q = 3`. And the coincidence argument is about
   **this mask**: `SUPPORT_TOL` is the one whose cut quantity is literally
   `pi(a)/pi_max`. **Do not extend the row to `Pi > 0` or `Pi > 1e-300` on a
   per-label reference** — those cut on absolute magnitude, which is a different
   object from the ratio the argmax is selected by, so the collapse has to be
   re-argued or re-measured rather than inherited. Extending it is the same move
   this item exists to stop.

   *Class-mass reference — the walls do separate, by a factor of four to five.*
   Bisected on `graphs/complete`, `h = 0`, `T = 1`, same-sign / mixed. Here the
   reference is indexed by **class**: the mask cuts on class mass while the
   argmax is a class, so the cut quantity and the argmax's identity are
   different objects and a mask can discard light classes for a long time before
   it reaches the heavy one.

   | reference | mask | support-set wall | **answer wall** |
   |---|---|---|---|
   | **class-mass** `Pi(C)` | `Pi > 1e-12 * Pi.max()` (`SUPPORT_TOL`) | 24 / 25 | 105 / 105 |
   | | `Pi > 1e-300` | 504 / 504 | 2404 / 2402 |
   | | `Pi > 0` | 544 / 543 | **2593 / 2591** |
   | | `isfinite(log Pi)` | none | none |

   **And do not carry that separation's stated reason either.** The
   measurement's own docstring explains it by calling the home class "the
   smallest in the row", which its own two numbers refute: the home class is
   `10^-2.266` at `n = 24` while the row's lightest class is `10^-13.717`. The
   `24 -> 105` is a measured fact about that reference's tail; the mechanism
   offered for it is not established.

   **So say which wall you mean every time you quote one — and say which
   coordinate the reference is indexed by, because the ratio between the walls
   does not survive a change of coordinate.** The version of this table
   installed here on the morning of 2026-08-30 put a class-reference wall and a
   label-reference wall in one column and concluded there was a factor of four
   in hand where there is none. Both numbers in it were true; the comparison was
   not. Item 6's `pi(argmax)/pi_max` is the **answer**-wall coordinate; on a
   per-label reference it is *also* the support-set coordinate, which is exactly
   why the two walls meet there — so the `n = 26 / 27 / 15` below are **both**
   walls, not the earlier of two.

   *Second question — is that test still meaningful here.* **A closed form
   evaluated where its own nonzero values underflow is a third case, not a
   variant of either row of the provenance table, and that table sends you
   confidently into the wrong one.** Below the float64 floor the closed form returns exact `0` for
   states it genuinely supports, so the exact-zero test — right for a closed
   form in general — begins discarding real support: on `graphs/complete`, from
   `n = 544`. **Provenance does not expire; the test it selects does.** Check
   the reference's smallest nonzero value against `1e-308` before you trust
   either row of it.

   **The branch, where it does expire:** evaluate the reference in log space and
   take support **structurally** — from the arithmetic that produced the value,
   not from a threshold on the value. **Do not reach for log space to buy
   reach. It does not buy reach.** On the answer axis the plain exact-zero mask
   goes *further* — `2593` against the log route's refusal at `n = 2471`. The
   argument for log space is that **it is the only one of the four that raises
   instead of returning a plausible number**: underflowed, the ratio comes back
   `1.000e+00` against a true `10^312` — stable, reproducible, and exactly item
   6's tolerance-shaped lie in another costume. **A route that raises at `2471`
   beats a route that lies at `2594`**, and that is the whole case; anyone who
   argued reach argued something false.

   **Both halves of the provenance table have now been the live bug, in that
   order.** The second one is
   `SUPPORT_TOL` masking with `H > SUPPORT_TOL * max(H, axis=1)`: the tolerance
   is relative to the **row max**, but what it has to clear is the reference's
   own **dynamic range** `pi_min/pi_max` — `3^-n` (same-sign, `q=2`), `3^-(n-1)`
   (mixed, `q=2`), `8^-(n-1)` (mixed, `q=3`). Genuine support therefore starts
   being discarded — at `n = 26 / 27 / **15**`, and **`q=3` mixed at `n = 15` is
   inside a route's reach and inside a stated fitted box.** **Its answer wall
   has now been measured and is the same `n = 15`** — this is a per-label
   reference, so by the paragraph above the two walls had to coincide. There is
   no margin here and there never was one; "the answer wall is later" was never
   available as a defence of `n = 15`. It drops the
   smallest-`pi` labels, which are exactly where `K/H` is largest — so the max is
   taken over a set excluding its own argmax. **It under-reports**, which is the
   direction that manufactures a design certificate, and it does so plausibly:
   `924x` low on the `h = 14` row, `9.08x` on the outer max, `57.8x` by `T = 16`.

   **The positive gate, which is provenance-independent and is the thing to
   write:** assert `support.sum(axis=1)` equals the known class size — `2^(n-1)`
   same-sign, `2^n - 1` mixed. `O(2^n)`, one line, and it fails loudly at **any**
   `n` rather than only above the size where the tolerance starts biting.

   > **Read this item as a decision, not as a paragraph.** Its earlier form
   > stated the relative-tolerance rule and the closed-forms-are-safe rider in
   > one block, and an agent took the right rule from the wrong half of it and
   > **manufactured three false results, one of them a refutation of the very
   > claim he had been sent to test.** The information was present and the
   > decision was somewhere else. Where a rule has a precondition, the
   > precondition belongs where the rule is *applied*.

   **And note where each defect is invisible.** The relative-tolerance bug shows
   only above `n ~ 15`–`27`, which is above where the dense route is gated — it
   is masked precisely in the range where anything checks it. That is the
   argument for the count assertion rather than for a better tolerance.

3. **Class multiplicities.** Any lumped or symmetry-reduced route reports
   numbers wrong by the class multiplicities if you forget them — **and wrong
   plausibly.** This is the most dangerous item on the list, because
   symmetry reduction is exactly what Phase 1.3 does to reach large `n`. A
   reduced-route number that merely looks reasonable has not been checked.

   **The guard is detailed balance**, and it is the guard because it is the one
   measured to fire: `1.5e-1` on a dropped `C(n-1,w)` where the normalisation
   check missed the same drop at `3.3e-16` — though **that miss is not evidence
   against normalisation checks in general**: the check that missed computes the
   distance from `1` of a vector it normalised two lines earlier, so it could
   only ever return round-off (§C). **Two things that are *not* guards.**
   The direction is not — **and neither is the retraction of the direction,
   which is the half that kept regenerating.** "Dropping `m(C)` always
   under-reports" was withdrawn on counterexamples, and the withdrawal was
   itself unqualified: **the phrase names two different corruptions, and they
   move the TVD in opposite directions.** Measured on `perfect_matching`'s pair
   chain, `q = 2`, same-sign, `T = 4`, every query row, `n = 4, 6, 8`:

   | the corruption | ratio to truth | direction |
   |---|---|---|
   | **density coordinates** — per-representative values summed with no reweighting, every class term divided by `m(C)` | `0.155`–`0.762` | **under**, 21/21 |
   | **mass coordinates** — `m` dropped from the reference only, then renormalised | `4.0`–`31.5` | **over**, 21/21 |

   The two differ by exactly `m(C)`, and the termwise proof in
   `convergence_reductions.tex` `rem:onesided` is **correct for the first**
   (`|P - Pi|/m <= |P - Pi|`, since `m >= 1`) while **every counterexample that
   withdrew it was the second.** Both sides were locally right. So the usable
   statement is neither the bare claim nor its bare denial: **the direction is a
   property of which corruption, and a claim about a direction that does not
   name its coordinate is not yet a claim.** Do not reach for it as a guard in
   either direction; the guard is detailed balance.

   > **This is the third density-vs-mass collapse in this item's history** —
   > the normalisation sum's coordinate above, this direction claim, and the
   > walls of item 2 — and they are one failure with three faces. **A
   > multiplicity is a change of coordinates, so any statement about a lumped
   > quantity that does not say which coordinate it is in has a free factor of
   > `m(C)` in it.** That is enough to flip a sign, move a wall, or make a clean
   > route fail its own check. Name the coordinate in the same sentence as the
   > quantity, every time.

   And a one-sided assertion is not a guard either, **for a reason that needs no
   direction at all**: the `chi^2` bridge is Cauchy–Schwarz between two
   quantities formed from the **same `(P, Pi)` pair**, so it holds for every
   normalised `Pi > 0` and never uses the fact that `Pi` is the *correct*
   reference. Corrupt `Pi` and both sides move together. Measured on the
   **over**-reporting corruption at `n = 8` — where a direction argument gives
   the wrong sign — it passes at every `h` and every `T in {2,4,8}`, 27 of 27
   (§C, where this is one reason with the wrong-reference-row case).

   **Run the normalisation sum beside it — and get its coordinate right before
   you write it down, because `m(C)` belongs in that sum exactly once.**
   `sum_C m(C) P[C] = 1` is the form for a route carrying a **per-representative**
   mass. A route already in **class-mass** coordinates has the multiplicity in
   the state, and the form there is `sum_C P[C] = 1`. In
   `families/perfect_matching/lumped.py` the reference is
   `Pi[C] = m(C) pi(j+k)` and `m` appears nowhere else in the pipeline by
   design, so it is the second case — and `sum_C m(C) P[C]` counts the
   multiplicity twice: measured, the **clean** route returns **13.57**. Name
   your route's coordinate first; the check is worthless in the other one and
   fails on correct data.

   **Take it on the propagated mass, *before* the reprojection.** Taken there it
   fires at `8.0e-1` on all four lumping corruptions, including the one detailed
   balance is blind to; the two are complementary and neither dominates. **The
   reason the placement matters is now measured, and it is stronger than "the
   reprojection makes it green":** post-reprojection the quantity is an
   **identity**,

   ```
   sum_C P[C] - 1  ==  (sum_C Pi[C] - 1) * (1 - <Pi, u>)      verified to 3.3e-16
   ```

   — the *reference's* normalisation error times a scalar. It therefore carries
   **zero information about the propagated state** and is inert exactly when the
   guard above it passes. On the corruption §C calls the decisive one it reads
   `1.0000000000000000` at every depth. That, and not a placement subtlety,
   is what `3.3e-16` was measuring (§C, which also had the two families
   confused).

   **Write *both* forms of it. They are not one guard under two normalisations,
   and each is the only one above tolerance in a regime the other misses.**

   ```
   abs = max_T |<Pi, u_T>|                 rel = max_T |<Pi, u_T>| / max|u_T|
   ```

   `abs` keeps the full `1/Pi[start]` amplification over the stationarity
   residual's `Pi.max()`-relative one — it fires at `1.0e-6` on a planted
   deviation of that size where `rel` reads `7.0e-13` and never fires — but it
   **expires with the deviation it is watching**: `8.0e-1` at `T = 1`, under
   `1e-12` from `T = 49`, so a route reading only deep depths watches a live
   corruption go quiet. `rel` is **flat in depth** — `4.5e-16` clean against
   `1.8e-1`–`8.6e-1` corrupted over `T = 1..80`, and still firing at `1.2e-11`
   at `T = 120` where `abs` has decayed to `1.8e-15` — but it gives back part of
   the amplification and so misses the small planted case. **Assert both**, each
   as a max over the depths you ran rather than per depth, against **one**
   tolerance: the drift is not a new property, it is the reference's
   normalisation and stationarity read in a different norm, so a second constant
   would be a second opinion about the same thing.

   > **The general shape, because this is the second time it has come up in this
   > item alone: two forms of a check that differ by a normalisation are two
   > checks whenever the normaliser is itself a moving quantity.** `max|u|`
   > decays, so dividing by it converts an expiring check into a flat one and a
   > sensitive one into a blunter one. Ask which regime each form is blind in
   > before you keep only one — and if a report puts the two facts in adjacent
   > bullets without saying that, expect the next reader to pick one.

4. **The gauge is decided by conditioning, not by symmetry.** Two separate
   facts get collapsed into one wrong rule of thumb here, so take them apart.

   *True:* the moment operator is **not symmetric in the permutation basis**,
   even though it comes from a Hermitian operator, because that basis is
   non-orthogonal. *Does not follow:* "so never reach for a symmetric
   eigensolver." That is a statement about **that basis**, not about solver
   choice — and repeating it forbids, at small `n`, exactly the thing that is
   fastest there.

   Work in the Hadamard/domain-wall basis and you still choose between two
   gauges: the **stochastic** one (`K` itself, acting on functions) and the
   **symmetrised** one (`S = D^{1/2} K D^{-1/2}`, `D = diag(pi)`).
   Reversibility makes `S` real symmetric, so `eigh` is valid there *and*
   strictly faster — one diagonalisation yields every label at every depth,
   and depth-halving yields `T` depths for `T/2` matvecs.

   **What silently produces the wrong number is the conditioning, not the
   validity.** `cond(D^{1/2}) = sqrt(pi_max/pi_min) = e^O(n)`, fixed entirely
   by the sector's stationary measure with nothing about the architecture in
   it — `3^(n/2)` at `q = 2`, both sectors. Past the ceiling this implies, a
   dense solve in the symmetrised gauge **returns plausible noise in the tails
   rather than erroring**, and the tails are exactly where label amplitudes
   are read. Measured crossover for the perfect-matching shell chain:
   `N ~ 200`.

   **Do:** symmetrised gauge for small-`n` whole-family sweeps, and take the
   factor of two; stochastic gauge for anything that must reach large `n` or
   read a tail. **Measure** each family's crossover and assert it as a stated
   `n` ceiling on any route that symmetrises — do not compute it from the
   formula above, which is a worst-case bound over the whole spectrum and is
   wildly pessimistic in practice. A remembered ceiling is not a gate.

   **The one conditional item on this list:** symmetrising needs reversibility
   (assumption `A6`). That holds for one layer of every architecture here, but
   for a *product* of layers only when the layer word is a palindrome — so it
   is unavailable for brickwork at even depth.

5. **The mixed sector's all-ones row is not a row of the support measure.** The
   all-ones label is the identity Pauli, which the global twirl fixes, so its
   Haar reference is `delta_b`. A closed form returning the support measure
   there is wrong by exactly `1.0`. Not a weak-notion problem, but you will
   meet it the moment you go strong.

   **Include that row everywhere and assert it contributes `0` — do not exclude
   it.** In the pair max of `relative_strong` it contributes `|1 - 1| = 0` and
   is what makes the pair multiset agree with the generalized Choi spectrum. In
   a **row functional** it also contributes exactly zero with the correct
   reference, so including it changes no number — and that is the argument for
   including it, not against. **Excluding it means no row functional ever
   exercises the reference at the one label where a closed form is most likely
   to be wrong.** The upstream code says as much about itself: no production
   number ever saw the difference. Converting the exclusion into a standing
   assertion costs nothing and turns a masked case into a test — and the right
   moment to install it is while the implementation is still correct there.

6. **Carry the deviation, and reproject it every step. A route that skips the
   reprojection looks *better* behaved than a correct one.** This is the one
   item on the list whose failure mode passes the check that catches the
   others, so it is worth the space.

   **Scope: this item applies to routes that read a deviation — Phase 1
   onward.** It does not apply to Phase 0, which compares whole kernels
   entrywise: there is no single reference row to deviate from and no tail
   being read, so there is nothing to carry and nothing to reproject. Phase 0
   is **exempt, by construction rather than by dispensation.** Taken literally
   without this clause the item says to build the deviation gauge two phases
   early, and an Implementer already had to make that call unaided.

   *Carry the deviation.* Propagate `u = R_b/pi_b - 1` (or `w = R_b - pi` in
   the additive gauge), not `R_b`. Every notion reads `u` directly:
   `eps_r = max|u|`, `TVD = sum pi u^+`, and the diagonal entry is the
   multiplicative error the legacy routes already compute. The point is that
   the one subtraction against the reference happens **once, exactly, in the
   initial condition**, instead of once per depth against an already-decayed
   row. `R_b` and `pi` agree to `1e-12` by depth `~25`, so any functional of
   the deviation read off `R_b` is a catastrophic cancellation. Measured at
   `n=12`: the deviation route is clean from `1e6` down to `1.6e-12` at depth
   60, freezing at `~20 eps_mach` **independently of `n`**, against the direct
   route's `2^n eps_mach`, which dies near depth 35. That floor is what makes
   an amplitude fit possible at all.

   *Reproject every step.* Each gauge lives in a subspace the recursion
   preserves exactly and floating point does not.

   | gauge | carried | exact invariant | the one-line guard |
   |---|---|---|---|
   | additive | `w = R_b - pi` | `w . 1 = 0` | `w -= w.sum() * pi` |
   | ratio | `u = R_b/pi - 1` | `<pi, u> = 0` | `u -= pi.dot(u)` |

   Both are exact no-ops in exact arithmetic, which is why they get deleted as
   micro-optimisations. They are not no-ops in floating point: `pi` is itself
   known only to `eps_mach`, so each step injects an `O(eps_mach)` component
   along the stationary direction, and **that component is multiplied by
   `lambda = 1` every step — alone among the modes it never decays.** The
   trajectory contracts normally until the true deviation reaches the size of
   the injected component, then stops. Measured: it flattens around depth 30
   regardless of `n`.

   *Why no downstream check finds this.* The standing guard against a roundoff
   floor is **floor and plateau together** — that `notion(T)/lambda_1^T` is flat
   over a window — with the plateau treated as primary, because roundoff is not
   monotone in depth and can drift back *above* a bare floor while remaining
   pure noise (at `n=4`, depth 90, a fitted amplitude came back as `2.6e9` and
   passed a floor check). A roundoff floor is noisy, so the plateau test fails
   on it and the check works. **An un-projected stationary component is a clean
   constant** — one eigenvector times one coefficient — so the curve flattens
   smoothly and the plateau test *passes*.

   > **A too-clean plateau is a symptom, not a reassurance.** Where you expect
   > the floor to look like noise and it looks like a constant instead, suspect
   > a surviving stationary component before you believe the number.

   The guard has to be the projection itself. And note the two readings that
   are invalid anywhere below the floor: **argmax labels and tie counts.** Every
   class ties at roundoff, so a tie count read below the floor reports "all
   classes are optimal" and a bare `argmax` reports index order as a finding.
   Report a tie count beside every argmax and gate on the floor, on the
   plateau, **and on the third gate below.**

   **Third gate: every row that can still move must still be moving. Floor and
   plateau are gates on the CURVE; this one is a gate on the ARRAY the argmax
   is taken over, and neither of the first two sees it.** A sweep that stops
   each row at its own stopping criterion and then holds it constant produces a
   **padded** array. Every row in it looks like a perfectly clean plateau —
   because it is a literal constant — so the plateau test does not merely miss
   this, it **certifies** it. Past the shallowest row's stopping depth the
   argmax is comparing live values against frozen ones, and the frozen ones win
   by not decaying.

   **Measured, and it is the whole of registry entry `WC8`.** On
   `graphs/complete`, `phase1.sweep_n` stops each row at `eps_r < 1e-5` and
   pads. The mixed-sector additive argmax was then read at the depth where
   `eps_r = 1e-2` — `T ~ n^2` there — and the frozen light rows overtook the
   live heavy one, producing a spurious **light-weight** argmax law with a
   plausible shape. Against the unpadded truth at the same depths it is wrong by
   **`5.29e3`, `9.81e3`, `2.53e4`** at `n = 20, 24, 32`. The true answer is the
   heaviest query weight `h = n - 1` — the same one the relative readout picks —
   at every depth from `T = 2`, `q = 2` and `q = 3`, `n = 4..64`. **The
   direction of the error is the tell and it generalises: padding freezes the
   rows that decay fastest, so a padded argmax drifts toward whichever labels
   converge soonest**, which is the opposite end of the weight range from the
   answer. (The withdrawn law itself is registered as `WC8`; it is not restated
   here, deliberately.)

   > **Two riders, and both are about how the failure presented.**
   >
   > - **The depth came from another notion's curve.** `eps_r = 1e-2` is a
   >   `relative_weak` depth; the array's validity window is a property of the
   >   *additive* rows. **An argmax read at a depth past where some of its own
   >   rows stopped is not an argmax** — carry each readout's validity depth
   >   with that readout, never borrow one.
   > - **The tell was recorded in the same array and read as physics.** The tie
   >   counts ran `1, 2, 6, 11, ... 55` at `n = 64`. That is this item's floor
   >   gate firing — ties multiplying as rows freeze — and it was read as
   >   structure in the label. **A tie count that grows with `n` at fixed
   >   depth is a gate report, not a finding.**

   The mechanical form: record, alongside the sweep, **the depth to which every
   row that can move is still live**, and have the argmax reader return
   `INVALID` past it rather than a number. `graphs/complete` carries this as
   `argmax_valid_to_T` and `graphs/cycle` as a per-readout validity depth; a
   padded array without such a field cannot be gated after the fact, because
   padding is not recoverable from the values.

   **Report where the max was attained *in the reference measure*, not only which
   label attained it.** One number does it:

   ```
   pi(argmax) / pi_max
   ```

   **A label is an identifier; this is the coordinate that says whether the
   number is trustworthy**, and three separate hazards in this document read off
   it and nothing else. Deep in the tail of `pi`, the amplitude is ill-conditioned
   (§0.3: an `L2`-accurate eigenvector pins it only to `2 eta / sqrt(sigma)`); the
   support mask may have discarded the argmax's own neighbourhood before the max
   was taken — **this ratio is the coordinate that locates you against item 2's
   *answer* wall, the one of that item's two walls that changes a number** — and
   on a per-label reference it is the very quantity the mask cuts on, so there
   the two walls are the same `n` and this ratio locates you against both; and
   the floor arrives there first. Quoting the label alone
   hides all three, and the reader cannot recover the ratio from the label without
   redoing the run.

   > **A constant that equals a tolerance is a bug.** If a reported max sits at
   > your `SUPPORT_TOL`, your floor, or `eps_mach` times something, you are
   > reading the tolerance and not the physics — and it will look like a clean,
   > stable, reproducible number while you do. This is the same shape as the
   > too-clean plateau above: **stability is not evidence when the thing you are
   > stable at is a parameter you chose.**

   *The conditional part:* the deviation recursion `u -> Mu` in the **ratio**
   gauge uses reversibility (`A6`), so it is unavailable for brickwork at even
   depth, the same restriction as item 4. The **additive** gauge is not
   conditional — `w_{t+1} = w_t K` follows from `pi K = pi` alone — so that is
   the gauge to carry where `A6` fails.

   **But do not read the `A6` clause as the only reason to prefer the additive
   gauge, because on a reversible family it points the wrong way.** `A6` holds at
   every depth on `graphs/path`, so that argument was unavailable there and the
   ratio gauge looked licensed. The second reason is unconditional and is about
   direction: **the ratio recursion acts on functions while `apply_layer` carries
   rows**, so reaching for it means writing a transposed applier — item 1's
   error, which on that family is invisible at **exactly `0.00e+00`** on every
   diagonal readout. *"Reaching for the conditionally-licensed gauge and writing
   a new applier to use it would have traded a real assumption for a silent
   bug."* Deriving the function-direction step from reversibility gives
   `Ku = ((pi*u)K)/pi` — this gauge plus a multiply-and-divide by `pi` every
   step, strictly worse.

7. **Eigenvalue indexing — the gap is `lambda_1`, not `lambda_2`.** This
   document is on `theory/`'s convention throughout
   (`convergence_notions.tex` §1). Within **one ergodic class of one sector**,
   order the spectrum by decreasing modulus

   ```
   1 = lambda_0 >= lambda_1 >= lambda_2 >= ...
   ```

   so `lambda_0` is the Haar mode, **the non-unit spectrum is indexed from 1**,
   and the spectral-gap deliverable is `lambda_1`. The eigenvector index
   matches — `u_0 = 1`, and every expansion in §0.3 runs over `i >= 1`. A
   Markov-chain textbook calls that same number `lambda_2`; we take the
   0-indexed one because it is the only indexing under which the eigenvalue
   index, the eigenvector index and the summation index of the reversible
   expansion agree, and because §0.3's spectral sum is written in it.

   So `lambda_2/lambda_1` is the **second** gap — the one that decides rank one
   (§0.3, §2.4) — and `lambda_1/lambda_0` is not a quantity anyone wants.

   *The rider, and it is `A7`.* The first inequality is strict only **within a
   class**. Both sectors have two closed classes, so on the *unrestricted*
   kernel `lambda_1 = 1` and every gap statement is vacuous rather than wrong
   (§A G1, §2.4). **Index after you restrict, never before.**

   **An index is not a place to put a multiplicity. Report `(value,
   multiplicity)` pairs.** Both conventions list repeats separately, so the
   index tells you *where you are in the list* and says nothing about how many
   eigenvalues share that value — and writing `lambda_0 > lambda_1` smuggles in
   the claim that the unit eigenvalue is **simple**, which is a hypothesis
   (`A7`), not notation. That smuggling is not a one-off: **three live errors in
   this project have been multiplicity claims in index clothing** — the
   retracted cross-sector gap claim (§A G2), the rank rule (§0.3, §2.4), and the
   strictness above. Carry `mult` as a field beside every eigenvalue you report;
   it is free from the same eigensolve and it is the field that makes the
   hypothesis visible.

   **In prose, say "subdominant".** It is the one name no convention can
   invert, and it is what `shared/notions.py` already calls the function:
   `subdominant_modulus`.

   *Why this is a convention and not a footnote.* Both readings were live in
   this document at once, and they meet in §A G3's
   `g_out(1) = 1 - lambda_2/lambda_1`, which they evaluate to **`0.5854`** (this
   convention) and **`0.4533`** (textbook) at `perfect_matching` same-sign
   `n = 4` — **neither erroring, both plausible `O(1)` gaps.** The
   most-depended-upon number in the project had two readings and nothing in the
   output told them apart. That is the failure this item exists to prevent, and
   it is why the worked number travels with the formula in G3.

### 0.7 Normalization — settle it before you believe any slope

At least three different exponent conventions are in play across the source
material, and conflating them changes a slope by a factor of order `n`:

- the paper uses `lambda_i^s` with **`s` = circuit size, i.e. gate count**;
- the family asymptotics use `D(s) = A lambda_*^s` with **`T` = layers**;
- and one layer of a perfect-matching-style family is `n/2` gates.

**The gates-per-layer factor is a property of the layer rule, and it is
sometimes `1`.** For the `graphs/*` families the edge-averaged layer applies
**one gate**, so `s` and `T` coincide and there is nothing to reconcile. Read
the list above as "find your family's factor", not as "there is a factor of
order `n` somewhere" — on a one-gate layer rule a reader who assumes the latter
goes looking for a discrepancy that does not exist, and the danger is finding
one. Get the factor from the family's `LAYER_RULE`, not from the shape of the
first three bullets.

**Two facts live in this section that three other sections need. They are named
here so those sections can point at one statement rather than each carrying half
of it** — that split is exactly how §1.2 came to be missing a caveat this section
had already written down.

**(N1) For an alternating family the depth unit is the PERIOD, not the layer.**
Anything read per layer on such a family oscillates with depth parity, and the
oscillation is not small. Measured on `brickwork/open_boundary`:

| read | per layer | per period |
|---|---|---|
| `eps_r/Err` spread (reading 2 below) | `4.3e-1` down to `8.9e-2` | `1.2e-16, 4.5e-5, 9.4e-4, 2.8e-3, 1.1e-2` |
| local rate `rho(T)` (§2.4) | spread `4.9e-1` down to `9.4e-2` | spread `2.0e-13` to `3.2e-3` |
| depth-to-reach | sawtooth bias up to **`0.71` layers** | — |

**The sawtooth is the dangerous one**, because `0.71` layers is the currency this
document judges residuals in — the calibration family quotes `-0.004` and `+1.2`
layers — so a per-layer read of depth-to-reach on an alternating family
manufactures a modelling residual out of a depth convention. **Read per period,
everywhere.**

**(N2) Has `lambda_1` stopped moving with `n`?** Several checks below and in §1.2
compare quantities across `n` and are valid only once it has. Where it has not,
consecutive `eps` decades' slopes **must** differ by
`ln(10) * d/d ln n [ 1 / ln(1/lambda_1) ]` — that is a prediction, not a failure,
and a check that assumes otherwise has **no valid instance** rather than a loose
one. Affected: reading 3 below, and §1.2, which now carries it as its third
branch.

**Both of these are properties of a *cell*, not of a family, and that is what
makes them actionable.** `brickwork/*`'s two cells differ in one property and
separate them cleanly: every number in (N1) is **open-boundary**, and on
`brickwork/periodic_boundary` the depth-to-reach sawtooth is **exactly `0.0`**.
**"This check fails on this class of cell" is an instruction; "this check is
unreliable" is not.** When you find a check misbehaving, look for the
neighbouring cell that differs in one property before you write the finding —
that is what turned three brickwork defects into three open-boundary defects.

The readout also differs by notion, and this changes the functional form rather
than a constant. **Write the depth arguments out — the two readouts are not
evaluated at the same one:**

```
one-parameter family:   D(s) = A lambda_*^s

relative:               eps_r(t) = e^{D(t)}  - 1
additive/measurable:    Err(T)   = erf( sqrt( D(2T) / 2 ) / 2 )
```

> **The `l1` (row) readout at depth `T` reads the family at depth `2T`.**
> Writing the two at a common argument is the available mistake, and it gives
> the pointwise-ratio notion **twice its true decay rate**. The doubling is not
> a convention: it is the `chi^2` identity of §C Phase 1b —
> `chi^2_b(T) = K^{2T}(b,b)/pi(b) - 1` — so getting it wrong changes an
> asymptotic form, not a constant.

Consequently **both readouts decay at the same rate and the whole separation
between them is in the amplitude**:

```
eps_r(t) ~ A lambda_*^t          Err(T) ~ sqrt(A / 2 pi) lambda_*^T
```

> **`Err` here is `max_b TVD`. §C's deliverable `eps_a` is `2 max_b TVD`. They
> are not the same symbol and this document has used them as though they were.**
> Every formula in this section is written on `Err`; every formula in §C is
> written on `eps_a`; the factor between them is exactly `2` and it reaches a
> reported number. **Write which one you are in beside any ratio you quote**, and
> convert at the point of use rather than at the point of definition:
>
> ```
> eps_r / Err    =  sqrt(2 pi A)          the half (TVD) normalisation
> eps_r / eps_a  =  sqrt(2 pi A) / 2      §C's normalisation
> ```
>
> Two families have now measured this and **they agree with each other** —
> `perfect_matching` reported `eps_r/Err` and `graphs/complete` reported
> `eps_r/eps_a`, and the factor `2` between their headline numbers was the
> symbol, not the physics. The same trap is recorded family-side: naively
> inverting `eps_a = 2 erf(...)` doubles every prefactor and reads as a
> modelling error.

**The 30-second self-check — three readings, and none of them is "compare a
slope to a predicted constant".** Take your exact curve at the largest `n` you
have, over the depths where the error runs between about `1e-3` and `1e-1`
(above §0.6 item 6's floor, below the pre-asymptotic knee).

> **Read these with the premise that the untrustworthy part is the *diagnosis*,
> not the measurement.** Every one of the three has now been run on a family it
> was wrong about, and in each case the number was right and the branch the
> reader was sent down was not: reading 2 has been tilted by a depth *parity*
> while its stated branch names the depth *unit*; reading 3 had no valid instance
> on four of seven cells; and reading 2's predicted level was off by a factor of
> `2` that was a symbol collision inside this document. **Each reading below
> therefore carries what else can tilt it.** Where a reading disagrees with its
> prediction, work down that list before touching a convention — and if the
> disagreement is a clean small integer, suspect a definition first.

1. **Both readouts have depth slope `ln lambda_*` — one power, not two.** Fit
   `ln eps_r` and `ln Err` against `T` separately; both come out at
   `ln lambda_*`. *Measured on `graphs/complete`: both to six decimals at
   `n = 8..128`.* This reading is clean on every family that has run it.
2. **`eps_r / Err` is flat in `T`**, at `sqrt(2 pi A)` — or `sqrt(2 pi A)/2` if
   what you divided by was `eps_a`. It needs no independent value of `lambda_*`,
   which is what makes it cheap. **Three things tilt it, and the depth unit is
   only one:**

   - **the depth *parity*.** On an alternating family, read per layer, this
     reading tilts even when the unit is right — `brickwork/open_boundary`
     spreads `4.3e-1` down to `8.9e-2` per layer against
     `1.2e-16, 4.5e-5, 9.4e-4, 2.8e-3, 1.1e-2` **restricted to one parity**.
     (N1). **Restrict to one parity before you conclude anything**; the old text
     here said a mis-set depth unit tilts it "and nothing else does", which sent
     a reader to correct a convention that was right.
   - **the normalisation.** `Err` against `eps_a` is a factor of `2` and it is a
     collision inside this document, not a property of your family — measured on
     `graphs/complete`, level `12.4476` against a predicted `24.7624`, ratio
     `0.5256, 0.5103, 0.5053, 0.5036, 0.5027` over `n = 16..128`, converging to
     `1/2` like `O(1/n)`, while the *shape* was flat in `T` to `7.2e-9`.
   - **the depth unit**, the original reason.

   **So read the flatness as the check and the level as a second, weaker
   reading.** The shape has been right on every family that has run it; the level
   has been wrong twice, both times for reasons that were not the family's.
3. **Take the depth-to-reach *difference*, not the ratio of slopes.** With
   `g = ln(1/lambda_*)` common to both readouts,

   ```
   [ T_rel(eps) - T_add(eps) ] * g  =  ln( eps_r / <the additive quantity you used> )
   ```

   **exactly, at every `n`, with no condition on `lambda_*` and no dependence on
   `eps`.** `g` cancels because it is the same `g`. Run it at three `eps` and the
   three answers must agree — *measured on `graphs/complete` at `n = 128`:
   `2.522093, 2.521526, 2.521525` at `eps = 1e-3, 1e-6, 1e-9`* — and then compare
   the common value against `ln(sqrt(2 pi A)/2)`: residual `+0.0500, +0.0204,
   +0.0105, +0.0053` at `n = 16..128`, clean `O(1/n)`. Being `eps`-free it also
   settles reading 2's factor without any argument about conventions.

> **What reading 3 replaces, and why the old form was worse than loose.** It used
> to say the two depth-to-reach **slopes** `dT/d ln n` stand in the ratio exactly
> `2`, hedged as "a convergence diagnostic rather than an identity at finite
> `n`". **That hedge is wrong in kind, not in degree.** Writing
> `T_eps(n) = [C(n) + ln(1/eps)] / g(n)` with `C = ln A`,
>
> ```
> dT/d ln n  =  (dC/d ln n)/g  +  (C + ln(1/eps)) * d(1/g)/d ln n
> ```
>
> and the predicted `2` comes from the **first term alone** — it needs `lambda_*`
> to have stopped moving with `n`, which is **(N2)** above and is the same
> condition §1.2's third branch turns on. On a **one-gate-per-layer** family
> `g ~ 1.2/n`,
> so `d(1/g)/d ln n ~ n/1.2` and the second term never stops dominating **at any
> `n`**. Measured on `graphs/complete`, the ratio drifts *up* — `1.338, 1.239,
> 1.273, 1.300, 1.313` — never toward `2`; the two-term expression predicts
> `1.388` against `1.313`, and `1.211` against `1.180` at `eps = 1e-6`. **So the
> ratio form has no valid instance on the four `graphs/*` cells**, and an
> implementer who ran it and reported the drift would be reporting a convention
> bug that does not exist — the exact failure this section was written to
> prevent, arriving inside this section's own check. **A check that manufactures
> the error it screens for is worse than no check**, because it spends the
> credibility of whoever ran it. The difference form has no such condition, which
> is why it is now the reading and the ratio is the footnote.

Measured on `perfect_matching`: predicted against measured `c = 11.76, 20.78`
vs `11.54, 20.60`, and `eps_r/Err = sqrt(2 pi A) = 28.92, 51.64` vs
`29.46, 52.05` — all `1`–`2%` and improving with `n`, with nothing fitted, **in
the `Err = max_b TVD` normalisation.**

**What this replaces, and the general rule is worth more than the factor of
two.** An earlier form of this check gave `eps_r ~ D` and `Err = erf(...)` *with
the same `D = A lambda_*^{2t}` in both*, and told you to expect
`ln eps_r` to have slope `2 ln lambda_*`. Run against a **correct** `eps_r`
curve it reports a clean factor of `2` and sends you to fix a convention that is
not broken. On PM at `n = 64` and `n = 200`, `eps_r/D` moves by three orders of
magnitude over `T = 12 -> 20` while `eps_r/sqrt(D)` is constant to `0.3%`.

> **A self-check whose failure branch is "your convention is wrong" is dangerous
> exactly when its own prediction is wrong** — that branch is always available
> and always plausible, so the check cannot distinguish its own error from
> yours. **If a slope comes out a clean multiple of a prediction, check the
> prediction before touching the convention.** A clean factor is evidence about
> the *pair*, and the half of the pair you wrote yesterday is not automatically
> the reliable one.

### 0.8 Right number, wrong use — five failures no step can catch

§0.6 is about **getting a number wrong**. This section is about **getting a
number right and then using it wrong**: a correct measurement quoted against the
wrong readout, a correct value under a stale provenance label, a correct check
that was never shown able to fail. No step's `If it fails:` branch can catch any
of these, because in every one of them the step *succeeded*.

Each has been made more than once in this project, in more than one place, by
people who had the right facts in front of them. They are here rather than in the
steps because patching them per step is what let them recur.

**1. The reduction's assumptions are not the scheme's assumptions. Check the
list for the thing you are actually doing.**

Every notion has *two* assumption lists and they are routinely different:

- what licenses **evaluating the quantity** — the reduction from the definition
  to something computable;
- what licenses **the approximation scheme on top of it** — the spectral
  expansion, the truncation, the amplitude.

The second is usually longer. `anticoncentration` is the widest case:
*evaluating* it needs `A5` and `A3` and nothing else, so the exact number is
computable at even brickwork depth — while the *scheme* needs `A2`, `A6`, `A7`
and `A1''`, three of which are unavailable there. **"This notion is available
here" and "this playbook is available here" are different sentences.** The table
at the head of §A–D is the scheme's list; a reduction's list belongs to
`convergence_reductions.tex` and does not license anything in this document.

The same confusion has a second form, which is how it usually presents: **a
figure measured on one readout quoted against another.** A `3.9e5` blow-up
measured on the strong *additive* error says nothing about a quadratic readout,
where the same mistruncation is merely loose. **Carry the readout with the
number, always** — the readout is part of the measurement, not context for it.

Three sightings so far, in §B, §C and §0.3. If you are about to write a number or
an availability claim, name the scheme and the readout it belongs to in the same
sentence.

**2. Provenance labels drift more easily than the numbers they label.**

A wrong number usually looks wrong. A number that is nearly right under a label
that is wrong looks fine forever, and then gets used as certification. This
project has now done it in both directions: a `float64` measurement cited as
exact confirmation (the finding that started the fact-check), and exact-arithmetic
values replaced by their near-identical `float64` neighbours while keeping the
"exact rational arithmetic" label (§0.3's gap table). In both cases the digits
were close enough that no consistency check could fire.

**So: re-check the label whenever you touch the number, and re-check the number
whenever you touch the label.** They decay independently. And when a number
carries a provenance strong enough to certify something — `[VERIFIED]`, exact
arithmetic, a proof — spend the extra second: that label is the entire reason
the number is being trusted, and it is the half nothing downstream tests.

**3. Every step's failure branch assumes the step *ran*. None of them assumes
the prerequisite does not exist.**

Read any `If it fails:` in this document and you will find it diagnosing a wrong
answer — a residual that grows, a subdominant eigenvalue of `1`, an estimate above the
truth. Every one presupposes that the thing you invoked exists and returned
something. **The first real failure reported against this playbook was not of
that kind:** Phase 0 says to gate against a shared route, and the shared module
it names did not exist.

That is not a defect in Phase 0 specifically; it is missing from every step.
So, as a standing rule:

> **A prerequisite that does not exist is a different failure from a
> prerequisite that returns the wrong thing, and it needs a different response.**
> A missing module, an unimported oracle, an absent reference file or a family
> that has not supplied its rank is **not** a diagnostic signal about the
> physics. Do not work around it, do not substitute a default, and do not read
> its absence as evidence of anything. **Report it as missing infrastructure and
> stop** — naming what was missing and which step wanted it. That report is the
> useful output, and it is useful precisely because nothing in the numbers can
> tell you the same thing.

**There is a third case, and it is the one that traps you.** The prerequisite
**exists, but not somewhere you are allowed to take it from** — the working
implementation lives in another family's folder. Every route out is forbidden by
a rule that is individually right: importing it is the cross-family dependency
the taxonomy exists to prevent; copying it is duplicated *infrastructure*, which
`CONVENTIONS.md` §9 forbids outright; and going without means reporting
compliance from arithmetic, which is the failure mode that produced the rule in
the first place. **Measured instance:** `shared/budget.py` did not exist and the
only working `120 s` in-process cap was `families/perfect_matching/cap.py`.

> **Do not pick the least-bad option. Report the three-way block and stop.** The
> response is the same as for a missing prerequisite, and for a sharper reason:
> the artifact existing in the wrong place is *evidence that it should be
> promoted*, and that is a decision above the step. Name the artifact, its
> current location, and the three rules that close the routes. A second family
> hitting the same wall is the strongest promotion signal the project gets, and
> it is only legible if the first one reported instead of quietly copying.

The corollary for whoever writes the next step: a step that names an artifact is
making a claim that the artifact exists **and is reachable from where the step
runs**, and it owes the reader a branch for each half.

**4. A gate that has never been seen to fail has not been shown to be a gate.
Break something on purpose.**

A check that passes tells you two things at once and does not distinguish them:
that the thing under test is right, or that the check is inert. A gate written
against a route that was correct all along has never once discriminated, and
"it passed" is equally consistent with a comparison of an object against
itself, a tolerance wide enough to admit anything, and a genuinely clean run.

**So feed every gate a deliberate corruption and confirm it rejects.** Do it at
the point the gate is written, not later: this is cheap while the harness is
open and never gets done afterwards. Two corruptions are already documented in
this repo, are family-independent, and are the right first pair — **the wrong
layer rule** (an edge-averaged mixture over the same edges, which is a
different ensemble on the same graph) and **a transposed applier**. Both were
caught when first tried, at `~15` lines. Phase 0b is where this document asks
for them.

This is the constructive half of the rule at §C Phase 1b: there, you *reason*
about which failures an assertion can catch by asking which way each moves the
two sides; here, you **demonstrate** it. Reasoning tells you a check should be
able to fire; only firing it tells you the wiring is connected. And it pays
twice — the corruption run measures the mechanism the check exists for, which
is how §0.6 item 1's blindness stopped being a claim and became `6.2e-1`
against `7.8e-16`.

**5. When a rule cannot be obeyed where you are, that is a scope question.
Record the exemption; never just skip it.**

Most rules in this document are stated flat, and a flat rule meets phases it
was not written for. §0.6 item 6 says to carry a deviation and reproject it —
Phase 0 has no reference row and reads no tail, so there is nothing to carry.
The rule is not being violated there; it does not apply. But the document said
so nowhere until someone had to decide alone, and the two failure modes around
that decision are both real: a literal reader builds the deviation gauge two
phases early, and a hurried one learns that rules here are optional.

**The action is the same either way: write the exemption down where the work
is, with the reason.** "Phase 0 is exempt from item 6: no reference row, no
tail" is a sentence in a docstring and it converts a silent skip into a
reviewable claim. Then say so upward, because a rule that needed an exemption
is a rule missing its scope, and the fix belongs in this document rather than in
each reader's judgement. Note which way this cuts: **an exemption you can state
in one clause is almost certainly real; one you cannot is almost certainly you
wanting to skip a step.**

---

## Phase 0 — before any family work

**Estimate the cost before you run anything** (rule 9, and it is a step here, not
only a rule). One line of arithmetic: state the size of the object, the number of
depths, and the sectors, and predict the wall time. The oracle's state is
`q^{4n}` float64 — `0.5 MB` at `n = 4, q = 2`, but `344 MB` at `n = 4, q = 3` and
`134 MB` at `n = 6, q = 2` — so its reach is short and reached suddenly. **Split
by sector before you run, not after**: sectors are independent, and one process
doing both is the easiest way to turn two passing jobs into one failing one. A
measured instance: both `n = 6` sectors in one process took `170 s` against the
`120 s` cap; separately they are `88.6 s` and `116.3 s`. Predict, then run. If
the prediction exceeds the cap, that is a result — report it rather than starting
the job. *(`CONVENTIONS.md` §4 assigns this to a `budget.py`. It does not exist
yet; do the arithmetic by hand and do not wait for it — §0.8 rule 3.)*

**Derive the prediction's call list from the stage list, mechanically. Do not
write it by hand.** Two agents on two families within one day printed a
prediction that covered a *different* stage from the one that blew the cap — one
modelled the gate plan while the teeth stage ran the oracle at `n = 6` (`134 MB`
per label against `0.5 MB` at `n = 4`); the other printed a prediction while a
gauge stage ran a general eigensolve at `n = 128, 256` and was killed at `600 s`.
The framing that generalises is the first implementer's: **"the prediction was
not wrong about what it modelled; it did not model the stage that blew the
cap."** No amount of care in the arithmetic catches that, because the arithmetic
was over the wrong set of runs. **Two sightings makes it a class, and the fix is
structural: enumerate the stages, then cost each one.**

**And do not transplant another family's cost constants.** `graphs/complete`'s
Phase 0 cost `26.3 s` against a predicted `7.9 s` — **`3.3x` low** — because a
per-twirl constant was carried over from `graphs/path` without re-measuring:
path's mixture is `n-1` edges, complete's is `C(n,2)`, and the per-twirl overhead
amortises differently. Harmless under a `600 s` cap and **not harmless at
`120 s`**. This is the same shape as every other cross-family transplant this
project has caught: what transferred had been fitted on the other family's
structure. **Re-measure the constant on your own family, or predict without it
and say the prediction is order-of-magnitude.**

**Say whether the measurement was taken under load.** A cap breach measured under
heavy contention may be the machine rather than the code — one suite measured at
load average `212` ran `138 s` against `~25 s` unloaded. A wall-time number
without a load figure beside it cannot be acted on.

**Do:** confirm the shared route reproduces the small-`n` exact oracle, on this
family, in the sector you are working, for all nine notions. **Then corrupt the
route deliberately and confirm the oracle rejects it** — see below; that half is
not optional and it is where the information is.

**Done when:** the generic route and the definitions-only oracle agree at small
`n`, **the gate has been shown able to fail**, and the kernel's assert-oracles
pass.

**The tolerance is not a constant — scale it.** Residuals here accumulate with
the size of the object, tracking `2^n * eps_mach`: measured `3.0e-15` at `n = 4`
and `1.9e-14` at `n = 6`, which extrapolates to `~9e-13` at `n = 12`. A fixed
`1e-12` therefore starts failing around `n = 12` **for reasons that are pure
accumulation and not a bug**, which is the worst kind of false alarm — it fires
exactly where you have stopped being able to check by hand. Use a small multiple
of `shared.notions.row_functional_floor(n) = 2^n * eps_mach`. It is the same
scale Phase 1.1's floor-and-plateau uses, and quoting one number in two phases is
the point.

**If it fails:** stop. Everything downstream inherits the error, and per §0.1 a
kernel bug corrupts all nine notions in a correlated way, so nothing later will
catch it. This is a shared-layer bug, not a family bug.

**If the shared route does not exist:** that is the other branch, and it is not
the one above (§0.8 rule 3). This step names `shared/` modules and an
independent-construction oracle; if the module this gate needs is absent, you
have **no gate**, not a failing gate. Do not proceed on the reasoning that
nothing has gone wrong yet. **Report which module was missing and which step
wanted it, and stop** — the report is the deliverable for that turn. The shared
layer is being built to a destination map (`CONVENTIONS.md` §3), so a module
named here may simply not have arrived; that is expected, and saying so is how
it gets prioritised.

### Phase 0b — give the gate teeth; corrupt the route on purpose

**This is the half of Phase 0 that produces information.** The comparison above
passing tells you the route is right *or* that the gate is inert, and it does not
distinguish them (§0.8 rule 4). Phase 0 is the only place a correlated
nine-notion bug is visible, so an unfired gate here is the one place in this
document where "it passed" is worth least.

**Do:** feed the same comparison two deliberate corruptions and confirm it
rejects both.

- **The wrong layer rule** — and this names a **shape**, not an instance: *the
  layer rule from a different cell of the grid, on the same connectivity.* Same
  graph, different ensemble; this is the mixture-vs-product distinction, and it
  is the corruption a taxonomy mistake would actually produce. **Which cell
  supplies it depends on your family, and you must pick one that is not your own
  rule.**
- **A transposed applier** — §0.6 item 1. On `brickwork/*` add the **wrong cycle
  phase** (`t0 = 1`), which is a second, independent mechanism for the same
  blindness and exists only there.

> **This step used to name "an edge-averaged mixture over the same edges" as
> *the* wrong layer rule. For every `graphs/*` family that is the CORRECT rule**,
> so the corruption was a no-op and the teeth stage **passed while testing
> nothing** — inert on four of seven cells, measured independently on three of
> them. A teeth stage failing to fire is the worst possible instance of the class
> it was written to fix. Four implementers each invented a working replacement
> unprompted, and **they are four different corruptions**, which is exactly why
> naming one was wrong:

| family | live wrong rule | caught, full kernel |
|---|---|---|
| `graphs/cycle` | `brickwork/periodic_boundary` | `1.7e-1`–`6.1e-1` (also on the diagonal) |
| `graphs/cycle` | `dropped_wraparound_edge` = `graphs/path` on `n` sites | `1.4e-1`–`3.4e-1` |
| `graphs/complete` | `uniform_random_matching` = `perfect_matching` | `2.8e-1`–`5.8e-1` (diagonal `1.0e-1`–`5.8e-1`) |
| `graphs/star` | **the sweep** — all `n-1` spokes as a sequential product in one layer | `5.3e-1`–`7.5e-1` |
| `brickwork/*` | `edge_averaged_same_edges` = `graphs/path` on the same edges | `2.7e-1`–`7.3e-1` (also on the diagonal) |

**`brickwork/*` is the confirming case**: there the originally-named instance is
live and catches correctly. It is not a fifth counterexample — it is the cell the
old wording was written from, which is how an instance got mistaken for a shape.

**The star's row is worth reading twice.** It had no same-connectivity grid cell
to borrow from — matching number 1, no such coordinate — so its substitute is the
gates-per-layer hazard of §0.7 instead. **When no other cell shares your
connectivity, the corruption still exists; it is just not a neighbour.**

> **A corruption need not be applicable at every `n`, and a teeth stage that
> assumes it is will silently skip.** A periodic brickwork is a proper 2-colouring
> of the ring's edges, which exists **only for even `n`** — so `graphs/cycle`'s
> first corruption runs at even `n` only, while its second has no such
> restriction. **Record the `n` range each corruption actually ran on**, beside
> the margin it caught by. A tooth that was skipped and a tooth that fired look
> identical in a green summary.

**Done when:** both are rejected, and **you have recorded the margin by which
each was caught, on the full kernel and on the diagonal alone.** The two columns
are the point, not decoration.

**Why both columns.** The transposed applier is caught by `6.2e-1` on the full
kernel and by `7.8e-16` on the diagonal — measured on `perfect_matching` at
`n = 4`, `q = 2`, `T = 4`. That second number is machine epsilon, and on three
other families the same column comes back **exactly `0.0`** (§0.6 item 1). **No
tolerance will ever catch a transposed applier on a diagonal readout**, on any
family, at any `n` — on most of the grid there is nothing to catch. So the
corruption run does not merely confirm the gate works; it measures the blindness
the gate exists to compensate for, and it converts §0.6 item 1 from a claim into
a number for your family.

**A corruption is per-cell AND per-gate, and the second half is newer. Both of
the standing corruptions above are inert against a diagonal-collapse gate, on
every family that has the collapse.** The gate in question asks whether the
pair max equals the diagonal max. Feed it the two corruptions and neither
moves it:

- **the wrong layer rule** — `graphs/complete`'s live instance is
  `uniform_random_matching`, and `perfect_matching`'s rule is PSD too, so it
  satisfies the collapse. The corruption swaps one collapsing kernel for
  another and the gate reports nothing. **Every wrong rule drawn from the five
  gate-rule folders has this problem against this gate** (§D).
- **the transposed applier** — the `pi`-symmetrised ratio matrix is *symmetric*
  under reversibility, so transposing moves the pair max by **exactly zero**,
  not by machine epsilon.

**So one corruption has three verdicts on one cell, and the readout is what
picks among them.** The transposed applier on `perfect_matching`, `n = 4`,
`q = 2`, `T = 4`: caught at `6.2e-1` on the full kernel, at `7.8e-16` on the
diagonal, and at exactly `0` against a collapse gate. **"This corruption is
live on my cell" is not a property of the corruption and the cell — it is a
property of the corruption, the cell, and the quantity you compare.** When you
add a gate, re-run the teeth stage *against that gate*; inheriting the margin
recorded for a different readout is inheriting a number about a different
experiment. If both standing corruptions come back inert, you need a third that
attacks what the gate actually reads — for a collapse gate, an ensemble whose
`Delta` is **not** PSD, which is what the constructed non-PCG witness is for.

**If a corruption is *not* caught:** the gate is inert and everything it has
certified is uncertified. Treat that exactly as a Phase 0 failure — stop — and
look first at whether the oracle shares something with the route that it should
not (§0.1: it may share the moment tensor and the minimal projectors, and
nothing built on them).

**Cost:** about 15 lines. **The harness is shared; the corruptions are not.** The
transposed applier is a property of the applier and every family inherits it
unchanged. The wrong layer rule is a property of *your* cell's position in the
grid, and the last agent to write it as inheritable produced a stage that passed
while testing nothing on four of seven cells. Write the harness once; **pick the
wrong rule per family, and record which cell you took it from.**

---

## Phase 1 — get exact data far enough out

The goal of this phase is **not** an approximation. It is a trustworthy exact
curve that reaches far enough in `n` for asymptotic behaviour to be visible.
No approximation is introduced anywhere in Phase 1.

### 1.1 Run the generic route; find how far it reaches

**Do:** run the general `2^n` route for this family across `n`, recording
depth-to-reach-`eps` for `eps` in `{1e-1, 1e-2, 1e-3}`. Order instances
cheapest-first and checkpoint, so a 120s window always yields rows.

**Done when:** you know the largest `n` reachable inside the cap, you have the
curve up to it, **and the curve has passed floor-and-plateau at every `n` you
keep** (§0.6 item 6). Exact data that has not passed that check is not exact
data, whatever the route is labelled — and the deep tail, which is where the
amplitude is read, is exactly the part the floor eats first. For orientation on
reach, the full `2^n` route gets to around `n ~ 12` (it exists to be obviously
correct, not fast); a lumped pair-chain route reaches `n ~ 40`; a specialised
`O(n)`-state chain reaches `n` in the thousands.

**A reach is not one number. State it per stage, and name the resource that
binds.** The orientation figures above are the *kernel* stage's, and the four
stages — kernel, depth loop, gap, readout — hit their walls at different `n`.
Three measured ways this has already misled:

- **The prefactor may not be `2^n`.** For `perfect_matching` the full route stops
  at `n = 8`, not `n ~ 12`, because the binding cost was the `(n-1)!!` matchings
  in the mixture (`10395` at `n = 12`), not the state space. Right mechanism,
  wrong number — and once a recursion removed the enumeration, the *kernel*
  became free while the **sweep** still died at `n = 12`.
- **The binding resource differs across the grid.** `brickwork/*`'s all-label
  route binds on **time** at `n = 13` while sitting comfortably inside memory;
  `graphs/path`, which shares its connectivity, binds on memory. **Do not carry
  "memory is the wall" across the layer-rule axis.**
- **There is a third resource and neither the cap nor the memory ceiling names
  it.** `graphs/star` raises on **float64 dynamic range** at `n ~ 512` — smallest
  positive reference mass `1.113e-308` — while `n = 448` finishes in `24 s` with
  the largest object `O(n^2)` doubles. That wall had been recorded as `n ~ 20`,
  off by `25x`, because a stopping point had been read as a reach.

**Distinguish a stopping point from a reach when you record one.** "This is where
I stopped" and "this is where it stops" are different claims and only the second
is reusable. **And where the wall is a support mask rather than a raise, say
which of its two walls you are quoting** — support-set or answer (§0.6 item 2) —
**and which coordinate the reference is indexed by**, because that is what
decides whether they differ at all. A reach statement means the **answer** wall;
on a class-mass reference it can sit a factor of five beyond the support-set
wall, and on a per-label reference the two are the same `n` and there is no
margin to quote.

**If the plateau looks *too* clean:** you are probably missing the
reprojection, not looking at a genuine floor — §0.6 item 6. Do not go on to 1.2
with it. A surviving stationary component is a clean constant, so the slopes in
1.2 will still fit, agree, and be wrong. *Measured demonstration, so this stops
being a warning:* `graphs/complete` at `n = 16`, same-sign — floor `5.6e-20`
**with** reprojection against `1.05e-15` without (a factor `19000`), and tail
flatness `1.38` with against **`0.00`** without. The un-reprojected tail is a
perfectly clean constant.

**Don't:** scan to large depth. At large `T` every notion is pure
`lambda_*^T` and tells you nothing new — the informative depths sit near the
crossing. Deep scans burn the budget for no information.

### 1.2 Ask whether the asymptotic regime has appeared

**Do:** plot depth-to-reach-`eps` against `ln n`, one curve per `eps`. Then check
the **spacing between the curves**, per `n`, against the eigenvalue.

**Done when: the `eps` curves are parallel with the spacing the eigenvalue
predicts.**

```
dT per decade  =  ln(10) / ln(1 / lambda_1)
```

with `lambda_1` taken from an **independent** source — an eigensolve, or better a
closed form. That independence is the point: it makes this a cross-check between
the curve and the operator rather than a self-consistency test on the curve.

**Quote it per decade, and check each decade separately.** A deviation confined
to the **shallow** decade (`1e-1 -> 1e-2`) **locates the elbow**; it is not a
failure and it is a diagnosis the old slope test could not make at all. A
deviation in the deep decade is a real disagreement.

**It holds identically on the additive readout**, with the same predicted
spacing — which is §0.7's "both readouts decay at the same rate and the whole
separation is in the amplitude", measured directly. Run both; agreement between
them is free evidence.

Measured, nothing fitted:

| family | `lambda_1` from | window | agreement |
|---|---|---|---|
| `graphs/star` | independent lumped eigensolve | `n = 16, 32, 128, 256, 448`: predicted `46.59, 95.44, 390.06, 783.02, 1372.48` against measured `46.37, 95.25, 389.31, 781.51, 1369.81` | **`0.19%`, flat in `n`** |
| `graphs/cycle` | its **closed form** — shares no code with the curve | deep decade `1e-2 -> 1e-3`, `n = 4, 7, 8, 9, 10`: `9.405, 27.695, 34.138, 40.577, 46.979` | **`-0.00%` at every `n`** |
| `graphs/cycle`, additive readout | same | same | within `0.03%` at every `n` |
| `graphs/cycle`, shallow decade | same | `n = 5, 6` | `-2.2%`, `-3.3%` — **the elbow, correctly located** |

**What this replaces, and why the replacement was not optional.** The criterion
here used to be *"the slopes `dT/d ln n` for the three `eps` values agree"*. That
is **unsatisfiable** on any family whose gap carries `n`-dependence, which is
four of seven cells:

- `T_reach` depends on `eps` through `ln(1/eps)/ln(1/lambda_1)`, so consecutive
  decades' slopes **must** differ by `ln(10) * d[1/ln(1/lambda_1)]/d ln n`. On
  `graphs/path` that is `5 ln 10 = 11.51` predicted against measured separations
  `11.83` and `11.88` — **and the spread grows with `n`.**
- **The old failure branch made it worse**, sending you to §1.3 to reach larger
  `n`, which on such a family is pure wasted work in the wrong direction.
- Three families hit this for three different reasons (`graphs/path`,
  `graphs/cycle`, `graphs/star`) before it was fixed.

**The new criterion reduces to the old one exactly when `lambda_1` is
`n`-independent** — the calibration family, whose measured slopes were
`0.543, 0.537, 0.534` against a predicted `0.5457` in one sector and
`2.679, 2.669, 2.662` against `2.6733` in the other, both better than `1%`. So
nothing is lost where the old test worked; it is recovered as a special case.

**Get the depth variable from the family's `LAYER_RULE` before you fit anything
in it** (§0.7, and this section and that one must agree — they did not). For a
**one-gate-per-layer** family the closed form is
`T_eps(n) = [ln A(n) + ln(1/eps)] / ln(1/lambda_1)` with
`ln(1/lambda_1) ~ 2(1-2c)/n`, so `T = Theta(n log n)` and `dT/d ln n` **grows
linearly in `n`** with an `eps`-dependent coefficient — measured `69.0 / 110.3 /
151.4` at `eps = 1e-1 / 1e-2 / 1e-3`. In those units nothing can converge. **The
variable that works is gates per site, `tau = T/n`**, in which
`d tau / d ln n -> 1/(1-2c) = (q^2+1)/(q-1)^2` — `5` at `q = 2`, `2.5` at
`q = 3`, the same limit for all three `eps`.

**If the spacing disagrees with the prediction**, in the deep decade, there are
**three** diagnoses:
- *`lambda_1` has not stopped moving with `n`* — §0.7 (N2), and **this is the
  branch that was missing.** It is not a defect and it is not "not asymptotic
  yet" in the sense that more `n` would fix: while `lambda_1` is still climbing,
  consecutive decades' slopes are *required* to differ by
  `ln(10) * d/d ln n [ 1/ln(1/lambda_1) ]`, and the right response is to check
  that prediction rather than to chase agreement. Measured on
  `brickwork/open_boundary`: raw slopes `6.360, 9.489, 12.168` — a `62%` spread —
  against separations `3.129` and `2.679` where the two-term prediction gives
  `2.783`. On `brickwork/periodic_boundary`, with a cleaner `n` grid,
  `1.6251` and `1.6281` against `1.6283` predicted — **`0.2%`.** §0.7 had stated
  this caveat for its own reading 3 and this section did not inherit it; it is
  now one statement in one place and both sections point at it.
- *You have a normalization error.* Run the 30-second self-check in §0.7 — it is
  much cheaper than the symmetry work. Note that reading 3 there is the
  **difference** form; the old ratio-of-slopes form has no valid instance on a
  one-gate-per-layer family and will manufacture a failure. And on an alternating
  family, read per **period** (N1) — a per-layer read carries a sawtooth of up to
  `0.71` layers, which is larger than the residuals this project treats as
  findings.
- *`lambda_1` is not what you think it is.* The spacing is a statement about the
  operator, so a disagreement accuses the eigensolve as readily as the curve —
  check which class and which restriction it was computed under (§A G1).

**Also ask, before assuming:** do we *expect* straight-line scaling for this
family at all? The slope differs by sector by a factor of `~5` in the calibration
family, and on `graphs/complete` the two sectors scale differently in kind —
same-sign `Theta(n log n)`, mixed `Theta(n^2)` — so "no straight line" may mean
you are looking at the wrong sector, not that the family misbehaves.

### 1.3 If you cannot reach far enough: exploit the family's symmetry

**Do:** find the family's symmetry and reduce. Two reductions worth looking for
first, because they are what carried the calibration family from `n ~ 12` to
`n ~ 8192`:
- **Exchangeability.** If the ensemble is invariant under site permutations,
  the transfer operator commutes with `S_n` and block-diagonalises by
  Schur–Weyl: label curves then depend only on Hamming weight, and each
  isotypic block has its own small solve instead of one `2^n` eigensolve.
- **Lumpability.** Look for a coarse statistic the chain is a function of. In
  the calibration family the chain lumps to a pair of occupation numbers, and
  then further at the extremal weights to an `O(n)`-state chain.

  *Lumpability of the kernel is not sufficient for a relative-error readout.*
  It also needs **`pi` constant on classes**. Kernel lumpability alone gives you
  the class *masses*, and a `TVD` is still computable from the lumped chain
  while `eps_r` is not — the ratio needs a per-label `pi` that the lumped state
  does not determine. `perfect_matching` has both conditions; a family with only
  the first gets the additive notions and not the relative ones. Check the
  second explicitly, and note that a lumped **ratio** route also loses the cheap
  normalisation guard (`sum_C P[C]/Pi[C] != 1`), so it needs the full-space gate
  instead.

- **A conserved statistic of a *transformed* coordinate.** The first two are
  both **state-space aggregations**; this one is not, and a family can have the
  third while failing both of the others. Change basis, and look for a grading
  the layer operator respects — if the operator is block *triangular* in that
  grading with a small top block, the top of the spectrum is an `O(n)` solve
  and nothing has been aggregated at all. Worked instance: on `graphs/path` the
  same-sign edge kernel conserves `a_i XOR a_j`, so in the character basis the
  layer is block lower-triangular in **domain-wall number**, and the `lambda_1`
  eigenspace of the full `2^n` kernel lies in the span of the `2n` characters
  with at most one wall — verified against the dense solve to `2.9e-15` on the
  projector, `n = 4..10`, `q = 2`.

  **Its standing check is the conditioning of the transform, not multiplicities**
  — there are no classes, so the multiplicity guard below has nothing to guard
  and cannot fire. The transform is a change of basis you introduce, so its
  condition number multiplies every error in the reduced solve; on the path it
  is Hadamard and `cond = 1`, which is luck rather than a property of the
  method. **Report `cond` of the transform beside any number obtained this way.**
  An ill-conditioned basis change is the exact analogue of the multiplicity bug
  — plausibly wrong numbers, no assertion violated.

**Done when:** the reduced route agrees with 1.1 on the **overlap**, and the
overlap is non-empty. Agreement on an empty overlap is not agreement.

**If it fails — check the reduction's own standing guard first**, which depends
on which of the three you took. For an aggregation (exchangeability,
lumpability): **class multiplicities**, per §0.6 item 3 — a lumped route that
drops them is wrong *plausibly*, and this is the auditor's standing checklist
item. For a similarity route: **the condition number of the transform.** Suspect
either before suspecting the physics. Taking the wrong one of the two wastes the
step: the multiplicity guard on a similarity route is vacuously green.

**Escalate:** this is the step to ask for correctness and speed audits. It is
the highest-risk step in Phase 1 — it is where family-specific cleverness
enters, and the auditor is already carrying "plausibly wrong numbers from
symmetry reduction" as a standing checklist item.

---

## Phase 2 — build the semi-empirical formula

Approximations start here, **one at a time**, each checked against the Phase 1
exact curve before the next is introduced.

**The step order is an attribution order, not the composition order, and it is
worth seeing why the two differ.** The composed formula applies the eigenspace
truncation first and the label claim second, with the label claim stated about
the *amplitude* (§0.5). The steps below go the other way round — label first —
because 2.1 does not *assume* a label, it **measures** the curve argmax
exhaustively over the exact range, and a measured restriction is an exact
evaluation at a known label rather than an approximation. So 2.3 introduces no
error you cannot see, and it isolates the truncation error for 2.5.

The consequence to carry: **the formula you deliver rests on the amplitude
argmax, and 2.1 measured the curve argmax.** 2.5 is where you check that the two
coincide above the handover depth. If they do not, say in the write-up which
claim the delivered formula rests on and over what range — this is the single
easiest place to state a verified range for one claim and quietly use it for the
other.

### 2.1 Measure the dominant label — do not guess it

**Do:** compute the full argmax table: which label attains the max, as a
function of `(n, T)`, per parity class, across your whole exact range.

**This is nearly free and you should not skip it.** The existing routes keep
one number per label and throw the rest of the row away; keeping the whole row
costs one extra `O(2^n)` reduction per depth on a step that already costs
`O(|E| 2^n)`.

**Guess only the *form* of the answer in `n`** — never the identity of the
label at a given `n`, which you can simply measure. The guess is small, and it
starts from data.

**Report a tie count beside every argmax, and `pi(argmax)/pi_max` beside it, and
gate both on the floor and the plateau** (§0.6 item 6). Argmax labels tie
structurally in symmetric families, so a bare `argmax` reports index order as a
finding; below the floor every label ties at roundoff, so an ungated table says
"all labels are optimal" in the one regime where that is guaranteed to be
meaningless; and the label alone does not say how deep in the tail of `pi` the
max was attained, which is what decides whether the amplitude read there is
conditioned at all.

**A tie decided below your own precision is a tie, and it will not announce
itself.** `graphs/star`'s even/odd `lambda_1` split closes **geometrically**,
`1.478e-1` at `n = 4`, `8.125e-6` at `n = 20`, `4.4e-14` at `n = 48` — an
inherited leader rule whose *sign* is right at every measured `n` and whose
margin is below any float64 readout by `n = 48`. The tie count is what makes that
visible, in a place nobody expected to need it.

**Done when:** you have argmax, its tie count, and `pi(argmax)/pi_max` as a
function of `(n, T)` over the exact range, per parity class, everywhere above the
floor.

**Expect it to change identity with depth.** In one worked case the optimal
label at depth 0 is all-ones, with multiplicative error `~3^n` times the
collisional error at `q = 2`; the all-zeros collision label takes over only for
`n >= 7` and at least 2 gates per site, and below that the source reports no
general pattern at all. In another, the worst row is `h = n` (exactly tied with
`h = 0`) for every even `n >= 6` — **but `n = 4` is a documented exception where
`h = 2` wins by 34%.**

### 2.2 Record the claim as an interval, with both ends

**Do:** write down the dominant-label claim: sector, **which of the two kinds of
claim it is**, the claimed label, the handover depth past which it dominates,
the verified range in `(n, T)`, the **exceptions**, and a status tag.

**Two different claims are both called "the dominant label", and conflating them
is the error this approximation actually produces.**

- **amplitude claim** — `a*` maximises `c_1(a)`. Depth-**independent**: it is a
  statement about one eigenvector. This is what closed forms are built on, and
  it is the one the composition order of §0.5 wants.
- **curve claim** — `a*` maximises the whole error curve `sum_i c_i(a) lambda_i^s`
  at depth `s`. Depth-**dependent**, and the argmax genuinely moves. This is
  what early-pruning routes use.

They agree asymptotically, because `lambda_1` eventually dominates, and they
disagree at exactly the depths where anything interesting happens. **A verified
range established for one does not transfer to the other.** Record which you
hold; a claim recorded without its kind is not usable by a shared gate.

**A dominant-label claim can fail at both ends, and usually does.** Early:
crossover and small-`n` anarchy (§2.1). Late: in the calibration family the
assumption that the max is attained at the extremal label is the one item in
its derivation that is neither definition nor proof, and it is **false in the
large-depth regime**. So the claim is an interval in `T`, never a bare
statement.

**And it does not transfer across a boundary condition, even within one
connectivity and one layer rule.** Worked, because the shape of the failure is
the dangerous one: the inherited leader label for brickwork — the
entangled-boundaries bit string — is **confirmed** for
`brickwork/open_boundary`, attaining the max at ratio exactly `1.000000` at every
`n`, and **refuted** for `brickwork/periodic_boundary`, where it is beaten by up
to `16x`. Carried across the boundary condition it is **exact at `n = 4` and
`94%` low at `n = 10`** — agreeing perfectly at the size where anyone would spot
check it and degrading smoothly afterwards, which is the worst possible profile
for a transplanted claim. **Record the boundary condition as part of the claim,
in the same line as the label.**

*And note the tie, because the confirmation is weaker than it reads.* The open
cell's leader is one member of a `2^floor(n/2)`-fold tie. The claim "this label
attains the max" is true; the claim "this is *the* dominant label" is not, and a
route that picks a representative from a tie is picking, not measuring
(§2.1, rule 11).

**Done when:** the claim is recorded with its exceptions list populated (an
empty exceptions list is a claim you have not checked hard enough), and the
code refuses to apply the shortcut outside the range rather than extrapolating.

**Escalate:** if you want the claim *proved* rather than verified, that is a
Theorist task. Note that for one family two proof routes were attempted and
**neither was completed** — verified-to-a-range is the normal state here, not a
placeholder for a proof that is about to arrive.

### 2.3 Restrict to that label; check against exact

**Do:** compute the curve using only the dominant label. Compare against
Phase 1.

**Check the sign first — it is free and it is a proof, not a diagnostic.**
Restricting a max to one label is a lower bound with no hypothesis at all, so on
this notion the restricted curve **cannot exceed the exact one at any depth**.
If it does, stop: that is not a residual to be fitted or a label to be improved.
It is a bug, and the three places it lives are the applier direction, the
reference row, and the sign convention (§0.6 items 1, 2 and 5). See §0.4, and
note that this check is *not* available on the additive and measurable notions.

**Done when:** the estimate is at or below exact everywhere, and the residual is
stated **in layers of depth** — the deliverable's own currency — and is **flat
or shrinking in `n`**.

**This is the criterion that matters most, so use it everywhere below too:**

> A residual that is flat or shrinking in `n` is a constant you can fit later.
> A residual that **grows** in `n` is a structural error, and fitting it will
> hide the bug rather than fix it.

For calibration: a converged approximation in this project landed at `-0.004`
layers of residual at `n = 8192`, shrinking like `N^{-1/2}`; the harder sector
sat at `+1.2` to `+2.1` layers but **flat in `N`** from `n ~ 2000`, which is
what made it a one-constant fit rather than a broken derivation.

**A residual growing in `n` has a known mechanism, so check for it before
assuming a novel one.** An unresolved cluster produces exactly this signature.
With two near-equal modes carrying nearly opposite coefficients the survivor has
the shape `lambda^T (delta + c eps T)`, whose local decay rate is
`lambda (1 + 1/(T - T_0))` — elevated above `lambda` and descending to it like
`1/T`, not geometrically. **A single exponential cannot have that shape**, so
fitting one leaves a residual that grows rather than settling. Go to §2.4 and
run the two-depth local-rate diagnostic, which costs no spectrum.

**If it fails:** go to 2.8 (ablate). Do not proceed past 2.5 with a known
unexplained residual — you will not be able to attribute the next one.

### 2.4 Determine the truncation rank — do not default it to 1

**Do:** establish, for this family, **this sector**, and **the label you are
propagating**, the rank `r` at which the top of the spectrum is a cluster (§0.3),
and record it beside the dominant-label claim. **Three tests, in this order** —
the order is not just cost, it is that each one answers a question the next one
cannot.

*1. The local-rate diagnostic, which needs no spectrum at all.* Compute the local
rate `rho(T) = eps(T+1)/eps(T)` **per period, not per layer** (§0.7 (N1)) at two
depths inside the asymptotic window — above the elbow, below the floor. An
isolated dominant mode gives a constant, up to `O((lambda_2/lambda_1)^T)`. An
unresolved cluster gives a rate **elevated above `lambda_1` and descending like
`1/T`**. Run this whenever a single-exponential fit leaves a residual that grows
with `n`.

> **"Per period" is one word and it is the difference between this diagnostic
> working and inventing a cluster.** On `brickwork/open_boundary` the dominant
> mode is perfectly isolated, and read **per layer** `rho(T)` still oscillates —
> spread `4.9e-1` down to `9.4e-2` at even `n`, against `2.0e-13` to `3.2e-3` per
> period. The per-layer signal matches **neither** of the two branches above, and
> the misreading available to a reader who has only those two branches is
> "elevated and descending" — a cluster that is not there. Open boundary only;
> `brickwork/periodic_boundary` does not show it, and no non-alternating family
> can.

> **This test is first because it is the only one that sees the amplitudes.** It
> is measured on the curve, so what it reports is the structure that is *live at
> your label*, and it will therefore sometimes disagree with a spectrum-only
> test. **That disagreement is a finding, not a failure of the diagnostic.** On
> `graphs/cycle` the spectrum says continuum while this diagnostic says isolated
> — `rho(T)/lambda_1 - 1` approaches from **below**, geometrically
> (`-1.02e-1` down to `-3.11e-6` over `T = 20..120`), where a cluster gives
> elevated-and-descending. The diagnostic was right about the readout, and test 2
> is what explains it.

*2. The stabiliser filter — which modes are live at your label.* Compute
`c_i(a*)` for the top few `i` (§0.3's amplitude half; the projection is already
in the eigensolve). A mode whose eigenvector is not fixed by the stabiliser of
`a*` has **exactly** zero amplitude there and cannot limit the truncation. On
`graphs/star` this promotes rank 1 from illegal to legal; on `graphs/cycle` it
doubles the governing gap exactly; on `graphs/path` it changes the competitor's
identity, leaves the verdict alone, and moves the residual by `1e3`. **Record the
stabiliser you relied on** — it is part of the rank claim, and the claim does not
transfer to a label with a different stabiliser.

*3. The scale-free ratio, on the live modes.* Report
`D(1) = ln(lambda_1/lambda_next) / ln(1/lambda_1)`, whose closing-gap form is
`(lambda_1 - lambda_2)/(1 - lambda_1)`, with `lambda_next` the largest **live**
eigenvalue below the cut. Rank 1 is legal iff this is `Theta(1)` across your `n`
range. Compute it **within the ergodic class**: the restriction is not an
optimisation — each sector has **two** closed classes (`A7`, §0.1), so the
subdominant eigenvalue of the unrestricted kernel is `1` and not the gap. **The
two sectors need different restrictions** — parity blocks of `|b|` in same-sign,
the complement of the absorbing all-ones label in mixed, which has no parity
blocks at all. §A G1 has both, and this step is most often run in the mixed
sector, which is the one where the same-sign recipe silently returns `1`.

> **Do not decide this on `g_out(1)`.** It is a per-layer ratio against a
> `Theta(1/n)` gap, so it decays on every family here — including the two that
> are rank-1-legal — and it separates nothing (§0.3). Report it if you like, as a
> companion to `D` and with the gap it sits on beside it; never as the criterion.

**Done when:** `r` is recorded **per sector and per stabiliser**, with `D(1)` at
three or more sizes and the `c_i(a*)` that justify which `lambda_next` was used,
and the code takes `r` as an input rather than defaulting to 1.

**Where to expect trouble — there are three independent mechanisms, and they hit
different sectors.** Check all three; none implies another.

**(i) A continuous spectral density at the top — a fact about the
*connectivity*, and it hits the *weak* notion.** In a low-dimensional, locally
connected family the top of the spectrum is a continuum rather than a set of
levels: on `graphs/path` the level spacing is `O(n^-3)` while the gap is
`O(n^-1)`, so `D(1)` **decays with `n`** — `~29.6/n^2`, same-sign, both parity
blocks identical. There is no cluster boundary at any rank (§0.3, fourth case),
so this is not "clustered at `r = 2`"; it is a family for which no rank is legal.
On `graphs/cycle` the same continuum is now **derived** rather than predicted:
`g_out ~ 8 pi^2 c / n^3` in closed form, from a closed form for all `2^n`
same-sign eigenvalues. **`brickwork/*` has it too, and it is the case that shows
why the criterion had to change**, because the half you would carry across from
`graphs/path` is the wrong half:

| | `1 - lambda_1` | `g_out(1)` | `D(1)` |
|---|---|---|---|
| `graphs/path` | `O(1/n)` | `~ 3 pi^2 c / (n^2 (n-1))`, i.e. `n^-3` | `~29.6/n^2` |
| `brickwork/*` | **does not decay** — `O(1)`, `0.36` at `q = 2` | `~ 3 pi^2 / n^2` | `~ n^-2` |

**Read the two `g_out` columns and you see different physics; read the two `D`
columns and you see one dispersion through two layer rules.** The `g_out`
expressions share a numerator and differ by exactly one power of `n`, and that
`1/(n-1)` **is** the path's gates-per-layer factor (§0.7) — a `graphs/*` layer
applies one gate where a brickwork layer applies `~n/2`. In `D` that factor
cancels against the same factor in `1 - lambda_1`, which is why both land at
`n^-2` and why the two cells become comparable at all. `graphs/cycle` lands there
too. **The 1D continuum's signature is `D ~ n^-2`, and it is invisible in raw
`g_out`, which reads `n^-2` on one of these cells and `n^-3` on another.**

`graphs/star` and `graphs/complete` do **not** have a continuum, so this is a
property of low-dimensional connectivity and not of a closing gap — the
distinction mechanism (iii) exists to keep you from collapsing.

**(ii) Near-isospectral parity blocks — a fact about the *measures*, and it hits
the mixed sector.** `perfect_matching`'s story, in full below, and it now has a
second family.

**(iii) The subleading mode is annihilated by the label's stabiliser — a fact
about the *symmetry*, and it hits whichever sector carries the symmetric label.**
Measured on three families from three different groups (§0.3's amplitude half).
This is the mechanism that decides whether (i) actually bites: `graphs/star` has
a decaying raw `g_out(1)` and is rank-1-**legal**, because its `lambda_2` is an
`(n-2)`-fold multiplet in the standard representation of `S_{n-1}` and every
leaf-symmetric label has exactly zero amplitude on it. **A spectral test alone
would have condemned it.**

*Do not read any one of these as the general case.* The sentence that used to
stand here — "same-sign has been isolated wherever anyone has looked" — was true
of the one family checked and sent the second family's implementer to look in the
wrong sector first. He found the same-sign continuum anyway, because this step's
other instruction (report the spacing per sector) made him compute it. **Run both
sectors before forming an expectation about either**, and run the stabiliser
filter before believing a verdict from the spectrum.

Mechanism (ii), stated in full. `perfect_matching`'s one measured cluster is its
**mixed** sector, so it does not bite the weak notion — but the reason it might
bite another family does. The proposed mechanism is that the mixed block's spectrum is the union of
the two parity blocks' spectra, and those two blocks' stationary laws differ
only through the normalisers `q^n ± 1`, a relative `O(q^-n)`. Of that, exactly
one part is shared and unconditional: the two parity classes' stationary
measures *are* `O(q^-n)` perturbations of one another for every family, because
`pi` is fixed by the sector and not by the architecture. That close measures
force close spectra is **not proved** and is false in general — so any family
whose mixed sector splits into two parity blocks differing by an `O(q^-n)`
normaliser is a *candidate*, and the candidacy has to be measured.

**Two families have now been measured and both confirm, so run the check rather
than the prediction.** That the mixed spectrum is the union of the two parity
blocks' spectra was verified for `perfect_matching`, proved generally by the
Theorist as `prop:mixedparity`, and independently confirmed on `graphs/star` at
`n = 4..18`. The sharper form, measured on `graphs/complete`:
`lambda_1(mixed) = lambda_1(same, even)` and
`lambda_2(mixed) = lambda_1(same, odd)` **exactly, at every `n`** — so the mixed
`g_out` *is* the parity-block splitting and is `Theta(q^-n)`: `3.64e-2` at
`n = 8`, `5.40e-6` at `24`, `7.85e-13` at `48`. Mixed is therefore §0.3's third
case there, `r = 2` **required** and `r = 1` true and vacuous, with a legal cut
because the pair is tight *and* isolated. **Verified to `n <= 48`**; at
`n = 56, 64, 80` the splitting reads `2.8e-15`, `3.7e-15`, `-6.7e-16` — the
float64 floor with the sign gone negative, which is dynamic range and not
physics.

**If `r > 1`:** cut at the cluster boundary, never inside it, and carry the
spectral **projector** rather than `r` separate amplitudes (§0.3). The cluster
may then be treated as exactly degenerate — **but that approximation has a
condition with two clauses, and this document asserted it unconditionally until
it was measured false.** The withdrawn sentence read "costs `s * g_in`, which at
`g_in = Theta(q^-n)` is below every numerical floor you have."
`approximations.tex` `rem:sgin` retracts it and derives what is true instead.
Both clauses must travel together; neither alone licenses the approximation.

**Clause 1 — `s * g_in << delta`, and it is a threshold in `n` you must
measure and report.** The `Theta(q^-n)` hides a polynomial prefactor and `n` is
not large: on `graphs/complete`'s mixed sector at `q = 2`, `g_in * q^n` climbs
`10.5 -> 225.6` over `n = 8..48`, so with that family's `s = Theta(n^2)` the
product is `Theta(n^3.2 q^-n)` and approaches zero **from above one** —
`s * g_in = 0.37` at `n = 16` and `5.3e-3` at `n = 24`. **The window opens with
`n`; it does not exist at every `n`.** So the condition is `s * g_in << delta`
with `delta` the relative precision you are claiming, which is a **per-family
threshold in `n` that is measured and reported beside the number**, not
asserted. Quoting it as unconditional licenses the approximation in exactly the
regime where it fails.

**Clause 2 — `kappa_C = O(1)`, and this is the one that can lose the answer
rather than degrade it.** The `s * g_in` error term is derived under
`c_i >= 0`. Without that hypothesis the relative error of replacing
`sum_{i<=r} c_i lambda_i^s` by `(sum_{i<=r} c_i) lambda_1^s` is
`s * g_in * kappa_C` with

```
kappa_C  =  sum_{i<=r} |c_i| / | sum_{i<=r} c_i |        the cancellation factor
```

and **`kappa_C` is unbounded.** When the cluster's members nearly cancel at your
argmax, `s * g_in` is the **leading term, not an error on it** — the shape is
linear in `s` at every depth, and calling that shape an "error" inverts what it
is.

**This is the diagnostic that separates two readouts of one cluster, and it is
why the notion decides the answer here.** A projector diagonal
`sum_i u_i(b)^2` is a sum of squares, so `kappa_C = 1` and the approximation is
safe — which is why `relative_strong` has a clean amplitude on
`graphs/complete`. An `l1` readout of the same cluster can have
`kappa_C >> 1` — which is why `additive_strong` does not. **Compute `kappa_C`
for your readout before you treat any cluster as degenerate**, and report it
with `s * g_in` in the same line; the pair is the licence and either one alone
reads as coverage it does not have.

*Near-degenerate and exactly degenerate are different objects, and they trade in
opposite directions.* `perfect_matching`'s mixed pair is **near**-degenerate,
`g_in = Theta(q^-n)`. `graphs/path`'s mixed top mode is **exactly** two-fold,
`g_out(1) <= 1.8e-14` at every `n = 4..10` — it is the path's two same-sign
parity blocks, which are exactly isospectral (whole spectrum, max difference
`1.2e-14`), reappearing through the sector similarity once the absorbing label
is removed. Exact degeneracy is the **easy** case for truncation, since treating
the cluster as degenerate costs nothing rather than `s * g_in` — and that
"nothing" is unconditional, because at `g_in = 0` the replacement is an
identity and neither clause above has anything to bite on. It is the
**impossible** case for reading an eigenvector, because the individual vectors
are defined only up to a rotation within the eigenspace and any quantity read
off one member is a property of that arbitrary choice. Only `P_r`-measurable
quantities are well posed. This is `approximations.tex` `rem:exactdegen`'s
situation arriving in a second family and in a sector that dominates.

**If no `r` is legal** — the continuum case, mechanism (i) above, **and only
after mechanism (iii) has been checked and did not rescue it** — stop here and do
not pick one anyway. There is no cut, and §2.5–§2.7's shape does not apply.
Record `D(1)` with its `n`-dependence, the `c_i(a*)` that fixed which
`lambda_next` it used, and escalate; the missing branch is named in §0.3 and is
open.

**And record what the local-rate diagnostic said, whichever way it went.** Where
test 1 says isolated and test 3 says continuum, you have `graphs/cycle`'s
situation: no legal rank by the spectral test, rank 1 empirically sufficient to
`8e-4` over `n = 7..10`, mechanism identified and not proved. **That is a
reportable state, not an unresolved one** — write it in three clauses like that
and do not round it to either verdict.

**Escalate:** an `r > 1` sector is where a closed form stops being a sum of
exponentials and becomes a projector norm. Nobody has written one. That is a
Theorist question, not something to fit around.

### 2.5 Restrict to the dominant eigenspace at that rank; check

**Do:** get the top-`r` spectral projector numerically and form the amplitude —
`sum_{i<=r} c_i(a)`, which at `r = 1` is the projection-norm ratio
`||P_1 vec(rho_a)||^2 / ||P_0 vec(rho_a)||^2` of §0.3 and, on the diagonal under
reversibility, is just `u_1(a)^2`. Evaluate at the dominant label. Check that
keeping only that block reproduces Phase 1.

**Default: solve in the sector you are reporting.** The two sectors' kernels are
similar (§A G2), so the eigen*values* are shared exactly and one solve serves
both. **That does not extend to this step for free** — but the prohibition this
document used to carry here was unconditional and rested on the wrong number,
and both halves of that are now corrected.

**`cond(M) = 2.618^n` is a CONDITIONING ceiling, so it is a fact about float64
and not a mathematical prohibition.** The sector similarity lift is an
*identity*: if `u^same` is an **exact** eigenvector then `M u^same` is an exact
eigenvector of the mixed kernel, at every `n`, with no error term of any kind.
**A symbolic transport of an exact closed form is licensed outright and needs no
crossover measurement.** What follows is therefore two tests, not a ban.

**Test 1 — is the object you are transporting EXACT or ASYMPTOTIC? "Symbolic"
is not the licensing property; "exact" is.** `cond(M)` multiplies the input's
*own* relative error, so a closed form that is a **leading-order asymptotic** —
remainder `O(1/n)`, or the `O(q^-n)` of a truncated mode — **is not exempt
merely because it is written in symbols.** Its remainder is mathematics: it
survives exact arithmetic and is amplified all the same. **This is the trap the
blanket prohibition was accidentally covering**, and it is the live question for
any family whose only route to a sector is a transport — `graphs/cycle`'s mixed
sector is exactly that case. For an asymptotic input the licensing quantity is
`A(b)` (below) times the closed form's own remainder, and **it must be carried
as a truncation error**, in the interval of §2.2, not waved at.

> **§2.5b's product lands in the second branch by default, so do not read the
> first one as covering it.** That step asks for "a pointwise asymptotic, valid
> uniformly down to the extremal label" — which is, in these words, *not exact*.
> A semi-empirical `u_1` is therefore the asymptotic case unless it has been
> promoted to an identity and verified as one. **The step that produces the
> object you would transport is the step that produces the remainder you must
> carry**, and it is stated as a remainder there.

**Test 2 — for a SCALAR readout, report `A(b)`, not `cond(M)`.** `cond(m)^n` is
a bound on a **norm**, and componentwise relative accuracy is never controlled
by a condition number — in either direction. With `M = m^{(x)n}`,
`u^mix(b) = <(x)_i m^T e_{b_i}, u^same>`, and since `m^T e_0 = (1,-1)^T` and
`m^T e_1 = (q+1, q-1)^T` the amplification of a normwise relative input error at
one label has a closed form:

```
A(b)  =  2^{z/2} (2q^2 + 2)^{(n-z)/2} ||u^same||_2 / |u^mix(b)| ,    z = #zeros in b
```

**and measured it is orders below the blanket figure.** On `graphs/cycle`, mixed
sector, `b` the single-zero label, `q = 2`:

| | `n = 6` | `n = 8` | `n = 10` | growth |
|---|---|---|---|---|
| `cond(m)^n` | `3.2e2` | `2.2e3` | `1.5e4` | `2.618^n` |
| `A(b)` | `4.71` | `7.03` | `10.69` | `~1.23^n` |
| ratio | `1.5e-2` | `3.2e-3` | `7.1e-4` | — |

**Three orders out at `n = 10` and separating** — and same shape at `q = 3`. So
the prohibition was resting on a number that overstates the risk by orders of
magnitude for the readout it was being applied to. Extrapolated, an input good
to `1e-10` would still deliver `~1e-4` at `n = 64`, which `cond(M)` declares
hopeless.

> **Scope that table honestly, because it is the half that can be over-read.**
> The `A(b)` bound is a theorem; the table is **one readout, one family,
> `n <= 10`**, and `1.23^n` is a base fitted to three points. Read it as "far
> below `cond(m)^n`, and measured", **not** as a growth law, and re-measure
> `A(b)` on your own family and your own label rather than carrying `1.23^n`
> across. A number that replaced an over-conservative bound is the easiest kind
> to turn into a new unconditional claim.

**So, operatively.** Transport an **exact** closed form symbolically — licensed,
no measurement. Transport an **asymptotic** closed form only with `A(b) x`
its own remainder carried as a truncation error. Transport in **float64** only
after measuring `A(b)` for your label — never blind, which is what the old
sentence was right to forbid and wrong to forbid unconditionally. **The
eigenvalue is free from one solve; the eigenvector costs `A(b)`, which is a
number you can compute rather than a door that is closed.**

**Pick the gauge by conditioning, not by symmetry** — §0.6 item 4. Below the
family's measured `n` ceiling, symmetrise and use `eigh`: it is valid, and it
is strictly faster. Above the ceiling, stay in the stochastic gauge and use a
general non-symmetric solver — the symmetrised solve will not error there, it
will return plausible noise in the tails, which is precisely the part of the
vector this step is about to read.

**If you do build the symmetrised matrix, build it from the kernel, not from
`pi`.** `S_ij = sqrt(K_ij K_ji)` equals `sqrt(pi_i/pi_j) K_ij` in exact
arithmetic and not in floating point: the right-hand side never mentions `pi`,
is a geometric mean of two probabilities each known to full relative accuracy,
and cannot overflow. The literal form multiplies entries by ratios as large as
`1e38`, which multiplies their absolute error by the same factor while leaving
the relative error untouched — so the matrix still looks entirely plausible and
the entries that end up small are the ones destroyed. Better still where only a
few modes are wanted: run subspace iteration with Rayleigh–Ritz in the
stationary inner product and never form `S` in any basis.

**Two exponentially large condition numbers, and they compound.** The gauge's is
`sqrt(pi_max/pi_min) = e^O(n)`; the cluster's is `1/g_in`. A backward-stable
solve in a gauge of condition number `kappa` hands the chain a perturbation of
size `kappa * eps_mach`, which the cluster then amplifies by `1/g_in`. Building
`S` well fixes the first and does nothing about the second. The cure has the
same shape on both sides: **do not form the ill-conditioned object** — build `S`
without `pi`, and compute the projector rather than the eigenvectors.

**Done when:** the restriction reproduces the exact curve **at large depth**,
by the residual criterion of 2.3; it is still at or below exact everywhere
(§0.4); and `argmax_a c_1(a)` agrees with the curve argmax 2.1 measured, above
the handover depth. Record the amplitude argmax as its own claim (2.2) if you
are going to build on it.

**Expect it to miss the early elbow, and do not treat that as failure.** The
whole reason this project computes amplitudes is that the rapid early drop
lives outside the dominant eigenspace (§0.3). Judge this step above the
**handover depth** `ln(R_r/eta) / ln(lambda_1/lambda_{r+1})` — the exact
denominator of §0.3, not `g_out(r)`, which runs it low by `10`–`14%` at the gaps
actually measured in the isolated case. Quote that depth rather than saying
"large": an unquantified "large depth" is how a fit gets taken inside the elbow,
and this depth goes into the write-up. If it comes out exponential in `n`, you
are at the wrong rank; go back to 2.4.

> **Compare the handover depth against the depths you are actually quoting at,
> and be prepared for the answer.** On `graphs/complete` the handover depth is
> **`~2.2x` the depth-to-reach-`1e-3`, at every `n` from 32 to 256** — so the
> band this project has committed to, `eps` in `[1e-3, 1e-1]`, sits **inside the
> elbow**, and fitting an amplitude there returns a plateau spread of `5`–`8%`
> rather than the `1e-6` a converged fit gives. **Any family whose `D(1)` is
> `O(1/n)` has this shape**, so this is a statement about the deliverable and not
> about one cell. It pairs with §1.2's per-decade rule from the other side: the
> shallow decade is where the elbow shows, and here the elbow reaches the deep
> one. If it does, say so — a `5`–`8%` plateau spread reported honestly is a
> finding about the band; the same number reported as a fitted amplitude is not.

### 2.5b Semi-empirical dominant *eigenvector* — as an object, before anything read off it

**Do:** find a semi-empirical form for the dominant eigenvector `u_1` itself —
or, at `r > 1`, for the cluster's **canonical members**, by the branch below —
as a **function on labels**, and check it as an eigenvector against the vector
2.5 solved numerically. No depth curve enters this step, and you read neither an
eigenvalue nor an amplitude off it yet.

#### At `r > 1`: name a vector before any of the rest of this section applies

Everything below this branch — the pointwise done-when, the componentwise rate,
the fast-coordinate diagnostic, the `L2` warning, both worked instances — is
written for **one vector**. A projector has no profile, satisfies no scalar
eigenvalue equation, and cannot be compared against a Krawtchouk mode, so at
`r > 1` the section is not merely harder, it is **inoperative until you have
named a vector**. That is the first step of this step, and it is the one the
cell that ran it had to invent.

**Do not name it by reading `u_1` and `u_2` off the solver.** Once `g_in` is at
or near the floor those two are an arbitrary rotation of the plane, and any
profile read off them is a property of the rotation. On the family that ran
this, both eigenvectors come back as `~50/50` mixtures of the two structures
below with opposite signs on the localized one, and the failure is not
qualitative but measurable: perturb the symmetrised chain by `1e-13`, re-solve,
and watch each mode's mass at the argmax label. At `n = 64`, `q = 2` it moves
from `(0.380, 0.608)` to `(0.037, 0.951)` — **a factor of ten on a per-mode
number, while the projector diagonal moves by `2e-13`.** At `n = 24` the same
test passes trivially, `1.4e-8`. **Run that test rather than assuming either
answer**: the hazard is a property of `(n, q)`, not of having a cluster, and it
is one re-solve.

**There is no single `n` at which this starts, and quoting one is the error to
avoid.** The wall tracks the splitting, which falls geometrically in `n` and
faster at larger `q`. Taking the basis as determined while `eps_mach/g_in <
1e-2`, `graphs/complete`'s mixed pair is determined to `n ~ 48 / 32 / 24 / 16`
and arbitrary from `n ~ 56 / 40 / 32 / 32` at `q = 2,3,4,5` — so a threshold
stated without its `q` is off by decades at the next `q`, and the same cell's
first published figure was wrong by eight of them. **Measure your own splitting
across `n` and `q` and report the wall as the table it is.**

**So "what is the profile, and does it collapse onto one curve" is not a hard
question at `r > 1`, it is a question with no answer as posed** — and the rest
of this branch is how you replace it with one that has an answer.

**The question that does have an answer: does the plane contain a direction
supported on `O(1)` labels? Read the cluster projector's diagonal, which is
basis-independent and which you already have from 2.5.** If it puts `~1` on a
single label or shell and `~1` spread over the rest, a delta is one of the two
directions and the split below is available. If it is spread smoothly across
the whole range, your cluster is two smooth profiles and it is a different
problem — do not carry this branch's verdict onto it. That one line separates
the two shapes of `r = 2` cluster this project has met, which §0.3's table
describes identically as "tight, isolated"; the mechanisms are not the same and
neither is the repair. If it does, the split into that direction and its
orthogonal complement inside the plane is fixed by the operator and not by you.
It is **canonical**, both members are well posed, and the rest of this section
applies to each of them separately. If it does not, you have no canonical basis
and the honest state is projector-only: quote `P_r`-measurable quantities, and
record that the profile question is not posed at this rank rather than answering
it in a basis nobody chose.

**Where it does, the move is to kill the localized member and solve what is
left.** Impose the constraint that defines it — value zero on its support, a
Dirichlet condition on the chain — and take the top eigenvector of the
**reduced** operator. Its eigenvalue is **simple** and gapped at the family's own
relaxation rate rather than at `g_in`, so that vector is well conditioned, and
every check below applies to it unchanged. The localized member usually needs no
solve at all: on `O(1)` labels it is a closed form you write down. **One
ill-conditioned pair becomes one well-conditioned eigenproblem plus one exact
vector** — not two solves, and the asymmetry is the payoff, because the exact
half is the half sitting on the extremal label. **Try this before anything
else at `r > 1`**; it is the transferable move, and it needs only that the plane
have a localized direction, not that the family resemble the one below.

**Check the reduced member back against the cluster, and expect the agreement to
be bounded by the splitting rather than by machine epsilon.** The Dirichlet
vector and the plane's own orthogonal complement of the localized direction
agree to `2e-15` only once `g_in` is below that; where `g_in` is larger they
agree to about `g_in`, which is correct behaviour and not a bug. **Assert
against a multiple of the measured splitting, not against a fixed tolerance** —
the fixed tolerance fails at exactly the `n` where the two objects are most
worth comparing.

**Then get the splitting — and on an `l1` readout get it before you read any
curve off the members, because it is not a refinement. It is the leading term.**
The canonical basis you have just built already determines it, and this is the
move the branch was missing.

**The identity first, because it is unconditional and it names the two cases.**
For *any* orthonormal basis `{v_1, v_2}` of the plane, with `d_1, d_2` the
diagonal and `V` the off-diagonal of `K` in that basis,

```
(lambda_1 - lambda_2)^2  =  (d_1 - d_2)^2  +  4 V^2
```

identically — it is the `2x2` compression, whose two eigenvalues *are* the
cluster's. So "the splitting is twice the off-diagonal" is never a fact about a
family; it is a fact about a **basis**, true exactly when `d_1 = d_2`. Both
extremes occur on this grid:

- **Symmetry split.** The two members lie in different eigenspaces of an
  automorphism `K` commutes with, so `V = 0` **exactly** and the splitting is
  `|d_1 - d_2|`. `graphs/path`'s mixed plane is this — the reflection-parity
  split — and there `d_1 = d_2` as well: the doublet is *exactly* two-fold
  (§2.4), measured to 15 digits at `n = 6, 8, 10`, `q = 2, 3`. Nothing to
  compute, and the projector carries the curve too.
- **Localized/smooth split.** `d_1 = d_2` and the splitting is `2|V|`, with `V`
  a **single matrix element**. That is `graphs/complete`'s mixed plane, worked
  below.

**The move, at a localized/smooth pair.** Write `t` for the normalised indicator
of the localized support and `u` for the Dirichlet member. Then

```
lambda_1 - lambda_2  =  2 |<t, K u>_pi| ,    <t, K u>_pi = sqrt(pi(supp t)) (K u)(x*)
```

and on this pair `(K u)(x*)` collapses: `u` vanishes on `supp t` by the Dirichlet
condition that defined it, so the diagonal term drops and what survives is one
hop per **live neighbour of the support**. **Count them rather than inheriting
"a single term"** — a support at the end of the label range with one live
neighbour gives one term; an interior support gives two.

Worked: `graphs/complete` mixed, `t = u_trap` on the shell `|a| = n-1`, whose
only live neighbour is `|a| = n-2` because the shell above is the unreachable
all-ones label (`up[n-1] = 0`):

```
lambda_1 - lambda_2  =  2 sqrt(pi_sh) dn[n-1] |u_bulk(n-2)|
```

against `eigh` where `eigh` still resolves the pair: ratio `1.040, 1.020, 1.013`
at `n = 16, 24, 32`, `q = 2`, taking `u` from the Dirichlet solve — `1 + O(1/n)`
with `n x` excess flat at `0.63, 0.48, 0.43`.

**The condition is `d_1 = d_2` to within `V` itself, and `V` is exponentially
small — so no `1/n` identity delivers it.** The degeneracy identity that makes
the cluster exist (`theta_1 = 2 w0`, below) holds only in the leading order of
`1/n`, and **the pair you would naturally check fails the condition by decades**.
`graphs/complete` mixed, `q = 2`, Dirichlet eigenvalue against the **bare**
indicator's diagonal `1 - dn[n-1]`:

| `n` | `d_1 - d_2`, bare pair | `d_1 - d_2`, dressed pair | `V` |
|---|---|---|---|
| 16 | `4.20e-3` | `9.8e-6`  | `3.74e-4` |
| 24 | `1.66e-3` | `1.0e-9`  | `2.76e-6` |
| 32 | `8.87e-4` | `4.9e-14` | `1.58e-8` |
| 48 | `3.77e-4` | at `eps_mach` | `3.94e-13` |

The bare diagonals differ by `O(1/n^2)` — **four decades above `V` at `n = 32`
and eleven at `n = 48`**. Taken at face value that says the splitting is
`O(1/n^2)`, and the `l1` derivation below is wrong by eleven decades. It does
not, because **the bare indicator is not the plane's member**: it is off it by
`Theta(n^{-1/2})`, as the worked instance below says. **Dress it** — use the
normalised `P e_{n-1}`, which the projector hands you and which needs no access
to the individual modes — and the mismatch collapses to `O(n V^2)`, far below
`V`; in that basis `2|V|` reproduces `lambda_1 - lambda_2` to `1e-4` relative at
`n = 16` and to the last digit from `n = 24`.

**So the bare vector is admissible for computing `V` and not for checking the
condition, and running the two together is the trap.** In `V` its error is
`O(1/n)`, the same order as the profile's own; in `d_1 - d_2` its error *is* the
quantity.

**The cheap form of the check, and the one to run.** In any in-plane orthonormal
basis `d_1 - d_2 = (lambda_1 - lambda_2) cos 2theta` and
`2V = (lambda_1 - lambda_2) sin 2theta`, with `theta` the localized direction's
angle to `u_1`. So **"equal diagonals" is exactly "the localized direction is a
balanced 50/50 mixture of the two exact modes"** — the tunnelling doublet — and
you test it on the mass the two modes put on the localized support, which this
branch already asks you to measure, not by comparing two rates. Measured
`cos 2theta = -0.014` at `n = 16`, `q = 2`, smaller at every larger `n`.

**Why compute `V` when `eigh` returns the splitting: because past the basis wall
it does not.** At `q = 2` it reads `3.7e-15` at `n = 56` and **`0.0` exactly**
from `n = 64`. `V` is a Dirichlet solve — gapped at the family's own rate, so
well conditioned — times a closed-form boundary value, and it is available at
every `n` the notion is quoted at. **Invert the formula for the splitting at
those sizes rather than reading `eigh`.**

**And this is why it is a step and not a remark: on an `l1` readout the splitting
is the leading term.** With the localized member on the argmax label `b`, the two
exact modes take `u_{1,2}(b) = +- 1/sqrt(2 pi(supp t))` and the rank-2 deviation
row is

```
w_T  =  [ (lambda_1^T - lambda_2^T) u  +  (lambda_1^T + lambda_2^T) t ]  /  (2 sqrt(pi(supp t)))
```

whose `l1` functional (§C) is `lambda_1^T` times a constant from the localized
term, plus `lambda_1^T T (lambda_1 - lambda_2)/lambda_1` times
`E_pi|u|/(2 sqrt(pi(supp t)))` — §0.3's factor **linear in `T`**, now in closed
form. Substituting the splitting,

```
eps_a(T) = lambda_1^T b(n) (T - T_0(n)) ,    b(n) = (K u)(x*) E_pi|u| / lambda_1
```

and **`sqrt(pi(supp t))` cancels between the two lines**: the splitting carries
it, the amplitude at the localized label carries its inverse. So `b` is a rate
times a boundary value times an `L1` integral with **nothing exponential in it**,
which is why it is measurable to eleven digits at `n = 256` where the splitting
it is built from is thirty decades under the float64 floor. `T_0` does not come
out of this and stays fitted.

Worked, same cell: `b(n) = dn[n-1] |u_bulk(n-2)| E_pi|u_bulk| / lambda_1
-> c_q sqrt n` with

```
c_q  =  2 (q^2-1)^{5/2} sqrt(2/pi) / (q^2 (q^2+1))
```

— `dn[n-1] = 2 w0/n` exactly, `|u_bulk(n-2)| -> (q^2-1)^{3/2} n^{3/2}/q^2` from
the closed form, `E_pi|u_bulk| -> sqrt(2/pi)` from the Gaussian limit of `pi`;
no fitted constant. `b_derived/b_fit` at `n = 128` reads `1.005, 1.001, 0.997,
0.997, 1.001, 1.002` at `q = 2,3,4,5,6,7`, and `q = 6, 7` were added after the
form was written. **A branch that stops at the projector produces none of this**,
so at `r = 2` it cannot close an `l1` cell.

**A third artefact of the apparatus, after the basis read off the solver and the
wall quoted at one `(n, q)`: a fitted constant that is a property of your `n`
grid.** Same shape as those two — a number describing the measurement rather
than the object — arriving at the end of this branch, on the quantity you read
off the members.

**The mechanism, and it is general.** The smooth member is `pi`-orthogonal to the
constant, so its node sits inside the bulk of `pi`; for a degree-1 member the
node is at `pi`'s **mean**, hence within one label of `pi`'s peak. An `l1`
functional of that member is therefore a lattice sum of an integrand with a
**kink sitting on the peak of the measure**, and its value depends on where the
node falls between two integer labels. That is a modulation **periodic in `n`**,
not a `1/n` correction — and its amplitude is `Theta(1/n)`, **the same order as
the `d/n` term you are about to fit**, which is why it cannot be averaged away.

Measured on `graphs/complete` mixed: `b(n)/sqrt n` carries a modulation locked to
`frac(n/q^2)`, period `q^2` because `pi`'s mean is `n/q^2`; detrended
peak-to-trough `1.8 / 3.4 / 5.1 / 6.9 %` at `q = 2,3,4,5` over `n = 30..72`,
minimum at `frac = 0` (node on a shell) and maximum near `frac = 1/2`. It lives
**entirely in the `l1` factor**: `E_pi|u_bulk|` alone modulates by the same
`5.0%` at `q = 4` while the rate-times-boundary-value factor is smooth to
`1e-5`. And `n x` peak-to-trough is flat at `2.86, 2.61, 2.45` over windows at
`n ~ 56, 88, 152` — the `Theta(1/n)` above.

**What it does to a fit, and this is on the record as a wrong answer reported to
the user.** The recorded grid `n = 16, 20, ..., 64` is `frac(n/q^2) = 0` at
**every** point when `q = 2`. A `b = sqrt n (c + d/n)` fit on it samples one
phase and reads that phase's offset into `c`: `1.25052` on the fit window then in
force, `1.249` on the current one, against the true `1.243779` — `0.22%` from
`sqrt(pi/2) = 1.253314`, inside the fit's own residual, and reported as plausibly
that. At `q >= 3` the same grid samples the phase pseudo-randomly, the modulation
dominates the `1/n` term, and the fit has **no valid residual at all**. **More
`n` on that grid could not have settled it:** at `n = 256` the raw `b/sqrt n` is
still `2.8%` below its limit.

**Done when — test a candidate constant by whether the implied subleading term is
flat, not by how close the constant looks.** Tabulate `n(1 - b/(c sqrt n))` and
require it to settle; a wrong `c` surfaces as a subleading coefficient that will
not sit still. At `q = 2`, `n = 24, 48, 96, 192, 256`: **`7.395, 7.229, 7.192,
7.176, 7.172`** for the derived `c_2 = 1.243779` against **`7.521, 7.539, 7.867,
8.582, 9.065`** for `sqrt(pi/2)`. The second diverges. The `0.77%` between the
two constants is invisible; the drift is not.

**Run that discriminator at a `q` whose phase is constant on your grid, or
detrend first.** On this grid `q = 3` and `q = 5` sample the phase, `n(1 - .)`
runs `3.93`–`4.41` and `2.16`–`5.32`, and it is reading modulation rather than
the subleading term — so the flatness test is quoted at `q = 2` while the
derivation is checked at all six `q`. That is rule 21 in its other direction:
vary `q` to settle the *form*, but know which `q` your *residual* is legible at.

**The suspicion to carry off this family:** any functional whose integrand is
kinked, capped, or thresholded at a label that moves with `n` will alias against
the label lattice. **A "smooth" ratio that is non-monotone in `n` at fixed `q` is
the symptom** — plot it against `frac(n/p)` for the natural period `p` before
fitting anything, and expect the amplitude to grow with `q`, since `pi`'s width
in labels falls like `sqrt n / q` and a larger `q` resolves the kink with fewer
lattice points.

**Read the done-when per member, and expect their domains to differ.**
"Uniformly down to and including the extremal label" is a criterion on the
label the notion reads, and at `r > 1` no single member need reach it: where
the localized member sits *on* the extremal label, the smooth member's domain
stops one short, and its criterion is the extremal **live** label — the last one
it is responsible for. Say which member covers which labels and check each on
its own. A smooth form evaluated where the delta lives is not a failure of the
form, and a smooth form that *is* checked there is not being checked.

**A per-label number off one member is a number only if `r` closes every
multiplet it touches.** The partial sum `sum_{i<=r} u_i(b) u_i` is
basis-independent when the cut lands at a cluster boundary and is not when it
lands inside one, which is the same rule §2.4 states about where to cut, arriving
at the object you are about to read. Trace-side and `P_r`-measurable quantities
are protected by Schur when the multiplet is a single irrep and the label set is
an orbit; the point side reads one label and has no such protection. **Do not
quote how far a cut-inside quantity moved as if that were its size**: the point
side sweeps a whole interval as the basis rotates, both endpoints attained, so
four relabellings giving a factor `2.17` and six giving `2.47` are samples from a
quantity that **has no size**. Report the mechanism and the verdict; the
magnitude is a property of the solver.

**Worked instance — the cluster that this branch was written from.** In
`graphs/complete`'s mixed sector the top is an `r = 2` cluster, both members
class functions of the Hamming weight, and the projector splits canonically as
`|u_bulk><u_bulk| + |u_trap><u_trap|`:

- `u_trap(a) = 1{|a| = n-1} / sqrt(pi(shell))` — the normalised indicator of the
  weight-1 Pauli shell, written down rather than solved for. It is the member
  carrying the extremal label, which is also the mixed argmax. **Tag it
  precisely: it is an exact closed form and an exact basis vector of the plane
  only to `O(n^-1/2)`; it is not an exact eigenvector of anything** — not of the
  full chain, not of the killed one. The plane's actual member is the normalised
  projection of that indicator, and the bare indicator's angle to the plane is
  `Theta(n^-1/2)`. The distinction is the difference between a true statement
  and a convenient one, and only the first survives being read at the extremal
  label.
- `u_bulk` — a degree-1 Krawtchouk mode times a Moebius tilt, obtained as the
  top eigenvector of the chain **killed at the trap shell**. **One
  approximation and no fitted constant.** `n x` pointwise deviation flat at
  `5.1`–`5.5` and `n x` componentwise deviation flat at `2.6`–`2.9` over
  `n = 32..256` at `q = 2`, checked at `q = 2,3,4,5`, down to the extremal
  **live** shell `|a| = n-2`.

**The degeneracy there is an identity, not a coincidence, and the mechanism is
worth recognising because it predicts the whole ladder.** The trap's escape rate
*is* the bulk relaxation rate — shell `m = j` leaks at `j` times the level-`j`
bulk rate — so **every** level of that sector is two-fold, not just the top.
Expect this wherever the label range ends in a trap or absorbing structure, and
see §2.4 for what a spectrum doubled at every level does to which ranks are
legal.

**What that identity does not do is license the splitting step above, and it is
the natural thing to cite for it.** `theta_1 = 2 w0` is exact as an identity
between two *limits* and holds only to leading order in `1/n` between the two
finite-`n` rates it equates — which is `O(1/n^2)` accuracy on a quantity the
splitting step needs to exponential accuracy. It explains why the cluster is
there; the `d_1 = d_2` that turns the splitting into twice an off-diagonal is a
separate and much sharper statement about the **dressed** members, checked
separately above. Citing the identity for both is right about one and four
decades wrong about the other.

**Why this comes before 2.6 and not after it.** Given a form for `u`, the
eigenvalue is not a second guess: it falls out of the eigenvalue equation,
readable off any component of `K u = lambda u` or from the Rayleigh quotient. So
a derived eigenvector **collapses two semi-empirical objects into one** — one
form, one failure mode, nothing to substitute in an order. That is a stronger
result than getting the two separately, and it is why this step is worth
attempting before the cheaper one.

**Why it is a step at all, and not a clause inside 2.7.** 2.7 used to ask you to
guess a limiting form for the eigenvector *and* evaluate it at the dominant
label, in one instruction. The two are separable, and an agent who skips the
form and guesses the amplitude directly has still nominally done 2.7. **Every
family in this project did exactly that.** All seven cells carry a closed-form
dominant **eigenvalue** — 2.6 is complete across the grid — and **not one carries
a derived amplitude**. Two carry red fitted constants (`graphs/cycle` `0.04503`,
`graphs/star` `0.40822`) obtained by measuring `A(n)`, fitting the constant, and
then trying to **recognise the decimal**: `10c/(9 pi^2)` with `c = q/(q^2+1)`,
and `1/sqrt 6`. The first reproduces `q = 2` to five significant figures and is
**wrong by a factor of `3` at `q = 3`** (`0.033774` against a measured `0.1013`)
— refuted, and recorded as refuted. The second agrees at `q = 2` to `7e-5` and
**cannot be refuted at `q = 3`, which is worse**: a recognised decimal carries no
`q`-dependence with it, so there is nothing to check except luck.

**The star's decimal has since been derived, and it was right — which sharpens
the point rather than blunting it.** The step returned
`A_anti / n -> s((q+1)/q)^{2/q^2}` with `s = (q-1)/(q+1)`, whose `q = 2` value is
`1/sqrt 6` exactly. The number survived; **its reason did not.** The two constants
`1/sqrt 6` and `3/sqrt 2` had been quoted as two pieces of evidence and are one:
their ratio is `s^{-2(1-q^-2)}`, identically `3^{3/2}` at `q = 2` — the same
clean-looking exponent that *vary `q` before adding digits*, below, shows to be a
`q = 2` artefact. So the
support was one coincidence counted twice, and **being right is not the same as
having checked.** `[F]` was the correct tag for it right up to the derivation,
and `[D]` only after.

**Where the eigenvalue is already known — which on this grid is everywhere — use
it as a constraint on `u`, not as a step you have skipped past.** A candidate `u`
must reproduce the known `lambda` through `(K u)(a) = lambda u(a)` **at every
component**, not only at the label whose amplitude you want. That is a sharp,
cheap check with many more equations than unknowns, and unlike a decimal
recognition **it can fail** — which is the property to prefer. Where the
eigenvalue is *not* yet known, the paragraph above applies instead and you get it
from the same equation for free.

**Read that check's `n`-dependence before you read its size. A componentwise
failure that does not shrink with `n` is evidence about your *coordinates*, not
evidence against your profile.** The eigenvalue equation is tested at the order
the eigenvalue lives at: on this grid `1 - lambda = O(1/n)`, so the quantity to
tabulate against `n` is `n x deviation`, not the deviation. Two failure shapes
then separate cleanly, and they carry opposite morals.

- **The deviation stalls — it stays `O(1)` and does not fall like `1/n`** (a
  factor of a few, drifting slowly at most). **Look for a fast coordinate before
  you doubt the profile.** A coordinate every gate touches equilibrates in `O(1)`
  steps while the slow label moves by `O(1)` out of a range `n`. Its
  back-reaction is `O(1/n)` in the *eigenvector* — invisible in a pointwise
  amplitude — and `O(1)` in the *equation*, precisely because the rate the
  equation measures is itself `O(1/n)`. **The check is failing on a term whose
  size is the size of the answer.** The repair is not a new profile but
  **adiabatic elimination of the fast coordinate**: carry it as a second
  component, `u(slow, fast=0) = F` and `u(slow, fast=1) = F + H/m`, expand both
  rows of `K u = lambda u` to `O(1/n)`, and take their *sum* — it eliminates `F`
  and determines `H`. Substituting `H` back leaves a first-order ODE for the
  profile.
- **The deviation grows with `n`.** That is the diagnosis that condemns the
  profile, and no coordinate you add will repair it. Go back to the form —
  **but read *where* the deviation lives before you decide what about the form
  was wrong.** This diagnostic is a max over labels, so a form that is right
  through the bulk and wrong only in an `O(1)`-wide layer at the end of the
  label range grows exactly like a form that is wrong everywhere. When the
  deviation is confined to that layer, the profile is usually not what is
  wrong: **its continuum limit is.** The repair is neither a new profile nor a
  new coordinate but **matched asymptotics** — solve the eigenvalue equation's
  *discrete* boundary recursion at `O(1)` distance from the end, match it to the
  bulk solution, and keep the finite-`n` factor the continuum form smoothed
  away. Measured on `graphs/complete`'s mixed bulk member, this is the entire
  difference between a refuted form and the accepted one: the continuum tilt
  `1/(1-y)` and the exact `n/(n-|a|-1)` differ by `m/(m-1)` in `m = n - |a|` —
  indistinguishable in the bulk, a factor `1.92` at `m = 2` and climbing to `2`
  — and that alone separates `n x` deviation growing `8.2, 19.0, 40.4, 83.1`
  over `n = 32..256` from flat at `2.6`–`2.9`. **Check this layer first,
  because it is where the extremal label lives**: a form wrong only there is
  wrong in precisely the one place the notion reads, and it is invisible to any
  `L2` or bulk-only comparison. Note also what the same recursion gives back —
  at the family above, its two solutions at the dominant rate are the bulk
  member and the localized member, so **the boundary recursion that repairs the
  profile is also what produced the cluster's canonical basis** in the `r > 1`
  branch above.

**So the three checks are not interchangeable and must not be ordered
cheapest-first as a filter.** The componentwise equation tests the *coordinate
structure*; the ratio between two labels and the pointwise residual test the
*profile*. Run them together and read them against each other: a form that fails
the first while passing the other two is diagnosed, not refuted. **Ordered
cheapest-first, this check rejects correct answers** — `graphs/star`'s hub-free
profile, which is the derived form with the back-reaction dropped, misses the
componentwise rate by a factor of `4.9`–`7.3` that does not fall with `n`, at
`q = 2,3,4,5` alike, while being the right pointwise amplitude form to `O(1/n)`;
the two-component form passes with `n x deviation` flat at `8`–`13` over
`n = 32..256`. **"Right amplitude" there means at fixed fast coordinate.** The
back-reaction is invisible within one value of it and decides comparisons
*across* values: on the star it sets the sign of the leader-label margin, which
the hub-free profile gets backwards (`-4.94` against a derived and measured
`+sqrt 2`). A family with a hub, a boundary site, an always-acted coordinate, or
any site of degree `Theta(n)` should expect this shape.

**Done when — and this is a criterion on the eigenvector, not on a depth
curve:** the form reproduces the solved `u_1` **pointwise**, at the relative
accuracy you intend to claim for anything read off it, **uniformly over the label
range down to and including the extremal label**; it satisfies the eigenvalue
equation componentwise **with the deviation falling at the order the eigenvalue
lives at**, as above; and it is checked at three `q`, not to three digits at one.

**An `L2`-accurate eigenvector is not evidence for an amplitude, and this is
where that has to bite** (§0.3). The amplitude will be a *pointwise* value at the
extremal label, which sits in the tail of `pi` carrying an exponentially small
share of the norm; an `L2` accuracy of `eta` pins it only to
`2 eta / sqrt(sigma)`. So a form justified by "it matches the eigenvector to
`1e-3`" is not justified at all, and no tightening of a norm distance makes it
so. **The guess has to be a pointwise asymptotic, valid uniformly down to the
extremal label.** That requirement belongs here, at the step where the form is
proposed, rather than at 2.7 where the number is read off — by then the form is
fixed and the criterion has nothing left to reject.

**Vary `q` before adding digits.** **Three `q` settle a closed form; three digits
do not.** `q = 2` is where this problem's structures collide: `(q+1)/(q-1)` and
`q^2-1` both read `3`; `2/(q^2+1)` and `q/(q^2+1)` both read `0.4`;
`ln((q+1)/(q-1))` and `ln(q^2-1)` both read `1.0986`. **A form matching one `q`
to five significant figures is not evidence** — this project has been wrong on
exactly that basis four separate times in a single day, including an exponent
that read as a clean `3/2` and is `2(1 - q^-2)`: `3^{3/2}`, `2^{16/9}`,
`(5/3)^{15/8}` against measured `5.196`, `3.4297`, `2.6062`, so the `3/2` was
itself a `q = 2` coincidence. The second and third `q` are cheap; the digits are
not the check and never become one.

**The rule does not only kill — the same `q = 2` collision above is the case
where it rescued an answer.** `1/sqrt 6` was supported by nothing but that
coincidence, and varying `q` overturned the *argument* while the derived
`q`-dependent form reproduced the *number* exactly. Read the rule as buying
standing rather than as a cull: a form that survives three `q` is worth more than
the same digits at one `q` whether it lives or dies, and the constant you rescue
this way is the one you can then quote at a `q` nobody measured.

**State the `q` a form was checked at every time you quote it, and state the `q`
it was not checked at** — an unqualified
closed form reads as `q`-general, which is a claim nobody made. **This rule is
not local to this step**: it governs every closed form in Phase 2, and 2.6, 2.7
and §A G4 invoke it by name.

**If it lands you get more than one number, and that is the argument for paying
the cost.** A form for the eigenvector gives **every label at once**, not just
the extremal one: the eigenvalue follows from the eigenvalue equation, the
amplitude follows by evaluation (2.7), the stabiliser facts §0.3 asks you to
*measure* per label — `c_i(a*)`, which modes are live — become computable, and a
dominant-label claim that moves (§0.6 item 2, `brickwork/*`) does not invalidate
the work. A recognised decimal for one label gives none of that.

**If it fails, guessing the amplitude directly is still allowed — and it is not
the same claim.** Take the fallback in 2.7 knowingly, and **treat what comes back
with more suspicion**, because the pointwise criterion above is exactly what a
direct guess cannot be held to: nothing checks it but the depth curve it was
fitted to. **Give the two different status tags** (§3.3): an amplitude *derived*
by evaluating a form that passed this step's done-when is `[D]`; an amplitude
guessed or recognised directly is `[F]` however clean the decimal looks, quoted
with the `q` it was checked at. **A recognised decimal is a fit with the fit
hidden**, and tagging it `[D]` because it shows no free parameter is the specific
mistake this split exists to stop.

**Worked example — the one cell that named this step instead of substituting for
it.** `graphs/complete` records in its open items that its `A(n)` is fitted
(`3(n+2)/4`), that the eigenvector of the tridiagonal weight chain is a
**Hahn/Krawtchouk-type object**, that a pointwise asymptotic at the all-zeros
label looks obtainable, and — in its own words — that **it must be pointwise, not
`L2`**. That is this step, identified and left open, which is a different and
better state than closed with a decimal. Read it before starting your own.

**Worked instance — the step ran end to end on `graphs/star`, and the payoff
above is what it paid.** `families/graphs/star/eigenvector.py`, `theory.tex` §4,
`13.2 s`: the dominant eigenvector is the **degree-1 Krawtchouk mode times a
tilt, plus the hub's back-reaction**, `u_1(a) = sqrt n [G(y) + c_hub H(y)/(n-1)]`
in `y = |a|/n`. **One approximation** — the profile is smooth on the scale `1/n`
— **and no free constant**: the normalisation is fixed by `int G^2 dpi = 1` and
the exponent by requiring smoothness at the node. (That `L2` condition is a
*normalisation*, not evidence. It fixes a scale; the pointwise checks then test
the shape. Nothing is read off a norm distance, which is what the warning above
forbids.) What came back that was not put in:

- **Two amplitude constants, `[F] -> [D]`**, replacing decimals that could not
  fail — the form checked at `q = 2,3,4,5` and **at every label**, the constants
  verified against the measured `A/n` at `q = 2,3,4`.
- **The eigenvalue, not as an input but quantised out**: smoothness at the node
  forces the ODE's exponent to be a positive integer, giving
  `n(1 - lambda_j) -> j(1 - q^-2)` and moving the gap constant *and* the ladder
  from `[F]` to `[D]`. This is the collapse-two-objects-into-one claim, cashed.
- **Which label leads**, previously measured and now derived, margin matching to
  a few percent — and decided entirely by the back-reaction term.
- **The subleading modes free**, `u_j -> He_j(sqrt n G)/sqrt(j!)`, Hermite
  polynomials in the *same* profile; `G` is §0.5's Koenigs linearizer.
- **The `L2` warning above, with a worked instance behind it**: the plain
  Krawtchouk mode has `L2` overlap `1 - 1.2e-3` with the truth while its
  pointwise value at the anticoncentration label is `23%` wrong.

**And this step is one the literature asked for.** `theory/sources/`'s closing
line on the star reads *"It may be possible to understand these results more
clearly by determining the dominant eigenvectors of the star graph."* It was
posed as an open direction and left undone; it is five lines of adiabatic
elimination once the fast coordinate is named. Treat that as the prior for the
other cells — **the reason nobody has the eigenvector is usually that nobody
tried it, not that it is hard.**

### 2.6 Semi-empirical eigenvalue — do the slope before the amplitude

**Do:** find a semi-empirical form for the dominant eigenvalue, **keeping the
amplitude exact/numerical**. Check the slope `dT / d ln n` against 1.2.

**If 2.5b landed, you already have this — read `lambda` off the eigenvalue
equation rather than guessing it again, and use this section only for its slope
check against 1.2.** What follows is the case where the eigenvalue and the
amplitude are *independent* guesses, which is where an ordering is needed at all.

**Why this order.** A slope error and an amplitude error are different
diagnoses, and the slope is both cheaper to obtain and cheaper to
check. In the calibration family both slopes came out right to better than 1%
while one sector's amplitude was off by a factor requiring a fitted constant of
`20.1`. Had the constant been fitted first, a *correct* slope would have been
hidden inside a *wrong* amplitude, and the ablation in 2.8 would have had
nothing clean to find.

**That argument is about the order of *semi-empirical substitutions*, and 2.5b
does not retire it — it scopes it.** The ordering binds whenever the eigenvalue
and the amplitude are two guesses that can fail independently, which is exactly
the situation an agent taking 2.7's fallback is in: form for the amplitude, no
form for the eigenvector, two objects and two failure modes. It does **not**
bind when `lambda` was derived from a form for `u`, because then there is one
object, one failure mode, and nothing to attribute between. **Both cases are
live in this document** — do not read 2.5b as replacing this section, and do not
read this section as requiring an independent eigenvalue guess you no longer
need.

**And that constant is still red, with the outcome this section warned about.**
`20.1` is `kappa`, the calibration family's boundary-sector amplitude constant;
it is `[F]` in the delivered table, and the Theorist has since established that
**it is not a constant at all**. The derived amplitude it stands in for is a
function of depth, running **`17.0` to `86.7` inside the very window over which
a least-squares fit returns `20.1`** — geometric mean `42.7` over that window. A
quantity varying `5x` across its own fit window has no significant digits; the
digits it was quoted to record the arithmetic and not the object. **So the
ordering in this section was right and was simply not carried through:** the
amplitude was fitted, the fit returned a stable-looking number, and nothing
downstream could tell that a stable fit had been taken over a moving quantity.
The warning and the unresolved constant are the same number.

**Done when:** the slope matches to ~1% with the amplitude still exact.

**Watch for a recorded hazard:** in the calibration family two source documents
give eigenvalue forms differing at `O(N^-2)` — `2/(q^2+1) + 1/N` versus
`2/(q^2+1) + 1/(N-1)`. As *asymptotic* statements they do not conflict, which
is how the discrepancy survived; at finite `N` they give different numbers and
code must choose. Expect this class of near-tie, and record which you chose and
why.

**It is the same shape as the collisions in 2.5b, in the other variable.** There
the rivals agree at one `q` and separate at the next; here they agree
asymptotically in `N` and separate at finite `N`. So the resolution is the same
one written there: **separate them in the variable they differ in, with a check
that can fail** — never by taking more digits of the fit that cannot tell them
apart.

### 2.7 Semi-empirical amplitude, with the exact eigenvalue substituted back

**Do:** evaluate 2.5b's eigenvector form — or, at `r > 1`, its cluster projector
— at the dominant label to get the amplitude, and check **with the exact
eigenvalue from 2.5/2.6, not your semi-empirical one.**

**This is the one-approximation-at-a-time rule in action.** Substituting both at
once makes a failure unattributable.

**The check here is the residual against Phase 1**, never a norm distance
between eigenvectors. **An `L2`-accurate eigenvector is not evidence for an
amplitude** (§0.3); the bound, and what the form has to be instead, are 2.5b's,
because they are criteria on the form and not on the number read off it. If you
have an amplitude in hand without a form that met them, you are in the fallback
below and not in this paragraph.

**The fallback: a direct guess, taken knowingly.** Where 2.5b did not land, you
may still guess the amplitude on its own. It is a **weaker claim and carries a
different tag** — `[F]`, not `[D]`, however closed the form looks — and it
inherits 2.5b's *vary `q` before adding digits* in full: **checked at three `q`,
with the `q` it was not checked at stated beside it.** The two red constants on
this grid are what an unchecked one looks like six months later (2.5b).

**Done when:** the residual criterion of 2.3 passes with the exact eigenvalue
in place. Then, and only then, substitute the semi-empirical eigenvalue too and
re-check.

> **This step assumes the answer has the shape `amplitude x lambda_1^T`. Check
> that it does before you fit.** That shape presupposes a finite rank — a few
> modes above a gap. Where the top of the spectrum is a **continuum** (§0.3,
> fourth case; §2.4 mechanism (i)) there is no rank, the sum does not collapse to
> a few terms at any depth a deliverable is quoted at, and a single-exponential
> fit is not a loose fit but the **wrong functional form**. The residual will
> grow with `n`, and §0.8 rule 5 will correctly tell you something is wrong
> while §2.8's ablation list contains nothing that can be turned off to fix it —
> because the defect is in the ansatz, not in an approximation you applied.
>
> **`PATTERN.md` has no branch for this and that is a known gap, not an
> omission you should route around.** What the deliverable wants there is a
> **scaling collapse** in the continuum's natural variable — for a 1D chain, the
> mode index scaled as `j pi / n` — rather than an amplitude and a rate. Nobody
> has written that step. Report the decaying `D(1)` with its `n`-dependence and
> the `c_i(a*)` that fixed which mode it was measured against, say which family,
> and escalate to the Theorist. Do not fit an exponential and record the residual
> as a calibration problem.
>
> **Check §2.4's mechanism (iii) before you conclude you are here.** A decaying
> raw `g_out` is not evidence of a continuum — `graphs/star` has one and is
> rank-1-legal — and the difference is whether the modes closing the gap are
> present at your label. Reaching this branch without having run the stabiliser
> filter means escalating a family that may not need it.

### 2.8 When a check fails: ablate before you fit

**Do:** turn the approximations off one at a time, against the Phase 1 exact
curve, and find which one costs the accuracy.

**Do this before introducing any fitted constant.** A free parameter introduced
earlier absorbs the diagnosis and you learn nothing.

**Worked example, and the reason this step exists:** in the calibration family
the ablation found the whole gap came from **the fluid closure, and only during
the growth phase** — the erf readout and the Koenigs linearization were free.
That is a specific, reportable finding. Without the ablation it would have been
one unexplained constant.

**Done when:** you can name the step responsible.

### 2.9 Fit only what survives ablation

**Do:** fit the residual. Then declare the fitted regime *with* the formula,
every time it is quoted.

**Done when:** the fitted constant is stable across the range — checked, not
assumed. In the calibration family the constant drifts by `0.005` layers over
`n = 2048 -> 8192`, which is what licenses calling it `N`-independent.

**State the box explicitly:** which `q`, which `n` range, which `eps` range.
The calibration family's box is `q = 2, 3`; `n = 16` to `8192`;
`eps` in `[1e-3, 1e-1]`. **Nothing is validated outside the box**, and an
asymptotic form quoted without the range it was fitted over is the single
easiest thing in this project to misuse later.

---

## Phase 3 — deliver

### 3.1 Simplify

**Do:** take large-`n` limits, drop subleading terms, make the formula legible.

**Done when:** it is as simple as it can be *while still reproducing the exact
data to the residual you achieved in Phase 2*. Re-check after each
simplification — a simplification is an approximation and gets the same
one-at-a-time treatment.

**Don't** simplify past the fitted regime and keep quoting the old accuracy.

### 3.2 Plot

**Do:** the deliverable is the semi-empirical formula converging to the exact
calculation as `n` grows. Write the data series next to the plot as JSON — the
plot is a view, the series is the artifact (`CONVENTIONS.md` §7).

### 3.3 Write it up

**Do:** fill in `families/<f>/theory.tex` — the formula, the convergence notion
it is stated in, the fitted regime, the assumptions used and where each enters,
and a status tag per claim (`[V]` verified / `[D]` derived / `[F]` fitted /
`[I]` imported).

**Also record what failed.** Refuted approaches go in the family's
`working_notes.md` and the refuted claims get pinned as tests **in the refuted
direction**. This is cheap and it prevents re-litigation — one family already
carries five refuted approaches recorded this way, and each is a route nobody
has to walk twice.

---

## The other notions — where each departs from the playbook above

Every notion is a readout on the same kernel, so Phases 0, 1 and 3 are mostly
shared and only the departures are written out below. **Where a step is not
mentioned, it is the step above, unchanged.** The four sections are referred to
as §A–§D elsewhere in this document.

**Read this table before any of the sections.** It is what each scheme *needs*,
by assumption label — and it is not the same list as the one that licenses the
reduction, because these license the *approximation of* the reduced form.

| step | needs | what breaks without it |
|---|---|---|
| `pi_b` denotes anything at all; `lambda_1 != 1` | `A7` | there is a two-parameter family of stationary measures, the kernel has a doubly degenerate eigenvalue `1`, and every row below is either ambiguous (*which* `pi`?) or vacuous (`lambda_1 = 1`) |
| depth curve is `sum_i c_i lambda_i^s` | `A2`, `A5`, `A3` | there is a *product* of layer kernels, not a power |
| the expansion, hence `c_i(b) = u_i(b)^2` | `A6` + `A7` | no eigenbasis (`A6`); no well-defined `pi` and no simple `lambda_0` to expand around (`A7`). The amplitude stops being an eigenvector value and becomes a projection norm you must compute |
| `lambda_i >= 0`, so truncation is a bound | `A1''` | discarded terms alternate in sign; a truncation bounds nothing, and §0.4's free check goes with it |
| diagonal collapse | `A1''` + `A6` + `A7` | `relative_strong` stays a `4^n` signed pair max. **`A1''` is not something you measure on five of seven folders — a gate rule of i.i.d. Haar gates on disjoint supports supplies it at every depth, and §D states the condition, the cells and the three riders. Read §D before running a collapse check.** |
| gap -> TVD conversion (§A) | `A6` + `A7` | `A7` twice over: for `pi_b` to denote, and for `lambda_1` to be the gap rather than `1` |
| the dominant-label claim | **nothing shared** | it is a per-family theorem; no method supplies it |
| the cluster rank `r` | **nothing shared** | a per-family, *per-sector*, *per-stabiliser* fact — about the spectrum **and** the amplitudes at your label |

**`A7` is the row every other row stands on**, and it is the one most easily read
past, because its content sounds like bookkeeping. It is not: its failure mode is
using the right property with the wrong witness, which passes every identity
check (§0.1). It is also the **weakest column in the shared coverage audit** —
verified on three families at `n = 4, 5`, and reasoned rather than measured for
the rest — so on a new family it is a thing to check, not to inherit.

*One reconciliation, so you do not think the sources disagree.* The collapse has
two derivations with two assumption lists: `A1'' + A6 + A7` via the reversible
expansion (`approximations.tex`), and `A1'', A3, A5, A7` with **no `A6`** via the
reduction (`convergence_reductions.tex` §2.4(d)). Neither is wrong; they reach
the same statement by different routes. `A7` is in both. If you are building the
*scheme* on top — which is what this table is for — you are on the expansion
route and need `A6`.

The last two rows are the whole shared/family boundary. Every other row is
audited once in the shared layer. Those two must be **asked for** per family and
refused a default.

Two facts about `A6` that decide which notions are available where.
`A6` holds for one layer of every architecture here, and for a *product* of
layers only when the layer word is a palindrome — so **brickwork at even depth
has no `A6`**, and with it no diagonal collapse, no `chi^2` bridge, and no
deviation recursion in the ratio gauge. `A1` also fails there, and that costs
`additive_strong` and `measurable_strong` specifically — **but only in
`brickwork/open_boundary`.** `brickwork/periodic_boundary` is rescued by its
shift automorphism, which makes the reversed kernel a *relabelling* of the
forward one, so the max over labels does not move even though individual rows
do. **Read "brickwork at even depth" as naming the open-boundary folder for
these two notions and both folders for the `A6` consequences above** — the two
restrictions have different scopes and this is the first place a reader meets
them. Details are per notion below.

---

### A. `spectral_gap_weak`, `spectral_gap_strong` — no label step, no amplitude step

The simplest playbook here and the one most likely to be misused. Both
approximations are absent: there is no label, and the amplitude is exactly what
this notion discards. What is left is one eigenvalue and the warnings, and the
warnings are the content.

**Notation — read §0.6 item 7 before this section, not after.** The deliverable
is the **subdominant** eigenvalue, which in this document's indexing is
`lambda_1` and in a textbook's is `lambda_2`. Every `lambda` below is on the
former. The two readings meet in G3 and differ there by `0.5854` against
`0.4533` without either erroring, which is why the convention is stated as a
convention rather than warned about here.

**Phase 0** — unchanged. **Phase 1** does not apply: there is no depth curve to
scan, and scanning one to extract a rate is strictly worse than the
eigendecomposition.

#### G1 Take the gap *within each ergodic class* — and the classes are not the same object in the two sectors

Both sectors decompose into exactly **two** closed classes (`A7`, §0.1), and in
both the unrestricted `lambda_1` is `1`. **But the classes are different objects,
and the same-sign recipe does not transfer.**

**Do — same-sign (`spectral_gap_weak`):** restrict `K^same` to each **parity
block of `|b|`**, take the subdominant eigenvalue within each, and maximise over
the two. This is exact, not an approximation: the parity of `|b|` is conserved in
the same-sign sector for every family here.

**Do — mixed (`spectral_gap_strong` also needs this half):** the mixed sector
**conserves nothing and has no parity blocks.** Its two closed classes are the
**absorbing all-ones label** (the identity Pauli, which the global twirl fixes)
and **its complement**. So restrict `K^mixed` to the complement of the absorbing
label — delete that one row and column — and take the subdominant eigenvalue
there. Do not look for a parity decomposition in this sector; there is none to
find.

**Done when:** you have the gap per class per sector, the restriction each sector
actually requires is **asserted in code rather than remembered**, and the
assertion names which decomposition it is enforcing.

*G2 lets you solve only one sector, and this step is still where the number is
made.* What the similarity transports is the **sector's** largest non-unit
eigenvalue — the max over classes, which is what the deliverable is. It does not
promise a class-to-class correspondence, so a *per-class* gap in one sector is
not a per-class gap in the other. Take the max before you transport, not after.

**If it fails:** if `lambda_1` comes out at or near `1.0`, you either skipped the
restriction or applied the same-sign one in the mixed sector. Both produce the
same symptom for the same reason — a second unit eigenvalue left in the spectrum.
**The restriction is not an optimisation; it is what makes the quantity the
gap.** Note the failure mode of applying parity blocks to mixed is the worse of
the two: depending on how the block masks are built it either errors outright or
**silently returns `lambda_1 = 1`**, which is exactly the number this branch is
telling you to distrust.

#### G2 The strong gap *is* the weak gap — this is a theorem, and it does not extend to the eigenvector

**Do:** compute one gap. Report it for both sectors, citing the similarity.

**Why.** The two sectors' label kernels are similar, exactly and symbolically,
for every `q`:

```
m(q) = [[1, -1], [q+1, q-1]],    M = m^{(x)n}
(m (x) m) . edge_kernel(q,'same')  =  edge_kernel(q,'mixed') . (m (x) m)
```

`M` factorises site-wise, so it conjugates **every edge operator**, hence every
gate set, every mixture over gates, every depth, every `n`, and **every family
in the grid** — path and brickwork included. The spectra are therefore identical
*with identical multiplicities*, unit eigenvalues included: both sectors have
unit multiplicity **2**. `spectral_gap_strong` is inherited from
`spectral_gap_weak` at zero cost.

**What this replaces, and the invalid step is worth keeping.** This step used to
say the inference was unproven, on the grounds that the two sectors have
structurally different unit eigenspaces — same-sign one unit mode per parity
block, mixed the support measure plus an absorbing state, and at `n = 8` the
absorbing class is `1` state against the complement's `255` while same-sign
splits `128/128`. **That structural half is true and is not what was wrong.**
The invalid step was the implication from *structurally different unit
eigenspaces* to *different unit multiplicity*. Both are 2. The refutation was
already inside the cited evidence: a full **multiset** match at `n = 4, 6, 8`
counts the unit eigenvalues too, so "equal spectra with unequal unit
multiplicities" was self-contradicting on its own citation. Different subspaces
of the same dimension is the ordinary case, not a discrepancy.

**And do not carry the theorem across to the eigenvector unpriced.** The
similarity is free for the eigen*value*; for the eigen*vector* it costs
something, and **what it costs is settled in §2.5, not here.** The short form:
the lift is an identity, so an **exact** closed form transports symbolically for
free; an **asymptotic** one does not, and float64 transport needs the per-label
amplification `A(b)` measured first. `cond(m^{(x)n}) = 2.618^n` is a normwise
conditioning ceiling and is **not** the number to price a scalar readout with —
it overstates the measured cost by three orders at `n = 10`.
**Read §2.5's two tests before transporting anything; do not price a transport
from this section.** The amplitude steps of every other notion still default to
their own sector's solve; only the gap is free unconditionally.

> **A check that can no longer fail is not evidence.** Anything that compares
> `gap_by_sector`'s two entries is now comparing a number with itself. It will
> agree at every `n`, in every family, forever, and that agreement says nothing
> about the kernel. Keep it as an assertion of the theorem if you like — but do
> not count it in a coverage table, and do not let its green tick stand in for a
> cross-sector check that actually has two independent inputs (§0.8: a check
> must be shown able to fail).

#### G3 Report the scale-free spacing, within the class and at a named label

**This is the step that makes the notion worth computing** — and it is the step
this document had keyed on the wrong quantity, so read it rather than reusing
what you remember of it.

**Do:** report, per sector, at three or more sizes:

1. the top **two** non-unit eigenvalues **within the class** — the same
   restriction G1 established: parity blocks in same-sign, the complement of the
   absorbing label in mixed — each with its **multiplicity** (§0.6 item 7);
2. `c_i(a*)` for those modes at the label the downstream notion propagates, so
   the next reader knows which of them are **live**;
3. `D(1) = ln(lambda_1/lambda_next) / ln(1/lambda_1)` on the live modes, whose
   closing-gap form is `(lambda_1 - lambda_2)/(1 - lambda_1)`;
4. `g_out(1) = 1 - lambda_2/lambda_1` as a **companion**, never on its own.

**Done when:** all four are reported with the sizes they were measured at, the
restriction they were computed under **named**, and the label whose stabiliser
item 2 used **named**. A spacing number without its restriction and its label is
not reusable, and this notion exists to be reused.

**Why `D` and not `g_out(1)`, in one line each.** `g_out(1)` is a per-layer ratio
against a `Theta(1/n)` gap, so it decays on every family in this grid — including
`graphs/star` and `graphs/complete`, which are rank-1-legal — and it therefore
separates nothing (§0.3). `D` is invariant under the depth unit, so it compares
across layer rules; and it is computed on the live modes, so it answers the
question the rank step actually asks.

*Worked, so a drift is visible rather than silent.* `perfect_matching`,
same-sign, even parity block, `n = 4`: `lambda_1 = 0.546667`,
`lambda_2 = 0.226667`, so `g_out(1) = 0.5854` and **`D(1) = 1.458`** — with the
difference form reading `0.706`, because this family's gap is `O(1)` and the two
forms coincide only as it closes (§0.3). Quote `D` and say which form any
companion number is in. If your `g_out` comes back **`0.4533`** you have divided the
subdominant eigenvalue by the unit one — the textbook indexing, §0.6 item 7 —
and the number is a different quantity, not a worse estimate of this one. Both
are plausible `O(1)` gaps and neither errors, so this line is the only thing that
separates them.

**Item 2 is not bookkeeping, and the cycle is why it is in this step.** On
`graphs/cycle` the all-zeros label is rotation-invariant while `lambda_2` (of
multiplicity 4) carries momentum `+-2pi/n`, so `c_2(a*) = 0` **exactly** —
measured mass on the momentum-carrying modes `2.2e-30` to `6.2e-26` at
`n = 6..12`. The gap that governs truncation there is `g_eff = 2 g_out(1)`,
**factor `2.0000` at every `n = 6..18` and both `q`** — a factor of two in every
handover depth downstream. The single number was the right idea; the wrong
eigenvalue was being read. `graphs/star` is the same mechanism with `S_{n-1}` in
place of `Z_n`, and there it moves rank 1 from illegal to legal.

**If it is omitted:** you have withheld the only quantity the rest of the
pipeline needs from this notion. This spacing is what decides whether **every
other notion's** amplitude step may be taken at rank one (§0.3, §2.4). Items 1
and 3 are free — the same eigensolve already has them — and item 2 is one
projection. A gap deliverable without them is a number nobody downstream can use.

#### G4 Semi-empirical form for the eigenvalue

**Do:** this is 2.6 and nothing else — guess a form for the gap in `n` and check
it against the exact eigenvalues. There is no 2.1–2.3 and no 2.5/2.5b/2.7, so
there is nothing to ablate against and 2.8 collapses too. **2.5b deletes here
for a reason worth stating**: this notion reads an eigen*value* and never
evaluates an eigenvector at a label, so it has no amplitude and no pointwise
criterion — which is also why nothing it establishes about the gap transfers to
another notion's amplitude (G2).

**Done when:** the residual criterion of 2.3 passes on `lambda_1(n)` itself,
stated with the `n` range — **but convert it to layers before you judge it**,
because the criterion is stated in layers and an eigenvalue residual does not
convert to a constant. A relative error `delta` in the eigenvalue shifts the
depth to reach a fixed `eps` by

```
  T * delta / ln(1/lambda)     layers
```

which **grows linearly with depth**. So an eigenvalue residual is never a
fittable constant, however small it looks as a relative error on the eigenvalue.
This is the same fact that puts the slope before the amplitude in 2.6, seen from
the other side.

**If it fails:** with one approximation in play the failure is in the form, and
the near-tie hazard of 2.6 is live here in its purest version — two forms
agreeing asymptotically and differing at finite `n`. Record which you chose and
why, and settle it the way 2.5b says: **vary `q` before adding digits.** With no
label, no amplitude and no ablation, a second `q` is the *only* check this notion
has that can fail — the collisions listed there (`(q+1)/(q-1)` against `q^2-1`,
`ln((q+1)/(q-1))` against `ln(q^2-1)`) are gap-shaped forms, so they are this
notion's near-ties and not someone else's.

#### The warning that is most of this notion

**A gap cannot be converted into another notion's number.** For a reversible
sector kernel (`A6`), with both `pi_b` and `lambda_1` taken **within `b`'s own
class** (`A7` — the bound is false with either read globally, and vacuous with
`lambda_1` read globally, since there it is `1`),

```
TVD(R_b, pi_b)  <=  (1/2) sqrt( (1 - pi_b(b)) / pi_b(b) )  lambda_1^T
```

> **The `lambda_1` in that bound is a PER-LABEL, IN-CLASS rate, and G2's
> sector-independence does not apply to it.** G2's theorem is about the
> **whole-sector subdominant** — the max over classes. Substituting it here, on
> the strength of "the gap is sector-independent", **gives a wrong number with no
> error anywhere.** Measured on `perfect_matching`: `0.546667` (same, even),
> **`0.333333`** (same, odd), `0.546667` (mixed) at `n = 4`; `0.584000`,
> **`0.328000`**, `0.584000` at `n = 6`. For an odd-parity label that is a factor
> **`1.64` in rate** and a materially different sufficient depth. The max over
> labels coincides across sectors, which is exactly why the substitution looks
> safe and why the failure is confined to per-label statements. **Take the rate
> from `b`'s own class, every time.**

so the conversion costs `sqrt(1/pi_min)`, and `pi_min` is exponentially small in
**both** sectors: `~q^-2n` in mixed, and `2((q-1)/2q)^n / (1 + q^-n)` within a
parity block in same-sign. Both give `sqrt(1/pi_min) ~ 2^n` at `q = 2`. A
constant spectral gap therefore certifies only `T = O(n)`, against an `O(log n)`
truth for the additive and measurable notions.

**Do not confuse `pi_min` with `pi_min/pi_max`.** The ratio is
`((q-1)/(q+1))^n`, which is the *gauge* condition number of §0.6 item 4 and not
this quantity; the two differ by `(2q/(q+1))^n`, a factor that **grows**. Using
the ratio here understates the conversion cost by `(4/3)^{n/2}` — `724` against
`243` at `n = 10`. The same expression appears correctly in §0.6 item 4 as
`sqrt(pi_max/pi_min)`, which is why the confusion is available at all.

**Read the direction carefully.** That is an *upper* bound on the error, hence a
*sufficient* depth: what is loose is the certificate, not the rate. **A
gap-based argument cannot be repaired by measuring the gap more accurately.**
This is the sharpest available statement of why this project computes amplitudes
at all, and it was reached independently three times upstream.

**One thing this notion is unusually robust to:** it survives `A1`'s failure at
even brickwork depth, because the gap is a function of the spectrum and the
spectrum is invariant under the `L2(pi)`-adjoint by which the reversed word
differs from the forward one. So is `relative_strong`, for the same reason.

---

### B. `anticoncentration` — the relative-error playbook with the label step deleted

The label is fixed at all-zeros by definition, so there is no optimisation and
no dominant-label claim to prove. **Everything else is unchanged**, including
the rank step: the amplitude is `c_1(0)`, which under `A6` + `A7` is `u_1(0)^2` — the
dominant eigenvector squared at the all-zeros label, nothing more.

**Phase 1** is cheaper than anywhere else in this document: propagate the single
row `R_0` and read one component. No matrix is materialised, and the route
reaches `n ~ 20`.

**Phase 2** is 2.4 through 2.9 with **2.1, 2.2 and 2.3 deleted**. 2.1 and 2.2
delete cleanly — there is no argmax to measure and no claim to record. 2.3 does
not; what it was checking reappears below as the gap to `relative_weak`. Done
when is 2.5–2.9's, 2.5b included, unchanged.

**2.5b is not an optional refinement here — it is this notion's entire
amplitude.** With the label fixed, `c_1(0) = u_1(0)^2` *is* the dominant
eigenvector evaluated at one point, so a form for the eigenvector and a form for
the amplitude are the same object, and a decimal recognised for `u_1(0)^2` is a
form for nothing. This is the notion where the pointwise criterion is least
avoidable and the `L2` temptation is largest, since the all-zeros label sits in
the tail of `pi` at every family in the grid.

**The deleted step is not free — it reappears as the gap between this notion and
`relative_weak`.** Anticoncentration is one of the `4^n` pairs entering the
relative error, so

```
| R_0(0)/pi_0(0) - 1 |  <=  eps_r      unconditionally — a LOWER bound, never an upper one
```

and the size of that gap **is** the dominant-label question. So the two notions
are not independent: they are the same computation with and without the label
step.

**If you are using this to bound something else:** the all-zeros label — the one
this notion fixes by definition — **is not always the dominant one**, so a
squeeze argument fed by an anticoncentration curve is wrong at exactly the
shallow depths where the crossovers live. At depth `0` the optimal label is
all-**ones**, with multiplicative error `~3^n` times the collisional error at
`q = 2`.

**State the regime before quoting it. It is now settled, and neither inherited
currency was right as stated.**

```
size:   n >= 8,  with n = 6 a definite exception
depth:  T >= 3n gates per site   —  NOT T >= 3 layers
```

- **Size.** Measured on `graphs/complete`: the argmax is `h = n` at `n = 4` and
  `n = 6`, and `h = 0` for every `n = 8..64` with **tie count 1**. The inherited
  `n >= 7` is close and not right; `n = 6` is not merely unchecked, it is an
  exception. `graphs/cycle` independently reproduces a crossing, at `n >= 7` with
  exceptions at `n = 4, 5, 6`. **Quote `n >= 8`** — it is the conservative
  reading and the one carrying a tie count.
- **Depth.** Measured on `graphs/cycle`: the argmax settles at `T = 24, 26, 27,
  30` for `n = 7, 8, 9, 10` — **about three gates per site**, and the constant is
  `3`, not the inherited `2`. The inherited `T >= 3` **layers** is the same
  condition written in the units of an `n/2`-gate layer, and is off by a factor
  of `n` for every `graphs/*` family.

> **This is §0.7's depth normalisation hiding inside a cross-cutting threshold,
> which is the worst place for it.** A gates-per-layer factor is visible when it
> sits beside a `LAYER_RULE`; inside a bare inequality quoted across the grid it
> is invisible, and it silently becomes a factor of `n`. **Any threshold in this
> document stated as a bare depth is owed its units** — convert it through your
> family's `LAYER_RULE` before you apply it, exactly as §0.7 says and §1.2 now
> does.

**Where the crossover lands, this notion and `relative_weak` are the same
curve**, and that is worth knowing before you compute both: on `graphs/cycle` the
dominant label for the parity-0 block is all-zeros, uniquely (tie count 1), at
`n = 7..10` and stable from `T >= 3n`, so §B's cheap single-row route computes
the max-over-labels quantity rather than a lower bound *inside that range*.
`graphs/complete` reports the same from `n >= 8`. Outside the range it is a lower
bound again, and the exceptions are real: weight-2 orbits with tie counts `2, 5,
3` at `n = 4, 5, 6` on the cycle.

**Measure it on your own family rather than inheriting any of the above.** §2.1's
argmax table is nearly free and is exactly the measurement that settles it — the
two numbers in the box are what two families found, not a law.

**Where this notion is unusually available — and read the scope of that
carefully.** *Evaluating* it needs `A5` (via the layer decomposition) and `A3`,
and nothing else: not `A1`, not `A1''`, not `A2`. So the exact quantity is
computable in places where the relative error's diagonal route is unlicensed —
brickwork at even depth in particular, where it remains what it is everywhere, a
lower bound on the relative error.

**That licence does not extend to the approximation scheme.** The scheme on top
of it needs what the table at the head of this section says it needs: `A2` for
the depth curve to be a power, `A6` + `A7` for the amplitude to be `u_1(0)^2`, `A1''`
for the truncation to be a bound and for §0.4's free check. **So at even
brickwork depth you can compute this notion exactly and cannot approximate it
with this scheme** — the reduction's assumptions and the approximation's
assumptions are different lists, and this notion is where the difference is
widest.

---

### C. `additive_weak/strong`, `measurable_weak/strong` — same two steps, different readout, and the free check is gone

Not simpler than the relative error and not harder: the same two approximations,
with a different readout, a different label claim, and — the change a reader
reusing the relative-error playbook will miss — a truncation that is **no longer
a bound**.

`measurable_*` needs no scheme of its own: it **equals** `additive_*` at
`k = 2`, and that equality is a `k = 2` accident. The proof turns on the tester
memory carrying `k - 1 = 1` copy of the output leg, whose per-site commutant is
then `span{I}`; at `k >= 3` it is `span{I, S}`, the adaptive cone is `2^n` times
larger, and additive `!=` measurable again. **Never quote "measurable = additive"
as a general fact.** It is also not a vacuity: on a generic objective the
adaptive cone beats the parallel one by 33–48%, so the collapse is a theorem
about this particular objective.

#### Phase 0 — the conventions bite here first

**Do:** the Phase 0 gate as written, **plus** an explicit direction assertion on
the applier.

**Done when:** the applier is named for the direction it carries, and the
support mask uses a relative tolerance.

**If you skip it:** §0.6 items 1, 2 and 3 are all invisible to a diagonal
readout and all first surface on a row functional. `diag(M^t) = diag((M^T)^t)`,
so a transposed applier passes every relative-error check ever run and then
produces a TVD that is not inaccurate but **meaningless**. A computed reference
row places its exact zeros at `±1e-17`, and a bare `> 0` mask admitted them
upstream to produce a spurious `eps_r = 1.078` on an ensemble whose true value
is exactly `0`. And a lumped route that carries representatives instead of class
masses is wrong plausibly. This is the notion that finds all three.

#### Phase 1 — keep the row, and get the depth argument right

**Do:** keep the whole row instead of discarding it, and accumulate
`TVD = sum_a (R_b - pi_b)^+` — the **positive part**, not `(1/2) sum |.|`, so
that no cancellation occurs in the sum. Then `eps_a = 2 max_b TVD`.

**Done when:** the row curve passes floor-and-plateau (§0.6 item 6), the factor
of `2` is present, and the depth convention is settled per the paragraph below.

**Cost:** one extra `O(2^n)` reduction per depth on a step already costing
`O(|E| 2^n)`. **The row functional is nearly free once the row is kept; the whole
cost is in keeping it at all.** Reach is `n ~ 12` over all labels, `n ~ 20` for
a fixed label.

**The readout is `erf`, at doubled depth.** From the same `D(s) = A lambda_*^s`:

```
relative:  eps_r(t) = e^D(t) - 1
additive:  Err(T)   = erf( sqrt(D(2T)/2) / 2 )
```

**The `l1` row readout at depth `T` reads the family at depth `2T`.** Writing
the two at a common argument is the available mistake, and it gives the
pointwise-ratio notion twice its true decay rate. The doubling is not a
convention: for a reversible kernel `chi^2_b(T) = K^{2T}(b,b)/pi(b) - 1`
exactly, so the `chi^2` at depth `T` *is* the diagonal ratio at depth `2T`.

Consequently `eps_r(t) ~ A lambda_*^t` and `Err(T) ~ sqrt(A/2pi) lambda_*^T`:
**same rate, and the whole separation between the two notions is in the
amplitude.** §0.7's self-check is built on this form; it used to be built on the
common-argument version, which is why that section now leads with the depth
arguments written out.

> **`Err` above is `max_b TVD`. This section's deliverable `eps_a` is `2 max_b
> TVD`.** The two symbols named the same object in two sections of this document
> and the factor `2` reached a reported ratio (§0.7). So: `eps_r/Err =
> sqrt(2 pi A)` and `eps_r/eps_a = sqrt(2 pi A)/2`. **Say which normalisation any
> ratio you quote is in, in the same line as the number.** If a row is ever
> rewritten from `max_b TVD` into `eps_a`, every prefactor doubles and nothing
> else changes — which reads as a modelling error and is not one.

**And the `erf` has a regime.** It is an asymptotic form, not an identity: it
needs many sites with small per-site deviation so the log-ratio is a sum of many
small terms and the CLT applies. Checked on a product of two-state reversible
chains chosen to be no circuit family at all, `erf` reproduces the true TVD to
`2%` in that regime and runs `7–9%` low once the per-site deviation is made
large.

#### Phase 1b — the `chi^2` bridge, as an assertion

**Do:** on any row route, assert `eps_a(T) <= sqrt( eps_r^diag(2T) )`.

**Done when:** it holds at every depth above the floor. Both quantities fall out
of the same propagation, so it costs nothing.

**Expect slack, and record how much.** Measured on `graphs/complete`: the bound
holds at every depth and every `n` with about **21% slack, flat in `n`**. A
one-sided assertion with stable slack is doing its job; slack that *drifts* with
`n` is telling you something the assertion itself will never fire on.

**If it fails:** you have a transposed applier. **That is the whole list, and it
is shorter than it looks like it should be.** An earlier version of this step
claimed the bridge also catches dropped class multiplicities and a wrong
reference row. Both are false, and the shared theory now says so:

- **Dropped multiplicities and a wrong reference row are ONE reason, not two,
  and writing them as two is what let a direction argument in.** The bridge
  `TVD <= 0.5*sqrt(chi^2)` is **Cauchy–Schwarz between two quantities formed
  from the same `(P, Pi)` pair**, so it holds for *every* normalised `Pi > 0`
  and **never uses the fact that `Pi` is the correct reference.** Corrupt `Pi`
  and both sides move together; the inequality survives intact and reports
  nothing. Anything that transforms `P` and `Pi` consistently is invisible to
  it **by construction**.

  *Measured, on both members.* A lumped route that drops `m(C)` passes at
  `perfect_matching`, `n = 4`, same-sign — true `TVD = 1.1866e-1` against
  `6.9218e-2`, at `T = 2, 4, 6, 8` — **and passes at `n = 8` on the
  over-reporting corruption too, 27 of 27 over every `h` and `T in {2,4,8}`**,
  which is the case a direction argument gets backwards. The wrong reference row
  this project has actually produced three times — a reversing or stationary
  measure in place of the Haar row — sits on both sides likewise. The bridge
  would catch an *arbitrary* wrong row, which is not the failure mode on record.

  **Do not carry the direction as the reason, which is how this was first
  recorded here, and do not carry the bare retraction either.** "Dropping
  `m(C)` always under-reports, and an under-report satisfies an upper bound
  trivially" is false as stated — but so is "the direction is withdrawn", and
  §0.6 item 3 now carries the measured version: the direction is a property of
  **which corruption**, under in density coordinates and over in mass
  coordinates, `21/21` each way. The reason above needs none of it. The guard
  that does fire is **detailed balance**, catching a dropped class multiplicity
  at `1.5e-1` where the normalisation check misses it at `3.3e-16`.

**So run the multiplicity guards separately, and §0.6 item 3 says which, where
and in what coordinate**: detailed balance, plus the normalisation sum **on the
propagated mass, before the reprojection**, in **both** of its forms. Taken
there it fires immediately — `8.0e-1` at `T = 1` on all four lumping
corruptions. Keep both because each goes blind where the other sees: the
**absolute** form carries the amplification that catches a small deviation but
expires with it (under `1e-12` from `T = 49`, after which a fixed tolerance
passes a live corruption), while the **normalised** form stays flat at
`1.8e-1`–`8.6e-1` corrupted against `4.5e-16` clean over `T = 1..80` and gives
part of that amplification back. §0.6 item 3 has the measured regimes. And use
`A7`'s rank-2 identity as the positive gate on the reference.

> **This bullet previously said `3.3e-16` and `0.768` were the same check on the
> same case, differing only in placement. That is false twice over: two
> families, two objects, two placements**, and it is measured now rather than
> inferred.
>
> - **Placement is real, and worse than "the reprojection makes it green".**
>   Post-reprojection the quantity is an **identity** —
>   `sum_C P[C] - 1 == (sum_C Pi[C] - 1)(1 - <Pi, u>)`, verified to `3.3e-16`.
>   It is the *reference's* normalisation error rescaled, so it carries **zero
>   information about the propagated state** and is inert exactly when the guard
>   above it passes. On the corruption this section itself calls decisive it
>   reads `1.0000000000000000` at every depth.
> - **The other half was never placement.** A different family computes
>   `abs(bad.sum() - 1)` two lines after `bad = bad/bad.sum()`
>   (`graphs/star/gate_reduced.py`, lines 167 and 158). It is measuring the
>   round-off of its own division and **cannot return anything else** — which is
>   also why the `3.3e-16` quoted against detailed balance's `1.5e-1` above is
>   not evidence that a normalisation check is weak.
>
> **Two checks that behave alike are not thereby the same check.** Both came
> back at machine epsilon; one was an identity and the other was a tautology,
> and the shared symptom is what let them be filed as one case with a
> placement disagreement between them.

> **The generalisable rule, which is why this is worth the space: a one-sided
> assertion catches only errors that push the bounded quantity *through* the
> inequality.** An error that deflates the left side, or that transforms both
> sides consistently, is invisible to it **by construction** — not by bad luck
> and not fixably. Before you write down what an assertion catches, ask of each
> failure mode which way it moves the two sides. If the answer is "down" or
> "both together", the assertion is not the guard for it and you need a positive
> gate instead.

**Do not use the bridge as a substitute for keeping the row.** It reads depth
`2T` to bound depth `T`, and `chi^2(T) ~ lambda_*^{2T}` decays at twice the rate
of what it bounds, so it exhausts its numerical range at roughly half the depth
of the direct route — giving up the deep tail first, which is exactly where the
amplitudes are read. It also needs `A6`, so it is unavailable for brickwork at
even depth. It is a gate and a retrofit.

#### 2.1–2.2 The label step is a *different claim about a different function*

**Do:** measure the additive argmax table in its own right.

**Done when:** you have `argmax_b TVD_b` as a function of `(n, T)`, with tie
counts **carrying the unit they are counted in**, recorded as its own claim with
its own verified range.

**"With tie counts" is not enough, and this is the same failure as §0.6 item 3's
coordinate.** "Tie count" names at least three different integers on this grid
and they differ by a class multiplicity:

| the count | what it counts |
|---|---|
| **weights** | how many query weights `h` attain the max — the reduced coordinate |
| **labels** | how many labels do, i.e. `sum_{h in argmax} C(n, h)` |
| **columns** vs **label-pairs** | the same split one level up, on a pair readout (§D) |

**They are not close.** On `perfect_matching` at `n = 4` the additive argmax is
the weight-2 class: **1 tied weight, 6 tied labels**. On `graphs/complete` the
mixed argmax ties **1 weight = `n` labels** and the same-sign one ties
**1 weight = 1 label** — so the ratio is not even a fixed function of `n` across
sectors. And the mistake is on record as a live audit finding, not a
hypothetical: a **column** count quoted as a **label-pair** count on a
`relative_strong` row, where the two run `1` against `4, 6, 8, 10` at
`n = 4, 6, 8, 10`.

**So: record both, and name the unit in the field itself.** A `tie_unit` string
beside the number ("query weights `h`; the same argmax is `C(n,h)` labels") is
the whole fix, and it is what makes a downstream gate able to compare like with
like — a gate comparing a dense route's label count against a reduced route's
weight count fails for a reason that is not a defect. **An unlabelled tie count
is an unlabelled number** (rule 22), and a tie count is exactly the kind of
integer that looks self-describing and is not.

**If you reuse the relative-error claim: that is the single most likely error in
reusing this playbook.** The additive argmax is **empirically a different
label** — measured to differ from the relative-error argmax over most of the
depth range on every fixed graph tested, and it is a weight-2 label for
`perfect_matching`'s same-sign sector at `n = 4`. A dominant-label claim proved
for `relative_weak` does not transfer.

**And fixing the label is a lower bound, not a shortcut.** A production route
evaluating one `b` reports `2 TVD_b <= eps_a`, exact only while that label
remains the argmax. Anything reported past the largest `n` at which an all-label
sweep was actually run is a lower bound and must be labelled one.

#### 2.3–2.5 The truncation changes character, and the free check is gone

**This is the substantive difference and it is not cosmetic.** An `l1` norm is
not a quadratic form, the modes do not decouple, and **there is no expansion of
`||w_T||_1` as `sum_i c_i lambda_i^T` with any signs at all** (nor for a signed
linear functional such as a mean offset, which *is* a spectral sum but with
coefficients of either sign). So the truncation here approximates the deviation
**vector** and then applies the readout, rather than truncating a non-negative
sum. Three consequences:

1. **The truncation is no longer a lower bound.** It can over-report, and in the
   mixed sector it does, by `1e13`.
2. **§0.4's free check is unavailable.** "An estimate above the truth is a bug"
   is not true here. Do not carry that check across.
3. **The error factorisation of §0.5 does not apply as written**, so the
   "geometric in depth means truncation, flat means label" attribution test is
   not available either.

**The rank step (2.4) is therefore not optional here — it is the step.** At the
wrong rank a quadratic readout costs a factor `1 + R_r` and stays a lower bound;
an `l1` readout costs the **cancellation ratio** and can exceed the truth. The
measured contrast: rank 2 in the mixed sector gives `-0.01` layers, rank 3 —
which breaks the second pair — is wrong by `3.9e5` relative at `n = 64`.

The rank-`r` estimate is

```
eps_a_hat(T)  =  2 lambda_1^T  max_b  || ( sum_{i<=r} u_i(b) u_i )^+ ||_{L1(pi)}
```

treating the cluster as one rate. **The amplitude is an `l1` functional of the
cluster projection** — so this notion arrives at the projector formulation from
the definition rather than from the pathology.

**At `r = 1` this has a closed form in the eigenvector alone, and that is the
step that makes the amplitude derivable instead of fitted. Write it down before
you reach for a closure.** Under `A6` + `A7` every non-stationary right
eigenvector is `L2(pi)`-orthogonal to the constant, so `<pi, u_1> = 0`, so
`E_pi[u_1^+] = E_pi[u_1^-] = (1/2) E_pi|u_1|`. The bracket is then a *scalar*
times a fixed vector, `(u_1(b) u_1)^+ = |u_1(b)|` times whichever half matches
the sign of `u_1(b)`, and the `2` out front cancels the half exactly:

```
<pi, u_1> = 0   =>   eps_a(T)  =  lambda_1^T * max_b |u_1(b)| * E_pi|u_1|
```

with no `erf` and no fitted constant. **Both factors are functionals of one
object — the dominant eigenvector — so this is where §2.5b pays for itself**:
on a family that has produced a semi-empirical `u_1` as an object, the additive
amplitude is `[D]`, not `[F]`, and the closure becomes something you *ablate
against* rather than something you assume (§C 2.8, rule 21).

**At `r = 2` with a localized member there is a closed form too, and it is
`T`-linear rather than a constant amplitude.** The splitting does not drop out,
it multiplies `T`; §2.5b's `r > 1` branch derives both it and the resulting
`eps_a = lambda_1^T b(n) (T - T_0(n))`, with `b` a rate times a boundary value
times an `L1` integral and nothing exponential in it. Use that rather than
fitting `b`, and read this section's `r = 1` formula as the degenerate case of
it where the splitting is absent.

**Assert `<pi, u_1> = 0` numerically rather than assuming it.** It is one
reduction and it is simultaneously the check that what you are holding is the
eigenvector and not a surviving stationary component (§0.6 item 6, the
too-clean plateau).

**And it demotes `erf` to an ablation with a known cost, which is what a third
approximation should look like.** Substituting `A = max_b u_1(b)^2` into
`eps_a = 2 erf(sqrt(D(2T)/2)/2)` and taking the small-argument limit gives
`max_b|u_1(b)| sqrt(2/pi) lambda_1^T` — **the `erf` closure replaces
`E_pi|u_1|` by `sqrt(2/pi)` and changes nothing else.** So it is not an
independent route to the amplitude; it is this formula with one factor
frozen at its Gaussian value. Measured on `graphs/complete`, `n = 16..128`,
`q = 2` and `q = 3`: the `l1` route costs **`0.000` layers at both `q`**, and
the `erf` closure costs **`+0.57` layers, flat in `n`, at `q = 2`** — the gap
being exactly `E_pi|u_1| = sqrt(2/pi)(1 - 0.686/n)` failing to be `sqrt(2/pi)`.
**A closure whose entire cost is one identifiable factor is a closure you can
delete.**

> **Carry the `q` with that number, because the closure's cost is not one
> number.** At `q = 3` the same `erf` column runs `-0.43, +0.47, -0.07, +0.48,
> -0.44, +0.49, -0.12` over `n = 16..128` — **sign-alternating and not flat**,
> where the `l1` route is still `0.000`. So "`erf` costs `+0.57` layers" is a
> `q = 2` statement and reads as a stable offset that could be absorbed into a
> constant; the two-`q` picture says it cannot (rule 21). **A closure measured
> at one `q` has not been measured.**

#### 2.3b Report `C/A`. This is the substitute for the check you cannot have

**Do:** alongside every estimate, compute

```
A  =  || ( sum_{i<=r} u_i(b) u_i )^+ ||_{L1(pi)}       the amplitude, as above
C  =  sum_{i>r} | u_i(b) |  || u_i ||_{L1(pi)}          the same sum, absolute values, no positive part
```

and report `C/A`.

**Done when:** `C/A` is reported with every number this notion produces, at
every `n`.

> **Pending — read this before you try to compute `C`.** As written, `C` needs
> **every** eigenvector above the cut, and §0.3 and §2.5 forbid exactly that
> ("at `r > 1`, compute the projector; never two amplitudes and a difference";
> "never form `S` in any basis"). So this step mandates a quantity its own
> conditioning rules will not let you obtain, and `approximations.tex` gives no
> route either — **the theory does not resolve this yet.** It is with the
> Theorist. Until it comes back: report `A`, report the rank `r` and `g_out(r)`
> that justify it, and say plainly that `C/A` is not yet computable by a route
> this document licenses. **Do not** substitute a cheap proxy — an
> `L2`-flavoured surrogate for `C` is exactly the substitution §0.3 says cannot
> certify an amplitude — and do not quietly drop the line. A named gap here is
> fine; a number of unknown provenance in its place is not.

**Why, exactly.** `TVD` is `1/2`-Lipschitz in `L1(pi)`, so the **absolute** error
of the rank-`r` truncation is at most `C lambda_1^T (1 - g_out(r))^T` — governed
by *the same outer gap* as the quadratic case. **At the right rank there is
nothing wrong with these notions; the additive scheme is not intrinsically worse
than the relative one.** What is not the same is the **relative** error:
dividing by `eps_a ~ A lambda_1^T` gives `(C/A)(1 - g_out(r))^T`, and `A` is the
amplitude *after* whatever cancellation occurs among the retained modes while
`C` is a sum of absolute values and knows nothing about it. **The cancellation
enters the relative error as a division, not as a subtraction.**

**If `C/A` is large:** you are at the wrong rank, and no amount of care in the
readout will recover it. **If you do not report it:** the route has not reported
its own conditioning, and no downstream check recovers that either. This is the
one number that should be standard output for these notions.

#### 2.8 Ablate — and remember the closures are a third approximation

**The `e^D - 1` and `erf` forms are closures, not "the readout of the scheme".**
They replace the exact functionals by smooth functions of a single scalar
statistic `D`, on the strength of a concentration or fluid argument about the
label distribution. They are neither of this document's two approximations, they
are family-side, and they carry their own error — for one family a fitted
constant of about `20` that no ablation has removed. **The scheme's readout is
exact**; the closure is the third thing to switch off in 2.8, and in the one
worked ablation in this project it was where the whole gap lived.

#### Where these notions are and are not available

- **`additive_weak` / `measurable_weak` need `A3` alone for the central
  identity** — the only notion in this document whose central identity needs
  nothing else — plus `A5` via the layer decomposition. In particular they do
  **not** need `A1''`, so the **exact quantity** is computable at even brickwork
  depth where the relative error's diagonal route is unlicensed.

  **That is the reduction's assumption list, and it does not license the
  scheme.** The rank-`r` estimate this section writes above is read off the
  reversible expansion, so it needs **`A6` + `A7`** — and `A6` fails for
  brickwork at even depth, because the layer word is not a palindrome (§0.6
  item 4). **So at even brickwork depth you can compute these notions exactly
  and cannot approximate them with this scheme**, exactly as in §B and for
  exactly the same reason. Availability of the quantity is not availability of
  the method; check the table at the head of §A–D, not the bullet you are
  reading.
- **`additive_strong` / `measurable_strong` are exactly the notions `A1`'s
  failure at even brickwork depth costs.** The row `l1` functional is the one
  thing the `L2(pi)`-adjoint does not preserve. Measured for
  `brickwork/open_boundary` at `n = 4`, depth 2: two orientation words *within
  the same-sign class* give `eps_a = 0.8235` and `1.2706`. **Do not compute #6
  or #8 at even depth in that folder** — the sector reduction is maximising over
  a strict subset of the orientation words, and the under-report is in the
  direction that certifies a design which has not been certified.
  `brickwork/periodic_boundary` is rescued by its shift automorphism, which
  makes the reversed kernel a *relabelling* of the forward one; individual rows
  move by up to `0.15` while the maximum does not move at all. Record that as a
  property of the functional, not of the ensemble — a future functional that is
  not a max over all labels would not inherit it.

**One cross-check worth keeping, because it routes around the main proposition
entirely.** The *squeeze*: if `eps_r^same < TVD^mixed` then the same-sign branch
cannot attain the maximum whatever its adaptive value is, giving
`measurable_strong = additive_strong` with no adaptive-collapse argument. Two
conditions, both of which have caught people: it needs the **max-over-labels**
weak relative error, not an anticoncentration curve; and its premise is a
*measured* inequality, holding from `T = 3` at `n = 6` and `T = 4` at `n = 8`
and **never** at `n = 4` out to `T = 12`.

---

### D. `relative_strong` — not a phase list, and this is the finding

**This notion is strictly harder than `relative_weak`, not simpler.** It is
missing an approximation rather than having a simpler one, and writing a phase
list for it would be writing a list with a hole in the middle. What follows is
the shape of the hole and what to do meanwhile.

**Why the label step disappears — in the general case, which is not necessarily
yours.** In the mixed sector the diagonal collapse is false **without a
hypothesis on the ensemble**: on a locally invariant non-PCG witness ensemble
the off-diagonal beats the diagonal by `5.7x` at `T = 1` and `5.1x` at `T = 3`.
That is why `shared/` must take the max over `4^n` **pairs**, not over `2^n`
labels. **There is no dominant-pair
theorem for any family, proved or conjectured**, so that step has no
approximation at all — only exhaustive evaluation, which needs the whole
`2^n x 2^n` array. **The wall is a memory wall, not a time wall.**

**Read the rest of this section as the shape of the problem where no gate-rule
hypothesis is available — and check whether yours is available before you build
any of it.** On five of seven folders the collapse is a theorem, the wall is not
there, and none of the machinery below is needed. The condition, the cells and
the riders are under "on most of this grid that question is already answered"
further down.

*(**Where the wall falls is currently an open number.** This document used to say
"2 GB of live float64 at `n = 12`", faithfully reproducing
`convergence_reductions.tex` §2.4(e) — and the arithmetic there is wrong:
`2^12 x 2^12 x 8B` is `134 MB`, and `2.1 GB` is `n = 14`. The `n ~ 12` figure is
not an independent measurement that happens to sit beside a bad calculation; the
source derives it **from** that calculation ("2 GB at `n = 12`, so `n ~ 12` is
the wall"), so correcting the arithmetic moves the conclusion. The fix is with
the Theorist. Meanwhile: **size the array yourself from `2^n x 2^n x 8B` plus
whatever copies your route holds live, and do not plan against `n ~ 12` as
though it were established.** The shape of the claim — a memory wall, not a time
wall — is unaffected.)*

**Vocabulary collision, flagged because it would be easy to make.** This "pair"
is a pair of **labels**. The near-degenerate "pair" of §0.3 is a pair of
**eigenvalues**. Two different open problems, and they are unrelated.

**Why the amplitude step survives in form but not in character.** The
off-diagonal coefficients are products `u_i(a) u_i(b)` and are **signed**, so the
truncation here is of a signed sum and §0.4's free check is unavailable — the
same loss as the additive notions, arriving by a different route. The scheme is
*half* present, and the surviving half is the weaker version: amplitude yes but
unsigned, label no.

**The useful question is not the one it looks like.** Wherever the diagonal
collapse *is* licensed, this notion becomes `relative_weak` with a sector max,
and the label step, the sign, and the free check all return together. So for a
new family the question to ask is **"does `A1''` hold in the mixed sector?"** —
which is already in the shared assumption audit and is far easier to settle —
and not "is there a dominant-pair theorem".

**And on most of this grid that question is already answered. Do not measure
it.** The shared theory proves a *sufficient condition for `A1''`*, and it is a
condition on the **gate rule**, not on the connectivity:

> **A layer that is a mixture over gate sets of tensor products of independent
> Haar gates on *disjoint supports*, i.i.d. across depth (`A2`), has
> `Delta = Phi_E - Phi_Haar >= 0`. Hence `Delta_T = Delta^T >= 0` at EVERY
> depth, odd included, hence `A1''` at every depth, hence the sector's global
> pair max EQUALS its global diagonal max.**

That is `convergence_reductions.tex`'s proposition that a layer of Haar gates is
PSD (`prop:haarlayerpsd`), fed through its Gram-collapse lemma
(`lem:gramcollapse`) and that lemma's gate-rule corollary
(`cor:gramgaterule`). **Check your `LAYER_RULE` against the hypothesis, cite the
corollary, and skip the measurement.** Where it applies, this notion is
`relative_weak` with a sector max and the whole §D apparatus above is
unnecessary — no `4^n` pair sweep, no memory wall, no dominant-pair question.

**Which cells. Five of seven folders, and getting the count wrong in either
direction costs something.** `perfect_matching` (`uniform_random_matching`) and
all four `graphs/*` (`edge_averaged`) satisfy the hypothesis at every depth.
`brickwork/*` does **not** — it fails `A2`, so the corollary is unavailable
there and citing it in `families/brickwork/*` would be citing a theorem whose
hypothesis is violated; brickwork gets the same collapse at *odd* depth by a
different argument (`lem:palindrome`), with the opposite parity. **Same
collapse, different licence — carry the licence, not just the collapse.** And
this is *not* a `perfect_matching` theorem: filing it as one is the error the
theory names in advance, and it would send four `graphs/*` cells to measure a
free result.

**Three riders, each of which changes what you may do with it.**

- **It is a statement about the GLOBAL max and says nothing per row.** The
  per-row claim is measured false: `perfect_matching`, `n = 10`, mixed sector,
  `1013` of `1024` rows attain their own maximum strictly off the diagonal at
  every `T = 2..20`, identically at `q = 2, 3, 5` — while the global max sits on
  a diagonal at all of those depths. A Gram matrix controls
  `max_{b,a}` and gives no control at all at fixed `b`
  (`rem:rowvsglobal`). If you need a row's max, you are outside this corollary.
- **`shared/` may not read the diagonal; your family may.** `shared/notions.py`
  correctly documents that there is *no* diagonal collapse in the mixed sector
  and keeps taking the max over pairs — that is the statement about the
  **general** case, where the gate-rule hypothesis is not available, and the
  constructed non-PCG witness is built to violate it. The two are not in
  conflict (`rem:witnessreconciled`). **A family that has discharged `A2` and
  the PSD proposition may read the diagonal in its own route and must not push
  that into `shared/`.**
- **A collapse *observation* is not a confirmation.** At a small class size or a
  low-rank `u`, the collapse holds for reasons that are not the theorem's;
  check `|C|` and the rank of `u` before quoting any measurement as evidence
  about it, and see the even-brickwork trap at the end of this section, where
  the collapse is numerically exact exactly where it is unlicensed.

**What to do now, concretely.**

**Do:** run the same-sign half on the `relative_weak` playbook unchanged; run
the mixed half by exhaustive pair evaluation to the memory wall; report the max
over sectors, labelled with the `n` it was computed at.

**Done when:** both halves are computed on the overlap and the reported number
names its reach. Two specifics that are easy to get wrong: **include the mixed
sector's all-ones row in the pair max** — it contributes `|1 - 1| = 0` and is
what makes the pair multiset agree with the generalized Choi spectrum, and it
goes into the **row functionals** on the same footing, as a standing assertion
that it contributes `0` rather than as an exclusion (§0.6 item 5); and use the
relative-tolerance support mask, since a computed reference has no exact zeros.

**If it fails:** the failure here is reach, not accuracy, and it is not
something a better implementation fixes. **Escalate the dominant-pair question
as a research item** — whether this notion is computable past the memory wall
depends entirely on its answer, and it is not an implementation detail.

**One consolation:** like the spectral gap, this notion **survives `A1`'s
failure at even brickwork depth**, because the pair-ratio multiset is carried
onto itself by the adjoint. Also note a recorded trap for anyone verifying the
collapse at small `n`: at even brickwork depth the diagonal collapse is
numerically **exact** where it is *unlicensed*, which makes a small-`n` check of
it actively misleading; and the pair max there is attained by a
diagonal/off-diagonal **tie** rather than by diagonal dominance, so any collapse
argmax needs a tie count.

---

## Coverage — how far each notion goes, and what is open in it

| notion | status | what is open |
|---|---|---|
| `relative_weak` | **full playbook**, Phases 0–3 | The rank step (2.4) has now been exercised on **seven** cells, and it was **re-keyed** as a result: the criterion is `D(1)` on the live modes, not `g_out(1)`. What is open is one level down — whether the *stabiliser filter* can be stated as a theorem rather than measured per label, and `R_0` in the handover depth is observed rather than bounded, so the handover depth is measured, not certified. |
| `anticoncentration` | **full**, §B | Its regime is **settled** and neither inherited currency was right: `n >= 8` with `n = 6` a definite exception, and `T >= 3n` gates per site rather than `T >= 3` layers. What is open is whether the crossover size is family-dependent — two families measured `8` and `7`. |
| `spectral_gap_weak`, `spectral_gap_strong` | **full**, §A. The two are **one computation** — the sectors are similar (G2), so the strong gap is the weak gap for every family, depth and `n`. | Whether we want a per-family gap *deliverable* at all, given that it cannot be converted into another notion's number. Unaffected either way: G3's spacing report is a prerequisite for every other notion and should be computed regardless. **G3 now asks for four things, not one** — the top two eigenvalues with multiplicities, `c_i(a*)`, `D(1)`, and `g_out(1)` as a companion — because the single number it used to ask for was the wrong one. |
| `additive_weak`, `measurable_weak` | **full**, §C | `C/A` is derived but has been reported on no family yet, so its typical size is unknown — **and how to compute `C` at all is an open hole, not a detail**; see §C 2.3b. (The `chi^2` bridge's coverage is no longer disputed: settled in the auditor's favour, with mechanism and a measured witness, and §C now states the settled scope.) |
| `additive_strong`, `measurable_strong` | **full**, §C, with one folder excluded | `brickwork/open_boundary` at even depth is outside the licence and the under-report is in the dangerous direction. Not a gap in the playbook — a restriction the playbook states. |
| `relative_strong` | **deliberately not a phase list**, §D | The real one. There is **no dominant-pair theorem for any family**, so the label step has no approximation and the reach is capped by a memory wall — **whose location is itself open**, the recorded `n ~ 12` resting on an arithmetic slip now with the Theorist (§D). §D gives the same-sign half, the exhaustive mixed half, and the reframing (ask whether `A1''` holds in the mixed sector, not whether a dominant-pair theorem exists). Closing this is a research item, not an implementation one. |

**Two things this document asks families for and will not default.** The
dominant-label claim, and the **cluster rank — per sector and per stabiliser**.
Both appear in every notion's playbook; neither has a shared source. A route that
supplies its own default for either is making an unrecorded family claim. **Note
what changed in the second one:** the rank was a per-sector spectral fact and is
now a per-sector, per-*label* fact, because the modes that limit a truncation are
the ones present at the label being propagated. A rank recorded without its label
is not reusable at another label — see `brickwork/*`, where a dominant-label
claim that is exact on one cell is `94%` low on its neighbour.

**Four open questions that would change what a family can compute**, in order
of how much:

1. **Is the cluster amplitude — `lambda_1^T ||P w_0||`, computed by projection —
   obtainable in closed form?** It is well posed precisely because the projector
   is the conditioned object and the individual amplitudes are not. Not
   attempted — **2.5b is the step that attempts it**, and its `r > 1` clause is
   this question written as an instruction. Note what the grid says about the
   `r = 1` version of the same question: seven cells have a closed-form
   eigenvalue and **none has a derived amplitude**, so the eigenvector is where
   the unclosed work in Phase 2 actually sits.
2. ~~**Does any family other than `perfect_matching` have a clustered mixed
   sector?**~~ ~~**Is a continuous top-of-spectrum universal to low-dimensional
   connectivity?**~~ **Both answered, and the second answer forced this
   document's rank machinery to be rebuilt.** Seven cells are measured. The
   continuum *is* a low-dimensional-connectivity fact — present on
   `graphs/path`, `graphs/cycle` and both `brickwork/*` cells, absent on
   `graphs/star` and `graphs/complete` — but a **decaying `g_out(1)` is not
   evidence for it**, because `g_out(1)` decays on all six. What replaces the
   question: **can the stabiliser filter be stated as a theorem?** Three families
   found `c_2(a*) = 0` by three different groups (`S_{n-1}`, `Z_n`, reflection),
   which is enough to make the mechanism certain and not enough to make it
   predictable — nobody can currently say, before measuring, which of a family's
   top modes its dominant label annihilates.
3. **What is the deliverable's functional form when the top of the spectrum is
   a continuum?** §2.7's `amplitude x lambda_1^T` ansatz does not apply and
   nothing in this document supplies a replacement. **Still the largest known gap
   — but it is now narrower than it was.** `graphs/cycle` has a derived continuum
   *and* an exact curve that is a single exponential to `8e-4`, because the
   continuum is not live at its label. So the branch is needed only where the
   continuum survives the stabiliser filter, and on the one family where that has
   been checked in detail it did not. **Whether the ansatz fails in practice is
   now a separate question from whether the spectrum is continuous**, and the
   second no longer implies the first.
4. **Is there a dominant-pair theorem for `relative_strong`, for any family?**
   It decides whether that notion is computable past the memory wall at all.

---

## Rules that cut across every step

1. **Never introduce two approximations in one step.** If accuracy degrades you
   must be able to name which one.
2. **Ablate before fitting.** A constant introduced early absorbs the
   diagnosis.
3. **A dominant-label claim is an interval**, with both ends stated and an
   exceptions list. Code refuses outside it rather than extrapolating.
4. **Gate each stage against the previous one on the overlap**, and require the
   overlap to be non-empty.
5. **Residual flat or shrinking in `n` = fittable. Residual growing in `n` =
   structural.** Do not fit a growing residual. An unresolved cluster is the
   known mechanism for the growing case — check it with the two-depth
   local-rate diagnostic (2.4) before reaching for a novel explanation.
6. **Truncate by clusters, never inside one**, and never default the rank to 1.
   The rank is an input — per family, per sector, **and per the label whose
   stabiliser you relied on** — like the dominant-label claim. **Decide it on
   `D(1) = ln(lambda_1/lambda_next)/ln(1/lambda_1)` computed on the modes that
   are live at your label, never on `g_out(1)`**, which decays on every family in
   this grid including the rank-1-legal ones and therefore separates nothing
   (§0.3, §2.4).
7. **On a quadratic readout, an estimate above the exact answer is a bug, not a
   residual** (§0.4). Free, and stronger than any tolerance check. Not available
   on the `l1` notions, which need `C/A` reported instead.
8. **Cross-checking notions against each other certifies almost nothing** —
   they are correlated through `K`. Gate against an independent construction.
9. **Each stage's cheapest instance must fit in 120s.** If it does not, that is
   a speed problem for that stage, not a reason to skip ahead.
10. **Don't scan deep.** Large `T` is pure `lambda_*^T` in every notion; the
    informative depths sit near the crossing.
11. **Report a tie count beside every argmax, and `pi(argmax)/pi_max` beside
    that, and gate it on all THREE of the floor, the plateau, and *every row
    that can move still moving*.** The third gate is not a variant of the first
    two: they are gates on the curve, it is a gate on the array, and a **padded**
    array — rows stopped at their own criterion and held constant — passes the
    plateau test *because* it is a literal constant. That is registry `WC8`: an
    argmax read at a depth borrowed from another notion's curve, on rows frozen
    at `eps_r < 1e-5`, wrong by `5.3e3`–`2.5e4` (§0.6 item 6). **Carry each
    readout's own validity depth, and return `INVALID` past it rather than a
    number.** **And a tie count needs the unit it is counted in** — weights,
    labels, columns and label-pairs are different integers separated by a class
    multiplicity, and quoting one for another is a live audit finding, not a
    hypothetical (§C 2.1). The label says which; the
    reference-measure coordinate says whether it is trustworthy — it is what
    locates you against the **answer wall**, the load-bearing one of a support
    mask's two walls — and on a per-label reference the *only* one, since there
    the mask cuts on this same ratio and the two walls coincide (§0.6 item 2).
    Treat a *too-clean* plateau as a
    symptom, and **a reported constant that equals one of your tolerances as a
    bug** (§0.6 item 6).
12. **The reduction's assumption list is not the scheme's** (§0.8 rule 1). "The
    quantity is computable here" does not mean "this playbook applies here". And
    **carry the readout with every number** — a figure measured on an `l1`
    readout says nothing about a quadratic one.
13. **Re-check the provenance label whenever you touch the number, and the
    number whenever you touch the label** (§0.8 rule 2). They drift
    independently, and the label is the half nothing downstream tests.
14. **A missing prerequisite is not a failed check** (§0.8 rule 3). If the
    module, oracle, reference or family-supplied input a step names does not
    exist, you have no gate rather than a failing gate. Report what was missing
    and stop; do not default it and do not read its absence as a result. **Same
    response in the third case — it exists, but only in a place you are not
    allowed to take it from.** Import, copy and do-without are all forbidden by
    rules that are individually right; report the three-way block rather than
    choosing the least-bad. Wanting it twice is what promotes it to `shared/`.
15. **Break your own gate on purpose** (§0.8 rule 4, Phase 0b). A check never
    seen to fail has not been shown to be a check. Record the margin it caught
    by, on the full object and on the diagonal — the second column is where the
    blindness is — and record **which `n` the corruption actually ran at**, since
    a skipped tooth and a fired tooth look identical in a green summary. **A
    corruption is specified as a shape, never as an instance**: the instance that
    is live on your cell is inert on someone else's, measured on four of seven.
    **And it is per-GATE as well as per-cell** — both standing corruptions are
    inert against a diagonal-collapse gate on every family that has the
    collapse, and the transposed applier scores `6.2e-1`, `7.8e-16` and exactly
    `0` on one cell depending only on which quantity is compared (Phase 0b).
    Liveness is a property of the triple (corruption, cell, readout); a margin
    recorded for one readout certifies nothing about another.
16. **Estimate cost before running, and split by sector** (rule 9 as a step, in
    Phase 0). A prediction over the cap is a result to report, not a job to
    start.
17. **A rule you cannot obey where you are needs a written exemption, not a
    silent skip** (§0.8 rule 5). If you cannot state the exemption in one
    clause, you are skipping a step rather than scoping a rule.
18. **Put the precondition where the fact is USED, not where it is explained —
    and make a symbol agree across sections rather than be defined in each.**
    This document has now **five times** contained the correct information in a
    place nothing consults at the moment of decision: the rank diagnostic filed
    inside a family paragraph while the decision table was keyed on the wrong
    quantity, and **again** when the quantity that actually separates the two
    families turned out to be sitting in that same paragraph; the support test's
    provenance rider stated in the same block as the rule it disqualifies, from
    which an agent took the right rule from the wrong half and manufactured three
    false results; `Err`/`eps_a` used as one symbol by two sections that each
    defined it correctly, at a factor of `2` that reached a reported number; and
    the **two-wall distinction**, whose two halves sat in §0.6 items 2 and 6 with
    neither item saying there were two.

    **The fifth one is the one to learn from, because it inverts the failure
    mode.** The first four were latent: the information was unread. The fifth
    was read — an agent had **both** items open, compared one item's wall
    against the other item's wall, and got the comparison backwards. **A fact
    split across two places is worse than a fact in one wrong place**, because
    the reader who finds both halves believes he has the whole thing. **Being
    wrong is recoverable. Being right in a place nobody stands is not, because
    it reads as coverage** — and being right in *two* places that do not
    acknowledge each other reads as confirmation. When you add a fact, name the
    step that will need it, check that step reads it, and check that nothing
    else states half of it.

    **And the sixth is the fifth's own repair, which is the part that should
    worry you.** In one day a support/answer wall ratio was carried across a
    boundary it does not cross **three times, each time by someone who had just
    been corrected on the previous one**: an implementer compared the two walls
    *within a family* and concluded a repair was worse than the bug; the fix for
    that was nearly carried *between families*; and the table written to prevent
    both then carried it *between reference types*, putting a class-mass wall
    and a per-label wall in one column (§0.6 item 2). **A failure that survives
    two corrections is not a mistake, it is the shape of the fact** — here, that
    a ratio between two walls is meaningless without the coordinate the
    reference is indexed by, which none of the three quotations carried. When
    you write the fix for a comparison error, **name the boundary the quantity
    does not cross**, not just the instance that crossed it; an illustration
    chosen to demonstrate a distinction is exactly where the distinction gets
    violated next.
19. **A check that misbehaves is a claim about a class of cell, not about the
    check.** Before writing "this is unreliable", find the neighbouring cell that
    differs in one property — that is what turned three brickwork defects into
    three *open-boundary* defects, and the second form is an instruction while
    the first is not.
20. **When you withdraw a fact, withdraw what rests on it. Conclusions do not
    retract themselves.** Grep the retracted claim's *words* across the repo
    before you file the retraction, and at every hit ask the second question:
    not "is this sentence still true" but **"was anything concluded here because
    of it"**. "Dropping `m(C)` always under-reports" was filed as one occurrence
    and was in **fourteen files, five of them live assertions** — including
    `gate.py`, where it argued that the `chi^2` bridge's uselessness was a
    **theorem**, and `phase13.py`, where it justified making a gate *optional*.
    Live conclusions resting on a dead premise, which the retraction as filed
    would have left standing. **A retraction that only deletes the sentence
    leaves the argument.** Three riders, each of which cost something here.
    **Docstrings and comments count as places**, and they are the half no test
    fails on. **Check whether the withdrawn half was load-bearing** — here it
    was not, so the fix was to re-ground the conclusion rather than delete it;
    say which of the two happened. And **a retraction can be wrong in exactly
    the way a claim can: by not naming its object.** This one withdrew a
    *direction* without saying which corruption, so the replacement was as
    unqualified as the original, propagated as well, and left both sides locally
    right and neither usable (§0.6 item 3). **Write the replacement to the
    standard you are holding the original to.**

    **And give it a mechanism, because the obligation on its own did not
    work.** `_agents/withdrawn-claims.md` registers each withdrawn claim with
    its pattern, what is true instead, and whether its dependents were
    re-grounded or deleted; `tests/test_withdrawn_claims.py` goes red when a
    registered phrase appears where it did not before. It is a tripwire on
    **reappearance**, not a detector of wrong statements — an occurrence that
    asserts a withdrawn claim and one that records the withdrawal are the same
    bytes — so writing history legitimately costs one `allow:` line, and that
    friction is the point.
21. **Vary `q` before adding digits, and prefer the object to the number**
    (§2.5b). Three `q` settle a closed form; three digits at one `q` settle
    nothing, because `q = 2` is where this problem's structures collide. The
    same rule in its constructive form: derive the **eigenvector**, and the
    eigenvalue and the amplitude follow from it with one failure mode instead of
    two — a recognised decimal is a fit with the fit hidden, and it takes `[F]`,
    not `[D]`.
22. **A recorded value's notion name is a unit claim. A target without its unit
    is not a record.** `shared/notions.py` fixes a normalisation for each
    notion and the name carries it: `additive_weak` is
    `2 max_b TVD` — the diamond-norm distance, `prop:add` — and **not**
    `max_b TVD`. So a routine that crosses a TVD curve at `eps` and writes the
    answer under `notion='additive_weak'` has not recorded a slightly wrong
    number; it has recorded a number in the wrong unit, and the error is a
    **fixed offset in the currency this document judges residuals in**:
    `ln 2 / ln(1/lambda_*)` layers, `0.757` asymptotically at `q = 2` and
    `0.431` at `q = 3`. Measured on `perfect_matching`'s ladder the correction
    runs `+1.148` at `n = 4` down to `+0.759` at `n = 1024` — the size of a
    modelling finding, and it reads as one.

    **This is the general form of a hazard this document already carries twice
    in one instance** — `Err` (`max_b TVD`) against `eps_a`
    (`2 max_b TVD`), in §0.7 and §C, which is rule 18's third example. The
    instance was fixed both times and the shape came back on a third file, so
    take the shape: **the factor is never the interesting part; the missing
    unit is.**

    **Mechanically, three things, and they are cheap.** Put the conversion in a
    **named constant** rather than a literal `2` (`NOTION_PER_TVD = 2.0`), so
    that grepping the constant finds every site. Write the **unit string onto
    the row** beside the value — target and value both, since a target in one
    unit and a curve in another is the same bug one level up. And when a series
    already exists in the old unit, **keep it under its own notion name** rather
    than rescaling it in place, so that the two are never silently comparable.
    A row that names a notion and does not name a unit should be treated as
    unlabelled, not as defaulted.

---

## If you need more than this document

- `CONVENTIONS.md` — layout, naming, data formats, the shared/family boundary.
- `families/<f>/theory.tex` — that family's formulas, assumptions, verified
  ranges, and refuted approaches.
- `theory/convergence_notions.tex` — the definitions and the relations between
  notions, with proofs. Go here for *why*, not for *what*.
- `theory/approximations.tex` — the two approximations: what each *is*, what
  error each incurs, how they compose, and the cluster-rank material behind §0.3
  and 2.4. Go here for the proofs of the bounds this document only states, and
  for the open questions a family may run into.
- `theory/numerics.tex` — how to evaluate those forms without the floating
  point lying to you. §2 is the two gauges and the full version of §0.6 item
  4; the rest covers floors, cancellation, and the log-domain product. Go here
  when a number is plausible but you cannot certify it.
- `theory/convergence_reductions.tex` — what we evaluate instead of the
  definitions, and the assumption that licenses each. §3 is the assumption
  audit; the coverage table there says which assumptions hold for which family,
  and **brickwork is the row to watch** — its PSD vectorization is proved at
  **odd depth only**, so a diagonal-collapse or eigenspace argument used there
  at even depth is outside the proved region.
- `SOURCE_INVENTORY.md` §6 — the structural anti-patterns to hold a design
  against.
