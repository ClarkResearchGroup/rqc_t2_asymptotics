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

Status: **weak relative error is written in full.** The coverage table below
says which notions are not yet covered and what blocks each. A named gap is
fine; a papered-over one is not.

---

## 0. Facts you need before you start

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

- **The stationary measures are not symmetric between sectors.** Mixed has one:
  `pi(a) ~ (q^2-1)^#{i : a_i = 0}`, independent of `b`. Same-sign has **two** —
  one per parity class of `|b|`. Reaching for "the" stationary measure is a
  recurring source of error.
- **A bug in `K` is a bug in all nine notions at once, and in a correlated
  way.** So cross-checking one notion against another certifies almost nothing.
  The kernel must be gated against an *independent* construction — one that
  shares none of the closed forms, the factorisation, or the Haar reference.

### 0.2 Weak relative error, precisely

```
eps_r  =  max over b, a  | R_b(a) / pi_b(a)  -  1 |,     same-sign sector
```

**It collapses to the diagonal `a = b`.** In the same-sign sector this collapse
always holds, so what you actually evaluate is

```
eps_r  =  max over b  | K^T(b,b) / pi_b(b)  -  1 |
```

(The collapse is licensed by PSD vectorization of the moment operator. It holds
unconditionally in same-sign; in the **mixed** sector it can fail, and there is
a known ensemble where the off-diagonal beats the diagonal by 5.7x. That is a
strong-notion problem, not yours — but never carry the collapse across.)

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

### 0.3 The dominant-eigenvector approximation, general form

With `lambda_i` the eigenvalues of `vec(Phi)` and `P_i` the eigenspace
projectors,

```
M  =  max_a  sum_{i>0}  ( ||P_i vec(rho_a)||^2 / ||P_0 vec(rho_a)||^2 )  lambda_i^s
```

At large depth only `lambda_1` survives:

```
log M  ~  s log lambda_1  +  max_a log( ||P_1 vec(rho_a)||^2 / ||P_0 vec(rho_a)||^2 )
```

**The amplitude is a projection-norm ratio onto the dominant eigenspace** — not
a free constant, and not the eigenvector by itself.

**Why the amplitude is worth the trouble** (this is the project's entire
premise, so it is worth being able to state): using only the spectral gap
amounts to assuming the optimal experiment lies *entirely* in the dominant
eigenspace, which straightens the "elbow" — the rapid early drop — out of the
error curve. Empirically those drops are large and fast, meaning most of the
dominant irrep's norm sits in eigenspaces with eigenvalues far below
`lambda_1`. Sharper still: converting a gap to a TVD costs `sqrt(1/pi_min)`,
which is `~2^n`, so a constant spectral gap only certifies `T = O(n)`. **The
`O(log n)` truth lives in the amplitude, not the gap.**

### 0.4 The two approximations are not symmetric — treat them differently

| | dominant-eigenvector | dominant-label |
|---|---|---|
| what it is | a method | a per-family theorem |
| shared | the whole pipeline: mean map -> Koenigs/Schröder linearizer -> amplitude -> readout | only the *shape* of the argument |
| family | **exactly one object: the mean map** | the claim, its proof, its verified range, its exceptions |
| known failures | — | changes identity at a crossover; false at large depth for at least one family; verified only to `N <= 24` for another |

**The operational consequence.** Shared code may compute argmax tables,
handover depths and claim records — the machinery to *state and check* a
dominant-label claim. It never supplies the claim. No shared route takes a
label shortcut by default; a family opts in with a claim, and the call
**refuses outside that claim's verified range** rather than extrapolating.

### 0.5 Five conventions that silently produce wrong numbers

None of these is conditional on any assumption — except item 4, which says so
explicitly. Every one has produced a wrong number in the source work.

1. **Direction.** Rows carry probability; columns do not. The transfer acts on
   the right of a row vector: `R_{t+1} = R_t K`. A transposed applier
   propagates columns, which are *not* probability vectors. Every **diagonal**
   readout is blind to the difference — `diag(M^t) = diag((M^T)^t)` — so it
   first appears the moment you keep a whole row. A TVD taken against the wrong
   one is not inaccurate, it is meaningless. Name any applier for the direction
   it carries.

2. **Support — this one is a weak-relative-error trap specifically.** Form
   ratios only where `pi_b(a) > 0`, and test that with a **relative
   tolerance**, never a bare `> 0`. A reference row computed from traces places
   its exact zeros at `+/-1e-17`; a bare `> 0` admits them and the ratio is
   noise. Upstream this produced a spurious `eps_r = 1.078` on an ensemble
   whose true value is exactly `0`. Closed-form references have exact zeros and
   are safe; computed ones are not.

3. **Class multiplicities.** Any lumped or symmetry-reduced route reports
   numbers wrong by the class multiplicities if you forget them — **and wrong
   plausibly.** This is the most dangerous item on the list, because
   symmetry reduction is exactly what Phase 1.3 does to reach large `n`. A
   reduced-route number that merely looks reasonable has not been checked.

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

### 0.6 Normalization — settle it before you believe any slope

At least three different exponent conventions are in play across the source
material, and conflating them changes a slope by a factor of order `n`:

- the paper uses `lambda_i^s` with **`s` = circuit size, i.e. gate count**;
- the family asymptotics use `D(T) = A lambda_*^{2T}` with **`T` = layers**;
- and one layer of a perfect-matching-style family is `n/2` gates.

The readout also differs by notion, and this changes the functional form rather
than a constant:

```
relative:            eps_r(t) = e^D - 1        (exponentiates; ~ D for small D)
additive/measurable: Err(t)   = erf( sqrt(D/2) / 2 )   (error-functions)
                     same D(t) = A lambda_*^{2t} in both
```

**The 30-second self-check.** Take your exact curve at the largest `n` you
have. Over the depths where `eps_r` runs between about `1e-3` and `1e-1`, fit
`ln eps_r` against `T`. Because `eps_r ~ D = A lambda_*^{2T}` there, the slope
should be `2 ln lambda_*` per layer. If your measured slope is a *clean
multiple* of what you predict — `2x`, `n/2 x`, `n x` — that is a convention
mismatch, not physics. **Fix the convention. Never absorb it into a fitted
constant.**

---

## Phase 0 — before any family work

**Do:** confirm the shared route reproduces the small-`n` exact oracle, on this
family, in the sector you are working, for all nine notions.

**Done when:** the generic route and the definitions-only oracle agree to
tolerance at small `n`, and the kernel's assert-oracles pass.

**If it fails:** stop. Everything downstream inherits the error, and per §0.1 a
kernel bug corrupts all nine notions in a correlated way, so nothing later will
catch it. This is a shared-layer bug, not a family bug.

*(No code paths yet — placeholders until `shared/` exists. The oracle and the
non-family counterexample generator both exist upstream and are inbound; see
`SOURCE_INVENTORY.md` §5.)*

---

## Phase 1 — get exact data far enough out

The goal of this phase is **not** an approximation. It is a trustworthy exact
curve that reaches far enough in `n` for asymptotic behaviour to be visible.
No approximation is introduced anywhere in Phase 1.

### 1.1 Run the generic route; find how far it reaches

**Do:** run the general `2^n` route for this family across `n`, recording
depth-to-reach-`eps` for `eps` in `{1e-1, 1e-2, 1e-3}`. Order instances
cheapest-first and checkpoint, so a 120s window always yields rows.

**Done when:** you know the largest `n` reachable inside the cap, and have the
curve up to it. For orientation, the full `2^n` route reaches around `n ~ 12`
(it exists to be obviously correct, not fast); a lumped pair-chain route
reaches `n ~ 40`; a specialised `O(n)`-state chain reaches `n` in the
thousands.

**Don't:** scan to large depth. At large `T` every notion is pure
`lambda_*^T` and tells you nothing new — the informative depths sit near the
crossing. Deep scans burn the budget for no information.

### 1.2 Ask whether the asymptotic regime has appeared

**Do:** plot depth-to-reach-`eps` against `ln n`, one curve per `eps`. Fit the
slope `dT / d ln n` over the largest half-decade of `n` you have.

**Done when: the slopes for the three `eps` values agree.** That agreement is
the test — a common slope is what "asymptotic" means operationally, and its
common value is the number your formula will later have to reproduce.

For calibration, a family where this worked: measured slopes came out
`0.543, 0.537, 0.534` for the three `eps` (converging on a predicted `0.5457`)
in one sector, and `2.679, 2.669, 2.662` (predicted `2.6733`) in the other.
**Both confirmed to better than 1%.** That is the standard of agreement to aim
at, and note the drift is monotone in `eps` — a small systematic residual, not
scatter.

**If the three slopes disagree**, there are exactly two diagnoses and they are
easy to tell apart:
- *You are not asymptotic yet.* Go to 1.3 and reach larger `n`.
- *You have a normalization error.* Run the 30-second self-check in §0.6
  first — it is much cheaper than the symmetry work, and a convention mismatch
  looks exactly like "not asymptotic yet".

**Also ask, before assuming:** do we *expect* straight-line scaling for this
family at all? The slope differs by sector by a factor of ~5 in the calibration
family above, so "no straight line" may mean you are looking at the wrong
sector, not that the family misbehaves.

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

**Done when:** the reduced route agrees with 1.1 on the **overlap**, and the
overlap is non-empty. Agreement on an empty overlap is not agreement.

**If it fails — check the class multiplicities first.** Per §0.5 item 3, a
lumped route that drops multiplicities is wrong *plausibly*. Suspect this
before suspecting the physics.

**Escalate:** this is the step to ask for correctness and speed audits. It is
the highest-risk step in Phase 1 — it is where family-specific cleverness
enters, and the auditor is already carrying "plausibly wrong numbers from
symmetry reduction" as a standing checklist item.

---

## Phase 2 — build the semi-empirical formula

Approximations start here, **one at a time**, each checked against the Phase 1
exact curve before the next is introduced.

### 2.1 Measure the dominant label — do not guess it

**Do:** compute the full argmax table: which label attains the max, as a
function of `(n, T)`, per parity class, across your whole exact range.

**This is nearly free and you should not skip it.** The existing routes keep
one number per label and throw the rest of the row away; keeping the whole row
costs one extra `O(2^n)` reduction per depth on a step that already costs
`O(|E| 2^n)`.

**Guess only the *form* of the answer in `n`** — never the identity of the
label at a given `n`, which you can simply measure. This is the single largest
change from the informal version of this playbook: the guess is smaller and
starts from data.

**Done when:** you have argmax as a function of `(n, T)` over the exact range,
per parity class.

**Expect it to change identity with depth.** In one worked case the optimal
label at depth 0 is all-ones, with multiplicative error `~3^n` times the
collisional error at `q = 2`; the all-zeros collision label takes over only for
`n >= 7` and at least 2 gates per site, and below that the source reports no
general pattern at all. In another, the worst row is `h = n` (exactly tied with
`h = 0`) for every even `n >= 6` — **but `n = 4` is a documented exception where
`h = 2` wins by 34%.**

### 2.2 Record the claim as an interval, with both ends

**Do:** write down the dominant-label claim: sector, the claimed label, the
handover depth past which it dominates, the verified range in `(n, T)`, the
**exceptions**, and a status tag.

**A dominant-label claim can fail at both ends, and usually does.** Early:
crossover and small-`n` anarchy (§2.1). Late: in the calibration family the
assumption that the max is attained at the extremal label is the one item in
its derivation that is neither definition nor proof, and it is **false in the
large-depth regime**. So the claim is an interval in `T`, never a bare
statement.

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

**Done when:** the residual is stated **in layers of depth** — the deliverable's
own currency — and is **flat or shrinking in `n`**.

**This is the criterion that matters most, so use it everywhere below too:**

> A residual that is flat or shrinking in `n` is a constant you can fit later.
> A residual that **grows** in `n` is a structural error, and fitting it will
> hide the bug rather than fix it.

For calibration: a converged approximation in this project landed at `-0.004`
layers of residual at `n = 8192`, shrinking like `N^{-1/2}`; the harder sector
sat at `+1.2` to `+2.1` layers but **flat in `N`** from `n ~ 2000`, which is
what made it a one-constant fit rather than a broken derivation.

**If it fails:** go to 2.7 (ablate). Do not proceed to 2.4 with a known
unexplained residual — you will not be able to attribute the next one.

### 2.4 Find the dominant eigenvector numerically; check

**Do:** get the dominant eigenvector numerically and form the amplitude — the
**projection-norm ratio** `||P_1 vec(rho_a)||^2 / ||P_0 vec(rho_a)||^2` of
§0.3, at the dominant label. Check that keeping only the dominant eigenspace
reproduces Phase 1.

**Pick the gauge by conditioning, not by symmetry** — §0.5 item 4. Below the
family's measured `n` ceiling, symmetrise and use `eigh`: it is valid, and it
is strictly faster. Above the ceiling, stay in the stochastic gauge and use a
general non-symmetric solver — the symmetrised solve will not error there, it
will return plausible noise in the tails, which is precisely the part of the
vector this step is about to read.

**Done when:** the restriction reproduces the exact curve **at large depth**,
by the residual criterion of 2.3.

**Expect it to miss the early elbow, and do not treat that as failure.** The
whole reason this project computes amplitudes is that the rapid early drop
lives outside the dominant eigenspace (§0.3). Judge this step in the
large-depth region only.

### 2.5 Semi-empirical eigenvalue — do the slope before the amplitude

**Do:** find a semi-empirical form for the dominant eigenvalue, **keeping the
amplitude exact/numerical**. Check the slope `dT / d ln n` against 1.2.

**Why this order** — this is a deliberate reordering of the informal sketch,
which does the eigenvector first. A slope error and an amplitude error are
different diagnoses, and the slope is both cheaper to obtain and cheaper to
check. In the calibration family both slopes came out right to better than 1%
while one sector's amplitude was off by a factor requiring a fitted constant of
`20.1`. Had the constant been fitted first, a *correct* slope would have been
hidden inside a *wrong* amplitude, and the ablation in 2.7 would have had
nothing clean to find.

**Done when:** the slope matches to ~1% with the amplitude still exact.

**Watch for a recorded hazard:** in the calibration family two source documents
give eigenvalue forms differing at `O(N^-2)` — `2/(q^2+1) + 1/N` versus
`2/(q^2+1) + 1/(N-1)`. As *asymptotic* statements they do not conflict, which
is how the discrepancy survived; at finite `N` they give different numbers and
code must choose. Expect this class of near-tie, and record which you chose and
why.

### 2.6 Semi-empirical eigenvector, with the exact eigenvalue substituted back

**Do:** guess a limiting form for the dominant eigenvector, compute its inner
product with the dominant label to get the amplitude, and check — **with the
exact eigenvalue from 2.4/2.5, not your semi-empirical one.**

**This is the one-approximation-at-a-time rule in action**, and it is worth
naming because the informal sketch already does it instinctively. Substituting
both at once makes a failure unattributable.

**Done when:** the residual criterion of 2.3 passes with the exact eigenvalue
in place. Then, and only then, substitute the semi-empirical eigenvalue too and
re-check.

### 2.7 When a check fails: ablate before you fit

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

### 2.8 Fit only what survives ablation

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

## Coverage — what this document covers, and what blocks the rest

| notion | status | what blocks it |
|---|---|---|
| `relative_weak` | **written above** | — |
| `relative_strong` | partial | Same shape, but the diagonal collapse is **not** licensed in the mixed sector, so 2.3's "restrict to the diagonal" becomes a full max over label *pairs* — and the all-ones row must be *included* there even though row functionals exclude it. Needs the reduced form and its cost from `theory/convergence_reductions.tex` §2, which is being written now. |
| `additive_weak`, `additive_strong` | partial — **the best-evidenced next one** | The readout changes from an `l-infinity` ratio to an `l1` row functional, so the asymptotic form error-functions rather than exponentiating (§0.6), and 2.3's "restrict to one label" becomes a TVD over a whole row. A worked closed form of exactly this shape already exists for one family. Needs §2 of the reductions doc, and needs the direction/support/multiplicity conventions of §0.5 live in code — a row functional is where all three first bite. |
| `measurable_weak`, `measurable_strong` | follow additive | At `k = 2` measurable **equals** additive, so these are the additive playbook unchanged. **This is a `k = 2` accident** — it fails at `k >= 3` and must never be quoted as a general fact. |
| `spectral_gap_weak`, `spectral_gap_strong` | not written | Structurally different: no amplitude step at all, so Phase 2 collapses to 2.5. Also mostly a *warning* — converting a gap to a TVD costs `~2^n`, so the gap alone certifies only `T = O(n)` while the truth is `O(log n)`. Blocked on a decision about whether we want a per-family gap deliverable at all, given that. |
| `anticoncentration` | not written | It is one entry of `K` (the all-zeros label), so it is a **lower** bound on the relative error and never an upper one — and the gap between them *is* the dominant-label question. So it is coupled to `relative_weak` rather than independent. Blocked on stating its regime first: below `n = 7` and 2 gates per site the source reports no general pattern. |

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
   structural.** Do not fit a growing residual.
6. **Cross-checking notions against each other certifies almost nothing** —
   they are correlated through `K`. Gate against an independent construction.
7. **Each stage's cheapest instance must fit in 120s.** If it does not, that is
   a speed problem for that stage, not a reason to skip ahead.
8. **Don't scan deep.** Large `T` is pure `lambda_*^T` in every notion; the
   informative depths sit near the crossing.

---

## If you need more than this document

- `CONVENTIONS.md` — layout, naming, data formats, the shared/family boundary.
- `families/<f>/theory.tex` — that family's formulas, assumptions, verified
  ranges, and refuted approaches.
- `theory/convergence_notions.tex` — the definitions and the relations between
  notions, with proofs. Go here for *why*, not for *what*.
- `theory/numerics.tex` — how to evaluate those forms without the floating
  point lying to you. §2 is the two gauges and the full version of §0.5 item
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
