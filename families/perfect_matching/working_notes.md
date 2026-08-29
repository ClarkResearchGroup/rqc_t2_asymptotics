# Working notes — Perfect matching (PM / PCG)

*Long, append-only, timestamped, messy. This file exists so the short documents
can stay short.*

Detailed records go here: what was tried, what failed and why, parameter sweeps
that went nowhere, half-finished derivations, reasoning that was superseded.
Dead ends are worth writing down precisely because they are dead ends — the next
agent should not re-walk them.

Discipline, so this stays useful rather than becoming a swamp:
- **Append; never rewrite.** Correct an earlier entry with a later one.
- **Timestamp and sign every entry** (`## 2026-08-29 — Iggy Implementer`).
- **Nothing here is authoritative.** When something settles, promote it into
  `theory.tex`, `optimizations.md`, or `README.md`, and leave the raw record
  here. A reader must never need this file to understand the family.
- **Don't summarise.** The short docs are the summary; that's their job.

---
## 2026-08-29 — Anna Archivist

Findings from the task A1 read-only survey of `../graph_t2_simplified` that are
**specific to this family**, filed here per `_agents/README.md`'s rule that
family-scoped notes live next to the family. Cross-cutting findings, the
per-file verdicts and the port destination map are in `SOURCE_INVENTORY.md`;
the survey narrative is in `_agents/archivist/log.md`. Nothing was copied from
the source repo — this is description only.

**Everything below is a report about another repo's state on 2026-08-29, not a
result of ours.** Their `strong_designs_code/` was being actively edited during
the survey, so treat anything numerical here as a snapshot to re-verify.

### Ready to promote — answers the `README.md` "TODO: pin down the exact ensemble"

From `tools/eight_notions.py:86` and `strong_pcg/moments.py`:

- **Underlying graph:** the complete graph `K_n`. One layer draws a perfect
  matching **uniformly from all `(n-1)!!` perfect matchings of `K_n`**, and
  applies a gate to every pair simultaneously. `n` must be even (asserted).
- **Gate distribution:** independent **Haar-random two-qubit gates on `U(d)`**,
  `d = q^2`, with `q` the local dimension. Work is done at `q = 2` throughout
  with `q = 3` (and some `q = 5`) as a cross-check.
- **Across depth:** layers are **i.i.d.**, so the depth-`T` kernel is the `T`-th
  power of the one-layer kernel. Recorded as assumption A2 in their
  `derivation.md` §4, and explicitly **false for the permuted-brickwork variant
  PB** — i.e. this is a property of *this* family, not a general one.
- Resulting constants: same-sign gate weights `(p, r) = (0.9, 0.1)` at `q = 2`
  with `c = q/(q^2+1)`; the mixed-sector per-edge rule is `(3/5, 1/5, 1/5)`.

This also settles why this family is a **sibling** of `graphs/complete/` and not
nested in it: both live on all-to-all connectivity, but a perfect-matching layer
applies `n/2` disjoint gates at once, whereas the graph routes define a depth
step as the **edge-averaged** single-gate map. Different transfer operators, and
the source repo keeps them in separate modules and validates them separately.

### Traps — the expensive things to know before writing any code here

**1. The `h <-> N-h` label tie is NOT time-reversal symmetry.** This is the one
I would most like the next person to read. All-zeros and all-ones labels are
exactly tied from depth 1 on, but the mechanism is a **rank collapse** —
`F K_M = K_M` for a site-covering layer — which together with per-gate detailed
balance forces `eps_abar(t) = eps_a(t)`. Their `findings.md` §1.6 exists
specifically to warn against reading it as a flip symmetry, and
`pcg_formula.tex` makes the same point algebraically: `A(h) = A(N-h)` holds
because `f` is even hence `L` is even in `v` — "the algebraic shadow of the
rank-collapse identity, *not* a time-reversal assumption".

Our own `README.md` and brief §4 carry a standing project-wide fact that all
families have time-reversal-symmetric moment operators. That may well be true
of the moment operators. The trap is that **the most visible symmetry in this
family is not an instance of it**, so reaching for TRS to explain the label tie
gives a wrong justification for a right answer. Raised to the Manager as a
Theorist question; not resolved.

**2. The dominant-label claim has a documented domain of validity — port it
conditionally or not at all.**
- same-sign: worst row is `h = n`, exactly tied with `h = 0`, for every even
  `n >= 6`. **`n = 4` is an exception** — `h = 2` wins there by 34%.
- mixed: worst row is the weight-one Pauli `h = 1`, verified over all `h` for
  every even `n <= 28`, `T <= 25`.
- `max_h A(h)` at `h = 0` is verified **exhaustively only to `N = 44`**.
- their assumption A6 (max over labels attained at `k = 0`) is the one item in
  `derivation.md` §4 that is neither definition nor proof, and is **false in the
  large-depth regime**.

**3. The relative error's diagonal collapse is a theorem here but not in
general.** It holds for this family in both sectors because `vec` of a single
Haar gate's channel is an orthogonal projector in both, so a layer is a convex
combination of projectors and stays PSD at every depth. Their
`verify_identities.py` exhibits a locally invariant **non-PCG** ensemble whose
mixed sector beats the diagonal by 5.7x. So the collapse is a family fact that
must not be lifted into shared code.

**4. Two of their `.tex` files state different formulas.** `pcg_formula.tex`
uses `lam = 2/(q^2+1) + 1/N` (0.006 layers accuracy); `pcg_notes.tex` uses
`1/(N-1)` (0.02 layers). Acknowledged in `pcg_notes.tex`'s own abstract.
Whoever writes our `theory.tex` must choose, and should know they are choosing.

**5. `pcg_label_curve` has an untrustworthy regime.** Their
`fable_review/breakage.py` located where `tools.fast_architectures.pcg_label_curve`
stops being reliable in the large-`eps` burn-in regime. The script is
disposable; the boundary it found is not.

### Approaches already tried and refuted — do not re-walk

- **Mehler kernel / Ornstein-Uhlenbeck picture** for the dominant eigenvector:
  tested and rejected, `findings.md` §2.10-2.12. §2.11 is titled "Can the Mehler
  picture give a bound? No".
- **Feshbach split on Fourier-Walsh degree `<=1` vs `>=2`**: tested, fails
  (`findings.md` §2.13, `pcg_notes.tex` §5).
- **The repeat-pair mechanism**: refuted — residual is `O(1/N)`, not `O(1/N^2)`
  (`fable_review/`, exp5).
- Two hypotheses of `ideas/pcg_irrep_block_routes.md`: refuted, `findings.md`
  §2.5. That note carries its own superseded-by-`pm_ensemble/` status header.

`pcg_notes.tex` §5 is literally titled "Two approaches that do not work". Carry
the refutations; they are cheap to hold and expensive to rediscover.

### State of the art over there, as of the survey

Their semi-empirical closed form for the strong measurable error:

    Err(T) = erf( sqrt(D/2) / 2 ),   D = A lam_*^{2T},   lam_* = 2/(q^2+1) + 1/(N-1)
    A^same  = gamma(q) N
    A^mixed = kappa(q) N Lam(q^2(1-1/N))^2 / (q^2-1)

Reported accuracy: **exact in the same-sign sector** (depth residual `-0.004`
layers at `n = 8192`, decaying like `N^{-1/2}`, **no free parameter**), and right
in structure but low by one constant in the mixed sector, fixed by a single
`N`-independent `kappa` (`20.1` at `q=2`, `15.9` at `q=3`). Both slopes
`dT/d ln n` confirmed to better than 1% out to `n = 8192`.

That `kappa` is the only free parameter in their whole asymptotic picture, and
their `ablation.py` attributes the gap to the **fluid closure during the growth
phase** — the erf readout and the Koenigs linearisation are free. **Deriving
`kappa` from first principles is, in my read, the most interesting open question
this family would inherit.**

### Caveat on all of the above
The asymptotics track was uncommitted and being edited minutes before and during
the survey. The propositions and the qualitative structure are stable; the
numbers have already been corrected upstream once. Re-verify before quoting.

---
## 2026-08-29 — Iggy Implementer — I1a: the registry cell goes live

Wrote `families/perfect_matching/ensemble.py` (`LAYER_RULE`, `matchings(n)`,
`layers(n)`, `routes()`) and flipped `shared/registry.ACTIVE` to
`{('complete', 'uniform_random_matching')}`. `R.load(R.translate('pm'))` now
resolves and `R.applier_for(mod.LAYER_RULE)` is `shared.kernels.apply_layer`.

Checked, not assumed: `layers(n)` returns exactly `(n-1)!!` **distinct** edge
sets for `n = 2..12`, and each covers every site exactly once. Verified range
`n in {2,4,6,8,10,12}`.

`layers(n)` returns the MIXTURE-of-matchings shape `apply_layer` wants (outer
list averaged, inner list a simultaneous product), not a flat edge list. That is
the F3 distinction and it is the reason the module declares `LAYER_RULE`.

### PATTERN.md gap #1 — no shared depth-`T` route exists, and PATTERN Phase 0 assumes one

Phase 0 says "confirm **the shared route** reproduces the small-`n` exact
oracle". There is no shared route. `shared/` currently has `kernels`, `notions`,
`numerics`, `registry` — no `solvers.py`. `CONVENTIONS.md` §2 puts "general
solvers over `2^n`: histories, dense `eigh`, ARPACK" in `solvers.py` and lists
it in the *first* column ("needed before the first number"), so this is a
missing shared module rather than a PATTERN defect per se — but PATTERN gives no
failure branch for "the step's prerequisite module does not exist", and its own
Phase 0 parenthetical ("No code paths yet — placeholders until `shared/` exists")
is now stale: `shared/` exists and is still missing the module Phase 0 needs.

The only depth-`T` kernel builder in the repo is `dense_kernel` inside
`tests/test_layer_rules.py`, which is test-local. `shared/` is not mine to edit,
so I am building the two Phase 0 routes inside this family folder, marked for
promotion. Reported to `main`.

### tests/ regression caused by activating the cell (reported, not fixed)

`tests/test_registry.py::test_declared_but_unimplemented_raises_its_own_error`
pins "a declared-but-unimplemented cell raises" **using `perfect_matching`** —
the one family the same file's own docstring in `registry.py` names as the one
to activate first. Activating it makes the test fail:
`1 failed, 123 passed in 20.1s`. Nothing else in the suite moved.

The test is right about the behaviour and wrong about the fixture; any of the
six still-inactive cells (`star`, say) would pin the same thing durably. Not
fixing it — `tests/` is under audit. Reported to `main`.

### Interpreter

`environment.yml`'s `rqc-t2` env has not been created (`conda` is not even on
PATH in an agent shell; `/opt/miniconda3/envs/` has no `rqc-t2`). Running under
`/opt/miniconda3/envs/qaravan-env/bin/python` — Python 3.12.9, numpy 2.1.3 —
which is what `environment.yml`'s own preamble says every script in this repo
has been running under, and it clears the stated floors. Recorded so no number
below is attributed to the pinned env.

---
## 2026-08-29 — Iggy Implementer — Phase 0 gated

**PM's kernel is gated against an independent construction, both sectors, all
nine notions. It passes, and — more usefully — the gate has been shown able to
fail.**

Everything below ran under `/opt/miniconda3/envs/qaravan-env/bin/python`
(3.12.9, numpy 2.1.3), not the pinned `rqc-t2` env, which does not exist.

### What was built (all family-side, all marked for promotion)

- `dense.py` — the generic dense `2^n` route. **Family-independent; belongs in
  `shared/solvers.py`.** Nothing in it mentions perfect matchings.
- `oracle.py` — the definitions-only oracle: `K(b,a) = Tr[Pi_a Phi(Pi_b)]/Tr Pi_b`
  on the full two-replica operator space (`q^{4n}` reals). Also
  family-independent.
- `phase0.py` — the gate, in eight stages, one per invocation.
- `reference/phase0.json` — every number below, in the `CONVENTIONS.md` §7
  schema.

### Results

| stage | result |
|---|---|
| `asserts` | conjugation residual `4.2e-17` (q=2), `1.8e-15` (q=3); local-twirl residual `< 4.2e-17` both sectors both q; reversibility residual **exactly 0.0** both sectors, both parities, both q |
| `kernels` | `max\|K_dense − K_oracle\|` over n=2 (q=2,3) and n=4 (q=2), both sectors, depths 1–6: **worst `3.0e-15`** |
| `notions` | all nine notions agree across both routes at every depth, n=2 and n=4 |
| `haar` | oracle chain at T=60 vs `haar_kernel`: worst `2.3e-15`, **including the mixed sector's all-ones row** |
| `n6_same`, `n6_mixed` | n=6, depth 1, rows {0, 63, 1}: worst `1.9e-14` |
| `teeth` | the gate rejects both deliberate corruptions — see below |
| `crosscheck` | production, this oracle, and the auditor's Weingarten-free oracle all agree to `3.4e-15` |

Two numbers worth calling out because they are *external* agreement, not
self-consistency:

- n=4, q=2, T=6: `additive_weak = 0.032184`, `additive_strong = 0.072371`.
  `tests/test_layer_rules.py` carries `3.218404e-02` / `7.237100e-02` from the
  correctness auditor's independent implementation, computed before
  `apply_layer` existed. Agreement to seven digits by a third route.
- n=2: every notion is **exactly 0**. PM at n=2 is a single Haar gate on the
  only matching, so it is exactly a 2-design; `shared/notions.py`'s docstring
  says so and this confirms it end to end.

### The gate has teeth — this is the part worth keeping

A Phase 0 that passes first time proves nothing unless the oracle can also
reject. `stage_teeth` feeds two deliberate corruptions to the same comparison,
at n=4, q=2, T=4:

| corruption | caught on full kernel | on the diagonal alone |
|---|---|---|
| F3, the edge-averaged mixture over the same six edges | `2.98e-01` same, `1.82e-01` mixed | `9.53e-02`, `6.06e-02` |
| transposed applier | `6.23e-01` same, `2.71e-01` mixed | **`7.8e-16`, `5.6e-17`** |

The second row is `PATTERN.md` §0.6 item 1's mechanism, measured on this family
for the first time: a transposed applier moves the kernel by 0.62 and the
diagonal by `8e-16`. So `anticoncentration` and every other diagonal readout is
*exactly* blind to it, and only a full-row comparison sees it. The claim was
stated in the playbook; it is now a number in this family's reference file.

### Three constructions, not two — and the moment-tensor concern is retired

`tests/test_independent_kernel.py` landed at 18:07, mid-Phase-0, from the
correctness auditor. It is a second independent construction and a *more*
independent one: it derives the two-fold twirl from invariant theory and never
touches `moment_tensor` or `weingarten_s2`.

`oracle.py` does share `moment_tensor` / `sector_superoperator` /
`site_projectors` with the production path. I judged that defensible — those
three *are* the definition of the object, and an oracle that redefined them
would be testing different physics — but it was the one shared surface that
could in principle carry a common-mode error. Running the two against each
other retires the question: **production, moment-tensor oracle and
Weingarten-free oracle agree to `3.4e-15`** over n=2 (q=2,3) and n=4 (q=2),
both sectors, depths 1–3. Recorded as `stage_crosscheck` rather than as a
paragraph, so it is re-runnable.

This is a deliberate duplication of *physics*, which `CONVENTIONS.md` §9
licenses ("two independent implementations of a notion is a real cross-check").
It is not a duplicated utility. That said, the redundancy is real and someone
should decide whether both survive — see the report to `main`.

### Budget: one violation, recorded

`stage_n6` initially ran both sectors in one process: **170 s, over the cap.**
I ran it without estimating first. Split by sector it is 88.6 s (same) and
116.3 s (mixed) — inside the cap, but `n6_mixed` is close enough that a loaded
machine could push it over. It is a one-off gate, not a sweep, so I have left
it rather than optimising; if it needs re-running under load, drop the `b=1`
probe.

### Reach of the oracle, stated rather than hidden

The oracle's state is `q^{4n}` float64: 0.5 MB at n=4 q=2, **344 MB at n=4
q=3**, 134 MB at n=6 q=2. So the exhaustive gate is n=2 (q=2,3) and n=4 (q=2);
n=6 is rows-at-a-time; n=4 at q=3 is out of reach and was not run. The q=3
evidence is therefore n=2 only, plus the closed-form/moment-tensor agreement
inside `shared/kernels.py`. Anyone quoting a q=3 result at n>2 should know the
independent gate does not cover it.

### PATTERN.md gaps found working Phase 0

Running record, per the Implementer brief. Gap #1 (no shared route exists;
no step has a failure branch for its own prerequisite not existing) was
reported after I1a and is recorded by the Planner as P6.

**Gap #2 — Phase 0 does not say what the oracle may share with the thing it
gates.** §0.1 gives a precise and genuinely useful three-item exclusion list
("shares none of the closed forms, the factorisation, or the Haar reference"),
and I built to it. What it does not say is whether the oracle may share the
*moment tensor and the minimal projectors*. That is not a detail: sharing them
is correct (they are the definition; an oracle that redefined them would test a
different object), but the opposite reading — "independent means write your own
Weingarten calculus" — is available from the text and is a large piece of work
aimed at the wrong target. I decided it myself and only found out I was right
because the auditor's Weingarten-free construction landed and agreed.
*Concretely:* one sentence in Phase 0 saying the oracle may share the moment
tensor and the minimal projectors, and must share nothing built on them.

**Gap #3 — Phase 0's success criterion has no tolerance, and a constant one is
wrong.** The text says "agree to tolerance at small `n`" and never says which.
I used `tests/conftest.py`'s `TOL['exact'] = 1e-12`. That happens to work here,
but it does not scale: my residuals go `3.0e-15` at n=4 and `1.9e-14` at n=6,
tracking `2^n * eps_mach`. Extrapolating, n=12 lands at `~9e-13` — brushing a
fixed `1e-12` threshold for reasons that are pure accumulation and not a bug.
The right scale already exists in the shared layer as
`shared.notions.row_functional_floor(n) = 2^n * eps_mach`, but `PATTERN.md`
mentions it only in Phase 1.1's floor-and-plateau, never in Phase 0.
*Concretely:* state Phase 0's tolerance as a multiple of `2^n * eps_mach` and
point at `row_functional_floor`.

**Gap #4 — nothing asks whether the gate can fail, and this was the most
informative thing in Phase 0.** Every other step in the document has an "If it
fails:" branch. Phase 0's is "stop", which is right. But there is no step
saying *verify the oracle rejects a known-bad kernel*, and by §0.1's own
argument that omission is serious: this is the only place a correlated
nine-notion bug is visible, so a gate that has never been shown to fail is
worth exactly as much as no gate. I added `stage_teeth` on my own initiative
and it produced the two best numbers in this phase — including the first
measurement of §0.6 item 1's blindness mechanism (transposed applier: kernel
moves 0.62, diagonal moves 8e-16). *Concretely:* add a Phase 0 step "corrupt
the route deliberately and confirm the oracle rejects it", naming the two
corruptions that are already documented elsewhere in the repo — the F3 layer
rule and the transposed applier. Both are ~15 lines and both are reusable by
every family.

**Gap #5 — §0.6 item 6 (carry the deviation, reproject every step) is stated
unconditionally, but Phase 0 cannot obey it.** Phase 0 compares whole kernels
entrywise; there is no single reference row to deviate from, and no tail is
being read. I judged Phase 0 exempt and said so in `dense.py`'s docstring. The
document does not say it is exempt, and an Implementer who took item 6
literally would either stall or build the deviation gauge two phases early.
*Concretely:* one clause in item 6 scoping it to routes that read a deviation,
i.e. Phase 1 onward.

**Gap #6 — no instruction to estimate cost before running.** `CONVENTIONS.md`
§4 says "Estimate before running" and assigns it to `budget.py`, which does not
exist. `PATTERN.md`'s cross-cutting rule 9 states the 120 s cap as a
requirement but never as a step. I ran a 170 s job. Small, and arguably
CONVENTIONS' problem, but `PATTERN.md` is the document I am told to work from
and it is where the instruction would have caught me.

### What worked — the playbook's author gets no other signal

- **§0.1's three-item exclusion list is the single most valuable sentence in
  Phase 0.** "Shares none of the closed forms, the factorisation, or the Haar
  reference" is specific enough to build against without judgement. In
  particular "the factorisation" is what made me propagate a full operator
  rather than a label vector — which is what makes the depth-2 comparison a
  real test of Markovianity instead of a restatement of it. A vaguer
  "independent construction" would have got a second label-space route and
  certified nothing.
- **§0.6 item 1 is exactly right and now has a number.** It predicted both that
  a transposed applier is caught on a row functional and that it is invisible
  on the diagonal. Both confirmed, `6.2e-01` vs `7.8e-16`.
- **The F3 guard worked preventively, which is the hard kind to notice.** I
  never hit `apply_row_transfer`'s raise, because `PATTERN.md`, `registry.py`
  and `kernels.py` all told me the mixture-vs-product distinction loudly enough
  that `ensemble.py` returned the right shape first time. Three documents
  saying the same thing was not redundant here.
- **§0.7's normalization warning has not yet bitten** — no slope has been
  fitted. Noting it as untested rather than as passed.

---
## 2026-08-29 — Iggy Implementer — Phase 1.1–1.2, weak relative error

Built `deviation.py` (the deviation route, **family-independent, marked for
promotion to `shared/numerics.py`**) and `phase1.py` (four stages). All numbers
in `reference/phase1.json`. Same-sign sector, q=2, `n = 4, 6, 8, 10`.

### 1.1 The curve, and floor-and-plateau

`lambda_2` **within the even parity block** (the block that dominates; the odd
block is strictly faster, as §0.2 says):

| n | lambda_2 (eigensolve) | rho(T) at T>=14 (curve, no spectrum) | amplitude A = eps/lam^T |
|---|---|---|---|
| 4 | 0.546666667 | 0.5466667 | 1.518519 |
| 6 | 0.584000000 | 0.5840000 | 1.849315 |
| 8 | 0.573609911 | 0.5736099 | 3.981407 |
| 10 | — | 0.5491984 | — |

Two independent determinations of the rate agreeing to 7 digits: the eigensolve
on the parity block, and the local rate read straight off the depth curve. The
second is PATTERN 2.4's diagnostic and costs no spectrum.

**Floor-and-plateau passes.** The amplitude `A(T) = eps(T)/lambda_2^T` is
constant to `1e-15` from T=10 to T=50 at every n, with the curve 12 orders
above any floor there. Drift over the last six live layers: `2.3e-15` (n=4),
`4.0e-15` (n=6), `1.4e-14` (n=8).

**The reprojection ablation shows almost nothing at these sizes, and that is
itself the finding.** Three routes on the same instance — deviation with the
guard, deviation without it, and the direct route — agree to better than 1%
until:

| n | direct departs | no_reproject departs | deviation still clean at T=60 |
|---|---|---|---|
| 4 | T=50 | T=55 | 2.78e-16 |
| 6 | T=57 | T=58 | 1.79e-14 |
| 8 | T=54 | never within T<=60 | 1.31e-14 |

The ordering PATTERN §0.6 item 6 predicts is there — deviation beats
no-reproject beats direct — but at depth 50-58, not the "dies near depth 35" the
document quotes. That figure is measured at n=12, where the direct route's
`2^n eps_mach` floor is `9e-13`; at `n <= 8` the floor is 16-64x lower and the
death depth moves out past the range Phase 1.1 tells you to scan. **So at every
size this route reaches, the guard cannot be validated empirically.** I am
carrying the reprojection on the theory plus PATTERN's n=12 measurement, not on
evidence of my own. Recorded as a limitation, not as a check that passed.

Two floor formulas bracket the truth. `deviation.floor_estimate` =
`eps_mach * pi_max/pi_min` is conservative by ~4x; `notions.row_functional_floor`
= `2^n eps_mach` is optimistic by ~6x. The sharp, free indicator is neither: it
is **the depth at which two routes that must agree stop agreeing.**

### 1.1 Argmax — the documented exceptions reproduce exactly

Every argmax carries a tie count (PATTERN rule 11) and all are above the floor.

- **n=6, n=8: argmax is the all-ones / all-zeros pair, tie count 2.** Exactly
  the archivist's trap #1 ("worst row is h=n, exactly tied with h=0, for every
  even n >= 6") and exactly why `notions.best_row` insists on a tie count — a
  bare argmax reports index order, and it reported 63 at n=6 and 0 at n=8 *from
  the same structure*.
- **n=4: argmax is a weight-2 label, tie count 6.** The documented n=4
  exception, and all six weight-2 labels tie. `best_row`'s docstring predicts
  precisely this ("a separate n=4 anomaly has all six weight-2 labels attaining
  the same-sign maximum, where there is no canonical 'the' worst label").
- The identity settles by T=3 (n=8) or T=4 (n=6); at T=1-2 it is elsewhere and
  the tie counts are large (70 at n=8 T=1). PATTERN 2.1's "expect it to change
  identity with depth" is correct here.

### 1.1 The diagonal collapse — I tested the wrong statement first

**Global collapse holds to `1.2e-15`.** `max_{b,a} |u| = max_b |u(b,b)|` at
every n and depth tested. That is the theorem.

I first tested the **rowwise** statement — that each row's max sits on its own
diagonal — and it **fails by up to 0.19**. That is not a defect in the family;
it is not the theorem. §0.4's Cauchy–Schwarz line says why: the bound is
`|u(b,a)| <= sqrt(D(a) D(b)) <= max_b D(b)`, which controls the global max and
says nothing about any individual row. Both residuals are now recorded, and the
distinction is written into `phase1.py` where the next reader will hit it.

### 1.3 (partial) Weight reduction — licensed and gated

The PM layer is a uniform mixture over **all** matchings of `K_n`, so the
ensemble is invariant under every site permutation and the row functional
depends on `b` only through `|b|`. Measured spread across rows of equal weight:
`2.2e-16` (n=4), `1.8e-15` (n=6), `8.9e-15` (n=8) — roundoff.

Carrying `n+1` representative rows instead of `2^n` is what takes the route from
n=8 to n=10 inside the cap. **It is a column-count reduction, not a lumping of
the state space**, so §0.6 item 3's class-multiplicity trap does not arise — the
full `2^n` state space is still carried. Gated on the n=8 overlap: reduced and
full routes give **identical** depth-to-reach at all three levels
(6.6286 / 10.7714 / 14.9142).

### 1.1 Reach, measured

| route | reach inside 120 s | what binds |
|---|---|---|
| full `2^n` rows | **n = 8** (3.8 s for 40 depths; n=10 would be ~1600 s) | `(n-1)!!` matchings, not `2^n` |
| weight-reduced | **n = 10** (13.0 s for 40 depths) | same |
| weight-reduced, n=12 | 686 s for 40 depths — **out** | 10395 matchings x 6 edges |

PATTERN 1.1's orientation ("the full `2^n` route gets to around n ~ 12") is
right about the mechanism and wrong for this family by two sizes, because here
the binding cost is the double factorial in the *mixture*, not the state space.
Going past n=10 needs real Phase 1.3 work — a lumped shell chain — not a bigger
machine.

### 1.2 The asymptotic regime has NOT appeared

| eps | n=4 | n=6 | n=8 | n=10 | slope 6->8 | slope 8->10 |
|---|---|---|---|---|---|---|
| 1e-1 | 4.6055 | 5.4241 | 6.6286 | 7.2250 | 4.187 | 2.672 |
| 1e-2 | 8.3211 | 9.7052 | 10.7714 | 11.0668 | 3.706 | 1.324 |
| 1e-3 | 12.1301 | 13.9863 | 14.9142 | 14.9089 | 3.226 | **-0.024** |

The three slopes are nowhere near agreement, and the 1e-3 slope is negative
from n=8 to n=10. PATTERN 1.2 gives exactly two diagnoses. **It is the first
one — not asymptotic yet — and the second is ruled out**, by §0.7's 30-second
self-check: the measured slope of `ln eps_r` against `T` equals `ln lambda_2`
from the independent eigensolve to seven digits, so the curve and the operator
agree on the rate and there is no convention factor between them. Redoing the
table in gate units (`T * n/2`) leaves the slopes disagreeing just as badly
(43.1 vs 66.6 at 8->10), which is the second confirmation.

The mechanism is visible in the rate itself: `lambda_2` is **non-monotone in n**
— 0.5467, 0.5840, 0.5736, 0.5492 — still wobbling at n=10. The negative 1e-3
slope is that plus a growing amplitude partly cancelling; it is real, not a bug.

**Next step is Phase 1.3 proper.** n=12 is 686 s with the current route.

### 2.4 comes free, and the answer is rank 1 — for the same-sign sector only

Running PATTERN 2.4's two tests early, because both were already paid for:

*Diagnostic (no spectrum).* `rho(T)` is **constant to seven digits from T=14**
at every n — 0.5466667, 0.5840000, 0.5736099, 0.5491984. Not elevated, not
descending like `1/T`. An isolated dominant mode.

*Confirming test.* Within the even parity block:

| n | lambda_1 | lambda_2 | g_out(1) = 1 - lam_2/lam_1 |
|---|---|---|---|
| 4 | 0.546666667 | 0.226666667 | 0.5854 |
| 6 | 0.584000000 | 0.200000000 | 0.6575 |
| 8 | 0.573609911 | 0.234285714 | 0.5916 |

`lambda_2` sits at **0.200–0.234 and does not move with n** — which is PATTERN
§0.3's stated "same-sign sector of `perfect_matching`: isolated top mode, gap
0.20–0.24", reproduced independently. `g_out(1) ~ 0.6`, flat.

**So `r = 1` is licensed for `perfect_matching`, same-sign, verified n = 4, 6, 8.**
Recorded with its range. This says **nothing** about the mixed sector, where
PATTERN records the cluster and `r = 2`; that is a per-sector fact and I have
not touched it.

`lambda_2` is doubly degenerate in every block (`ev[2] == ev[3]` at every n).
Noted, not investigated.

One incidental: the **odd** parity block has `lambda_1 == lambda_2 == lambda_3`
at n=4 and n=6 (`g_out = 0`). It never dominates, so it does not affect the
weak relative error — but any future route that reads an odd-block eigenvector
is reading one out of a genuinely degenerate space.

### On audit F14

I did not use `notions.subdominant_modulus`; `parity_lambda2` does its own
eigensolve on the parity block. After the F14 report I added the guard the
finding implies — assert the block carries **exactly one** unit eigenvalue
before taking `ev[1]` — rather than relying on a perfect matching covering
every site. It passes at n=4,6,8, both parities.
