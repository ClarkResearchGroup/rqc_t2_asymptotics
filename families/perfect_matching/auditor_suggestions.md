# Auditor suggestions — Perfect matching (PM / PCG)

*Written by the auditors, worked by the Implementer. Per
`Planning/agent-team-layout.md`.*

Every finding is tagged `[correctness]` or `[speed]` and is meant to be
actionable — a finding the Implementer cannot act on without asking a follow-up
question isn't finished.

Entry format:

> ### [correctness] <short title> — OPEN | APPLIED | REJECTED
> **Where:** file and line.
> **Finding:** what is wrong, and the concrete case that shows it.
> **Suggested fix:** or "unclear — needs discussion".
> *(if REJECTED: why, so it isn't re-raised next review)*

Resolved entries stay, marked APPLIED or REJECTED. A rejected finding without a
recorded reason gets found again by the next audit and costs the same time twice.

Filing a finding here does not notify anyone: the auditor also creates a
follow-up task in `_agents/TASKS.md`.

---

# Review C2/C3/C4 — 2026-08-29, Adam Auditor

**Method.** Everything below rests on an *independent* construction of the label
kernel, written for this review and sharing nothing with the project's closed
forms, factorisation or Haar reference: it builds the explicit 2-copy operator
space, applies the exact Haar gate twirl as the Hilbert-Schmidt projection onto
the commutant of `{U^ox2}` (same-sign) resp. `{U ox Ubar}` (mixed), and reads
`K(b,a) = Tr[Pi_a Phi(Pi_b)] / Tr Pi_b` from the definition.  Verified range of
everything below: `q = 2`, `n = 4` and `n = 5`, `T <= 20`, three layer rules
(perfect matching, single-gate complete graph, brickwork open/periodic), both
sectors.  Nothing here is checked above `n = 5`.

**Environment note, including a mistake of mine.**  The system interpreter has
no `numpy`, so my first move was `pip3 install --user numpy pytest` — which
Anna's `environment.yml`, landed mid-review, explicitly forbids ("agents do not
create or modify the environment").  **I have reverted it** (`pip3 uninstall`;
the system interpreter is back to no `numpy`, and
`/opt/miniconda3/envs/qaravan-env` is intact).  Every number in this file was
re-run under `/opt/miniconda3/envs/qaravan-env/bin/python` (3.12.9, numpy 2.1.3)
and is bit-identical to what I first measured.  `tests/` — 30 tests, 13.4 s —
passes there.

## What checked out

Recorded because a verification that is not written down gets redone.

- **`shared/kernels.py` is correct against an independent construction.**
  `edge_transfer`/`apply_row_transfer` and `haar_kernel` agree with my
  independent object to `<= 1.1e-15` at `n = 4, 5`, both sectors.  That is the
  `PATTERN.md` Phase 0 gate, and it is now genuinely passed rather than assumed.
- **`lem:chi2` is true** — identity and bound, to `1e-15`, all depths, both
  sectors, two families.  See F1 for the one word that has to change.
- **`lem:palindrome` (1) is true.**  Brickwork reversibility residual against
  the class references: `<= 3.8e-13` at depths 1, 3, 5; `4.1e-2 / 1.3e-2`
  (open) and `1.7e-2 / 1.8e-3` (periodic) at depths 2, 4.  PM: `<= 3.8e-13` at
  every depth.  Exactly the odd/even split the lemma predicts.
- **`prop:brickeven`'s numbers reproduce exactly.**  Open brickwork, same-sign,
  `n = 4`, depth 2: `eps_a(EO) = 0.823529`, `eps_a(OE) = 1.270588` — Theo's
  `0.8235 / 1.2706` to six digits, from an independent kernel.  Periodic gives
  `EO = OE` exactly (`0.470588` at depth 2, `0.150588` at depth 3), which
  supports the corrected periodic claim.
- **`rank(K_Haar) = 2` exactly**, both sectors, every family tested, with
  `K_Haar^2 = K_Haar` and `K K_Haar = K_Haar K = K_Haar` to `2e-16`.  The
  same-sign Haar rows are the two parity-block measures; the mixed ones are
  `delta` at the all-ones label and the support measure on the other 15.

## Findings

### [correctness] F1 — `lem:chi2` is true, but its `pi` is not "the stationary measure" — OPEN
**Where:** `theory/convergence_reductions.tex` `lem:chi2` (l.667) and `A6`
(l.957, "reversible with respect to its stationary measure").

**Finding.** Each sector's kernel has **two** ergodic classes, hence a
2-parameter family of reversing measures, and the chi-squared identity holds for
**every one of them**.  I verified that: with `pi` taken as the sector trace
measure `mu(a) ~ Tr Pi_a` (which *is* stationary and *does* satisfy detailed
balance, residual `3e-18`), the identity
`chi^2_b(T) = K^{2T}(b,b)/pi(b) - 1` still holds to `1e-15` and the bound
`eps_a(T) <= sqrt(eps_r^diag(2T))` still passes — while `eps_a` is stuck at
`1.0625` (same-sign) and `1.9922` (mixed) for **every** depth instead of
decaying.  That is exactly the error a previous pass of mine made, and the
lemma as written does not exclude it.

**Suggested fix.** State the lemma with `pi_b = K_Haar(b, .)`, the stationary
measure **of `b`'s ergodic class** (same-sign: the parity block of `|b|`;
mixed: the support measure, or `delta_b` at the all-ones label), and restate A6
the same way — "reversible with respect to the Haar reference row `pi_b`", not
"its stationary measure".  A6's per-family paragraph already says "same-sign per
parity block"; the headline sentence and the lemma do not, and they are what
gets read.

### [correctness] F2 — the "free assertion" catches one of the three failures it advertises — OPEN
**Where:** `theory/convergence_reductions.tex` §2.8, use (i) after `lem:chi2`:
"checking `eps_a(T) <= sqrt(eps_r^diag(2T))` costs nothing and catches a
transposed applier, dropped class multiplicities and a wrong reference row".

**Finding.** Tested all three on PM, `n = 4`, same-sign:
- *transposed applier* — **caught.**  `eps_a` from columns is `2.9`–`3.7`
  against a bound of `0.39`–`0.0098`; the assertion is violated at every depth.
- *dropped class multiplicities* — **not caught, and provably cannot be.**
  Measured: true TVD `1.1866e-1`, multiplicity-dropped `6.9218e-2`, assertion
  passes at `T = 2,4,6,8`.

  **The REASON given here was wrong and is corrected 2026-08-30 (registry
  `WC1`); the conclusion is unchanged.** I wrote that dropping `m` always
  under-reports, so an under-report trivially satisfies an upper bound. That is
  a proof about *density* coordinates (every class term divided by `m(C)`) and
  the number quoted above is one. In **mass** coordinates — which is what
  `lumped.py` carries and what `phase13`'s C1/C3 build — dropping `m` from the
  reference **over**-reports, measured 21/21 at `n = 4,6,8`, every `h`, by
  factors `4.0`–`31.5`. The direction is a property of the corruption, not of
  the class.

  The clause that survives needs no direction: the bridge
  `TVD <= 0.5*sqrt(chi^2)` is Cauchy--Schwarz between two quantities formed
  from **the same `(P, Pi)` pair**, so it holds for every normalised `Pi > 0`
  and never uses the fact that `Pi` is the right reference. Measured on the
  over-reporting corruption at `n = 8`: the bridge passes at every `h` and
  `T in {2,4,8}`, 27 of 27. That is the same mechanism as the *wrong reference
  row* bullet immediately below, so the two are one reason.
- *wrong reference row* — **not caught** for the wrong reference this project
  has actually produced three times (a reversing/stationary measure in place of
  the Haar row): both sides are computed against the same wrong `pi`, and F1
  shows the inequality survives.  It would catch an *arbitrary* wrong row, which
  is not the failure mode on record.

**Suggested fix.** Keep "transposed applier".  Strike the other two and replace
with a pointer to the guards that do fire: for multiplicities the normalisation
guard already in §2.9 (measured `sum_C P[C] = 0.768` vs `1.000` when they are
dropped — it fires immediately), and for the reference the decay check in F5
below.

### [correctness] F3 — `apply_row_transfer` implements the graph layer rule; a PM caller gets a plausible wrong kernel — OPEN
**Where:** `shared/kernels.py:486`, `apply_row_transfer(S, edges, q, sector)`,
`out /= len(edges)`.  Sharpened by `shared/registry.py`, landed mid-review:
that file declares **three** layer rules (`edge_averaged`,
`alternating_disjoint`, `uniform_random_matching`) and this applier implements
exactly one of them — `edge_averaged` — while its signature says only "edges".
No family is wired up yet, so this is still latent rather than live.

**Finding.** The function *averages* over the edges it is passed — one random
gate per layer, which is the `graphs/*` layer rule.  A perfect-matching layer is
a **product** over the disjoint gates of a matching, then an average over
matchings.  The signature invites the confusion: a PM layer *is* a list of
edges.  Measured at `n = 4`, mixture-over-a-matching against the true PM layer:
`||dK||_max = 0.81` (same-sign), `0.40` (mixed); `eps_a` ratios
`2.56 / 4.87 / 9.27 / 17.6 / 63.7` at `T = 2, 4, 6, 8, 12` — a different decay
rate, not a different constant.  And it is silent: the wrong kernel is
row-stochastic to `1e-16`, non-negative, and converges to the *same* Haar rows,
so every oracle in `kernels.py` passes.  This is my notes' item 4 ("same graph,
different layer rule") arriving in shared code, on the priority family.

**Suggested fix.** Take a layer spec rather than an edge list —
`apply_row_transfer(S, layer, ...)` with `layer = [[e1, e2, ...], ...]`, an
outer mixture over inner simultaneous products — or, if the mixture semantics
are to stay, rename the argument `mixture_edges` and raise when it is handed a
set of pairwise-disjoint edges covering more than 2 sites, which is a matching
and never a mixture anyone means.  Regression numbers to pin, PM `n = 4, q = 2`,
same-sign, exact: `eps_a = 3.603712e-01, 1.076949e-01, 3.218404e-02` at
`T = 2, 4, 6`; mixed: `8.103529e-01, 2.421695e-01, 7.237100e-02`.

### [correctness] F4 — `pi_min` in the same-sign sector is the min/max *ratio*, not `pi_min` — OPEN
**Where:** `theory/convergence_reductions.tex` §2.2, under `eq:gaptotvd`:
"`pi_min ~ ((q-1)/(q+1))^n` in the same-sign sector".

**Finding.** `((q-1)/(q+1))^n` is `pi_min/pi_max` — it matches the measured
ratio to every digit at `n = 4, 6, 8, 10` (`1.234568e-2`, `1.371742e-3`,
`1.524158e-4`, `1.693509e-5`).  The actual `pi_min` is
`2((q-1)/2q)^n / (1 + q^{-n})`; measured `7.352941e-3, 4.807692e-4,
3.039883e-5, 1.905488e-6`.  The conversion cost quoted next to it,
`sqrt(1/pi_min)`, is therefore `724` at `n = 10`, not `243`: wrong by
`(2q/(q+1))^{n/2} = (4/3)^{n/2}`, which grows.  The **conclusion** ("a constant
spectral gap certifies only `T = O(n)`") is unaffected — at `q = 2` the truth is
`0.7 * 2^n`, still exponential — which is why this survived.
`numerics.tex` `eq:gaugecond` uses the same expression **correctly**, as the
condition number `sqrt(pi_max/pi_min)`; the two documents currently disagree
about what it denotes.

**Suggested fix.** In `convergence_reductions.tex`, replace with
`pi_min = 2((q-1)/2q)^n(1+q^{-n})^{-1}`, so `sqrt(1/pi_min) ~ q^n/sqrt(2)` at
`q = 2` — i.e. the same `2^n` as the mixed sector, which is a cleaner statement
than the one it replaces.

### [correctness] F5 — `eq:gaptotvd` needs `lambda_2` *within the ergodic class* — OPEN
**Where:** `theory/convergence_reductions.tex` `eq:gaptotvd` and its (d) entry.

**Finding.** The same-sign kernel has **two** eigenvalues equal to 1 (measured,
PM `n = 4`: `|eig| = 1, 1, 0.546667, 0.333333, ...`), one per parity block.  A
`lambda_2` read off the whole sector kernel is `1` and the bound is vacuous but
does not error.  With the within-class `lambda_2` the bound holds with slack
`9.6x` (even block) and `4.2x` (odd block), flat in `T`.  The (c) prose warns
about the unit eigenspaces in the context of `#2` vs `#2'`; the equation and the
(d) entry do not, and the equation is what gets implemented.

**Suggested fix.** Write `lambda_2` as "the second-largest `|eigenvalue|` of the
kernel **restricted to `b`'s ergodic class**", and add it to (d) alongside A6.

### [correctness] F6 — the `sqrt(pi/2) = 1.2533` tightness constant does not hold for circuit families — OPEN
**Where:** `theory/convergence_reductions.tex` §2.8, "the bound overshoots by
**exactly** `sqrt(pi/2) = 1.2533`".

**Finding.** Measured bound/truth, at the largest depths where both are above
the floor:

| family | sector | converged ratio | plateau |
|---|---|---|---|
| PM `n=4` | same-sign | `1.0218` | `T = 6..20` |
| complete `n=4` | same-sign | `1.0195` | `T = 6..40` |
| complete `n=5` | same-sign | `1.0060` | `T = 10..60` |
| PM `n=4` | mixed | `1.3660` | `T = 6..20` |
| complete `n=4` | mixed | `1.5086` | `T = 20..40` |
| complete `n=5` | mixed | `1.7328` | `T = 40..60` |

Read on the plateau, per `numerics.tex` §4: past `T ~ 40`–`60` the ratio runs
away (to `1e7`) because `eps_r^diag(2T)` has hit the floor while `eps_a(T)` has
not — which is an independent confirmation of §2.8's own statement that the
bridge exhausts its numerical range at roughly half the depth of the row route.
The like-for-like comparison is complete-graph `n=4 -> n=5`: same-sign
`1.0195 -> 1.0060` (tightening), mixed `1.5086 -> 1.7328` (loosening).  PM and
complete differ at the same `n` (`1.366` vs `1.509`, mixed), so the constant is
family-dependent as well as `n`-dependent.

So the overshoot is **sector-dependent**: in the same-sign sector the bound is
nearly tight and gets tighter with `n` — *better* than the Gaussian prediction;
in the mixed sector it is looser than `1.2533` and **grows with `n`** over the
two sizes I can reach (same family, `n = 4 -> 5`).  The `sqrt(pi/2)` figure was verified only on a product
of two-state chains, which is the Gaussian regime by construction, so the check
could not have found this.  The asymptotic overshoot is the `L2(pi)`-to-`L1(pi)`
norm ratio of the dominant eigenfunction, and there is no reason for that to be
the Gaussian value in either sector.

**Suggested fix.** Replace "exactly `sqrt(pi/2)`" with the measured table and
the verified range, and state the general form (`||w||_{L2(pi)}/||w||_{L1(pi)}`
at the dominant eigenfunction) rather than a constant.  The downstream claim
"`6x` tighter than the ordering relation" is a toy-chain measurement and should
carry that label.  **This does not affect the validity of the bound**, only the
statement of how much it loses — but the mixed sector is where the strong
notions live, and a loss that grows with `n` matters there.

### [correctness] F7 — A0's parenthesis contradicts itself and contradicts A2 — OPEN
**Where:** `theory/convergence_reductions.tex` §3, A0 table ("free when: all
layers are *identically* distributed (A2 suffices; A2 alone does not)") and A1's
per-family paragraph ("for which A2 is sufficient.  **A2 alone is not**").
`§3 A2` says "A2 implies A1".

**Finding.** A2 is defined as "layers i.i.d. across depth", which includes
identical distribution, so A2 does suffice for A1 and "A2 alone does not" is
false as written.  The intended statement is about **independence** alone:
brickwork's layers are independent but not identically distributed, so brickwork
fails A2, and that is why A1 fails there.  Three sentences in the same document,
two right and one wrong, and the wrong one sits in the summary table.

**Suggested fix.** "free when all layers are identically distributed —
implied by A2; independence alone does not suffice, which is the brickwork
case."

### [correctness] F8 — the ergodic-class decomposition is load-bearing and has no assumption label — OPEN
**Where:** `theory/convergence_reductions.tex` §3 (whose own header says "an
assumption live in code but absent from this list is a bug in the list").

**Finding.** "Each sector splits into two classes that never mix, and the Haar
reference is the class's stationary measure" is used by: `#3`'s (c) ("A1$''$
plus **the parity split**" — named in the prose, absent from (d)'s label list),
`lem:chi2`'s `pi` (F1), `eq:gaptotvd`'s `lambda_2` (F5), A6's per-family
paragraph, `#2'`'s unit-eigenspace argument, and it is live in
`shared/kernels.py` (`stationary(..., parity)`, `haar_row`, `valid_rows`).  It
has no label, so no reduction can cite it, and the citation rule silently does
not cover the one structural fact that four separate reductions depend on.

**Suggested fix.** Add it to §3 as its own assumption (A7, say): "each sector's
kernel is reducible into exactly two closed classes — same-sign by the parity of
`|a|`, mixed into the absorbing all-ones label and its complement — and
`K_Haar` is rank 2, one row per class."  Then cite it in `#3` (d), `lem:chi2`
(d), and `eq:gaptotvd` (d).  It is checkable in one line: `rank(K_Haar) == 2`.

### [correctness] F9 — the mixed-sector condition number in `numerics.tex` — OPEN
**Where:** `theory/numerics.tex` §2.3, `kappa = (q^2-1)^{n/2}` (mixed).

**Finding.** `pi ~ (q^2-1)^{#\{i: a_i = 0\}}` on the support, so
`pi_max/pi_min = (q^2-1)^{n-1}` and `kappa = (q^2-1)^{(n-1)/2}` — the stated
value is too large by `sqrt(q^2-1)` (`1.73` at `q = 2`).  And "on the full label
space" the all-ones label has `pi = 0`, so `pi_min = 0` and `kappa` is infinite;
the formula is a statement about the support.  The same-sign value
`((q+1)/(q-1))^{n/2}` is **correct** (verified against the measured ratio at
`n = 4, 6, 8, 10`), as is the `n = 12` table entry `7.3e2 = 3^6`.

**Suggested fix.** `(q^2-1)^{(n-1)/2}`, "over the support; the absorbing
all-ones label carries `pi = 0` and is excluded".  Neither the `q = 2`
coincidence ("both `3^{n/2}`", which becomes `3^{n/2}` vs `3^{(n-1)/2}`) nor the
`n`-where-it-exhausts column changes materially.

### [correctness] F10 — excluding the mixed all-ones row hides the bug it was written for — OPEN
**Where:** `theory/convergence_reductions.tex` §1 ("The row is excluded from
every row functional") and `shared/kernels.py:469` `valid_rows`.

**Finding.** With the correct reference, that row's TVD is exactly 0, so
excluding it changes no number — which is precisely why excluding it means no
row functional ever exercises the reference at the one label where the closed
form is most likely to be wrong.  `kernels.py`'s docstring says so itself: "no
production number ever saw the difference".  Anna's `haar_row` is correct there;
the exclusion means nothing would notice if a later one were not.

**Suggested fix.** Include the row in row functionals and assert its
contribution is 0, rather than excluding it.  That converts a masked case into a
standing test at zero cost, and makes `valid_rows` unnecessary for `#5`–`#8`.

### [correctness] F11 — `lem:palindrome`'s hypothesis is about moment operators; part (3) needs the ensembles — OPEN
**Where:** `theory/convergence_reductions.tex` `lem:palindrome` (l.235).

**Finding.** Parts (1) and (2) check out algebraically — I followed the
adjoint-reversal and the `X^dagger X` / `Y^dagger Y` factorisations and both are
correct, including the need for `Lambda_mid >= 0` to take the square root at odd
`T` — and (1) is confirmed numerically (see "What checked out").  But the
hypothesis is stated on the **layer moment operators** (`Lambda_i` and
`Lambda_{T+1-i}` "equal in distribution"), while part (3)'s proof argues about
the **unitary word** `U = g_T ... g_1` and concludes that `U^T` is distributed as
the reversed word.  A moment operator is a deterministic object, and two
different layer ensembles can share one; when they do, (1) and (2) still follow
and (3) does not.  Since A1 is defined as a statement about the *ensemble*
("the reversed architecture has the same distribution"), (3) needs the layer
*ensembles* to agree, not their second moments.

**Suggested fix.** State the hypothesis once at the ensemble level — "the layer
ensembles satisfy `L_i =_d L_{T+1-i}`" — and note that (1) and (2) need only the
induced moment operators while (3) needs the ensembles.  Two lines, and it makes
the lemma usable for a family whose layers are specified by a moment operator
alone.  Nothing in our current taxonomy is affected: every family here has
layers of independent Haar gates, where the two hypotheses coincide.

### [correctness] F12 — the unlicensed diagonal collapse is *exact* at small `n`, which is a trap — OPEN
**Where:** `theory/convergence_reductions.tex` `#3` (c)–(d): "for
`brickwork/*` at even depth A1$''$ is not proved, so the diagonal route is
unlicensed there and its output is a lower bound of unknown tightness".

**Finding.** Measured, `n = 4`, `q = 2`, full max over pairs against max over
the diagonal, with the relative-tolerance support mask:

| architecture | sector | depths | pair-max / diag-max |
|---|---|---|---|
| brickwork open | same-sign | 1–5 | `1.000` at every depth |
| brickwork open | mixed | 1–5 | `1.000` at every depth |
| brickwork periodic | both | 1–5 | `1.000` at every depth |
| PM | both | 1–4 | `1.000` at every depth |

So at **even** brickwork depth, where the licence is absent, the collapse is
numerically exact — to the last digit — in both sectors.  That is the trap: an
implementer who "checks the collapse at small `n`" will find it holds and
conclude the restriction is pedantry.  The doc's position (unlicensed, not
false) is correct and this is evidence for it, but the evidence reads the wrong
way unless it is written down.

**Second half, and the more interesting one.** The *value* ties but the
**argmax is frequently off-diagonal**: at open-brickwork depth 2 the pair max is
attained at `(b,a) = (0101, 1111)` as well as on the diagonal; at PM `n=4`,
`T=4`, at `(1001, 0110)`.  So the max is attained by a *tie* between a diagonal
and an off-diagonal pair, not by the diagonal strictly dominating.  That is the
same shape as the `h <-> N-h` label tie already on record — a degeneracy, not
the symmetry the argument invokes — and it means a route reporting `argmax`
without a tie count will report index order as a finding
(`convergence_reductions.tex` §2.9 already says this about lumped routes; it
applies here too).

**Suggested fix.** Add the measured table to `#3` (c) as "verified exact at
`n = 4`, depths 1–5, both boundary conditions, both sectors — which does not
license it", and require a tie count alongside any diagonal-collapse argmax.

## What I could not check, and why

- **The non-PCG witness ensemble is not in this repo.**  Three claims rest on
  it: "off-diagonal beats the diagonal by `5.7x` at `T=1`, `5.1x` at `T=3`"
  (`#4`), "A1$''$ is sufficient but not necessary in the same-sign sector"
  (`#3`), and the `eps_r = 1.078` support-mask incident.  None can be checked
  here.  Worth importing — it is the only object in the material whose job is to
  be a counterexample, and it is the one thing we do not have.
- **The `N ~ 200` symmetrised-gauge crossover is unchecked.**  It needs the PM
  lumped shell chain, which does not exist in this repo yet.  Class 2 of my
  standing-check taxonomy is therefore a proposal I have **not** validated
  against a real instance; see `_agents/correctness-auditor/notes.md`.
- **`theory/approximations.tex` was excluded by instruction** (in progress).
- **Nothing is checked above `n = 5`.**  My independent construction is
  `q^{2n}`-limited.  In particular the F6 mixed-sector trend rests on two
  points, `n = 4` and `n = 5`.
- **The `#2` vs `#2'` full-spectrum multiset match at `n = 4, 6, 8`** is an
  upstream measurement; I did not re-run it.
- **All §2(e) cost and reach figures** are inherited, as the document itself
  says.  Not re-run.


---

# Review C5 — the port — 2026-08-29, Adam Auditor

**Method.** Three routes, all independent of the code under test.

1. **The independent kernel**, now landed permanently as
   `tests/test_independent_kernel.py` (task C6, done). Explicit `q^{4n}`-leg
   two-copy operator, exact Haar twirl as the Hilbert-Schmidt projection onto
   the commutant, no Weingarten calculus, no closed form, no factorisation.
   It reproduces `edge_kernel`, `apply_layer` (both layer rules, depths 1 and
   2) and `haar_kernel` to `<= 1e-12` at `n = 2,3,4` and on a row subset at
   `n = 5`, `q = 2` and `q = 3`. 39 tests, 12.3 s with `--runslow`.
2. **The witness ensemble** (`tests/witness.py`), swept over 40 gate seeds and
   depths 1--8, both sectors.
3. **A surrogate lumped shell chain** — a reversible birth--death chain on
   `h = 0..N` with `pi_h ~ C(N,h) 3^{N-h}`, `N` up to 400 — built to validate
   the Class-2 (symmetrised-gauge) check *without* the family data that check
   was waiting on. See F17/F18; this is the answer to "should `fastchains.py`
   be prioritised".

**Verified range for everything below:** `q = 2` (and `q = 3` where stated),
`n <= 5` for kernel work, `T <= 20`, `N <= 400` for the surrogate chain, 40
seeds for the witness. Nothing here is checked above `n = 5`.

## What checked out

- **`shared/kernels.py` passes Phase 0 properly.** `edge_kernel`,
  `apply_layer` for both implemented layer rules, and `haar_kernel` agree with
  the independent construction to `<= 1e-12`, at `q = 2` and `q = 3`, in both
  sectors, at depth 1 **and depth 2**. The depth-2 agreement is the one that
  is not a restatement: the independent route applies the channel twice to the
  full two-copy operator and only then reads labels, so it tests **A5**
  (`K^T = (K)^T`) rather than assuming it.
- **A7 verified on the independent object.** `rank K_Haar = 2`,
  `K_Haar^2 = K_Haar`, `K K_Haar = K_Haar K = K_Haar`, both sectors,
  `n = 2,3,4` — computed on a Haar reference that shares no formula with ours.
  Now pinned in `test_independent_kernel.py`.
- **F3 stays fixed, and is now pinned from the independent side.** The two
  layer rules differ by `0.81` (same-sign) and `0.40` (mixed) at `n = 4`, both
  kernels built without `shared/`, so the regression survives `apply_layer`
  being rewritten.
- **`log_matmul`'s balancing and guard.** Read, not re-measured; the logic is
  right and the guard fails in the safe direction (raises rather than
  returning a lossy matrix). Not independently benchmarked.

## Findings

### [correctness] F13 — `assert_haar_reference` passes the exact incident it was written for — OPEN
**Where:** `shared/notions.py:assert_haar_reference`.

**Finding:** its docstring names three recorded wrong-Haar-reference incidents
as its reason for existing, and it catches only one of them (the mixed
all-ones row). Feed it the **same-sign stationary measure broadcast over every
row** — the C2 incident verbatim — and it passes, because that object is
shaped right and every row of it is a probability vector. Measured at `n = 4`,
`q = 2`:

| | rank | `eps_a` at `T = 2, 4, 8, 16` |
|---|---|---|
| true `K_Haar` | 2 | `9.21e-1`, `5.25e-1`, `1.69e-1`, `1.76e-2` |
| stationary-measure stand-in | **1** | `2.000000`, `2.000000`, `2.000000`, `2.000000` |

The stand-in gives a **flat, non-decaying** additive error at every depth, and
`assert_haar_reference` reports nothing. The generative question — *what set
of wrong inputs does this check also accept?* — answers itself here: it
accepts every row-stochastic matrix of the right shape whose mixed all-ones
row is a delta. That is a very large set, and it contains the failure the
function is named after.

**Suggested fix:** add A7's own one-line check to `assert_haar_reference`,
guarded by size so it stays cheap:

```python
sv = np.linalg.svd(H, compute_uv=False)
if np.sum(sv > 1e-10*sv.max()) != 2:
    raise AssertionError(...)          # a rank-1 stand-in is the C2 incident
if np.abs(H @ H - H).max() > tol:
    raise AssertionError(...)          # K_Haar is a projector
```

and, in the same-sign branch, assert the parity split explicitly: rows of even
and odd `|b|` must have **disjoint supports** and each must be constant across
its block. Both are `O(4^n)` at the dense sizes where this function is called
at all. Cite **A7** by label in the docstring — the check *is* A7's
"checkable in one line", and citing it is what tells the next reader that a
rank-1 reference is a licence failure and not a tolerance failure.

### [correctness] F14 — `subdominant_modulus` reports `1.1e-16` for a layer that does not cover every site — OPEN
**Where:** `shared/notions.py:subdominant_modulus`.

**Finding:** it drops *every* eigenvalue within `STATIONARY_TOL` of modulus 1
and never asserts **how many** it dropped. A7 fixes that number at exactly 2.
A family whose `layers(n)` misses an edge — an off-by-one in a path graph, a
matching that fails to cover an odd `n` — leaves sites frozen, which
multiplies the unit eigenspace and is invisible to every other oracle:

| `n` | layer | # eigenvalues within `1e-9` of modulus 1 | `subdominant_modulus` |
|---|---|---|---|
| 3 | all edges | 2 | `0.600000` |
| 3 | only `(0,1)` | **4** | **`1.11e-16`** |
| 4 | all edges | 2 | `0.753729` |
| 4 | only `(0,1)` | **8** | **`1.11e-16`** |

`1.11e-16` reads as "converges in one layer" — the most optimistic possible
answer, on a chain that never converges at all. Under-reporting the error is
the dangerous direction: it manufactures a design certificate. The kernel is
row-stochastic, non-negative and reversible throughout, so nothing else fires.

A second, cheaper-to-hit variant: the function drops on **modulus**, so a
modulus-1 eigenvalue that is not `+1` (a periodic chain's `-1`) is also
discarded, and the function then reports a decay rate for a chain that
oscillates forever.

**Suggested fix:** two lines, and cite **A7**:

```python
near = ev[ev >= 1 - tol]
if near.size != 2:
    raise AssertionError(
        f'{near.size} eigenvalues of modulus 1, not the 2 that A7 fixes; '
        f'the layer probably does not cover every site')
# and, on the raw (signed/complex) spectrum, assert those two are +1
```

While you are there: state in the docstring that the returned value is the max
over **both** ergodic classes, not `lambda_2` within `b`'s class. That is the
right conservative choice for a strong notion and it is a *different quantity*
from the one `eq:gaptotvd` cites (F5), so it should say so.

### [correctness] F15 — `notions.py` rests on A1 and cites only A4 — OPEN
**Where:** `shared/notions.py:_sectors_for`, `additive_error`,
`relative_error`, `notions_at_depth`.

**Finding:** "max over two sectors is the genuine supremum" needs **two**
assumptions: **A4** (conjugation invariance, which is what makes `(0,2)` a
relabelling) and **A1** (transposition invariance, which is what collapses the
16 orientation words onto two classes). The code checks A4 —
`assert_sectors_complete` — and never mentions A1. Grep for `A1` in `shared/`
returns nothing.

This is not hypothetical: `convergence_reductions.tex` §3 records A1 as
**false** at even brickwork depth for both boundary conditions, measured, and
§3's table says that costs notions #6 and #8 there. So `additive_strong` and
`measurable_strong` computed for `families/brickwork/*` at even depth would be
wrong, and every oracle in the module would pass. The module is currently
correct only because the one active family is `perfect_matching`, where A1
holds — i.e. it is correct by which family happens to be active, which is the
condition `registry.py` was built to remove.

**Suggested fix:** make the licence an argument rather than an assumption.
`notions_at_depth` already takes `check`; give it a required
`sector_collapse_licensed: bool` (or read a `def a1_holds(depth)` off the
family module through `registry.load`), and have `_sectors_for` raise for
`strong=True` when it is false, with the brickwork case named in the message.
Weak notions are unaffected — they do not collapse anything. Cite **A1** and
**A4** by label in `_sectors_for`'s docstring; right now it explains A4's
content without naming it, which is what makes A1's absence invisible.

### [correctness] F16 — `symmetrise_reversible` checks the support pattern, not reversibility — OPEN
**Where:** `shared/numerics.py:symmetrise_reversible`.

**Finding:** the docstring says "REVERSIBILITY IS CHECKED, not assumed". What
is checked is that the **sparsity pattern** is symmetric (`K > tol` equals
`K.T > tol`). The set of wrong inputs that also passes is every non-reversible
chain with symmetric support, which is the generic non-reversible chain.
Concretely, a 4-state row-stochastic chain with full support and a cyclic
bias:

```
K = [[.10 .60 .10 .20]
     [.20 .10 .60 .10]
     [.10 .20 .10 .60]
     [.60 .10 .20 .10]]
```

Kolmogorov's criterion on the 3-cycle `0->1->2->0`: forward `0.0360`, backward
`0.0040`. Grossly non-reversible. `symmetrise_reversible` **accepts it**, and
the returned matrix has a different spectrum:

| | eigenvalues |
|---|---|
| `K` | `1`, `-0.6`, `+-0.4i` |
| `sqrt(K.K^T)` | `0.89282`, `-0.49282`, `0`, `0` |

The spectral gap reads `0.4928` instead of `0.6`, and even the **top**
eigenvalue is `0.8928` instead of `1` — so this particular failure does have a
one-line detector that the function does not use.

(Caution for whoever writes the test: a **tridiagonal** chain is a bad
counterexample. Any tridiagonal `K` with `K[i,i+1]K[i+1,i] > 0` is diagonally
similar to `sqrt(K.K^T)` whether or not it is reversible, so a birth--death
counterexample will show no spectral discrepancy at all. I built one first and
it proved nothing. The counterexample needs a cycle of length `>= 3`.)

**Suggested fix:** an exact `O(n^2)` check that needs no `pi` and is log-safe.
Reversibility is equivalent to `l_ij = log K_ij - log K_ji` being a potential
difference: build `phi` by a spanning tree over the support from state 0, then
assert `l_ij == phi_j - phi_i` for **every** supported pair. That is
Kolmogorov's criterion in one pass and it is exact. Cheap partial alternative
if that is too much: assert `lam_max(sqrt(K.K^T)) == 1`, which catches the
example above. Either way, change the docstring sentence — "the support
pattern is checked" — because the current wording is what would stop the next
reader from adding the real check.

### [correctness] F17 — Class 2 is now VALIDATED, and `assert_reconstructed_row` does not catch it — OPEN
**Where:** `shared/numerics.py:assert_reconstructed_row`, and my own C1 notes,
which proposed it.

**Finding.** The check is marked *unvalidated* in its own docstring because
the object the noise happens on does not exist in this repo. It does not need
to: a **reversible birth--death surrogate** with `pi_h ~ C(N,h) 3^{N-h}` has
the same shape (lumped shell chain, `pi` spanning `e^{-O(N)}`) and needs no
family data. Built at `N = 60..400`, symmetrised through
`symmetrise_reversible`, top eigenvector by `eigh`, `pi` reconstructed as
`u^2`:

| `N` | log-`pi` spread | exact `pi[h=0]` | reconstructed | relative error | `assert_reconstructed_row` |
|---|---|---|---|---|---|
| 60 | `-81` nats | `3.189e-08` | `3.189e-08` | `1.05e-12` | PASSES |
| 120 | `-164` | `1.017e-15` | `1.017e-15` | `1.47e-10` | PASSES |
| 200 | `-275` | `1.029e-25` | `1.028e-25` | `3.00e-04` | PASSES |
| 300 | `-417` | `3.299e-38` | `3.999e-36` | `1.20e+02` | PASSES |
| 400 | `-551` | `1.058e-50` | `3.635e-33` | **`3.44e+17`** | **PASSES** |

At `N = 400`, 172 of 401 states are wrong by more than 1%, the amplitude at
the extreme label is wrong by 17 orders of magnitude, and the check passes.
**Both of its clauses are structurally vacuous for this reconstruction**:
`u^2` is non-negative by construction, so clause 1 can never fire; and `eigh`
returns an `l2`-normalised `u`, so `sum(u^2) = 1` by construction and clause 2
can never fire either. They are not weak checks — for this route they are
identities.

So the ordering was unlucky: of the three clauses I proposed, the two that
landed are the two that do not bind, and the one deliberately omitted as
"needs family data" is the one that does the work. It does not need family
data.

**Suggested fix — a validated, family-free replacement.** The induced floor
can be computed from the eigenvector itself:

```python
def amplitude_bound(u, i):
    """Relative-error bound on entry `i` of a vector reconstructed from the
    symmetrised gauge. Refuse to report the amplitude if this exceeds the
    tolerance you need."""
    return 2*np.finfo(float).eps*np.linalg.norm(u)/abs(u[i])
```

Measured against the surrogate, this tracks the truth:

| `N` | measured relative error at `h=0` | `2 eps ||u|| / |u_0|` |
|---|---|---|
| 60 | `1.05e-12` | `2.49e-12` |
| 120 | `1.47e-10` | `1.39e-08` |
| 200 | `3.00e-04` | `1.39e-03` |
| 300 | `1.20e+02` | `2.22e+02` |
| 400 | `3.44e+17` | `7.37e+00` |

It is within a factor of `2.4` at `N = 60`, `4.6` at `N = 200`, `1.8` at
`N = 300`. **Use it only as a gate, never as an error estimate**: at `N = 400`
it reports `7.4` while the truth is `3.4e17`, because `u_0` is itself noise
there and the formula divides by it. As a gate that is harmless — any value
above the requested tolerance means "refuse", and `7.4` is above every
tolerance anyone would ask for. It never says "fine" when it is not, at any
size tested.

Two further things the surrogate settles:

- **The failure is in the eigenvector route, not the gauge.** Reconstructing
  a *propagated row* `K^8(b, .)` through the same symmetrised gauge is accurate
  to `5.6e-17` at every `N` tested and at both a bulk `b` and the extreme
  `b = 0`. So "the symmetrised gauge is dangerous" is too broad: **a history
  route through it is fine and a spectral route through it is not**, because
  only the latter reads entries that sit `O(N)` nats below the vector's own
  norm.
- **`N ~ 200` is a readout, not a size.** The degradation is smooth and
  entirely predicted by `sqrt(pi_a)` versus `eps*||u||`; which `N` it bites at
  depends on *which entry you read*. `numerics.tex`'s advice to assert a
  measured `n` ceiling per family should be replaced by, or at least paired
  with, this per-entry gate, which needs nothing remembered.

### [correctness] F18 — the witness's even-depth case is a theorem, not an accident — OPEN
**Where:** `tests/test_witness.py::test_mixed_collapse_happens_to_hold_at_even_depth`,
and `tests/witness.py`'s module docstring.

**Finding:** measured on the witness, 40 gate seeds, depths 1--8, both sectors:

- `M_T = M_1^T` exactly (`1.2e-16`) — the witness has **A2** at the
  superoperator level;
- `Delta_1 = M_1 - M_Haar` is Hermitian (`<= 6e-17`), and
  `M_1 M_Haar = M_Haar M_1 = M_Haar = M_Haar^2`, so `Delta_T = Delta_1^T`;
- therefore at even `T`, `Delta_T = (Delta_1^{T/2})^2` is PSD — which is
  **A1''** verbatim. Minimum eigenvalue of the symmetric part: `~ -3e-15` at
  every even `T`; genuinely negative (`-1.6e-2` to `-5.5e-1`) at odd `T` for
  every seed whose collapse fails.

Across 40 seeds, A1'' holding always implies the mixed collapse holding
(10/10); the converse fails (6 seeds are non-PSD and collapse anyway), which is
the recorded "A1'' is sufficient but not necessary" claim, now measured here
rather than cited from upstream.

The conclusion the test draws — *check only at even depth and the
counterexample is invisible* — is right. The reason given is wrong, and the
wrong reason costs something: framed as an accident, the even-depth case looks
like a wobble to be worked around. Framed correctly it is **the only test in
the suite that ties an assumption label to its consequence**, which is the
licence check `convergence_reductions.tex` §2 asks for and nothing currently
performs.

**Suggested fix:** rename to `test_mixed_collapse_holds_where_A1pp_holds`, and
assert both halves in the same test — that `Delta_T` is PSD at even `T` *and*
that the collapse holds — so the implication is what is pinned. Keep the odd-`T`
test as the refutation, and assert there that `Delta_T` is **not** PSD, so that
a witness which drifted into PSD-ness at odd depth is reported as a broken
witness rather than as a broken theorem. State in `witness.py`'s docstring that
the witness is a counterexample **to the collapse without A1''**, not to the
collapse.

### [correctness] F19 — `test_same_sign_collapse_holds` cites a theorem whose hypothesis is false where it runs — OPEN
**Where:** `tests/test_witness.py::test_same_sign_collapse_holds`.

**Finding:** it cites Belkin Theorem 1, whose hypothesis (ii) is A1''. It runs
at `T = 1, 2, 3`; on the shipped seed 7, `Delta_T` is indefinite at `T = 1`
(min eig `-7.9e-2`) and `T = 3` (`-4.8e-4`). So at two of its three
parametrisations the cited hypothesis is **false** and the test passes anyway.
The same-sign collapse held at all 40 seeds and all depths, including every
non-PSD one.

Right conclusion, wrong licence — the same shape as the label-tie/TRS incident
(A1'). What the test actually evidences is the stronger statement, that A1'' is
sufficient but not necessary in the same-sign sector, which is exactly the
claim `#3`'s (c) makes and which had no check in this repo.

**Suggested fix:** re-word the docstring to cite the sufficient-but-not-
necessary statement, and add the measured fact — "holds at 40/40 seeds
including the 30 where `Delta_1` is indefinite" — as the verified range. If
Theorem 1 is to be cited at all, cite it on a depth where its hypothesis is
checked to hold.

### [correctness] F20 — `arg_relative_*` is reported without a tie count — OPEN
**Where:** `shared/notions.py:notions_at_depth`, the per-sector diagnostics
loop.

**Finding:** `arg_additive_*` goes through `best_row` and carries
`ties_additive_*`; `arg_relative_*` is a bare `np.argmax` with no tie count,
in the same loop. The module's own `TIE_TOL` comment says "an argmax is always
reported with a tie count", and `best_row`'s docstring explains why: upstream
reported all-zeros in one module and all-ones in another *from the same
numbers*. The relative functional is where a tie is most expected — F12 of the
previous review found the pair max attained by a diagonal/off-diagonal **tie**
rather than by diagonal dominance, so an argmax read off it without a count is
exactly the reported case.

**Suggested fix:** route it through `best_row(pair[s], np.arange(1 << n))` —
note **every** row, not `valid_rows`, per `relative_error`'s own docstring —
and emit `ties_relative_*`. Two lines. While there, `strong_sector_additive`
and `strong_sector_relative` decide with a bare `>`; on an exact tie they
silently report `'same'`. Give them a `'tie'` value or a tolerance.

## What I could not check, and why

- **Nothing above `n = 5`.** The independent construction carries a `q^{4n}`
  tensor: 65 kB at `n = 4`, 1 MB at `n = 5`, 16 MB at `n = 6`. `n = 6` is
  reachable and was not run.
- **`log_matmul`'s 50x speed claim, the 2e-6 unbalanced drift, and the
  float32 threshold shift** are all inherited upstream measurements. I read the
  code and believe the logic; I re-measured none of them.
- **The real PM shell chain.** F17 validates the Class-2 check on a
  *surrogate* with the right structure, not on the object upstream measured.
  The surrogate reproduces the phenomenon and yields a gate that needs no
  ceiling; it does not confirm upstream's specific `N ~ 200`, and F17 argues
  that number is a property of the readout rather than of the family.
- **`shared/registry.py`'s alias table against `families/README.md`** — checked
  by `test_registry.py`, not independently by me.
- **`families/perfect_matching/` is a moving target** (the Implementer is
  building Phase 0 routes there for later promotion) and was out of scope for
  this pass by the Manager's instruction.

---

# Review C14/C17 (partial) — 2026-08-29, Adam Auditor

**Interpreter: `/opt/miniconda3/envs/qaravan-env/bin/python` (3.12.9, numpy
2.1.3, scipy 1.15.2).** The `rqc-t2` env does not exist yet — `conda env list`
shows only `a-spyder-env`, `pennylane-env`, `pg-env`, `pgm-env`, `qaravan-env`,
`test-env`. Everything below ran under `qaravan-env`.

**Scope.** The Manager called a wind-down mid-pass. C14 (review the two
objections to the brief) and C17 (is `shared/` PM-shaped?) are filed here.
C15, C16 and C18 are partial and the partial results are recorded at the end of
this section rather than left implicit. Nothing here required editing
`shared/`; F21–F24 are for whoever owns `shared/` when the audit resumes.

**Everything below is measured at `q = 2`, `n = 4` and `n = 6`, `q=2` only, and
`T <= 3`.** No claim here has been checked above `n = 6`.

### [correctness] F21 — `assert_reversible` cannot fail for any family, at any depth: it takes no family and no depth — OPEN
**Where:** `shared/kernels.py`, `reversibility_residual` / `assert_reversible`.

**Finding.** The signature is `assert_reversible(q, sector, parity=0, tol)`.
The body builds `edge_kernel(q, sector)` — a `4x4` array that is a function of
`(q, sector)` and nothing else — and checks detailed balance against
`stationary(2, q, sector, parity)`. There is no `n`, no layer word, no depth,
no family. **It is a constant-function check.** Its return value for a given
`(q, sector, parity)` is the same number for `perfect_matching`,
`graphs/star`, `brickwork/open_boundary` and any family not yet written, and it
would be the same number if `layers()` were deleted.

The docstring names the property it is protecting correctly — "detailed balance
on the edge kernel is what makes every layer, and hence every depth,
reversible" — and that sentence is a *theorem with a hypothesis*
(`convergence_reductions.tex` A6, "Per family"): products over **disjoint**
edges and convex combinations preserve reversibility, and **powers of a single
reversible kernel** stay reversible, "so A6 is free wherever A2 holds". A2 is
where the generality stops. A product of two *different* self-adjoint kernels is
not self-adjoint, so for `brickwork/*` A6 holds only at the palindromic (odd)
depths.

**Measured, `n = 4`, `q = 2`, same-sign, open-boundary brickwork
(`E = [(0,1),(2,3)]`, `O = [(1,2)]`), detailed-balance residual of the depth-`T`
word against `stationary(4, 2, 'same', parity)` on its support:**

| word | parity 0 | parity 1 |
|---|---|---|
| `K_E` (depth 1) | 1.39e-17 | 3.47e-18 |
| `K_E K_O` (depth 2) | **3.335e-02** | **4.050e-02** |
| `K_O K_E` (depth 2) | **3.335e-02** | **4.050e-02** |
| `K_E K_O K_E` (depth 3) | 6.94e-18 | 1.30e-18 |

and in the same process `assert_reversible(2, 'same', 0)` returned `2.78e-17`
and `assert_reversible(2, 'same', 1)` returned `0.0` — **passing**, at the depth
where A6 is false by 4e-2. The odd/even pattern is exactly
`Lemma:palindrome`/`Lemma:period`; this is our own measurement of it rather than
the inherited `2.3–39` figure.

This is the F13/F16 shape one level up: a check named for an ensemble property,
whose body tests a gate identity. It is also the fifth shape from the C5 notes —
every clause is an identity on the caller — but the identity is over *families*
rather than over one route, which is why it survived the pass that fixed F16.

**Suggested fix.** Two functions, not one, and the name goes with the stronger.
1. Rename the existing one `assert_edge_kernel_reversible(q, sector, parity)`
   and put in its docstring that it establishes A6 **only under A2**, citing A2
   by label.
2. Add the function Percy asked for and the one A6 actually names:
   `assert_reversible(K, pi, tol=1e-12)` taking the *depth-`T` kernel* and *the
   Haar reference row's measure*, residual `max|pi[:,None]*K - (pi[:,None]*K).T|`
   restricted to `pi > 0`. Call it from any route that symmetrises, that reads a
   real spectrum, or that uses the gap-to-TVD conversion. Regression fixture is
   the table above: it must return `<1e-15` on `K_E K_O K_E` and `>3e-2` on
   `K_E K_O`, both at `n=4, q=2` — i.e. the same commit that adds the guard shows
   it firing, per `CONVENTIONS.md`.
3. Record the A6 status per family and depth-parity where `LAYER_RULE` is
   recorded, not in a docstring — see F22.

### [correctness] F22 — three per-family, per-depth assumption statuses have no home in the family contract; one of them is a bare boolean the caller invents — OPEN
**Where:** `shared/registry.py` `REQUIRED`/`OPTIONAL`; `CONVENTIONS.md` §3;
`shared/notions.py` `_sectors_for` / `notions_at_depth`.

**Finding.** `LAYER_RULE` is required, has no default, and `registry.load`
**cross-checks the declaration against the family's grid coordinates**, so the
module and the taxonomy cannot disagree. That is the right pattern and it exists
in exactly one place. The assumptions that vary across our seven declared
families do not get it:

| assumption | varies over our grid | where a family declares it | who checks it |
|---|---|---|---|
| A1 (sector collapse) | `brickwork/*`: **false at even depth** | nowhere | the caller passes `sector_collapse_licensed=True/False` per call |
| A6 (reversibility of the depth-`T` word) | `brickwork/*`: **odd depths only** | nowhere | F21: nothing |
| A1'' (diagonal collapse) | `brickwork/*`: **odd depths only** | nowhere | nothing; the string `A1''` does not occur in `shared/` or in `families/perfect_matching/` |

F15's fix made A1 a required argument, which is a real improvement over a
default — but it moved the failure from "silently wrong" to "whatever the caller
asserts", and the caller is family code. For `brickwork/*` the correct value is a
function of depth parity; for `brickwork/periodic_boundary` the correct value at
even depth is `True` *for a different reason* (`convergence_reductions.tex` §3,
footnote †: A1 is false as stated but the cycle's shift automorphism makes every
functional here invariant). **A boolean cannot express "true, by a rescue
argument that is a property of the functional and not of the ensemble", and the
next reader has no way to tell that from "true, unconditionally".**

**Suggested fix.** Extend `CONVENTIONS.md` §3's family contract and
`registry.REQUIRED` with one entry:

```python
ASSUMPTIONS = {
    'A1':   lambda T: True,          # or lambda T: T % 2 == 1
    'A6':   lambda T: True,
    'A1pp': lambda T: True,
}
```

plus a free-text `ASSUMPTION_NOTES` keyed by the same labels, for the periodic
rescue. Then `notions_at_depth(..., sector_collapse_licensed=...)` takes the
predicate's value rather than a caller-invented literal, and `registry.load`
rejects a family that omits a label the grid says varies. Precedent and rationale
are `LAYER_RULE`'s, verbatim: a default makes the answer depend on which family
happens to be active.

### [correctness] F23 — `spectral_gap_weak` is per *period*, and nothing records how many layers a period is — OPEN
**Where:** `shared/notions.py` `notions_at_depth`, `period_kernels` /
`subdominant_modulus`.

**Finding.** The `period_kernels` argument is correct and its docstring says why:
"for an alternating family a period is two layers, and reading a gap off `K^T`
would return `lam_2^T`". But the returned `spectral_gap_weak` /
`spectral_gap_strong` / `gap_by_sector` carry **no field saying what a period
is**. For `perfect_matching` and `graphs/*` one period is one layer; for
`brickwork/*` one period is two layers, so the per-layer rate is
`sqrt(spectral_gap_weak)`. Two families' `spectral_gap_weak` values are then not
comparable, and the deliverable is a convergence curve *compared across
families*.

This is precisely the convention drift my brief names — "a clean factor of 2,
`n/2` or `n` is convention, not physics, and must never be absorbed into a
fitted constant" — arriving as a factor of 2 **in the exponent** rather than in
the prefactor, which is the harder one to spot: both curves are straight lines
on a log plot and only the slope differs.

**Suggested fix.** `notions_at_depth` returns `layers_per_period` alongside
`gap_by_sector`, sourced from the family module (a new `LAYERS_PER_PERIOD`
integer in the §3 contract, `1` for every currently-declared cell except
`brickwork/*` which is `2`), and any cross-family comparison or fit converts to
a per-layer rate explicitly, `gap ** (1/layers_per_period)`. Not checkable today
— `brickwork/*` has no code — so land it as a field with a value of 1 and a
comment, not as a computation.

### [correctness] F24 — the closed-form Haar reference is never gated against the family's own fixed point anywhere in `shared/`; the only gate that does it lives in PM's folder — OPEN
**Where:** `shared/notions.py` `assert_haar_reference`;
`families/perfect_matching/phase0.py` `stage_haar`.

**Finding.** `assert_haar_reference` says so itself: "When `notions_at_depth`
builds `H` itself the comparison is vacuous by construction." That is the path
every family will use, since `haar=None` is the default. The non-vacuous check —
run the ensemble to `T = 60` and compare against `haar_kernel` — is
`stage_haar` in `families/perfect_matching/phase0.py`, i.e. family code, and it
uses `families/perfect_matching/oracle.py`.

So for the single most error-prone object in this project (four recorded
incidents), the property "this family's chain actually converges to the closed
form" is verified once, for one family, by code the second family cannot call.
A7's own entry in `convergence_reductions.tex` is explicit that this is the
weakest column in the assumption table, that every entry is a measurement at
`n = 4,5`, and that `graphs/star` and `graphs/path` "inherit the row on the
reasoning of the A7 entry, not on evidence".

**Suggested fix.** Promote the check to `shared/`, parameterised by an applier
rather than by a family:

```python
def assert_chain_converges_to_haar(apply_one_layer, n, q, sector, T=60, tol=1e-9)
```

propagating the `2^n` identity through `T` layers and comparing to
`haar_kernel(n, q, sector)`. It is `O(T * 2^n * cost(layer))`, affordable to
`n ~ 8`, and it is the one-line "known limiting case" from my C1 notes that
would have caught all four recorded incidents. Then `PATTERN.md` Phase 0 tells
each new family to call it, instead of each new family reimplementing
`stage_haar`.

### [correctness] F25 — `stage_reach`'s docstring claims an overlap gate the code does not run; the numbers do agree, and I checked by hand — OPEN
**Where:** `families/perfect_matching/phase1.py` `stage_reach`.

**Finding.** The docstring says it "gates against `stage_curve` on the `n = 8`
overlap — `PATTERN.md` §1.3: agreement on an empty overlap is not agreement."
The function never reads `stage_curve`'s rows and never compares anything. I ran
the comparison by hand from `reference/phase1.json`: the 40 depths at `n = 8`
agree to **exactly 0.0** relative difference, bit for bit. So the claim is true
and the gate is absent, which is the worst combination — the next person to
change `deviation.run` or the representative set has nothing that fails.

Bit-identical agreement is itself the informative part: the weight-reduced route
runs the *same* code on a subset of columns, so the overlap gate tests exactly
one thing — that the max over the `n+1` representatives is the max over all
`2^n` rows. That *is* the content of the reduction, and it is worth gating; but
it is not an independent-route check and should not be described as one.

**Suggested fix.** Make `stage_reach` load `reference/phase1.json`'s `curve`
stage, assert the overlap is non-empty, assert equality on it, and record the
residual as a row. Then reword the docstring to say what it tests — "the
representative set attains the same max as all `2^n` rows at `n = 8`" — not
"agrees with `stage_curve`", which reads as a route cross-check.

---

## C14 — the user's two objections to the brief, checked independently

**(a) "Bake TRS into shared code from the start" is a hazard as written. UPHELD,
and the codebase has already done the thing Percy warned about — twice before
the policy was decided, and a third time in the fix for the first two.**

Percy's argument was prospective. The evidence is not:

| instance | claims | tests |
|---|---|---|
| F16 (fixed) `symmetrise_reversible` | reversibility is checked | the sparsity pattern |
| F15 (fixed) `notions.py` | max over two sectors is a supremum | A4 only; A1 unnamed |
| **F21 (new, open)** `assert_reversible` | "every layer, and hence every depth, is reversible" | a `4x4` gate identity independent of family and depth |

F21 is the sharper instance, for the reason F13 was sharper than the others:
`assert_reversible` is *itself the fix* for "reversibility was relied on and
nowhere checked" (its docstring says so, citing `CONVENTIONS.md` §6). The repair
for an unchecked assumption was a function that cannot check it. Measured: it
passes at even brickwork depth where the residual is 4e-2.

One refinement to Percy's recommendation, from what the code shows. He asked for
`assert_reversible(K, pi)` **plus a recorded per-family status**. The second half
is the load-bearing one and it is the half that did not get built (F22): A1, A6
and A1'' all vary by family *and by depth parity*, and there is nowhere in the
family contract for any of them. A checked precondition with no recorded status
still leaves the caller inventing the answer, which is where
`sector_collapse_licensed` is today.

**(b) Brief §6 over-assigns the asymptotic guess to the family. UPHELD as a
statement about the documents; NOT YET TESTABLE in code, because none of the
code exists.**

`shared/koenigs.py` has not been written; neither has `solvers.py`, `labels.py`,
`budget.py` or `store.py`. So the question "is it assigned one way and
implemented the other" has no answer yet — there is nothing implemented. What
*can* be checked is whether the documents already reflect the Koenigs finding,
and they half do:

- `CONVENTIONS.md` §2 puts `koenigs.py` in `shared/`, "parameterized by a mean
  map", and §2's surgery list says the method/mean-map seam "does not currently
  exist anywhere" upstream. That is Percy's point, correctly landed.
- `CONVENTIONS.md` §1's family-specific list still reads "**the asymptotic
  functional-form guess** and any fitted constants". That is the
  over-assignment, surviving one level down from the brief. Under the Koenigs
  finding the functional *form* falls out of shared machinery; what is
  family-specific is the mean map, the closure approximation, and the fitted
  constants.

**Suggested fix (documents only, no code):** change `CONVENTIONS.md` §1's bullet
to "the mean map and the closure approximation, plus any fitted constants — the
functional *form* comes from `shared/koenigs.py`, which is why the mean map is
the seam", and add the same sentence to `PATTERN.md` §1.4, which is where the
shared/family asymmetry is stated in full. Worth doing now rather than after
`koenigs.py` exists: a boundary written into the module layout is much harder to
move than one written into a bullet.

---

## C17 — is `shared/` secretly PM-shaped? Verdict: **less than feared, and the residue is concentrated in one place**

The premise of the project is brief §6: build once against PCG, reuse for every
family. Seven cells are declared, one has code. I read `kernels.py`,
`notions.py` and `registry.py` against the question "what happens if
`graphs/path` or `brickwork/open_boundary` is activated tomorrow", and ran the
brickwork case where I could.

**What is genuinely family-independent, checked rather than assumed.** More than
I expected, and it should be said first because it is the part that would be
expensive to rebuild:

- `apply_layer`'s two-level mixture-of-simultaneous-gate-sets **is** the layer-rule
  axis, and all three declared rules are expressible in it. `registry` says so
  and it is true: what is missing for the other two rules is the layer *spec*,
  which is family code, not an operator.
- `edge_kernel`, `stationary`, `haar_row`, `valid_rows`, `row_functionals` are
  functions of `(n, q, sector)` alone. No family enters. `_hamming`, the parity
  split, the mixed sector's absorbing row — all sector structure, not layer rule.
- `subdominant_modulus`'s `unit_modes=2` is A7, not PM: it is the thing that
  fires when a *new* family's `layers()` fails to cover every site, which is the
  most likely first bug in `graphs/path` or `graphs/star`. That check is aimed
  at family two, not at family one, and it is the best thing in the module.
- `registry` refuses rather than substitutes: `LAYER_RULE_APPLIERS
  ['alternating_disjoint'] is None`, `translate('brickwork')` raises,
  `load` rejects a `LAYER_RULE` that disagrees with the grid cell. Activating a
  new family fails loudly and early in three separate places.

**What would silently give wrong answers.** Three, and they share one shape.

1. **F21, `assert_reversible`** — passes at even brickwork depth where A6 is
   false by 4e-2 (measured, `n = 4`). Nothing downstream of it would notice,
   because the routes A6 licenses (symmetrised eigensolve, real spectrum,
   gap-to-TVD) all produce plausible numbers on a non-reversible kernel.
2. **F22, `sector_collapse_licensed`** — a per-call boolean, invented by the
   caller, for a property that varies by family *and depth parity* and that for
   one family is true only via a rescue argument about the functional. Passing
   `True` at even brickwork depth is a one-character wrong answer with no guard.
3. **F23, `spectral_gap_weak`** — per *period*, with no record of how many
   layers a period is. Two families' gaps silently differ by a squaring.

The shape they share, and it is the C17 answer in one sentence: **`shared/`'s
*objects* are family-independent and its *assumption bookkeeping* is not.** The
kernel, the reference, the functionals and the appliers all generalise. What
does not generalise is the record of which assumption holds for which family at
which depth — and every one of the three failures above is that record being
absent, or held in a docstring, or delegated to the caller. `LAYER_RULE` is the
one assumption with a real home in the contract and a cross-check against the
grid, and it is the one that will not break.

**What would need rewriting rather than extending.** One thing:
`alternating_disjoint` needs **depth-dependent layers**, and nothing in
`shared/` or in `families/perfect_matching/` supports a layer word. `deviation.run`,
`dense.kernel_at_depths` and `IK.kernel` all apply the *same* `gatesets` at every
step. `registry`'s comment already names this ("`alternating_disjoint`
additionally needs depth-dependent layers ... which no caller here supports
yet"). It is an honest note, but the consequence is bigger than the note
suggests: the signature `run(n, q, sector, gatesets, depths)` has to become
`run(n, q, sector, layer_word, depths)` in every route, and `K^T = (K)^T`
(A5/A2) stops being available, which is the assumption `phase1`'s whole
`lambda_2`-amplitude plateau method rests on. That is a rewrite of Phase 1's
method for `brickwork/*`, not an extension of it — worth knowing now, while it
is a paragraph.

**One measurement problem I hit, worth recording.** `grep A2 shared/` returns two
hits and **both are false positives**: they are references to Anna's survey task
`A2` in `TASKS.md`, not to assumption A2. The assumption labels `A1`..`A7` and
the task labels `A1`, `A2`, `T1`.. share a namespace, so the grep that the
project uses as its audit trail ("an assumption live in code but absent from the
table is a bug in the table") is not sound in either direction. Cheapest fix:
write assumption labels in code as `[A2]` or `asm:A2`, consistently, and say so
in `CONVENTIONS.md` §5 next to the other naming rules.

**Verified range of this verdict.** The brickwork numbers are `n = 4`, `q = 2`,
same-sign, one boundary condition, depths 1-3. Everything else is a read of the
source. I did **not** activate a second family, so "would break" is a prediction
in every case except F21, which is measured.

## What this pass did NOT check, and how far each got

Recorded per my brief: an unchecked item reported as unchecked is useful; one
reported as fine is a liability.

- **C15 (reference files as oracles) — one third done.** What I established:
  **nothing in the repo reads `reference/phase0.json` or `phase1.json`.**
  `grep` for both filenames returns only the two writers and two prose
  mentions. `write()` in both phase scripts does `blob[stage] = rows` and
  rewrites — a re-run **replaces** a stage with no comparison and no diff, so a
  changed number is visible only in `git diff`. So today they are not oracles,
  they are regenerable logs; the Manager's concern is about the trajectory and
  it is the right concern. Two concrete things I did find:
  (i) `CODE_VERSION = 1` is a module-level literal in both scripts and has never
  been incremented, so the field that `CONVENTIONS.md` §7 justifies as "a stale
  value is detectable" cannot detect one;
  (ii) every one of the 1266 rows is `status: "[V]"`, including
  `depth_to_reach_*` and `argmax_label`, which are readouts of a curve rather
  than independently verified quantities.
  **Not done:** whether every row regenerates today (I ran no stage end to end),
  and what a reviewer should do when a number legitimately changes.
- **C16 (verification-size gap) — the ceiling question is answered; the
  which-claims-rest-on-extrapolation question is not.** I ran the independent
  construction at **`n = 6`** and it works: PM layer, depth 1, `q = 2`, one row,
  **51.6 s same-sign / 40.0 s mixed**, agreeing with `shared.kernels.apply_layer`
  to **1.1e-16** and **1.4e-17**, rows summing to 1 to 3e-16. So `n = 6` is
  inside the cap at one (row, sector, depth) per invocation, exactly the
  stage-per-invocation shape `phase0.stage_n6` already uses.
  **The blocker was not time, it was memory, and it is one function.**
  `test_independent_kernel.kernel` builds `P = [projector(...) for a in
  range(2**n)]` — at `n = 6` that is 64 operators of 134 MB = **8.6 GB**. The
  fix is a site-wise readout: contract the `4n`-leg operator against the two
  one-site projectors axis by axis, `O(q^{4n} * n * 2)`, no `2^n` projectors
  materialised. I wrote and validated it (agrees with `IK.kernel` at `n = 4` to
  5.6e-16 both sectors); it is 15 lines and is the cheapest available raise of
  the verification ceiling from 5 to 6. The hard wall above that is `q^{4n}`:
  `n = 7` is 2.1 GB per operator and `n = 8` is 34 GB, so **6 is the ceiling for
  even `n` at `q = 2`, not a budget choice.**
  **Not done:** the list of claims resting on extrapolation from `n <= 6`, and
  whether there is an error class that only appears above the ceiling. My
  instinct — recorded as instinct, not a finding — is that the class to worry
  about is dynamic range rather than structure: `SUPPORT_TOL`'s own comment says
  its justification "does not survive to large `n`", and
  `deviation.floor_estimate` grows as `3^n`, so both the mask and the floor are
  `n`-dependent in a way that `n <= 6` cannot exercise.
- **C18 (PATTERN.md's quantitative claims) — not started.** 1959 lines, not
  swept. The one mechanism I would hand the next auditor: the Implementer's
  finding (§1.1's `2^n` reach of `n ~ 12` is `n = 8` for PM because `(n-1)!!`
  binds first) is a *cost-model* error, and `families/perfect_matching/
  ensemble.py`'s `routes()` already states the correct model —
  "cost is `(n-1)!! * (n/2) * 2^n` per depth; the double factorial is what
  binds, not `2^n`". So the sweep to run is: every reach figure in `PATTERN.md`
  against the `valid_n` and `note` fields of each family's `routes()`, which is
  the machine-readable copy of the same claim. Also note
  `convergence_reductions.tex` §2's consolidated reach table is explicitly
  flagged "**We have re-run none of them**" — so `PATTERN.md` numbers inherited
  from it carry that provenance and should say so.
- **`shared/numerics.py`** — 482 lines, not read this pass.
- **`families/perfect_matching/lumped.py`** — 419 lines, not read. It is the
  `n ~ 40` route and therefore where C1 Class 1 (multiplicities) and Class 2
  (symmetrised gauge) both live. **This is the highest-value unaudited file in
  the repo** and the audit should resume there.

---

# Adjudication — 2026-08-29, Adam Auditor (targeted, audit queue still paused)

**Environment.** Everything in this section was produced on the project
interpreter `/opt/miniconda3/envs/rqc-t2/bin/python` (3.14.7, numpy 2.5.2),
today. Earlier sections of this file ran on `qaravan-env`; no number below is
inherited from those.

**Scope.** Two items the user asked for by name: the `spectral_gap_weak` vs
`spectral_gap_strong` conflict between `ORDERING.md` E3 and
`all_notions.py`/`working_notes.md`, and the Implementer's C3/C4 corruption
result. Nothing else was audited. `lumped.py` is still unread as a whole.

### [correctness] F26 — the two sectors are *similar*, by an explicit per-site conjugation; `spectral_gap_strong ≡ spectral_gap_weak` identically, for every family and every `q` — OPEN

**Where:** `theory/convergence_reductions.tex` §2.2, the paragraph "The strong
gap does not follow from the weak one" (lines ~735–746); `ORDERING.md` E3 (lines
93–108) and its row 2 of the recommended order (line 290). Both say the same
thing in the same words; the doc is the source and `ORDERING.md` cites it.

**Finding.** The licensing sentence is

> "Equal spectra with unequal unit multiplicities give unequal gaps."

Its premise is false, and the same paragraph contains the reason: it already
says the two sectors are **similar**. Similar matrices have identical spectra
*with identical multiplicities* — algebraic and geometric — so "equal spectra
with unequal unit multiplicities" is not a state of affairs that can obtain. The
paragraph's own cited evidence (a full **multiset** match at `n=4,6,8`) refutes
it too: a multiset match includes the unit eigenvalues.

The similarity is not the hand-wave `PT_2 ∘ Φ_same ∘ PT_2` on superoperators,
which does not obviously descend to the label kernel. It descends, and here is
the matrix. With

```
m(q) = [[1, -1], [q+1, q-1]],     det m = 2q,     M = m^{⊗n}
```

we have, **symbolically, for all `q`** (sympy 1.14, exact rational in `q`):

```
(m ⊗ m) · edge_kernel(q,'same')  =  edge_kernel(q,'mixed') · (m ⊗ m)
```

— the residual is the exact zero matrix, not a tolerance. Because `M = m^{⊗n}`
factorises site-wise, it conjugates `E_e ⊗ I` into `E'_e ⊗ I` for **every** edge
`e`, hence every simultaneous gate set, every convex mixture over gate sets,
every depth, every `n`. Therefore

```
K_mixed(any layer word) = M · K_same(same word) · M^{-1}          (exact)
```

Confirmed numerically as well: max entrywise residual `≤ 6.3e-15` for PM at
`q=2,3`, `n=4,6`; for a single fixed matching, a single edge (frozen sites), a
path i.i.d. single-edge mixture, a cycle mixture, non-uniform mixture
probabilities, and ragged `n=5`. The edge identity holds at `q = 2,3,4,5,7,11`.

**Consequences, in order of how much they change:**

1. **`spectral_gap_strong == spectral_gap_weak` is a theorem, not a
   measurement, and not PM-specific.** The Implementer's `4.2e-15` at `n=4,6,8`
   is right and is round-off. Measured here independently: `0.5466666666666666
   / 0.5839999999999999 / 0.5736099111219534`, sectors differing by
   `0.0 / 2.2e-16 / 6.2e-15`. Unit-modulus mode count is `2` in **both** sectors
   at all three `n` (so `subdominant_modulus`'s `unit_modes=2` is right, and it
   is right in both sectors for the same reason).
2. **The Planner's own prescribed computation also gives equality**, so this is
   not two agents measuring different objects. E3 says to take the mixed gap by
   deleting the absorbing all-ones row and column and reading the subdominant
   eigenvalue of the complement. Done: that complement has `λ = 1, 0.5466667`
   (`n=4`), `1, 0.584` (`n=6`), `1, 0.57360991` (`n=8`) — identical to the
   same-sign **even** parity block's `λ_2`, which is the max over the same-sign
   classes (the odd block gives `0.333333 / 0.328 / 0.41714286`, always
   smaller). Equality survives every definition of "the gap" I could construct.
3. **The structural observation in E3 is true and is not the same claim.**
   Same-sign has one unit mode per parity block; mixed has the support measure
   plus the absorbing identity-Pauli row. Those *are* structurally different
   coordinate decompositions — a `128/128` split against a `1/255` split at
   `n=8`. A matrix can carry several invariant decompositions; the count of unit
   eigenvalues is `2` either way. The invalid step is
   *structurally different unit eigenspaces ⟹ unequal unit multiplicity*.

**Suggested fix.**

- `theory/convergence_reductions.tex` §2.2: replace the paragraph with the
  similarity, stated with the conjugator and its licence. Suggested wording of
  the load-bearing sentence: "**#2′ = #2 identically**, because
  `K_mixed = m^{⊗n} K_same m^{-⊗n}` with `m = [[1,-1],[q+1,q-1]]`, an identity
  in `q` on the 4×4 edge kernel that lifts site-wise to every layer word. This
  is unconditional — it needs no assumption label, because it is an identity of
  the edge kernels rather than a property of an ensemble." Keep the (c′)
  paragraph on `eq:gaptotvd` unchanged: the *within-class* `λ_1` warning there
  is correct and is a different point.
- `ORDERING.md`: `#2′` is **not** a serial predecessor of anything by way of the
  gap. Delete the E3 edge as a gap dependency and mark row 2 "free from #2, by
  the sector similarity (F26)". See F27 for what must *not* be deleted with it.
- `shared/notions.py`: `spectral_gap_strong` should say in its docstring that it
  is provably equal to `spectral_gap_weak` for any family built from
  `edge_kernel`, so a future reader does not read the equality as evidence.

### [correctness] F27 — two things that must not be inherited from F26: the sector-agreement check is vacuous, and the DEV *amplitude* is not free — OPEN

**Where:** `shared/notions.py::notions_at_depth` (`out['gap_by_sector']`);
`ORDERING.md` E3's second claim, that `#2′` "unblocks the DEV rung of #4, #6,
#8".

**Finding, two halves.**

1. **`gap_by_sector`'s two entries can never disagree.** By F26 they are equal
   for every family, every `n`, every `q`, exactly. So any future use of "the
   two sectors' gaps agree" as a sanity check is a check that cannot fire —
   auditor notes C5/C14, the shape where a guard's clauses are identities on the
   route that calls it. It is fine to keep the field (it is free and it records
   provenance); it is not fine to read agreement as evidence of anything.
2. **The similarity is exact in algebra and ill-conditioned in floating point,
   and the strong notions' amplitudes go through the ill-conditioned part.**
   `κ(M) = κ(m)^n`; at `q = 2`, `κ(m) = 2.618`, giving `κ(M) = 4.7e1` (`n=4`),
   `2.2e3` (`n=8`), `4.9e6` (`n=16`), `2.4e13` (`n=32`), `5.6e26` (`n=64`).
   Transporting the subdominant eigenvector across sectors is accurate now
   (residual `7.4e-16 / 1.5e-15 / 8.3e-15` at `n=4,6,8`) and will not be at the
   sizes this project cares about. So: the **eigenvalue** is free from the
   same-sign solve at every `n`; the **eigenvector / amplitude** is free only
   below roughly `n ~ 16` and must be solved in its own sector above that.
   This is exactly C1 Class 2 (the gauge that returns plausible noise where the
   amplitude is read), arriving through a new door.

**Suggested fix.** In `ORDERING.md`, split E3 into the two halves: drop the gap
edge (F26), keep an amplitude edge for `#4, #6, #8` and annotate it "the mixed
eigenvector is *not* transportable from same-sign at large `n`: `κ(m^{⊗n})`
grows as `2.618^n`, `5.6e26` at `n=64`". If anyone does implement the transport
as an optimisation, it needs a measured `n` ceiling in the sense of
`numerics.tex` §2.5, not a computed one.

### [correctness] F28 — `rem:exactdegen`'s degeneracy is understated at `n=6` and absent at `n=8`; the claim has no verified range attached in the sense the project means — OPEN

**Where:** `theory/approximations.tex` `rem:exactdegen`, the sentence "the
same-sign *odd* parity block of `perfect_matching` has `λ₁=λ₂=λ₃` at `n=4` and
`n=6`". Also `ORDERING.md` E4, which repeats it.

**Finding.** Measured on the one-period PM layer, `q=2`, same-sign, odd parity
block, top non-unit `|eig|` (the doc's indexing, `λ₀ = 1`):

| `n` | odd block, top non-unit `|λ|` | its multiplicity |
|---|---|---|
| 4 | `0.33333333` | **3** |
| 6 | `0.328` | **6** |
| 8 | `0.41714286` | **1** — simple, then `0.31687915` six-fold |

So the claim is right at `n=4`, **understated at `n=6`** (six-fold, not
three-fold — the rank rule "`r` must be at least the multiplicity" therefore
demands `r ≥ 6` there, not `r ≥ 3`), and **false at `n=8`**, where the odd
block's top is simple and the degeneracy has moved off the top. The remark's
framing — "by a symmetry rather than by a coincidence", `g_in = 0` "at every
`n`" — does not survive `n=8` as stated: whatever the symmetry is, it stops
pinning the *top* of the odd block.

This does not change the family's deliverable (the odd block still never
dominates: `0.417 < 0.574` at `n=8`), which is exactly the condition under which
this project's errors survive. Its cost is to the rank rule, which is stated in
terms of "the multiplicity" without a number that is right.

**Suggested fix.** Two sentences in the remark: give the measured multiplicity
per `n` (`3, 6, 1` at `n = 4, 6, 8`), and state the range as `n = 4, 6` with
`n = 8` recorded as a counterexample to the top-of-block version of the claim.
If the symmetry argument is meant to be general, it needs to explain why it
stops applying at `n=8`; if it is empirical, it needs to say so. Either way the
even block, which is the one that is read, is unaffected: its top non-unit is
simple at `n = 4, 6, 8` (`0.5466667`, `0.584`, `0.57360991`).

### [correctness] F29 — the guard that catches C3 *and* C4 is computed, returned, and thrown away by the harness that concludes it does not exist — OPEN

**Where:** `families/perfect_matching/lumped.py::run` (returns `drift`),
`::assert_lumping` (four guards, `drift` not among them),
`::lumping_residuals` (five residuals, `drift` not among them);
`phase13.py::pair_curve` line 90–92 (returns it) and `phase13.py::stage_teeth`
line ~232, `c, _, g = pair_curve(...)` — the `_` is the drift.

**Finding.** I replicated `teeth` independently at `n=8`, `T=1..24`, all nine
row weights, and reproduce the Implementer's five rows exactly, including that
C3 passes `cover`, `rowsum` and `pisum` at machine precision (`0.0`,
`2.2e-16`, `4.4e-16`) and fires only `stationary` (`5.7e-1`) and `balance`
(`4.6e-1`). That part of his conclusion is **confirmed**.

What the harness does not report is that `run` also computes the *other* half of
the auditor's Class-1 normalisation check — `sum_C P[C] = 1` on the
**propagated** mass, as `drift[T] = ⟨Π, u⟩ = Σ_C P[C] − 1` pre-projection — and
that it fires on **every** corruption:

| case | `cover` | `rowsum` | `pisum` | `stationary` | `balance` | **`drift`** | readout error |
|---|---|---|---|---|---|---|---|
| C0 clean | 0 | 2e-16 | 1e-16 | 3e-16 | 1e-16 | **7.8e-16** | 4.4e-15 |
| C1 no `m` | 0 | 2e-16 | **8.5e-1** | **5.7e-1** | **4.6e-1** | **4.4e-1** | 1.7e+3 |
| C2 density | 0 | **9.2e-1** | 1e-16 | **9.6e-1** | **4.6e-1** | **8.5e-1** | 9.9e-1 |
| C3 no `m`, renormalised | 0 | 2e-16 | 4e-16 | **5.7e-1** | **4.6e-1** | **8.0e-1** | 7.3e-1 |
| C4 dropped orbit | **2.2e-1** | **7.4e-1** | **6.2e-1** | **5.0e-1** | 1.3e-16 | **4.9e-1** | 6.9e-3 |

So the sharp statement is **not** "for a ratio lumping the standing guard is
detailed balance, not normalisation". It is:

- the normalisation guard that fails on C3 is the one on the **reference**
  (`Σ_C Π[C] = 1`), which renormalising is defined to defeat;
- the normalisation guard on the **propagated mass** (`Σ_C P[C] = 1`) is a
  different check, it is the one the auditor's Class-1 note actually asks for
  first, it fires at `8.0e-1` on C3, and it is the **only** cheap check that
  fires on all four corruptions. `balance` is blind to C4 (`1.3e-16`);
  `cover`/`rowsum`/`pisum` are blind to C3. The two cheap guard families are
  complementary, not ranked.

The drift is currently a *reported diagnostic* in `stage_shell`
(`max_preprojection_drift`) and nothing else — it is not in `assert_lumping`, so
no production path refuses a number on it, and `stage_teeth` discards it, so the
project's own "demonstrate the guard firing in the same commit" rule
(`PATTERN.md` §0.8 rule 4) has not been met for it.

**Suggested fix.** Three small edits, all in this family's code:

1. `stage_teeth`: capture the drift (`c, dr, g = pair_curve(...)`) and add
   `max|drift|` as a sixth column of the guard table. This is a one-character
   change to a line and one entry in `worst`, and it converts the C3 row's
   conclusion from "only balance catches it" to the correct pairing.
2. `assert_lumping`: it cannot check the drift (it has no `u`), so add a
   separate `assert_mass_conserved(Pi, u, tol)` called from `run` at every
   depth **before** the reprojection, raising rather than returning. The
   docstring should say why it must be pre-projection: after the projection it
   is identically zero and the check is vacuous — `lumped.py` already says this
   in prose at line 84–86 and then does not act on it.
3. `lumped.py`'s module docstring lists "four guards" against the Class-1 trap;
   make it five and put the drift first, since it is the one with full coverage
   on the corruptions actually built.

**One wording correction, small and worth making because it is a factor.** The
working note and the report say C3 "under-reports `eps_r` by 27%". Measured,
`got/truth` is `0.2701` at the `1e-2` crossing and lies in `[0.2701, 0.2861]`
across all depths: the route reports **27% *of* the truth**, i.e. it
under-reports **by 73%**, a factor of `3.7`. `rel = 7.2986e-01` in the stored
row is `1 − 0.2701` and is the shortfall, correctly. "Under-reports by 27%"
reads as a mild shortfall and describes a different, much less alarming number
than the one that was measured; C4's `0.69%` is genuinely small, and the two
should not be phrased the same way.

### C4 is confirmed and is the sharper half of the pair

`C4` moves `eps_r` by `6.9e-3` and the depth-to-reach at `1e-2` by
`0.0000` layers (measured `1.8e-15`, i.e. zero), while four of five guards fire
between `2.2e-1` and `7.4e-1`. The Implementer says he did not expect this and
he is right to record it: it is the mirror of C3, and the pair together is the
argument for keeping guards that no readout justifies. Filed as a pattern in
`_agents/correctness-auditor/notes.md` rather than as a finding, because there
is nothing to fix.

---

# Review SP1 — 2026-08-29, Sammy Speedster (speed auditor)

**Method and environment.** Everything below ran on
`/opt/miniconda3/envs/rqc-t2/bin/python` (3.14.7, numpy 2.5.2), Apple M2,
8 cores, 24.0 GiB. **Load state, stated because it has misled this project
before:** the 1-minute load average was 2.5–8 at the start of every run and rose
to 19–37 *during* the heavy ones; that rise is self-inflicted (BLAS opens 8
threads). No competing `python` process existed at any point. The contention
control is that dense GEMM held **202.7 / 190.5 / 189.8 GFLOP/s at N = 4096 /
8192 / 16384** — flat across a 64x work increase, which is what an uncontended
measurement looks like. **Nothing here was measured at load 200.** One caveat
that is real: the machine was 12.93 GB into swap for the whole session (SF5).

**What this review is.** It reproduces and characterises the `n = 14` kernel
lead, then follows the wall to wherever it moved. Scripts are in the session
scratchpad and are not repo artifacts; every number below is a single-command
re-run of code short enough to paste, and the reproduction instructions are in
each finding.

---

### [speed] SF1 — the `(n-1)!!` enumeration is removable exactly, and PM's exact reach goes n=8 -> n=14 — OPEN

**Where:** `families/perfect_matching/ensemble.py:layers`, consumed by
`dense.layer_matrix`; the reach claim in `ensemble.routes()['dense_2n']`
(`valid_n: (2, 10)`, `'cost is (n-1)!! * (n/2) * 2^n per depth; the double
factorial is what binds'`), and `all_notions.SIZES = (2, 4, 6, 8)`.

**Finding.** The mixture never has to be enumerated. Write `A_m` for the
`uniform_random_matching` layer operator on `m` sites and `ek` for the two-site
edge kernel; then

```
A_m[b, a] = (1/(m-1)) * sum_{j=1..m-1} ek[b_0, b_j, a_0, a_j] * A_{m-2}[b_rest, a_rest]
```

**Licence, stated where the step is rather than below it.** A uniform random
perfect matching of `[m]` pairs site 0 with a *uniform* `j` in `{1..m-1}`, and
**conditionally** the remainder is a uniform random perfect matching of the
other `m-2` sites. The `{0,j}` gate set and the layer on the rest act on
disjoint tensor factors, so the conditional layer operator factorises as a
tensor product; and `A_{m-2}` is the *same* tensor for every `j` by relabelling,
which requires `ek[b_i,b_j,a_i,a_j] == ek[b_j,b_i,a_j,a_i]` — measured `0.0`
exactly, both sectors, `q=2`.

Cost becomes `sum_m (m-1) * |nz(ek)| * 4^(m-2)`, i.e. `O(n * 4^n)`, against
`(n-1)!! * (n/2) * 4^n`.

**Exactness, gated against the route it replaces** (`dense.layer_matrix` with
`E.layers(n)`), `max|dK|`:

| n | same | mixed |
|---|---|---|
| 2 | 0.0 | 0.0 |
| 4 | 5.6e-17 | 5.6e-17 |
| 6 | 2.2e-16 | 1.1e-16 |
| 8 | 8.9e-16 | 1.3e-15 |
| 10 | 2.8e-15 | 1.1e-14 |

and at `q = 3` and `q = 5` (`n = 4, 6`) to `<= 2.2e-16`. The recursion is
`q`-general: `q` enters only through `ek`.

**Speedup, with the instance:**

| n | `dense.layer_matrix` (enumerating) | recursion | speedup |
|---|---|---|---|
| 8 | 0.064 s / 0.077 s | 0.0009 s / 0.0010 s | 74x / 77x |
| 10 | 15.61 s / 16.59 s | 0.011 s / 0.017 s | **1403x / 966x** |
| 12 | over the 120 s cap | 0.245 s | — |
| 14 | — | **5.13 s, 2.44 GB peak RSS** | — |

**What it gives up — three things, and none of them is precision.**

1. **The measure.** The recursion has no argument for the mixture, so it can
   only ever be the *uniform* PM ensemble. Weighting the same `(n-1)!!`
   matchings by `exp(-beta * span)` (a plausible geometry-biased family) gives
   `max|K_weighted - K_recursion| = 4.5e-1` at `n=8, beta=1` on a `max|K| =
   6.6e-1` scale, and the weighted kernel is row-stochastic, non-negative, and
   has the same Haar rows — so every structural oracle passes on either. If a
   weighted-matching family is ever activated, this route is silently the wrong
   ensemble for it. It should be named `pm_layer_matrix_uniform`, or take the
   measure as an argument that only accepts `'uniform'`.
2. **Matrix-free application.** `A_n` is a mixture whose summands each need
   `A_{n-2}` on a *different* site subset, so recursing on a vector re-expands
   to `(n-1)!!`. There is no cheap `A @ v` on this route, and therefore no
   escape from `8 * 4^n` bytes (SF4). The route past `n=14` remains the lumped
   `pair_chain`, which trades per-label resolution.
3. **Other layer rules.** Nothing transfers — and nothing needs to. See SF6.

**What it gains, which I nearly failed to check because habit says a fast route
loses precision.** Row-sum error of the produced kernel: enumeration `5.6e-16`
(n=8) -> `1.1e-14` (n=10), growing with the number of matchings summed;
recursion **`2.2e-16` at every `n` from 2 to 14**, flat, because each level sums
`m-1` terms and renormalises. Minimum entry exactly `0.0` in both. Extrapolating
the enumeration to `n=12` gives `~1e-13`. **The fast route is also the better
conditioned one.**

**Suggested fix.**
1. Land the recursion as a route in `families/perfect_matching/` (it is
   family-specific: the licence is a property of the uniform PM measure).
   Register it in `routes()` as e.g. `dense_2n_recursive`, `exact: True`,
   `valid_n: (2, 14)`, with the memory note from SF4 in its `note` field.
2. **Keep `dense_2n` and keep it gated against the new route** at `n = 4, 6, 8,
   10`. That gate is the only thing standing between "we removed the
   enumeration" and "we replaced the ensemble", and it is cheap (16 s at n=10).
3. Correct `routes()['dense_2n']['note']` — "the double factorial is what binds,
   not `2^n`" is now true only of that route, not of the family.
4. Raise `all_notions.SIZES`, but see SF2/SF3 first: the sweep as written does
   **not** reach n=14 even with a free kernel.

---

### [speed] SF2 — `notions_at_depth` recomputes the one-period spectral gap once per depth: 13 dense eigensolves where 1 is needed — OPEN

**Where:** `shared/notions.py:657`, inside `notions_at_depth`:

```python
    if period_kernels is not None:
        gaps = {s: subdominant_modulus(P) for s, P in period_kernels.items()}
```

and the caller `families/perfect_matching/all_notions.py:stage_sweep`, which
already computes `gaps` itself at `t1..t2` and then passes the *same*
`period_kernels` into all 12 depth calls plus the withheld-branch call.

**Finding.** The spectral gap is a property of the one-period kernel — the
module says so, and it is why `period_kernels` is a separate argument. It does
not depend on `T`. As written, `stage_sweep` performs **26 dense nonsymmetric
`eigvals` per `n` (2 for `cost_gap` + 24 inside the depth loop), where 2 are
needed.** Profiled at `n = 10`: `eigvals` is **3.145 s of 3.476 s (90%)** of
three `notions_at_depth` calls.

Measured end-to-end, nine notions, 12 depths, both sectors, with SF1's kernel:

| n | cost_kernels | cost_gap | cost_notions | total |
|---|---|---|---|---|
| 8 | 0.02 s | 0.03 s | 0.46 s | 0.51 s |
| 10 | 0.43 s | 1.05 s | **14.12 s** | 15.59 s |

`cost_notions` is 91% of the run and is 90% spectral gap. Hoisting the gap out
of the depth loop:

| n | 12 depths as written | 12 depths, gap hoisted | speedup |
|---|---|---|---|
| 8 | 0.50 s | 0.13 s | 3.8x |
| 10 | 13.76 s | 2.47 s | 5.6x |
| 12 | ~330 s (2 x 26.9/35.4 s x 13) | ~65 s | ~5x |

**The second half of this finding is a reporting defect and it is the part that
travels.** `stage_sweep` records `cost_gap` as the 2 eigensolves it does itself
and books the other 24 to `cost_notions`. So the field named for the eigensolve
reports **1/13 of the eigensolve cost**, and the recorded reach attributes the
run to the wrong stage. That is the same class as the `n=40`-that-was-`n=72`
incident: a cost record naming the wrong resource. It is also why
`all_notions.py`'s docstring claim — "eight of the nine notions are `O(4^n)`
reductions on them and are free relative to building them" — reads as true and
is now false: at `n=10` the notions cost **33x** the kernels.

**Suggested fix.** In `notions_at_depth`, accept the gaps as a value
(`gaps=None` computed only if `period_kernels` is given *and* `gaps` is not), or
have `stage_sweep` compute them once and pass them. Either way, add a one-line
comment saying *why* — the gap is per period, not per depth — because the next
person will re-add the convenience. And re-derive `cost_gap` so it covers every
eigensolve performed for that `n`.

---

### [speed] SF3 — the spectral gap does not need `dgeev`: the layer is exactly reversible on each closed class, and ARPACK in that gauge is 149-186x faster — OPEN

**Where:** `shared/notions.py:subdominant_modulus`, `raw = np.linalg.eigvals(...)`.

**Finding.** `eigvals` computes the *entire* nonsymmetric spectrum of a
`2^n x 2^n` matrix to get one number. Measured: **26.9 s (same) / 35.4 s (mixed)
at n=12**, and `N -> 4N` per size step makes that `~1700-2200 s` at n=14 — the
single largest cost in the project and, on its own, 15-18x the 120 s cap.

The PM layer kernel is **exactly reversible on each closed class**, so
`S = D^{1/2} K D^{-1/2}` is symmetric there and its eigenvalues are `K`'s.
Measured symmetry residual of the gauged operator: **`1.0e-17`** at every `n`
tested, both sectors. Closed classes are the two parity blocks (same-sign) and
the complement of the all-ones label (mixed) — `stationary()` already supplies
the right measure for each.

| n, sector | `eigvals` (as written) | `eigvalsh` on the gauge | `eigsh(k=4/8)` matrix-free | agreement |
|---|---|---|---|---|
| 10 same | 0.503 s | 0.037 s (13.8x) | 0.009 s (**55x**) | 4.4e-16 |
| 10 mixed | 0.712 s | 0.063 s (11.3x) | 0.013 s (**53x**) | 6.0e-15 |
| 12 same | 26.938 s | 0.756 s (35.6x) | 0.145 s (**186x**) | 1.3e-15 |
| 12 mixed | 35.361 s | 2.688 s (13.2x) | 0.238 s (**149x**) | 6.4e-14 |
| 14 both | ~1700-2200 s (est.) | not run | **17.6 s measured** | — |

**The conditioning question, answered rather than waved at.** Adam's Class 2
says the symmetrised gauge returns noise in the tails past a measured ceiling.
It does not bite here, for two independent reasons, and both should be recorded
so nobody re-litigates it: (a) `kappa(D^{1/2})` on the *label* measure is
`8.1e1 / 2.4e2 / 7.3e2` at `n = 8 / 10 / 12` — it grows like `3^{n/2}`, so it is
`~2.2e3` at n=14, nothing like the `e^{Theta(N)}` of the shell chain; and (b)
Adam's own C5 correction says the failure is in the **eigenvector** route, not
the gauge — and `subdominant_modulus` returns a **modulus, not a mode**, by
explicit design. This is the case the two-gauge argument was written to allow.

**Two guards, and I built the counterexamples rather than asserting they fire.**
`n=10`, same-sign parity-0 block, truth `lam2 = 0.549198384`:

| route | self-adjointness residual | unit modes found | `lam2` |
|---|---|---|---|
| clean | 7.4e-16 | 1 | 0.549198384 (err 3.3e-16) |
| gauge applied to the wrong index (a bug I actually wrote) | **1.1e+00** | 0 | 0.814647070 |
| mixed-sector measure used for the same sector | **1.1e+00** | 1 | 0.549197356 (err **1.0e-06**) |
| parity blocks merged (wrong closed class) | 3.5e-16 | **2** | 0.549198384 |

Read the last two rows together. The wrong-reference corruption is Adam's
Class 3 exactly — it moves the answer by `1e-6`, which is *plausible* — and the
residual catches it loudly. The wrong-class corruption is **invisible** to the
residual and is caught only by the unit-mode count. **The two guards are
complementary, not ranked**, and the unit-mode count is the one
`subdominant_modulus` already has (F14) — it must survive the rewrite. Note the
cost: with `eigsh(k)` the count can only see up to `k` near-unit modes, so F14's
guard weakens from exact to "detects up to `k-1` spurious unit modes per class".
`k=8` keeps it comfortably above the `2^{#frozen sites}` it exists to catch.

**Suggested fix.** Add `subdominant_modulus_reversible(K, n, q, sector, k=8)`
alongside — not replacing — `subdominant_modulus`, gated against it on the
overlap `n <= 12` where both run. **Name it for what it verifies:** it returns
the subdominant modulus *given* reversibility on a supplied class decomposition,
and it must assert both (self-adjointness residual, and the unit-mode count per
class) rather than assume either. The class decomposition is `shared` — it is
A7's two ergodic classes, not PM's.

---

### [speed] SF4 — the reach is now a MEMORY reach: `8*4^n` bytes, 16x per size, and n=14 is the wall — OPEN

**Where:** any route that materialises the `2^n x 2^n` layer;
`dense.kernel_at_depths`, which materialises one per depth.

**Finding.** With SF1 the kernel build at n=14 costs **5.13 s and 2.15 GB**. The
time is comfortable; the bytes are not. Per sector-layer, float64:

| n | one layer | 12 depths x 2 sectors (what `stage_sweep` holds) |
|---|---|---|
| 10 | 8.4 MB | 0.19 GiB |
| 12 | 134 MB | 3.00 GiB |
| 14 | **2.00 GiB** | **48.0 GiB** |
| 16 | **32.0 GiB** | 768 GiB |

Two consequences.

1. **`stage_sweep` as written cannot reach n=14 even with a free kernel** — it
   needs 48 GiB for the depth stack, and 44 s *per matmul* for the depth
   propagation (measured; 12 depths x 2 sectors = ~970 s). Its wall is n=12,
   at ~3 GiB and ~65 s with SF2 and SF3 applied.
2. **n=16 is out by 4x on physical RAM**, so `n=14` is the last size for any
   dense-layer route on this machine, and it is a memory wall. Because the step
   is `16x`, **`MEMORY_FRACTION` cannot move it**: any fraction between `1/12`
   and `3/4` admits n=14 and refuses n=16.

**The route that does reach n=14, measured end to end.** Drop the `2^n x 2^n`
depth stack and carry only the `n+1` Hamming-weight representative rows. That is
licensed by the `S_n`-invariance of the uniform PM mixture, and I checked the
licence rather than assuming it: **both row functionals are constant on Hamming
weight classes** — max spread within a class `<= 7.3e-12` over `T = 1..8`,
`n = 6, 8, 10`, both sectors — and `max over all 2^n rows == max over the n+1
representatives` to `5.6e-16` (tvd) and `7.3e-12` (pair).

All nine notions, both sectors, depths 1..12, with SF1 + this + SF3:

| n | build | 12 depths x (n+1) rows x 2 sectors | gap | **total** | peak RSS |
|---|---|---|---|---|---|
| 10 | 0.03 s | 0.03 s | 0.03 s | **0.09 s** | 0.08 GB |
| 12 | 1.35 s | 2.24 s | 0.93 s | **4.51 s** | 0.42 GB |
| 14 | 16.24 s | 12.60 s | 17.62 s | **46.47 s** | 4.35 GB |

The n=10 values are identical to the as-written full-matrix route
(`add_weak(T=12) = 1.286357e-03`, `rel_weak = 5.716173e-03`, `lam2 =
0.549198384028`, all to the digits printed). At n=14: `lam2_same = lam2_mixed =
0.498401229065`, `add_weak(12) = 6.949144e-04`, `rel_weak(12) = 4.899587e-03`,
`floor(n) = 3.64e-12`.

Peak RSS at n=14 is 4.35 GB only because both sectors' layers are resident at
once; the row arrays are `15 * 2^n` and free. Processing sectors sequentially
and combining the row functionals afterwards halves it to ~2.4 GB.

**Suggested fix.** A row-restricted readout is the change that matters, and it
is small: `row_functionals(K, H)` assumes a square `K` (it reads `K[d,d]` with
`d = arange(K.shape[0])`). Give it a `rows=` argument carrying the row labels,
so it can be handed an `(R, 2^n)` block. Everything downstream already maxes
over rows. **Name the licence at the call site** — "max over `n+1`
representatives, licensed by `S_n`-invariance of the uniform PM mixture,
verified n<=10" — because it is family-specific: `graphs/complete` has it,
`graphs/path`, `graphs/cycle` and both brickworks do **not**.

**And call `budget.predict_bytes` before the allocation, not `hard_cap` after.**
At n=14 the row route plans 4.3 GiB against the 8.0 GiB ceiling and is admitted;
`stage_sweep` plans 48 GiB and is refused, with the resource named. That is the
new module doing exactly the job it was added for, on a real instance.

---

### [speed] SF5 — the memory ceiling is a fraction of PHYSICAL RAM on a machine that is 12.9 GB into swap; measured availability is 5.6 GiB against an 8.0 GiB ceiling — OPEN

**Where:** `shared/budget.py`, `MEMORY_FRACTION = 1/3` and
`physical_memory_bytes()` / `memory_ceiling()`.

**Finding.** The Manager asked me to tune `MEMORY_FRACTION`. My answer is that
the fraction is not the problem and the **base** is. Measured on this machine
mid-session, between my own runs:

```
physical                24.00 GiB      -> ceiling 8.00 GiB
free                     0.01 GiB
inactive                 5.56 GiB
speculative + purgeable  0.02 GiB
--------------------------------      AVAILABLE  5.60 GiB
wired                    2.78 GiB
compressor occupies      9.48 GiB, holding 48.2 GiB uncompressed
swap                    12.93 GB used of 14.34 GB
```

So the ceiling currently admits a job **1.43x larger than the machine can hold
without swapping**, and `vm.swapusage` says the swap file has 1.4 GB of headroom
left. The Archivist's rationale for `1/3` — concurrent sessions, plus workspace
and a copy for a dense factorisation — is exactly right as *reasoning*; it is
just applied to a number that does not describe this machine's state.

**Why this matters more than the usual "the estimate is loose".** The refusal
message says "do not report a wall time measured past it, because past it the
machine is swapping and the timing is the swap." That warning is currently
disarmed for the band 5.6–8.0 GiB: a job in that band is admitted *and* swaps,
and its wall time is the swap. Every timing this project records in that band is
suspect and the guard says it is fine.

**Suggested fix, in order of value.**
1. **Read availability, not physical.** `free + inactive + purgeable +
   speculative` from `vm_stat` on Darwin, `MemAvailable` from `/proc/meminfo` on
   Linux. Keep `physical_memory_bytes()` as the fallback and say in the
   docstring which one was used, because the two differ by 4.3x here.
2. **Keep `MEMORY_FRACTION` and keep it at `1/3` of *availability*.** On today's
   numbers that is 1.87 GiB, which would refuse my n=14 row route — so it wants
   to be higher against availability than against physical. I do not have enough
   samples of the machine's idle state to name the right value, and I would
   rather say that than guess: **record availability at the top of every capped
   run for a few days and set the fraction from the distribution.** That is a
   cheap standing measurement and it is the only thing that turns this from a
   guess into a number.
3. **Report the margin, always.** `predict_bytes` already returns the ceiling;
   have callers log `planned / available`, so an unexpected slowdown can be
   attributed to swap after the fact instead of being mistaken for contention.

**Not a criticism of the module.** Adding the memory half is the single most
useful thing that happened to the budget this session, and SF4 is a live
instance of it refusing the right job for the right reason.

---

### [speed] SF6 — `(n-1)!!` was the grid's only super-exponential prefactor; nothing about SF1 transfers to `graphs/path`, and nothing needs to — OPEN

**Where:** the `LAYER_RULE` axis in `families/README.md` /
`shared/registry.py`; relevant to `graphs/path`, which is starting now.

**Finding.** The question "does the PM speedup transfer to the other layer
rules" has a cleaner answer than yes-or-no: **the other rules never carried the
cost.** Depth-1 dense layer build, same `n`, same machine, same applier:

| n | `edge_averaged` / path (`\|E\|=n-1`) | `edge_averaged` / complete (`\|E\|=n(n-1)/2`) | `alternating_disjoint` (one gate set) | `uniform_random_matching` (SF1) |
|---|---|---|---|---|
| 8 | 0.002 s | 0.006 s | 0.001 s | 0.001 s |
| 10 | 0.045 s | 0.239 s | 0.023 s | 0.014 s |
| 12 | 1.139 s | 5.710 s | 0.521 s | 0.245 s |

`edge_averaged` is `O(|E| * 4^n)` and `alternating_disjoint` is `O(n * 4^n)`;
neither has a factorial. So after SF1, **all seven family folders sit on the same
`4^n` wall**, and PM is no longer the expensive one — it is now the *cheapest*
build in the grid, because the recursion bypasses the generic
`apply_layer` + `as_kernel` path (which materialises `S` at `4^n` **and** the
output kernel at `4^n`, and loops over `2^n` columns in Python; measured peak RSS
1.00 GiB at n=12 against the recursion's 0.19 GiB).

**What this means for `graphs/path`, concretely.**
- Do **not** port SF1. Its licence is conditional uniformity of the *matching
  measure*; a path family has no matching measure. This is the
  same-graph-therefore-same-object hazard one level down: same *speedup*,
  therefore same applicability.
- Do port SF2, SF3 and SF4's row idea — all three are about the kernel's
  spectral structure and the readout, not about the ensemble. **With one
  caveat that is the reason this bullet exists:** SF4's `n+1`-representative
  reduction is licensed by `S_n`-invariance, which `graphs/path` does **not**
  have. Its symmetry group is reflection only, order 2, so the row reduction is
  `2^n / 2` rows, i.e. nothing. A path family reaches n=14 for the *kernel*
  (SF1 is not needed) and for the *gap* (SF3), and stays at `2^n` rows for the
  readout unless someone finds a different reduction.
- `graphs/path`'s reach statement should therefore be written per *stage*
  (kernel / depth / gap / readout) from the start, not as one `n`. PM's was
  written as one `n` and it is why the wall moved without anyone noticing.

**Suggested fix.** Record the per-stage cost model in
`families/README.md` next to the layer-rule axis, since it is a property of the
axis rather than of any family, and put the measured table above into
`OPTIMIZATIONS.md`.

---

### [speed] SF7 — `budget.hard_cap` overshoots by the length of one LAPACK call, and the new dense route is made of exactly those — OPEN (validated, not a defect in the module)

**Where:** `shared/budget.py:hard_cap`; its docstring already states this
limitation. This finding is the measurement, and the fact that PM's routes have
crossed the line where it starts to bite.

**Finding.** The docstring's reasoning was "everything in this family is a loop
over many small operations — the largest single array op in `lumped.py` is a
`441 x 441` matvec, so the granularity is milliseconds here." That is no longer
true of PM. Measured, `n=12` matrix, 5.00 s budget:

| call | outcome |
|---|---|
| `np.linalg.eigvals` (LAPACK `dgeev`, N=4096) | **cap fired at 26.54 s** — a 5.3x overshoot, the full length of the call |
| `A @ A` (BLAS `dgemm`, N=4096) | finished in 0.75 s, cap did not fire |
| pure-Python loop | cap fired at 5.00 s, exact |

This matches the Archivist's 17x on a 6000x6000 GEMM: the overshoot is the
duration of the atomic call, so it grows as `N^3`. At n=14 a single `dgeev`
would run ~1700-2200 s past a 120 s cap — **the cap would be 15-18x exceeded and
the process would have to be killed by hand**, which is the failure the module
was built to end.

**Good news that should be recorded with it:** SF1's kernel build is *not* one
large call — it is `(m-1) * |nz(ek)|` strided adds of `4^{m-2}` elements, so at
n=14 the granularity is ~0.1 s and the cap bounds it tightly. The three stages
differ, and the reach table should say which stage is cap-guarded and which is
not.

**Suggested fix.** Nothing in `hard_cap` — it does what it says. The fix is a
size check *before* the call, and `predict_bytes` already establishes the
pattern. Add the time analogue for the two calls that are known to be atomic and
cubic: refuse `eigvals`/`eigvalsh` above a measured `N` rather than starting one.
The calibration is in this file: `dgeev` at 26.9 s for N=4096 and `N -> 4N` per
size step is `~64x`, so `N = 8192` is already ~7 minutes.

---

### [speed] SF8 — S2 (`direction='function'` on `apply_layer`) is NOT worth building, and the floor that motivates it does not exist in the form claimed — OPEN (verdict)

**Where:** task `S2` in `_agents/TASKS.md`; `families/perfect_matching/deviation.py`
module docstring and `floor_estimate`; `working_notes.md` §1.3.

**What I was asked.** Whether to build a function-direction applier so the
full-space route can carry the *ratio* gauge, whose floor is flat in `n`, rather
than the *additive* gauge, whose floor is `eps_mach * ((q+1)/(q-1))^n = eps * 3^n`.

**Verdict: no.** Three independent reasons, any one sufficient, in increasing
order of interest.

**(1) The 1.2e-2 number is from a route S2 does not touch.** `working_notes.md`
§1.3 says it itself: the `n = 24` floor of `1.2e-2` is in **mass coordinates on
the lumped pair chain**, where `Pi_max/Pi_min` carries class multiplicities —
and "**S2 would not change `lumped.py`**; it would change `deviation.py`, which
is the full-space route." Both halves are right. The premise and the fix are
about different routes, and the sentence connecting them is the only thing
holding the task together.

**(2) On the route S2 *would* change, the floor is unreachable by five orders of
magnitude in memory.** Full-space additive floor `eps * 3^n` against the memory
that route needs:

| n | `eps * 3^n` | `8 * 4^n` for the layer |
|---|---|---|
| 14 | 1.06e-09 | 0.002 TiB |
| 16 | 9.56e-09 | 0.031 TiB |
| 20 | 7.74e-07 | 8 TiB |
| 24 | 6.27e-05 | 2.05e+03 TiB |
| **27** | **1.69e-03** | **1.31e+05 TiB** |

The floor first crosses the `1e-3` level `PATTERN.md` §1.1 asks a depth-to-reach
at around **n = 27**, where the layer alone is 131,000 TiB. With SF1 the
full-space route reaches n = 14, where the floor is `1.06e-09` — **six orders
below** the level anyone reads.

**(3) The floor is not `eps * pi_max/pi_min` in the first place, and this is the
part worth keeping.** I built a genuine function-direction propagation (`u ->
K u`, using SF1's dense layer, which *is* the function direction) and ran it
against the shipped additive `deviation.run`, plus the reversibility detour
`((pi*u) K)/pi`, on the same rows to `T = 70`:

- All three curves agree, and **none of them plateaus at all** — at `n = 12` the
  signal is still on the exponential at `T = 70`, down at `2.4e-19`, three orders
  **below** the predicted absolute floor of `1.18e-10`.
- Worst **entry-wise relative** disagreement between the additive gauge and the
  function-direction gauge: `1.2e-14` (n=8), `8.0e-14` (n=10), `3.3e-13` (n=12),
  including at the label of **minimum** `pi`, through `T = 60`, both sectors.
- Gated against the shipped code rather than my own: `deviation.run` vs the
  function-direction gauge, `T = 1..30`, `<= 6.9e-15` relative at n=8.

**Why, stated as a proof rather than an observation, because it is the reusable
part.** `w(a) = pi(a) u(a)`, and by reversibility
`(wK)(a') = pi(a') * sum_a u(a) K(a', a)`. **Every summand carries the factor
`pi(a')`.** So the roundoff in entry `a'` is `eps * pi(a') * max|u|` — relative
to `pi(a')`, not to `pi_max`. There is no cross-scale cancellation to lose, and
the additive gauge is *automatically relatively accurate on a reversible chain*.
`eps * pi_max/pi_min` is the floor for a chain that is **not** reversible;
reversibility is a standing project fact, and the bound was derived without it.

**And a cost to S2 that has not been priced.** `apply_layer` is the function
whose misuse is this project's F3 incident — a mixture read as a product —
serious enough that `apply_row_transfer` was split off and made to *refuse* a
matching argument. Adding a second orthogonal axis (`direction=`) to that
signature doubles the ways a caller can mean the wrong thing, on the one
function where meaning the wrong thing is silent.

**Suggested fix.** Close S2 as WON'T-BUILD with the reason recorded, and make
two corrections that outlive it:
1. `deviation.floor_estimate`'s docstring should say it is a bound for a
   **non-reversible** chain and is measured **~10 orders conservative** here
   (`1.18e-10` predicted, `~1e-20` absolute measured at n=12, T=30). The
   recorded "conservative by ~4x" is a different, much smaller claim than what I
   measure; someone gating on it as an *estimate* rather than a *refusal* will
   discard good data. Adam's C5 distinction applies exactly: **record whether a
   bound is a gate or an error bar.** This one is a gate, and a very loose one.
2. The module docstring's "**this route's floor grows with `n` and the ratio
   gauge's does not**" is the sentence that generated the task. It is true of the
   *bound* and false of the *route*: measured, both gauges' relative accuracy is
   flat in `n` to within a factor of 30 over n=8..12.

**What I could not check.** Everything above is the full-space label kernel with
a reversible layer. I did **not** re-derive the lumped route's mass-coordinate
floor, so `1.2e-2` at n=24 there stands as measured — and the summands there
carry `Pi(C')` including the multiplicity, so the same argument may or may not
apply. If someone wants that, it is a separate measurement on `lumped.py` and it
is the one that would actually change a reach.

---

### [speed] SF9 — the independent-verification ceiling: a site-wise readout gives 9x and 8.6 GB -> 1.16 GB, and buys 14x the coverage at n=6 — OPEN

**Where:** `tests/test_independent_kernel.py:kernel`,
`P = [projector(n, q, sector, a) for a in range(N)]` and the
`for a in range(N): trace_product(P[a], Y, n)` loop.

**Finding.** Adam's C16 is that production sizes outrun independently-verified
sizes and the gap widens. He diagnosed the blocker correctly — `2^n`
materialised projectors, `q^{4n}` reals each, 8.6 GB at n=6 — and proposed a
site-wise readout. I built it and it does more than remove the memory: the
`2^n` **`trace_product` calls per row** are each a full `q^{4n}` contraction, and
they go too.

`Tr[Pi_a Y]` for **all** `2^n` labels at once, contracting one site at a time and
keeping the label bit as an output axis; `O(n * q^{4n})` work, peak memory one
operator:

```python
P = np.stack([_site_projector(q, sector, 0), _site_projector(q, sector, 1)])
Z, m, nlab = Y, n, 0
for s in range(n):
    ax = [nlab, nlab + m, nlab + 2*m, nlab + 3*m]      # a_s, b_s, c_s, d_s
    Z = np.transpose(Z, [i for i in range(Z.ndim) if i not in ax] + ax)
    Z = np.einsum('...abcd,zcdab->...z', Z, P, optimize=True)
    Z = np.moveaxis(Z, -1, nlab)                       # labels stay in site order
    nlab += 1; m -= 1
return Z.reshape(-1)
```

**Validated**, against `IK.kernel` at n=2,3,4 (`0.0` / `0.0` / `2.1e-17` and
`5.6e-17`, both sectors) and against `shared.kernels` at n=5,6,7
(`2.2e-16 / 1.1e-16 / 7.8e-16`). **The `moveaxis` is load-bearing** — without
it the label axes accumulate at the tail and the *next* site contracts the wrong
legs, which I hit: it produced a plausible, block-structured, wrong answer
(`0.525` off at n=2) rather than an exception.

**Measured**, PM layer, one row, depth 1, `q=2`, same-sign:

| | shipped route | site-wise |
|---|---|---|
| n=6 wall time | **51.6 s** (Adam's measurement) | **5.75 s** |
| n=6 peak RSS | **8.6 GB** | **1.16 GB** |

Split at n=6: build `Pi_b` 0.26 s, `apply_layer` 5.45 s, readout **0.031 s**.
The readout is now 0.5% of the row.

**Which term binds now, and at what size.** Not the readout, and not `2^n`:

| n | operator (`8*q^{4n}`) | build `Pi_b` | one twirl | readout | est. one edge-averaged layer |
|---|---|---|---|---|---|
| 5 | 0.008 GiB | 0.014 s | 0.005 s | 0.002 s | 0.1 s |
| 6 | 0.125 GiB | 0.265 s | 0.082 s | 0.036 s | 1.2 s |
| 7 | **2.000 GiB** | 4.424 s | 2.533 s | 0.639 s | **53.2 s** |
| 8 | **32.0 GiB** | — | — | — | out on RAM |

**n=7 is now reachable** for one row at depth 1 (~58 s), but it peaked at
**5.90 GB**, which is above this machine's *measured available* 5.60 GiB (SF5) —
it will swap, and a wall time taken there is the swap. n=8 is out by 4x on
physical RAM. **PM has no odd `n`, so for this family the independent gate's
ceiling stays n=6.**

**The recommendation is therefore not "go to n=7" — it is "spend the 9x on
coverage".** Measured in one window:

> n=6, PM layer, same-sign, **7 rows (one per Hamming weight) x depths 1 AND 2**:
> **80.4 s, 1.04 GB**, agreeing with `shared.kernels` to **4.4e-16** (depth 1)
> and **2.2e-16** (depth 2).

That is **14 row-depth pairs where the shipped route affords 1**, and it includes
the depth-2 comparison Adam names as the thing that tests A5. It directly closes
the C16 gap for PM at n=6 rather than moving it one size.

**Suggested fix.**
1. Replace `kernel`'s readout with the site-wise contraction. Keep the function
   signature and keep `test_rows_are_probability_vectors` — the row-defect check
   still works, and is now free.
2. Extend the n=6 gate from one row to the `n+1` weight representatives at
   depths 1 and 2, and record the wall time in the test so the next person can
   see the budget.
3. **Do not also `apply_layer`-optimise it, and this is the important half.**
   The obvious next 2.2x is prefix-sharing the PM mixture (matchings that agree
   on site 0's partner share a twirl: 45 twirls become 20 at n=6). It is exact
   common-subexpression elimination and I am recommending **against** it: it
   makes the oracle's control flow the same shape as SF1's recursion, and the
   oracle's entire value is that it shares nothing with what it gates. This is
   `CONVENTIONS.md`'s "any refactor that lets it import a helper from `shared/`
   destroys the only property it has", one step earlier — the refactor does not
   have to import anything to converge on the same idea.

---

# Spot check — 2026-08-30, Adam Auditor

One finding, raised out of order: Sammy flagged `row_functionals` as contested
between us before applying a speed patch to it, I looked at the mask to answer
him, and this fell out.  **I was not editing `shared/` and have no pending edit
there** — the collision he was avoiding does not exist, but the line he named
does have a defect, and it is not the one on record.

### [correctness] F30 — `SUPPORT_TOL` is measured against the wrong scale, and discards genuine support — OPEN
**Where:** `shared/notions.py:313` in `row_functionals`:
`support = H > SUPPORT_TOL*np.max(H, axis=1, keepdims=True)`, with
`SUPPORT_TOL = 1e-12`.

**Finding.** The tolerance is relative — which is right, and is what
`PATTERN.md` §0.5 item 2 asks for — but it is relative to the **row maximum**,
while the thing it must separate from roundoff is the reference's own **dynamic
range**.  Those are different scales, and the reference's range is exponential
in `n`:

| | `pi_min/pi_max` | first `n` where genuine support is masked |
|---|---|---|
| `q=2` same-sign | `((q-1)/(q+1))^n = 3^-n` | **26** |
| `q=2` mixed | `(q^2-1)^-(n-1) = 3^-(n-1)` | **27** |
| `q=3` same-sign | `2^-n` | 40 |
| `q=3` mixed | `8^-(n-1)` | **15** |

Closed forms verified against `stationary()` to all digits at `n = 4..22`
(`q=2`) and `n = 8` (`q=3`).  Past those sizes the mask silently drops the
smallest-`pi` labels — which are exactly the labels where `K/H` is largest, so
the max is taken over a set that excludes its own argmax.  It **under-reports**
the relative error, the dangerous direction, and it does so plausibly: the
number stays positive, decays, and fits an exponential.

`q=3` mixed at `n = 15` is the one that matters now — that is inside lumped-route
reach, and `q=3` is in the perfect-matching family's stated fitted box
(`families/perfect_matching/theory.tex`: `q = 2, 3`).

**This is not the same defect as the `> 0` mask on record.**  That one *admitted*
numerical zeros (`eps_r = 1.078` on an ensemble whose truth is 0).  This one
*rejects* true support.  Same parameter, opposite direction, and a relative
tolerance fixes only the first.

**Suggested fix.** Mask against the row's own smallest legitimate value rather
than its largest: for a closed-form reference the exact zeros are exact, so
`H > 0` is correct *and* safe there and no tolerance is needed at all; for a
computed reference, compare against `row_functional_floor(n)` (already in this
module, `2^n * eps`) scaled by the row sum, not against `max(H)`.  Either way,
assert `support.sum(axis=1)` equals the known class size — `2^(n-1)` same-sign,
`2^n - 1` mixed — which turns a silent truncation into a failure.  That assert
is `O(2^n)` and would have caught this at any `n`.
**Note for the speed audit:** this line is inside `row_functionals`, which
Sammy's SF4 patch also touches.  The two changes are orthogonal (his adds a
`rows=` path, this changes the mask) and should not be merged by one hand.

### [correctness] F31 — `stationary(n, ...)` has no size guard and will take the machine down — OPEN
**Where:** `shared/kernels.py:407` `stationary`, and by inheritance
`haar_row` / `haar_kernel`.

**Finding.** It allocates `2^n` float64 unconditionally.  I called
`stationary(32, 2, 'same', 0)` while measuring F30 and the process was killed
(exit 137) — that is a 34 GB request, and `haar_kernel(32, ...)` would ask for
`2^n x 2^n`.  Nothing in the signature or the docstring says where the wall is,
and the caller that trips it is not doing anything unreasonable: `n = 32` is an
ordinary size for the *reduced* routes this project is built to reach, and the
label-space functions are the natural thing to reach for.

**Suggested fix.** Raise above a stated ceiling rather than allocating —
`CONVENTIONS.md` §6, "validity is a code state; a route outside its declared
range raises".  `n <= 24` is `128 MB` for a vector and is already past the
`n ~ 20` reach of any full-space route in the §2 cost table; `haar_kernel`
wants a tighter one (`n <= 14` is `2.1 GB`, which the reductions doc already
names as the wall).  The message should say which route the caller wants
instead, since at those sizes there is always a lumped one.

*(Filed as an aside to F30, not from a systematic pass over `kernels.py` — the
same missing guard may be on other `2^n` allocators in that module.)*

---

# Review C18 — 2026-08-30, Adam Auditor. Two guards asked whether they guard.

**Interpreter:** `/opt/miniconda3/envs/rqc-t2/bin/python` (3.14.7, numpy 2.5.2).
**Verified range of everything below:** `n = 8`, `q = 2`, same-sign, `T = 1..80`
for the lumping findings; `n = 13,14,15`, `q = 3,4`, mixed and same-sign,
`T = 1..16`, three layer rules for the support-wall finding. Nothing here is
checked outside those boxes and I say so again inside each entry.

### [correctness] F32 — `PATTERN.md` §C's contradiction is PLACEMENT, confirmed by measurement; the post-reprojection normalisation check is algebraically inert — OPEN

**Where:** `PATTERN.md` §0.6 item 3 (the "*Open, ...*" paragraph) and §2.8/§C
(the `3.3e-16` sentence); `families/perfect_matching/lumped.py:464` `run`.

**Finding.** Percy's suspected reconciliation is **right**, and it is now
measured rather than reasoned. `n = 8`, `q = 2`, same-sign, worst over query
rows `h = 0..8` and depths `T = 1..24`, the five `phase13::teeth` cases:

| case | `\|<Pi,u>\|` PRE | `\|<Pi,u>\|` POST | `\|sum_C P[C] - 1\|` PRE | POST | `sum_C Pi[C]` |
|---|---|---|---|---|---|
| C0 clean | 7.809e-16 | 3.500e-17 | 6.661e-16 | 3.331e-16 | 1.000000000 |
| C1 `Pi` without `m` | 4.431e-01 | 3.437e-01 | 8.867e-01 | 8.810e-01 | 0.150735294 |
| C2 density transition | 8.493e-01 | **2.391e-16** | 8.493e-01 | **2.220e-16** | 1.000000000 |
| C3 `m` dropped **and renormalised** | 8.000e-01 | **3.593e-16** | 8.000e-01 | **8.882e-16** | 1.000000000 |
| C4 dropped orbit | 4.927e-01 | 3.058e-01 | 6.205e-01 | 6.205e-01 | 0.379499027 |

The PRE column reproduces F29's `4.4e-1 / 8.5e-1 / 8.0e-1 / 4.9e-1` exactly. The
POST column is the finding: **on C3 — the one corruption `pisum` is blind to
(`4.4e-16`) and the one §C calls "the case that matters" — the check taken after
the reprojection reads `1.0000000000000000` at every depth.** Per-depth, `h=0`:
PRE `0.667437, 0.810743, 0.891717, 0.937939, ...`; POST `1.0` to the last bit at
all eight depths.

**The exact mechanism, so nobody has to re-measure it.** With `u -= <Pi,u>` and
`S = sum_C Pi[C]`,

```
sum_C P[C] - 1   (post-projection)   ==   (S - 1) * (1 - <Pi,u>_pre)
```

verified to `3.3e-16` over C1/C3/C4 x `h in {0,3,8}` x `T = 1..12`. So after the
reprojection the propagated-mass check **contains no information about the
propagated state at all** — it is guard 3 (`sum_C Pi[C] = 1`) rescaled by a
factor that is `1 + O(drift)`. Where guard 3 passes it is identically zero; where
guard 3 fires, guard 3 already fired. **Taken after the reprojection it is not a
weak check, it is not a check.**

Two corrections to how §0.6 item 3 and §C currently describe it, both measured:

1. **"the two are complementary and neither dominates" is right, but not for the
   reason implied, and the reason matters.** The pre-projection drift is
   `<Pi, u_t>`, and `<Pi, u_0> = 1 - S` while `<Pi, L^t u_0> = <Pi L^t, u_0>` —
   so it **cannot** fire where guard 3 (`sum_C Pi[C] = 1`) and guard 4
   (`Pi L = Pi`) both hold exactly. It is not a fifth independent property; it is
   guards 3 and 4 read **dynamically, in a different norm**. That norm is the
   whole value: `lumping_residuals['stationary']` divides by `Pi.max()`, and the
   drift divides by `Pi[start]`. Planted a stationarity violation of size `eps`
   on the start class (`n=8`, `h=8`, `Pi[start]=3.04e-5`, `Pi.max()=6.21e-1`,
   row-stochasticity preserved):

   | `eps` | guard 4 `stationary` | `balance` | **PRE mass** |
   |---|---|---|---|
   | 1e-3 | 4.899e-08 | 6.657e-08 | 1.000e-03 |
   | 1e-6 | 4.899e-11 | 6.657e-11 | 1.000e-06 |
   | **1e-9** | **4.903e-14 (PASSES 1e-12)** | **6.657e-14 (PASSES)** | **1.000e-09 (FIRES)** |

   A factor `Pi.max/Pi[start] = 2.0e4` at `n=8, h=8` and `1.4e2` at `h=4`, and it
   grows with `n` like the reference's dynamic range. **That** is why the
   pre-projection check earns its place — not because it sees a property the
   others cannot, but because it sees the same property in the norm the deviation
   gauge actually reads. Say that, or the next reader will delete it as redundant
   with guard 4 and be half right.

2. **The absolute form of the check EXPIRES with depth and the doc says "at every
   depth".** `sum_C P[C] - 1` is proportional to the deviation, which decays. On
   C3, worst over `h`: `8.0e-1` at `T=1`, `6.7e-3` at `T=8`, `9.2e-7` at `T=24`,
   and it **falls under `1e-12` at `T = 49`** — after which a corrupted route
   passes. The scale-free form does not expire:

   | `\|<Pi,u>\|/max\|u\|`, worst over `h` | T=1 | T=8 | T=24 | T=40 | T=80 |
   |---|---|---|---|---|---|
   | C0 clean | 3.4e-16 | 3.3e-16 | 3.9e-16 | 3.7e-16 | 4.3e-16 |
   | C1 | 1.9e-1 | 2.2e-1 | 2.8e-1 | 2.8e-1 | 2.8e-1 |
   | C2 | 3.0e-1 | 3.0e-1 | 3.0e-1 | 3.0e-1 | 3.0e-1 |
   | C3 | 8.6e-1 | 4.8e-1 | 3.6e-1 | 3.6e-1 | 3.6e-1 |
   | C4 | 1.9e-1 | 1.8e-1 | 1.8e-1 | 1.8e-1 | 1.8e-1 |

   Fifteen orders of separation, flat in `T`, verified `T = 1..80` at `n = 8`.

**Suggested fix**, three edits, none of them a threshold change:

- `PATTERN.md` §0.6 item 3: replace the "*Open, and it is the reason the two
  recorded numbers disagree*" paragraph with the settled statement — the two
  numbers are **two different checks on two different objects** (see F37 in
  `families/graphs/star/auditor_suggestions.md`: the
  `3.3e-16` is a *reference* sum taken on an explicitly renormalised vector, on
  `graphs/star`, not this route), and **separately**, taken after the
  reprojection the propagated-mass check is the identity above. Keep the
  instruction (sum pre-projection); delete the "open" marker; add the norm
  argument from (1) and the scale-free form from (2).
- `PATTERN.md` §2.8/§C: the sentence "the normalisation check misses it at
  `3.3e-16`" must name **which** normalisation check (`sum_C Pi[C]`, on the
  reference) and **which** case (`graphs/star`, multiplicity dropped **and
  renormalised**). As written it reads as the propagated-mass check on this
  route, which is the opposite of true. Drop "on the same case" — it is two
  cases in two families.
- `lumped.py:464` `run`'s docstring is already correct and is the only place in
  the repo that says so; promote its sentence into `PATTERN.md` verbatim rather
  than re-deriving it.

### [correctness] F33 — the pre-projection drift is computed at every call and discarded at every call site — APPLIED 2026-08-30

**Where:** `families/perfect_matching/phase13.py:75` `pair_curve` returns
`(curve, drift, guards)`; the four call sites are `phase13.py:160`
(`curve, _, _`), `:227` (`c, _, g` — **`stage_teeth` itself**), `:387`
(`c, _, _`) and `families/perfect_matching/anticon.py:357` (`cur, _, _`).

**Finding.** `lumped.run` does the right thing — it reports `<Pi,u>` from before
the projection, precisely because after it the number is vacuous. **Nothing
consumes it.** `grep -rn drift families/ shared/ tests/` returns `lumped.py`
only. So the only normalisation number that reaches
`reference/phase13.json` is `guards['pisum']`, which is `sum_C Pi[C]` on the
**reference** — exactly the guard C3 was built to defeat, and it reads
`4.44e-16` on C3 in the stored file today. The route has the good guard and
records the disarmed one.

This is not hypothetical damage: `stage_teeth`'s printed conclusion is "the two
cheap guards pass on it [C3]". With the drift consumed, C3 has a *third* guard
firing at `8.0e-1` and the sentence changes.

**Suggested fix.** In `pair_curve`, after `LU.run`, compute
`drift_rel = max_T |drift[T]| / max_T max|u_T|` and put it in the `guards` dict
next to `cover/rowsum/pisum/stationary/balance`; `stage_teeth`'s
`worst`/`fired` machinery then picks it up with no other change, and its own
table gains the column that makes C3 a three-guard case. Assert it at
`1e-12` in `assert_lumping`'s sibling position (it needs `L`, `Pi` **and** the
run, so it belongs in `run`, not in `assert_lumping`). Measured separation:
`4.5e-16` clean against `1.8e-1 .. 8.6e-1` corrupted, flat over `T = 1..80` at
`n = 8`, `q = 2`, same-sign — the only box it has been checked in.

**APPLIED, and my own suggested form was half wrong.** Landed in
`lumped.py` (`DRIFT_TOL`, `drift_residuals`, `assert_no_drift`) and
`phase13.pair_curve` (`check=True` by default; `stage_teeth` passes
`check=False` because it wants residuals, not exceptions). All four discard
sites go through `pair_curve`, so one edit reaches `phase13.py:160,227,387` and
`anticon.py:357` together. `stage_teeth` now reports `drift_abs`/`drift_rel`
and they fire on **all four** corruptions, C3 included; its printed conclusion
is corrected.

**THE CORRECTION, and it matters more than the wiring.** F33 recommended the
scale-free form `|<Pi,u>|/max|u|` *because* the absolute one expires. That
treats the two as one guard with a better normalisation, and they are not one
guard:

| | `abs = max_T \|<Pi,u_T>\|` | `rel = max_T \|<Pi,u_T>\|/max\|u_T\|` |
|---|---|---|
| amplification over `stationary`'s `Pi.max()` norm | `1/Pi[start]` | gives most of it back |
| behaviour in depth | decays with the deviation | flat on a gross corruption, slow on a small one |
| planted `eps = 1e-6` on the synthetic chain | `1.0e-6`, **fires** | `7.0e-13`, **never fires** |
| same chain, `eps = 1e-3`, at `T = 120` | `1.8e-15`, **expired** | `1.2e-11`, **still fires** |

Each has a regime where it is the only one above tolerance, so **both** are
computed, reported and asserted. My "install the scale-free form" was the right
half of a two-part answer, and the half that would have been installed alone is
the one that misses a small violation. `tests/test_drift_guard.py` pins one
case of each direction with a clean control for both, on a **synthetic**
reversible chain that imports no family — the property is general and pinning it
on PM's API would be the accidental-coupling failure this project has had twice.

**And the false-alarm control, which the original finding did not ask for.**
Clean pair chain, worst over every `h`, `T = 1..16`: `drift_abs` =
`1.8e-15 / 3.9e-15 / 7.5e-15` at `n = 16 / 32 / 64`, i.e. growing like
`~1.2e-16 n`, reaching `1e-12` near `n ~ 8500`; `drift_rel` = `1.5e-16` and
flat. So the tolerance has a factor ~8 of headroom at `n = 1024` and **is not
verified above `n = 64`** — recorded in the guard's own docstring, because a
guard that fires on a correct route at a size nobody has tried is the other way
to lose.

### [correctness] F34 — §0.6 item 3's normalisation formula is written in the wrong coordinate for the route it points at — OPEN

**Where:** `PATTERN.md` §0.6 item 3 and §2.8/§C both say to run
`sum_C m(C) P[C] = 1` on the propagated mass.

**Finding.** `lumped.py` carries **mass coordinates** on purpose — its module
docstring is explicit that `P[C] = sum_{a in C} R_b(a)`, so the multiplicity is
already inside `P[C]` and appears exactly once, in `Pi`. Applied literally to
the **clean** PM route the doc's formula returns, at `n = 8`, `h = 4`:

```
T=1  sum_C P[C] = 1.000000000000   sum_C m(C) P[C] = 13.566571
T=2  sum_C P[C] = 1.000000000000   sum_C m(C) P[C] = 13.422338
T=3  sum_C P[C] = 1.000000000000   sum_C m(C) P[C] = 12.815417
T=4  sum_C P[C] = 1.000000000000   sum_C m(C) P[C] = 12.463736
```

i.e. **the prescribed check is a false alarm on a correct route** and would be
"fixed" by dividing the multiplicity back out — which is the C3 corruption
arriving through the front door. The formula is right only for a route carrying
per-representative *densities*. This is the brief's "a clean factor of `m` is
convention, not physics" in miniature: the two conventions differ by exactly
`m(C)` and the doc names neither.

**Suggested fix.** State the coordinate in the same sentence as the formula:
*"in **mass** coordinates (`P[C] = sum_{a in C} R_b(a)`) run `sum_C P[C] = 1`; in
**density** coordinates (`P[C] = R_b(a)` for a representative `a`) run
`sum_C m(C) P[C] = 1`. They are the same check and they are not the same
expression; `lumped.py` uses the first."*

### [correctness] F35 — `assert_max_not_pinned_to_tolerance` cannot fire on its only call path — APPLIED 2026-08-30

**Where:** `shared/notions.py:498` `assert_max_not_pinned_to_tolerance`, called
from `pair_functional:550` under `if reference == 'traced'` only.

**Finding.** Same shape as F32: **something upstream in the same call has already
guaranteed its result.** On the `'traced'` branch, `_support_mask` calls
`assert_support_gap(H)` first, which refuses whenever any entry has
`pi/pi_max` in `(tol/margin, tol*margin) = (1e-14, 1e-10)`. The pinning
assertion fires when the argmax's `pi/pi_max` lies in `(0, margin*tol] =
(0, 1e-10]`. Split that interval:

- `(1e-10, ...)` — not pinned, nothing to catch;
- `(1e-14, 1e-10)` — **`assert_support_gap` has already refused**;
- `(0, 1e-12]` — those columns are masked out, so `ratio` is set to `1` and
  `dev = 0` there; such a column can only be the argmax when the whole row's
  deviation is zero, and the call site filters those rows out with `at[value > 0]`.

Measured: the **star incident the docstring cites as its reason for existing**
(`pi/pi_max = 2.4e-12`) is refused by `assert_support_gap`, not by this
function; and over 20 000 random `(K, H)` rows with log-uniform dynamic range,
`assert_support_gap` refused 9 781 and **this assertion refused 0**.

The property is still enforced — by the earlier gate — so no number is wrong.
What is wrong is that the repo now contains a guard that has never fired and
cannot, sitting under a docstring that says it is what catches the star
incident. Per `PATTERN.md` §0.8 rule 4 that is an unvalidated guard, and per
the C5 note a guard that cannot fire is not defence in depth.

**Suggested fix.** Two options, both concrete; I recommend the second.
(a) Mark it explicitly as subsumed by `assert_support_gap`, keep it as a
belt-and-braces for the case where someone loosens `PINNED_MARGIN` on the gap
gate but not here, and say in the docstring that it has never been observed to
fire. (b) **Re-point it at the constant it does not share.** The pinning failure
has a second flavour that nothing checks: a max attained where the *deviation*
is at the roundoff floor rather than where the *reference* is at the support
tolerance — `row_functional_floor(n)` is already in this module and is a
different number from `SUPPORT_TOL`. Assert `value > margin*row_functional_floor(n)`
beside the existing clause and the function becomes live on both branches,
including `'closed_form'`, where today it is not called at all. Whichever is
chosen, the same commit must show it firing.

**APPLIED**, by the second option in the fix: the dead `SUPPORT_TOL` call on
the `'traced'` branch is **removed** and replaced by a comment naming
`assert_support_gap` as the live gate, and the function is now called on the
**`'closed_form'`** branch against a new constant it shares with nothing,
`notions.UNDERFLOW_FLOOR = 1e-308`.

That makes it live on the branch every family actually uses, and it catches a
failure nothing in `shared/` checked: a closed-form reference masked with
`H > 0` past the size where its own small values underflow, so the max is taken
over a set whose lightest members were deleted by the double range rather than
by the formula. That is `PATTERN.md` 0.6 item 2's **third branch**, and it is
`perfect_matching`'s `SHELL_REFERENCE_COMPLETE_TO = 536` — a hand-maintained
per-family ceiling — turned into a per-call assertion that needs no remembered
number.

Demonstrated firing at `pi/pi_max = 1e-307`; **silent** at `1e-100`, which is
the control that matters, because `PATTERN.md` 0.3 says the worst label is
*supposed* to be deep in the tail and a guard that refused that would refuse the
right answer. Silent on every reference this repo builds (smallest kept
`pi/pi_max` is `6.3e-7` at `n=14, q=2` mixed and `3.8e-13` at `n=10, q=5`
mixed). Both halves pinned in `tests/test_notions.py`.

### [correctness] F36 — "the answer wall is later than the support-set wall" is false on the label-space reference; measured for `q=3` mixed — OPEN

**Where:** `PATTERN.md` §0.6 item 2, the two-wall block and the
`"Its answer wall has not been measured"` sentence.

**Finding — the requested measurement, and it goes the other way.** For the
`SUPPORT_TOL` mask on `kernels.haar_kernel(n, 3, 'mixed')`, the **answer wall is
`n = 15`, identical to the support-set wall.** Not four to five times later.
Not one size later.

Method: rows `b` of every weight `0..n-1`, `H = kernels.haar_row`, truth from
`notions.pair_functional(K, H, 'closed_form')` (the exact-zero mask), compared
against the same computation under `H > SUPPORT_TOL*rowmax`; `K` propagated with
`kernels.apply_layer`. Layer `edge_averaged` (all `C(n,2)` pairs):

| n | genuine support deleted | rows whose **argmax** is deleted | outer max, truth -> masked |
|---|---|---|---|
| 13 | none (only the all-ones label, `pi = 0`) | 0 / 13 | 2.737e+11 -> 2.737e+11 |
| 14 | none | 0 / 14 | 2.492e+12 -> 2.492e+12 |
| **15** | **15 labels of weight 14** | **1 / 15** (the `h=14` row) | **2.265e+13 -> 2.494e+12, 9.08x low** |

At `n=15` the `h=14` row's own argmax sits at `pi/pi_max = 2.27e-13` and its
`eps_r` falls from `2.2648e13` to `2.4511e10` — **924x low at `T=1`** — while the
outer max over rows falls 9.08x. Depth `T = 1,2,4,8,16`: `9.08x, 10.3x, 13.2x,
21.8x, 57.8x`. Under-reporting at every depth, which is the
certificate-manufacturing direction.

**The mechanism, and it is why the two walls coincide rather than nearly
coincide.** In the mixed sector the per-label reference is monotone in `|a|`
(`pi(a)/pi_max = (q^2-1)^{-|a|}`, `n`-independent), and the pair functional's
argmax for row `b` is its **home label** `a = b`, whose reference ratio is the
*same quantity* the mask cuts on. So the first `n` at which the mask deletes any
genuine label is the first `n` at which some row's home label is deleted. The
two walls are not two measurements of a tail shape; they are the same inequality.

**Bounded to `SUPPORT_TOL`, per Percy (`e7db4c3`), and the bound is right.** The
coincidence argument needs a mask that cuts on `pi/pi_max`. `Pi > 0` and
`Pi > 1e-300` cut on **absolute** magnitude, so for those the collapse would
have to be re-argued and I have not done it — the `2404`/`2593` answer walls in
the table above are theirs and are not covered by anything here.

Confirmed as a property of the reference, not of the family, by scaling the
tolerance down so both walls are reachable (label-space reference,
`edge_averaged`, `T` searched over `1,2,4,8`):

| q | sector | tol | support-set wall | answer wall |
|---|---|---|---|---|
| 2 | same | 1e-3 | 8 | 9 |
| 2 | same | 1e-5 | 12 | 13 |
| 2 | mixed | 1e-3 | 8 | **8** |
| 2 | mixed | 1e-5 | 12 | **12** |
| 3 | same | 1e-3 | 10 | 11 |
| 3 | mixed | 1e-3 | 5 | **5** |
| 3 | mixed | 1e-5 | 7 | **7** |
| 4 | mixed | 1e-3 | 4 | **4** |
| 4 | mixed | 1e-5 | 6 | **6** |

Mixed: equal, always. Same-sign: **exactly one larger**, always — the parity
restriction, since only labels of `|b|`'s parity carry support. A ratio of
`1.00` to `1.13`, against the `4`–`5` the document generalises from
`graphs/complete`.

Layer dependence, `n=15`, `q=3`, mixed, `T=1..16`: `edge_averaged` and a
two-set near-matching mixture both hit the wall at `n=15` (`9.08x`–`57.8x` and
`2.31x`–`9.78x` under-report respectively). A gate set that does not cover every
site (7 disjoint pairs at odd `n`) never reaches the tail at all and shows
nothing — not a legal family layer at `n=15`, recorded so the null result is not
mistaken for a counterexample.

**Verified range and what I did NOT check.** `q in {2,3,4}`, both sectors,
`n <= 15` at `q=3` mixed and `n <= 14` in the scaled-tolerance scan, `T <= 16`,
two genuine layer rules, one query row per weight (not all `2^n` rows). I did
not check `q >= 5`, brickwork at even `n`, or any *class*-space (lumped)
reference — and the last is the point of the next paragraph.

**Suggested fix.** §0.6 item 2 currently states the two-wall rule generally and
supports it with one family's numbers. Both halves need editing:

1. **Say which reference each pair of numbers is about.** The `24 -> 105` pair is
   measured on `graphs/complete`'s **lumped class** reference `Pi[C] = m(C)pi(C)`;
   the `26 / 27 / 15` support walls are on the **per-label** reference
   `pi(a)`. Those differ by the class multiplicities `C(n,w)`, which is exactly
   the object §0.6 item 3 is about — so the item currently compares a wall on one
   object with a wall on another, in the same table. That is the same
   like-against-like error the item's own retraction paragraph warns about, one
   level up.
2. **Replace "it is later than the support set's — here by a factor of four to
   five" with the measured statement:** *on a **class** reference the walls can be
   far apart (`24 -> 105` on `graphs/complete`), because class mass mixes `pi`
   with a multiplicity and the argmax's class need not be the lightest; on the
   **per-label** reference they coincide (mixed) or differ by one (same-sign),
   because the argmax is the home label and the mask cuts on the home label's own
   ratio. The ratio is a property of the reference's coordinates, not a factor to
   carry.* Then `q=3` mixed at `n=15` needs no separate caveat: its answer wall
   **is** `15`.

*(Scope note, so nobody re-opens a closed question: this is about whether the
general claim in `PATTERN.md` is supportable. It is not about PM, whose blast
radius is separately established as empty — PM runs even `n` only, so `q=3` mixed
first bites at `n=16`, and no recorded PM value is at `q != 2` above `n = 6`.)*

### [correctness] F39 — five live copies of the withdrawn direction claim, and the claim is not simply false — OPEN

**Where:** `families/perfect_matching/lumped.py` module docstring (~line 33),
`families/perfect_matching/phase13.py:24-26`,
`families/perfect_matching/formulas.md` §5, `_agents/theorist/log.md`, and
`theory/convergence_reductions.tex` `rem:onesided`. Registered as `WC1` in
`_agents/withdrawn-claims.md`; tasks `WC1-a` .. `WC1-e`.

**Finding, and the first half is a correction to the retraction itself.** The
phrase "dropping `m(C)` always under-reports" names **two different
corruptions**, and they move the TVD in **opposite** directions. Measured on
PM's pair chain, `q=2`, same-sign, `T=4`, every query row `h`:

| corruption | `n=4` | `n=6` | `n=8` | direction |
|---|---|---|---|---|
| **A. density coordinates** — per-representative values summed with no reweighting, i.e. every class term divided by `m(C)` | ratio `0.583`–`0.762` | `0.275`–`0.609` | `0.155`–`0.571` | **under**, 21/21 |
| **B. mass coordinates** — `m` dropped from the **reference** only, renormalised (`phase13`'s C1/C3; what star and complete measured) | `4.0`–`26.0` | `6.1`–`31.3` | `7.0`–`31.5` | **over**, 21/21 |

So the theory document's proof is **correct for A** — `|P-Pi|/m <= |P-Pi|`
termwise since `m >= 1` — and the counterexamples that got it withdrawn
(`graphs/star`'s `0.645` against `0.609`; `graphs/complete`) are **B**. Neither
"always under-reports" nor "the direction is withdrawn" is right. The right
statement is *which corruption*, and the two differ by exactly `m(C)` — the same
density-vs-mass confusion as F34, **third instance in one day**.

**Why the copies matter individually, in descending order of consequence:**

- **`phase13.py:24-26`** is the worst and I would fix it first. It reads: *"the
  auditor's Class 1 proof says a dropped multiplicity always under-reports, so
  the direction that would let an upper-bound assertion catch it is exactly the
  direction it never takes"* — and it is the stated reason a gate is
  **optional**. `phase13` builds corruption **B**, which takes that direction
  21/21 times. The justification is inverted for the route it is about.
- **`lumped.py` (~line 33)** is load-bearing in its own sentence and is in the
  file whose entire design is mass coordinates, i.e. corruption B.
- **`formulas.md` §5** states it hardest — *"a lumped route always
  under-reports, never over-reports"* — and pairs it with the `eps_r` readout,
  where C3 genuinely does report `0.270`–`0.286` of the truth. **Both are true
  of that file's own numbers and they are different readouts:** on the same
  corruption the `eps_r` readout under-reports and the TVD over-reports. That is
  worth saying explicitly rather than picking one.
- **`_agents/theorist/log.md`** and **`convergence_reductions.tex`
  `rem:onesided`** are the source the other three inherited from. Until the
  `.tex` is corrected the retraction will keep regenerating — it already has,
  fourteen times.

**Suggested fix — re-ground, do not delete (rule 20).** The conclusion *"no
upper-bound assertion can catch a dropped multiplicity"* is **still true**, and
the surviving reason is stronger and needs no direction at all:

> the bridge `TVD <= 0.5*sqrt(chi^2)` is Cauchy--Schwarz between two quantities
> formed from **the same `(P, Pi)` pair**, so it holds for *every* normalised
> `Pi > 0` and never uses the fact that `Pi` is the correct reference.

Measured on corruption **B** at `n=8` — which over-reports by up to `31.5x`, so
the direction argument gives the wrong sign — the bridge **passes at every `h`
and every `T in {2,4,8}`, 27 of 27**. This is the same mechanism §C already
gives for the *wrong reference row* bullet, so the two bullets collapse into
one reason. Concretely, in each file: strike "always under-reports ... so",
keep "no upper-bound assertion can catch it", and give it the both-sides
reason. In `phase13.py` the gate should stop being optional on that ground.

**Verified range.** `q = 2`, same-sign, `n = 4, 6, 8`, `T = 4` for the direction
table and `T in {2,4,8}` for the bridge, PM's pair chain only. **Not** checked in
the mixed sector, at other `q`, on the shell chain, or on any other family — the
star and complete figures quoted above are those families' own measurements, not
mine.

---

# Review C20 — 2026-08-30, Adam Auditor

*Interpreter `/opt/miniconda3/envs/rqc-t2/bin/python` (3.14.7, numpy 2.5.2).
Dense `2^n` route via `shared.kernels.apply_layer` on `ensemble.layers(n)`,
same-sign, closed-form reference; readout gated bitwise (`0.000e+00`) against
`shared.notions`.*

**Context.** This cell's `anticoncentration == relative_weak` record
(`formulas.md:940-990`, and `theory.tex`'s "Coincidences between notions, with
their ranges") is the best-documented of the
seven — a `T*(n)` table over `n=4..64` with the `n=4` case written as `—`
meaning *never*, an explicit verified range (`q=2`, `T<=16`), and the
lower-side-only reading spelled out. Independently reproduced here at
`n = 4, 6, 8`: merge exact from `T=3` at `n=6,8`, and at **no** depth at `n=4`.
No finding against the claim.

### [correctness] F45 — the "unresolved number" at `n=4` is resolved: `PATTERN.md` §2.1's `34%` is this file's own `0.3414650817849785`, to ten digits. It is not a discrepancy; it is a complement — OPEN

**Where:** `families/perfect_matching/formulas.md:980-990` (*"We have reproduced
the exception and not the number... Recorded as an open discrepancy, not
resolved in either direction."*) and `PATTERN.md:1913` (*"`n = 4` is a
documented exception where `h = 2` wins by 34%"*).

**Finding.** There are **three** numbers in play at `n=4, T=16` and they are
three descriptions of two objects. Measured:

| quantity | value |
|---|---|
| `relative_weak` = `max` over pairs `(b,a)` of `|K/H-1|` | `9.6601e-5`, argmax pair `(5,5)`, a weight-2 label |
| row-`0` max, `max_a |K(0,a)/H(0,a)-1|` | `6.3615e-5` |
| `anticoncentration` = `K(0,0)/H(0,0)-1` | `4.1893e-5` |
| **row ratio** `row0max / relative_weak` | **`0.658534918`** |
| **anticoncentration ratio** `anticoncentration / relative_weak` | **`0.433669336`** |

So:

* `0.658535` in `formulas.md` is the **row** ratio, and the file names it
  correctly (*"the extremal row is `0.658535` of the maximum"*);
* `-0.3414650817849785` in `reference/phase13.json` is `1 - 0.658535`, the
  **shortfall of that row**;
* `PATTERN.md`'s `34%` is that same shortfall, `0.341465`, to every digit
  `PATTERN.md` quotes. **The number was reproduced; nobody recognised it because
  it is written as the complement of the number this file stores.**
* the file's own per-depth table row `4 | ... T >= 3 -> 0.566` is
  `1 - 0.433669`, the shortfall of the **anticoncentration** ratio — a different
  object, correctly recorded, sitting forty lines from the other one.

`PATTERN.md`'s *sentence*, however, is wrong in the way the ratio/shortfall
inversion always is: it says *"`h = 2` wins by 34%"*, but `h=2` beats the
`h=0` row by `1/0.658535 - 1 = 51.9%` — which is the figure `formulas.md`
already quotes. `34%` is how far the `h=0` row falls **short**, not how far
`h=2` wins by. Same shape as the auditor's own note *"a number described by its
complement is a wrong number — prefer the factor"*.

**Suggested fix.**

1. `formulas.md:980-990` — close the open discrepancy: state that `PATTERN.md`'s
   `34%` is `1 - 0.658535 = 0.341465`, i.e. this family's stored deficit, and
   that the reproduction was exact. Keep the retraction of the *sentence*: the
   winner's margin is `51.9%` (a factor `1.519`), not `34%`.
2. Wherever either number travels, name which of the two ratios it is. The two
   differ by a factor `1.519` **because the diagonal collapse fails in row `0`
   at `n=4`** — `row0max = 6.36e-5` against `diagonal = 4.19e-5` — so
   "the `n=4` exception" is two exceptions (the row is not the argmax, and
   within that row the diagonal is not the row max) and only one of them is what
   the anticoncentration claim is about.
3. Ask the Manager to carry the `n=4` exception into
   `theory/all_families.tex` §D, which currently records this cell as
   "merge, MEASURED, `T >= T*`, with `T*=3` for `n<=12` and `2` for `n>=14`" —
   dropping the `—` that this file's own table puts in the `n=4` column.
   (Filed to him separately.)


---

# Review C21 — 2026-08-31, Adam Auditor. Scope audit of the strong-notion
# single-label / single-diagonal reduction

**Assignment (from the user, via the Manager).** The perfect-matching *strong*
notions are computed from one entry of a lumped mixed-sector chain, while the
quantity they are supposed to equal is a max over all label pairs. How far does
that propagate, would anything catch it if the argmax moved, and what should the
epistemic labels be.

**Environment.** `/opt/miniconda3/envs/rqc-t2/bin/python` (3.14.7, numpy 2.5.2),
`PYTHONPATH` at the repo root. Every number below was measured this session on
the dense `2^n` route or on the family's own chains; where I only argued, I say
so. Nothing here was run above `n = 14` on an all-label route (`n = 512` on the
class-lumped proxy).

**The single most important sentence in this review.** *The reduction splits
into two halves with completely different epistemic status, and the project
treats them as one.* Half A ("the pair max sits on the **diagonal**") is a
**theorem**, unconditional in `n`, `q` and `T`, and I give the proof and its
scope below. Half B ("that diagonal is the **weight-one** one") is a genuine
measured claim with a genuine range, and it is the only thing at risk. Framing
the finding as "the strong notions rest on an `n <= 10` assumption" is
pessimistic by one half and imprecise about the other.

## What checked out, measured this session

Recorded because a verification that is not written down gets redone.

- **The diagonal the chain reads IS the full pair max**, exactly. `label`
  coordinate of `mixed_chain.relstrong_curves` against
  `reference/extremal_row.json`'s `eps_r at the extremal row` (a max over all
  `2^n` columns): ratio `1.000000000` at `n = 8, 10, 12`, `q = 2, 3`,
  `T = 4, 8, 12` -- 18 of 18 cells. Independently, on the dense route,
  `pairmax / diag(h=1)` is `1.00000000` at `n = 8, 10`, `q = 2, 3`, every
  `T = 1..40`, and `pairmax` is attained at `(b, b)` with `h(b) = 1` at
  `n = 12` and `n = 14`, `q = 2`, `T = 1..12`.
- **The `class` coordinate is NOT that quantity at small `(n, T)`** and is a
  strict under-report: `141.4` against `206.3` at `n = 8, T = 4` (`1.46x`),
  `1.30e7` against `2.72e7` at `n = 12, q = 3, T = 4` (`2.09x`). It converges
  to it at the crossing depths, which is what `stage_relative_strong`'s gate 2
  measures and states the range of. No action -- recorded so that nobody reads
  the `class` rows as the notion at shallow depth.
- **`sec:f-relstrong`'s sector ratio is exactly right.** "the mixed sector
  beats same-sign by `8.1x` to `7.9e4`": over its own stated grid (`q=2`,
  `n=4,6,8,10`; `q=3`, `n=4,6,8`; `T=1,2,3,4,6,8,12`) I measure min `8.114` at
  `(n,q,T) = (4,2,1)` and max `7.91e4` at `(8,3,2)`. Reproduced, not assumed.
- **The additive label claim extends further than the repo records it.**
  Measured fresh: the mixed additive argmax has `h = 1`, the mixed sector wins,
  at `n = 8, 10`, **`q = 3`** (never recorded here at all), `T = 1..30`; and at
  `q = 2`, `n = 8, 10`, `T = 1..50` -- i.e. past `T = 12`, up to the roundoff
  floor, which announces itself as the tie count jumping from 1 to `n`.

### [correctness] F46 The mixed diagonal collapse for this family is a THEOREM. Three files treat it as unlicensed or as an `n <= 10` measurement — OPEN

**Where:** `shared/notions.py:875-889` (`relative_error` docstring);
`theory/convergence_reductions.tex` `sec:relstrong` (c);
`families/perfect_matching/theory.tex` `sec:f-relstrong`, "The label"
paragraph; `families/perfect_matching/mixed_chain.py` `stage_relative_strong`
(cites no assumption for the collapse at all).

**Finding.** `relative_error`'s docstring says flatly

> "There is NO diagonal collapse in the mixed sector: `relative_strong` cannot
> be read off diagonal entries."

`convergence_reductions.tex` `sec:relstrong` (c) says the opposite for this
family -- *"true for the perfect-matching family (where it is a theorem,
because each sector's vectorization is independently a convex combination of
projectors)"* -- and gives no proof. `sec:f-relstrong` treats it as a
measurement, `[VERIFIED, n<=10]`. The family route cites neither. Four
statements, no shared label, and they have never had to meet on a page
(auditor notes: *a label is a collision detector*).

**The theorem, five lines, and it is unconditional in `n`, `q` and `T`.**

1. One PM layer's moment operator is `E_M [ ox_{e in M} P_e ]`, an average over
   perfect matchings of a tensor product of **orthogonal** projectors, hence
   self-adjoint PSD on the Hilbert--Schmidt space.
2. The layer word is that one operator repeated (i.i.d. layers), so
   `Phi^T` is PSD for **every** `T`, even and odd.
3. `{Pi_b}` is an orthogonal basis of the commutant with
   `Tr Pi_b = (q^2-1)^{h(b)} ~ pi(b)`, so the pi-symmetrised label kernel
   `S(b,a) = <Pi_b, Phi^T Pi_a> / sqrt(Tr Pi_b Tr Pi_a)` is the **Gram matrix**
   of `Phi^{T/2}` on an orthonormal set. Symmetric, PSD.
4. `Phi_Haar` is the spectral projector at eigenvalue 1 of a PSD contraction, so
   `Phi^T - Phi_Haar` is PSD too, and
   `u_T(b,a) = K^T(b,a)/H(b,a) - 1 = sum_{i>=2} lam_i^T f_i(b) f_i(a)`.
5. A PSD matrix satisfies `|u(b,a)| <= sqrt(u(b,b) u(a,a)) <= max_c u(c,c)`.
   **So the max over pairs equals the max over the diagonal.**

**Measured. NOTE: the "both directions" claim originally made here is
WITHDRAWN by F53 -- the witness same-sign row is not PSD, so the table has one
PSD family (PM, both sectors) and one non-PSD ensemble that collapses anyway.
The `eigvalsh` check is SUFFICIENT, not a discriminator.**

| object | `lam_min` of the pi-symmetrised **one-layer** kernel | global pairmax / global diagmax |
|---|---|---|
| PM mixed, `q=2,3,5`, `n=4..10` | `-3e-15 .. -4e-17` (PSD to roundoff) | `1.000000000000` at every `T=1..20` |
| PM same-sign, same grid | `-2e-16 .. -4e-17` | `1.000000000000` at every `T=1..20` |
| `tests/witness.py` same-sign | ~~`+8.605e-2` (PSD)~~ **CORRECTED: `-7.8555e-2`, NOT PSD -- see F53** | `1.0000` at `T=1..6` |
| `tests/witness.py` **mixed** | **`-7.8555e-2` (NOT PSD)** | `4.835 / 1.000 / 5.103 / 1.000 / 4.628 / 1.000` at `T=1..6` |

The witness's `~5x` counterexample -- the very number `relative_error`'s
docstring rests on -- is **odd powers of a negative eigenvalue**, and it
disappears at even `T` exactly as the theorem predicts. The mechanism is
identified, not merely consistent: **that half survives F53**, because it rests
on the theorem plus the even-`T` restoration inside one fixed ensemble, which
varies only the parity of `T`.

**The distinction that makes the two docstrings compatible, and it is
load-bearing: the theorem is about the GLOBAL pair max, not the per-row max.**
Up to `1013` of `1024` rows have their own row max off the diagonal at
`n = 10` -- which is F45's `n=4` same-sign observation, generalised, and is
*not* a counterexample to anything `relative_strong` computes, because
`relative_strong` is a global max.

**Suggested fix.**

1. `shared/notions.py:885` -- replace the flat sentence with the conditional
   one, and name the condition: *"the global pair max equals the global
   diagonal max whenever the depth-`T` moment operator is PSD self-adjoint;
   sufficient are (i) an i.i.d. layer word with a PSD layer (measured
   `lam_min >= -3e-15` for PM, both sectors, `q=2,3,5`, `n<=10`, and derivable
   from the layer being a convex combination of tensor products of orthogonal
   projectors), (ii) `T` even with a self-adjoint layer, (iii) A1'' (a
   mirror-square word). NOT available for an alternating layer word at odd
   depth -- a product of two PSD operators need not be PSD. The per-ROW max is
   a different statement and is false: up to 99% of rows attain their own max
   off the diagonal."*
2. Add `shared/kernels.assert_layer_psd(L, pi, tol)` -- one `eigvalsh` -- and
   call it in `mixed_chain.relstrong_curves` next to `assert_detailed_balance`,
   which is the guard it belongs beside. It is **not** vacuous: it fires on
   `tests/witness.py`'s mixed layer at `-7.9e-2`, which is a real object in
   this repo, and that is its recorded witness. **F53 amendment:** document it
   as **one-sided**. It also fires on the witness's *same-sign* layer, at the
   same `-7.8555e-2`, where the collapse nevertheless **holds** at every
   `T=1..6`. Failing the assertion means "not licensed by this route", never
   "the collapse is false"; write that in the message, or the first person who
   trips it on a fine ensemble will relax it.
3. `theory.tex` `sec:f-relstrong` -- the "diagonal" half of the label
   paragraph becomes **`[D]`**, unconditional in `n`, `q`, `T`, with the
   five-line proof or a pointer to it. **Only the "weight-one" half keeps a
   verified range**, and it should be stated as its own sentence (see F47).
4. `convergence_reductions.tex` `sec:relstrong` (c) -- the claim is right, the
   argument sketch is right, and it needs the Gram step written out plus the
   scope clause "i.i.d. layer word", because as it stands the sentence would
   also be read onto brickwork, where it is false at odd depth. (Theo's file;
   routed, not edited.)

### [correctness] F47 `relative_strong` has no label-claim gate at all, and its evidence is in a JSON nothing reads — OPEN

**Where:** `families/perfect_matching/mixed_chain.py`
`stage_relative_strong` (lines 543-684); `reference/extremal_row.json`;
`tests/test_pm_depth_series.py`.

**Finding.** `stage_additive_strong` opens with
`assert_additive_label_claim()`. `stage_relative_strong` has no counterpart.
Its three gates are: the four written crossings (`RELSTRONG_QUOTED`), the two
coordinates agreeing, and the transposed-applier control. **None of the three
can see the label claim**, and gate 1 cannot in principle: `RELSTRONG_QUOTED`
was copied out of `sec:f-relstrong`, whose numbers were produced by the same
identification, so it gates arithmetic drift against a number that shares the
assumption. That is the ninth shape in my notes -- *a check is only a check if
nothing upstream has already guaranteed its result* -- one level up, at the
level of the reference rather than the code.

I checked the natural candidates and **nothing in the repo would catch a moved
argmax at `n > 14`. Stating that plainly is the most important line in this
review.**

| candidate catcher | why it cannot fire |
|---|---|
| `RELSTRONG_QUOTED` (gate 1) | the document's numbers came from this identification |
| gate 2, class vs label coordinate | both coordinates read the **same** `k=1` state; a moved argmax moves both identically |
| gate 3, transposed applier | tests the applier direction; blind to which state is read |
| `strong >= weak` | asserted in `tests/test_notions.py:346,492` for **additive** only, on the dense route at `n <= 8`; there is no such assertion anywhere on the lumped route, and `relative_weak` (same-sign) is `250x`--`5e5x` smaller than `relative_strong`, so the inequality has three to six orders of slack and could not bind even if it were asserted |
| tie counts | recorded only where an all-label sweep ran, i.e. `n <= 14` |
| `chi^2` bridge | relates the additive diagonal to the relative diagonal -- both from the same assumption -- and `mixed_chain` itself records it as vacuous above `n ~ 32` |
| `_addstrong_gate_multiplicity` | detailed balance; blind to which state is read |
| the roundoff floor / plateau guards | a wrong-label curve is a perfectly clean exponential |

And `reference/extremal_row.json`, which is the actual evidence for the
relative claim, **is read by no code in the repo** (`grep -rn extremal_row
--include='*.py'` returns only its own generator). *After finding a guard, grep
its return value, not only its definition* -- here, after finding evidence,
grep its consumer.

**Suggested fix.** Add `assert_relative_label_claim()` to `mixed_chain.py`,
called first in `stage_relative_strong`, shaped exactly like
`assert_additive_label_claim` and reading **two** files because the evidence is
split:

```python
def assert_relative_label_claim():
    """ [V] q=2: n=4,6,8 (all_notions 'sweep': arg_relative_mixed,
        arg_relative_col_mixed EQUAL and h=1; ties_relative_mixed == n;
        strong_sector_relative == 'mixed'), T=1..12;
        n=14 ('sweep_fast': ROW argmax h=1 and sector mixed only -- the
        column diagnostics are NOT recorded there, so n=14 verifies the
        weight-one half and not the diagonal half);
        q=2,3: n=8,10,12, T=4,8,12 (extremal_row.json, h==1, ties==n).
        EXCEPTION n=2: h=2 and the sectors tie.
        The DIAGONAL half is [D] and needs no range -- see F46. """
```
plus a `tests/test_pm_depth_series.py` test in the shape of
`test_the_additive_label_claim_holds_and_keeps_its_exception`.

**And say what the assert is and is not.** Like its additive twin it re-reads a
stored file, so it is a **tripwire on the recorded evidence**, not a check at
the `n` the numbers are used. Name it accordingly and put the sentence *"this
cannot fire at `n > 14`; the reduction there is an extrapolation"* in the
docstring, so its silence is never read as coverage. (Same reason
`assert_additive_label_claim` should carry it: it is silent by construction at
every `n` in `ADDSTRONG_SIZES` except `8`.)

### [correctness] F48 `sec:f-addstrong` cites a RELATIVE-error measurement as the verification of the ADDITIVE label claim — OPEN

**Where:** `families/perfect_matching/theory.tex` `sec:f-addstrong`,
the paragraph beginning "Both halves of that `delta` are now facts".

**Finding.** The text reads:

> "$h=1$ is the extremal row **[VERIFIED here]**: exhaustive over all $n+1$
> weight classes, $q=2$ and $q=3$, even $n=8,10,12$, $T=4,8,12$ ... (`extremal_row.py`)."

`extremal_row.py` computes `NO.pair_functional`, records
`notion='relative_strong'`, and its docstring says it exists for the
relative-strong row. It is **not** a measurement of the additive argmax.
`PATTERN.md` section C 2.1 forbids this transfer by name -- *"a dominant-label
claim proved for `relative_weak` does not transfer"*, *"the additive argmax is
empirically a different label"* -- `mixed_chain.py:704-707` says in a comment
that it is checking against `all_notions.json` "NOT against `extremal_row.py`,
which measures the relative-strong argmax", and
`working_notes.md:2463` already records someone making this exact mistake once.
Third occurrence of one confusion; the conclusion is right both times, which is
what lets it survive (the project's signature failure).

**The imported range is wrong in both directions, which is the actionable part.**
The two claims' evidence sets are not nested:

| | `n` | `q` | `T` |
|---|---|---|---|
| additive, actual evidence (`all_notions.json`) | 4, 6, 8, **14** | **2 only** | 1..12 |
| relative, actual evidence (`extremal_row.json`) | 8, 10, **12** | **2 and 3** | 4, 8, 12 |

So `sec:f-addstrong` currently claims `q=3` coverage for the additive claim
that the repo does not have, and drops the `n=14` coverage that it does have.
`sec:f-addstrong` then quotes `kappa(3)`, `c(3)` and `p` at `q = 3, 4, 5`, all
of which rest on `delta = q^2/n` at `h = 1`.

**Suggested fix.**

1. Replace the citation with `reference/all_notions.json`
   (`arg_additive_mixed` / `ties_additive_mixed` / `strong_sector_additive`)
   and the exact range `q=2`, `n=4,6,8,14`, `T=1..12`, exception `n=2`.
2. State that the additive claim at `q >= 3` is **not verified in this repo**,
   or run it. I ran it: the mixed additive argmax has `h=1`, tie count `n`, and
   the mixed sector wins, at `q=3`, `n=8,10`, `T=1..30` (above the floor), and
   at `q=2` out to `T=50`. That is 20 minutes of `extremal_row.py`-shaped work
   to make a recorded row; until it is recorded, the sentence should say
   `q = 2` only.
3. `extremal_row.py` is a good file and its stage should gain a sibling
   `stage_argmax_row_additive` computing `TVD` instead of `pair_functional` on
   the same `n+1` representative rows -- same licence, same cost, and it is
   what would have prevented this.

### [correctness] F49 The recorded tie count on the relative-strong argmax is the COLUMN count, and it is quoted as if it were the label-pair count — OPEN

**Where:** `families/perfect_matching/theory.tex` `sec:f-relstrong`,
"argmax with tie count $1$"; `shared/notions.py` `notions_at_depth`
(`ties_relative_col_*` vs `ties_relative_*`).

**Finding.** Measured over all `2^n x 2^n` label pairs, the number of pairs
attaining the relative max is exactly `n`: **4, 6, 8, 10** at `n = 4, 6, 8, 10`
(`q=2` and `q=3`, `T = 1,2,3,4,6,8,12`, 56 of 56 cells). The `1` in the
document is `ties_relative_col_mixed`, the tie count among **columns within the
winning row**, which is a different and also correct number. The recorded
`ties_relative_mixed` is `n`.

This is the class-multiplicity slip `rows.py` warns about in its own docstring
(*"Getting it wrong would say '2 labels are optimal' where 6 are"*), and it
matters here because the whole point of the claim is that the extremal object
is a **class** -- which is what licenses the `S_{n-1}` lumping. A tie count of
`1` says the opposite.

**Suggested fix.** `sec:f-relstrong`: "argmax with tie count `n = C(n, n-1)`
over all label pairs -- the whole weight-one class and nothing else -- and tie
count `1` among the columns of the winning row." Both numbers, both named. The
additive paragraph already gets this right (`ties == n`, asserted); make the
two paragraphs say the same thing.

### [correctness] F50 The extrapolation is in DEPTH as well as in `n`, and for `relative_strong` the depth factor is the larger one. No document says so — OPEN

**Where:** all four affected documents.

**Finding.** Every discussion of this reduction I found -- the brief, both
`theory.tex` sections, `epsilon_scaling.tex` `sec:code`, the status
board -- states the range as an `n` range. The label claim's evidence is also
bounded in `T`, at `T <= 12` (`all_notions`) or `T in {4,8,12}`
(`extremal_row`), and the numbers are read far outside it:

| row | verified `T` | `T` at which the recorded numbers are read | factor |
|---|---|---|---|
| `relative_strong` | `<= 12` | `12.5` (`n=8`) to **`1545`** (`n=1024`, `eps=1`); `1.51n + O(log n)` | up to **129x** |
| `additive_strong` | `<= 12` | `18.6` (`n=256`, `eps=0.1`) to `~48` (`n=4096`, `eps=1e-9`) | up to **4x** |
| `additive_strong`, Fable T23 | `<= 12` | `tau_1` to `~80`, i.e. `T ~ 100` at `n=4096`, `eps=1e-30` | up to **8x** |

`PATTERN.md` 2.2 is explicit that a dominant-label claim *"is an interval in `T`,
never a bare"* statement, and that it *"can fail at both ends, and usually
does"* -- with the recorded late-end failure being *"the assumption that the max
is attained at the extremal label ... is false in the large-depth regime"* in
the calibration family. That is precisely the regime `relative_strong` operates
in.

**What I measured about it, and the direction is reassuring.** The margin
`d(h=1)/d(h=2)` on the exact per-label diagonal **plateaus in `T` and grows in
`n`**: `12.8, 19.9, 31.0, 46.7` at `n = 8, 10, 12, 14` (`q=2`, plateau value,
reached by `T ~ 8` and flat to `T = 40`). Roughly `n^2`. On the class-lumped
proxy, which reaches the operating depths, `d1/d2` is `67, 329, 1400, 5754,
23309, 93800` at `n = 16, 32, 64, 128, 256, 512`, and `k = 1` is the argmax at
every `k = 1..6` and every depth tried including `T = 179` at `n = 128` and
`T = 1.4n`. **Nothing trends towards a crossover; everything trends away from
one.**

**Suggested fix.** Every place the range is quoted, quote it as `(n, T, q)`,
not `n`. Concretely: `sec:f-relstrong` "**[V]** `q = 2`: `n <= 14`, `T <= 12`;
`q = 3`: `n <= 12`, `T in {4,8,12}`. Used at `T` up to `1.51n`; the
extrapolation in `T` is larger than the one in `n`."

### [correctness] F51 The `[V]` on 144 recorded rows does not say what it is conditional on, and the caveat that exists is on the wrong rows — OPEN

**Where:** `families/perfect_matching/reference/mixed_chain.json`, all three
stages; `families/perfect_matching/mixed_chain.py` `record()` /
`_addstrong_rows()` / `stage_relative_strong`.

**Finding.** Three tiers of caveat quality in one file, and they are inversely
related to how far the numbers are extrapolated:

| stage | result rows | `status` | `note` |
|---|---|---|---|
| `additive_strong` | 64 | `[V]` / `[V] (= additive_strong by prop:meas at k=2)` | **carries it**: "equals `additive_strong` within the label claim's verified range (`q=2, n<=14, T<=12`) and is a LOWER BOUND on it outside" |
| `additive_strong_eps` | 54, `n` to 4096, `eps` to `1e-9` | same | **omits it** -- the note is about the eps axis only, although `stage_additive_strong_eps` does call `assert_additive_label_claim` |
| `relative_strong` | 90, `n` to 1024 | `[V]` | **empty** -- no note at all, and no label-claim gate anywhere in the stage (F47) |

`PATTERN.md` section C 2.1's own rule is *"Anything reported past the largest
`n` at which an all-label sweep was actually run is a lower bound and must be
labelled one."* By that rule 144 of 208 recorded rows are mislabelled, and the
one stage that gets it right puts it in `note` where no consumer reads it,
while `status` -- the field the status board and every downstream reader use --
says `[V]`.

**Suggested fix.** Two fields, both machine-readable, on every row of all three
stages:

```python
identification='weight-one mixed Pauli, exact where the label claim holds'
identification_range=dict(q=2, n_max=14, T_max=12,
                          also=dict(q=3, n_max=12, T=(4, 8, 12)),
                          exception='n=2: h=2, sectors tie')
status='[V | label claim]'   # or '[V]' inside the range
```
and `status='[V | label claim]'` for every row outside `n <= 14, T <= 12`.
The literal string is a suggestion; what is not negotiable is that the
conditionality reaches `status`, because that is the field that travels.

### [correctness] F52 Proposed epistemic labels, and the two status-board cells — OPEN

**Where:** `status/status.json` (`perfect_matching.data`), and every claim
listed below.

**Finding.** `status.json`'s schema is `data{notion: [max_n, converged?]}`.
`relative_strong` reads `[1024, true]` and `additive_strong` /
`measurable_strong` read `[4096, true]`, with no field in the schema that could
express "the identification was verified to 14". The board is not wrong under
its own schema -- `_note` says the colour is "can we see convergence to a clean
asymptotic form yet" -- but a reader takes green at 4096 as "checked at 4096",
and one number cannot carry both facts.

**Suggested labels, claim by claim.** `[D]` derived / `[V]` verified /
`[F]` fitted / `[I]` imported-or-open.

| claim | now | proposed | range qualifier |
|---|---|---|---|
| global pair max = global diagonal max, PM, both sectors | `[V, n<=10]` | **`[D]`** | none needed -- unconditional in `n, q, T` for an i.i.d. layer word (F46) |
| the per-ROW max is on the diagonal | implied | **false**, and should be recorded as an explicit non-claim | up to 99% of rows violate it |
| the diagonal argmax is the weight-one label, relative | `[V, n<=10]` | **`[V]`** | `q=2`: `n<=14`, `T<=12`; `q=3`: `n<=12`, `T in {4,8,12}`; exception `n=2` |
| the row argmax is the weight-one label, additive | `[V]` | **`[V]`** | `q=2`: `n<=14`, `T<=12`; exception `n=2`. **`q>=3` unverified in-repo** (F48) |
| mixed sector attains the strong max | `[V]` | **`[V]`** | same ranges; measured `251x`--`5e5x` margin at `n=8,10` |
| `mixed_chain.json:relative_strong`, 90 rows, `n=8..1024` | `[V]` | **`[V \| label claim]`** | value is exact; identification is `n<=14, T<=12` |
| `mixed_chain.json:additive_strong` + `_eps`, 118 rows, `n=8..4096` | `[V]` | **`[V \| label claim]`** | same |
| `eq:relstrongamp`, `eq:relstrongdepth` | `[VERIFIED, 128<=n<=1024]` | **`[V \| label claim]`**, plus `[F]` on `a_q` | the `[V]` is of the *formula against the curve*; the *curve* is the notion only under the label claim |
| `eq:rv-addstrongdepth` / `sec:rv-addstrong` | unlabelled | **`[D \| label claim]`** | no status or range appears in section 2 at all -- see below |
| `epsilon_scaling.tex` `sec:measurement` table | `[V]` | **`[V \| label claim (1)]`** | its own `sec:code` (1) states the range correctly; the table does not inherit it |
| `_agents/fable/t23` "Evidence (all `[V]`)" | `[V]` | **`[V \| label claim]`** | `n` to 4096, `eps` to `1e-30`, i.e. `T ~ 100` against a claim verified at `T <= 12` |

**Two placement defects, both the shape my notes call "a licence stated below
the step it licenses has not been stated":**

- `theory.tex` **"Asymptotic forms in full"** (`sec:rv-addstrong`, `sec:rv-relstrong`)
  presents boxed formulas with **no status tag and no range**, deferring both
  to `sec:f-*` fifteen hundred lines below. The summary table in section 1 has
  neither either. A reader stops at the box.
- `epsilon_scaling.tex` `sec:code` states claim (1) with a **perfect** range
  (`[V]`, `q=2`, `n=4,6,8,14`, `T=1..12`, and the `n=2` exception) -- it is the
  best-labelled statement of this claim anywhere in the repo -- and
  `sec:measurement`, 750 lines earlier, carries a bare `[V]`. The correct fact
  is present and the reader will not have reached it.

**Suggested fix for the board.** Add a sibling key rather than overloading
`data`:

```json
"perfect_matching": {
  "data": { "relative_strong": [1024, true], "additive_strong": [4096, true] },
  "identified_to": {
    "relative_strong":  [14, 12, "q=2; q=3 to n=12, T in {4,8,12}"],
    "additive_strong":  [14, 12, "q=2 only; q>=3 unverified"],
    "measurable_strong":[14, 12, "= additive_strong by prop:meas at k=2"]
  }
}
```
and one line in `_note` or a new `_identified_to` key: *"`data` is how far the
VALUE was computed; `identified_to` is how far the value was verified to BE the
notion. They differ by a factor of 73 in `n` and 129 in `T` on the strong rows,
and the second is the one a claim rests on."*

**Two cheap gates that would make the extrapolation a measurement instead**,
both proposed with their costs because a proposal without a cost is a wish:

1. **The class-lumped `k`-margin, available today, no new derivation.**
   `MC.diagonal_curve(W, Pi, lg, k, smax)` already accepts any `k`; running
   `k = 1..6` and asserting `k = 1` is the argmax costs `6x` the existing
   weight-chain sweep -- **2.9 s at `n = 16..512` for all six `k` and all
   depths**, measured. It is a *proxy* (class coordinate, so it merges `(k,s)`
   and is a strict under-report at shallow depth), and it would only catch a
   gross move. It is still the only check in this list that reaches the depths
   and sizes the numbers are read at, and the margin it reports -- `67` at
   `n=16` growing to `93800` at `n=512` -- is a number worth recording whether
   or not it is ever asserted on.
2. **The exact per-label diagonal at `h >= 2`, at any `n`, `O(n^2)` states.**
   For a row `b` with `h(b) = h`, `Stab(b) = S_h x S_{n-h}` and its orbits on
   labels are the pairs `(j, i) = (|supp a n supp b|, |supp a \ supp b|)`. That
   is the same lumping argument `marked_layer_matrix` already uses at `h = 1`
   (where it is `(k, s)`), one index wider. `3(n-1)` states at `h = 2`. This
   turns the *whole* label claim from an `n <= 14` measurement into an
   all-`n` one, for both notions. **I did not build it** -- the transition law
   needs the joint matching statistics of two marked sites, which is more than
   an audit should land unreviewed -- and I estimate it at a day, gated against
   the dense route at `n = 8, 10, 12`.

## What I could not check, and why

- **I could not bound the weight-one claim rigorously, and the natural bound
  fails.** At even `T`, `u_T(b,b) = sum_{i>=2} lam_i^T f_i(b)^2 <=
  lam_2^T (1/pi(b) - 1)`, and since `pi(h=2)/pi(h=1) = q^2-1`, this looked like
  it would give `h=1` dominance with a factor-`3` margin at `q=2`. **It does
  not.** Measured, `lam_2^T (1/pi(h=2) - 1) / d(h=1)` is `0.96` at `T=1` and
  climbs through `3.8` at `T=4` to `7.2` at `T=14` (`n=8`, `q=2`), and its
  asymptote is `n / ((q^2-1)(1 - a_q/n))` -- **loose by a factor of order `n`**,
  because it charges the whole mass `1/pi(b)` to the top mode. So the argmax
  half of the claim is not bounded, only measured, and I could not close it.
  Recorded so nobody re-derives the same dead end.
- **I did not run any all-label sweep above `n = 14`**, and I do not believe
  one is affordable: `4^n` is 2.1 GB at `n = 14` and 34 GB at `n = 16`, and the
  `(n+1) x 2^n` row-block route (which is what I used at `n = 12, 14`) still
  needs the `4^n` layer resident. `n = 14` took `9.2 s` to build.
- **I did not check `q = 5` at all** beyond confirming the layer is PSD there
  (`n <= 8`). Every large-`n` PM series in this repo is `q = 2`
  (`status.json:_q_caveat`), so this is a hazard and not a blast radius.
- **I did not re-derive Fable's T23 constants or Theo's `lem:kappaeps`.** My
  scope was the identification underneath them, and I take their arithmetic as
  given; F52's proposed relabelling of their rows is about what the numbers are
  numbers *of*, not about whether they are right.
---

# Review C21b — 2026-08-31, Adam Auditor (self-correction, requested by the user)

**Method.** `/opt/miniconda3/envs/rqc-t2/bin/python` (3.14.7, numpy 2.5.2), four
scripts in the session scratchpad, all under 1 s. Everything below is measured.
The `n=3` extension of `tests/witness.py` written for this review reproduces the
shipped `n=2` numbers (`4.8352 / 1.0000 / 5.1029 / 1.0000 / 4.6275 / 1.0000`,
mixed) to printed precision, which is what licenses it.

### [correctness] F53 The witness same-sign row of F46's table is WRONG, and the case it recorded is structurally incapable of failing — OPEN

**Where:** F46's evidence table above (row 3), now struck through;
`_agents/correctness-auditor/notes.md` (corrected);
`tests/test_witness.py::test_same_sign_collapse_holds` (lines 108-114);
`tests/witness.py` module docstring, paragraph "WHY IT EXISTS";
`theory/convergence_reductions.tex` `rem:witnesssamesign` (Theo's, correct on
the number) and `rem:witnessreconciled` (Theo's, and see item 3 below).

**Finding, three parts. Part 1 is Theo's and it is right.**

1. **`+8.605e-2` is not a `lambda_min`.** The witness's same-sign one-layer
   pi-symmetrised kernel has spectrum `{-0.0785550, +0.0860500, 1, 1}` — the
   **same** spectrum as its mixed sector, to every printed digit. `lam_min` is
   `-0.0785550` in **both** sectors. What was recorded is a different eigenvalue
   of the same matrix, read off the closed parity block the leader sits in. The
   same-sign sector is **not PSD**, its ratio is `1.0000` anyway, and it is
   therefore an instance of "the collapse holds without PSD" (`rem:collapse_nonnec`),
   not of a two-directional detector. **The "measured, both directions" claim in
   F46 is withdrawn; the theorem in F46 is untouched — it is a proof, and the
   PM rows of the table are unaffected.**

2. **Both same-sign blocks are vacuous, not just the equal-weight one, and the
   general reason is RANK.** `rem:witnesssamesign` argues the non-PSD block is
   `2x2` with equal weights `t_01=t_10=3`, so `u` has constant modulus. True,
   and it does not cover the other block (weights `9` and `1`), whose `u` at
   `T=1` is `[[+0.009561, -0.086050], [-0.086050, +0.774450]]` — **not**
   constant modulus. That block cannot fail either: a `2x2` Haar-supported block
   leaves `u` of **rank one** once the stationary mode is removed, and a rank-one
   symmetric `u = ±ff^T` satisfies `|u(b,a)| = |f(b)||f(a)| <= max_c f(c)^2`
   **whatever the sign of the eigenvalue**. The numbers show it at zero margin:
   `0.086050 = sqrt(0.009561 x 0.774450)` exactly. Measured confirmations:
   keeping only the **negative** mode gives ratio `1.0000` at `T=1..6`; keeping
   only the **positive** mode gives `1.0000` at `T=1..6`; and over **40
   independent gates x `T=1..6`** the worst `n=2` same-sign pair/diag is
   `1.0000000818`. So `rem:witnesssamesign`'s conclusion is right and its
   sentence *"the witness's only non-vacuous same-sign block is the PSD one"* is
   not: **neither** block is evidence, and no `n=2` same-sign ensemble can be.

3. **The same objection lands on `rem:witnessreconciled`.** It projects the
   single negative eigenvalue out of the witness's `Delta`, re-propagates, gets
   `1.00` at every `T=1..6`, and offers this as confirming the mechanism.
   Measured: **deleting the positive eigenvalue instead also gives `1.00` at
   every `T=1..6`.** The mixed `u` has rank two; either deletion leaves rank
   one; rank one cannot fail. The experiment measures the rank it destroyed, not
   the sign it removed, and it does not discriminate the mechanism. (The
   mechanism is still identified, by the theorem plus the even-`T` restoration
   at fixed ensemble — that argument does not use the deletion.)

4. **It is a shipped guard that cannot fail.**
   `test_same_sign_collapse_holds` asserts
   `abs(pair.max() - abs(diag).max()) < 1e-10` at every depth in `DEPTHS` and
   documents itself as *"the positive half of the pair below"*. By part 2 it
   passes for every gate, every depth and every `a`. **It is a `[GUARD]` on a
   `2x2` shape, and the docstring calls it evidence.**

**Suggested fix.**

1. `tests/test_witness.py:108-114` — keep the test (it is a fine regression
   pin on the machinery) and **rename the intent in the docstring**: it verifies
   that the `n=2` same-sign kernel is block-`2x2`, hence rank-one `u`, hence
   collapsing identically; it is **not** a positive control for Theorem 1. One
   sentence, and add the pointer: *"this cannot fail — see F53; the real control
   is `test_same_sign_collapse_FAILS_at_n3` (F54)."*
2. `tests/witness.py` module docstring, "WHY IT EXISTS" — the sentence *"in the
   same-sign sector the relative error sits on the diagonal `a = b` (Theorem 1
   of the Belkin paper), and in the mixed sector it need not"* reads as a
   general statement of both halves. Add: *"at `n=2` the same-sign half is
   **forced** by the block structure and is tested nowhere; see F54."*
3. Anyone re-quoting the F46 table: use `lam_min = -7.8555e-2` for **both**
   witness sectors, and state that the check is one-sided.

### [correctness] F54 The same-sign collapse has no negative control anywhere in the repo. It is constructible, it costs 0.3 s, and I built it — OPEN

**Where:** `tests/witness.py` (`Q, N = 2, 2` and the docstring paragraph
justifying it); `tests/test_witness.py` (no same-sign failing test).

**Finding.** Given F53, the repo contains **no** ensemble that makes the
same-sign diagonal collapse fail, so nothing can detect the same-sign half of
`shared/notions.py`'s pair-vs-diagonal decision regressing. The stated reason
`witness.py` is pinned at `n=2` is that the superoperator is `4096x4096` at
`n=3`. **That object is not required:** the label kernel needs the channel
applied to the `2^n` label projectors — `8` applications of a `64x64` map. Full
`n=3` sweep including the Haar reference: **0.3 s**, well inside the 120 s cap.
`apply_local_twirl` is the only thing that needs generalising (it hardcodes the
`n=2` 8-axis reshape; the general form is a per-site `q^4 x q^4` superoperator
applied along axes `(i, n+i, 2n+i, 3n+i)` of the `4n`-axis tensor).

**Measured, `n=3`, `q=2`, `T=1..8`:**

| gate | `asym(S)` | `lam_min` | same-sign pair/diag `T=1..8` |
|---|---|---|---|
| witness gate as-is (`SEED=7`) | **`1.3e-1`** | `-0.0729` | `2.61 / 1.00 / 3.93 / 1.00 / 2.42 / 1.30 / 1.58 / 1.83` |
| symmetric `G = UU^T` (COE), seed `101` | `1.1e-16` | `-0.1382` | `1.00 / 1.00 / 1.00 / 1.00 / **1.1347** / 1.00 / **1.0550** / 1.00` |

- **Use the COE row as the control.** `G = G^T` makes every layer self-adjoint,
  so `lem:palindrome` (1) gives A6 and (2) gives A1'' **at even `T` only**; the
  middle letter is indefinite, so odd `T` is unprotected. Measured exactly that:
  **even `T` is `1.0000` at every depth and every gate tried; odd `T` fails.**
  The failing pair is `(0,1,0),(1,0,0)` at `8.21e-5` against a diagonal max of
  `7.23e-5` — four orders above roundoff — and the Haar-supported blocks are
  `4x4`, so `u` has rank `3` and *can* be falsified. **`8` of `30` independent
  COE gates fail, up to `5.32x`.** This is simultaneously the missing negative
  control **and** the first non-vacuous confirmation of `lem:palindrome` part
  (2): at rank `3`, even-`T` collapse was falsifiable and did not falsify.
- **Do not use the as-is gate for this.** It fails at even `T` too (`1.30` at
  `T=6`), but its label kernel is not self-adjoint (`1.3e-1`, against `6e-17` at
  `n=2`), so it violates A6 as well and isolates nothing. It is a good separate
  control **for A6**, and worth keeping as one, labelled as such.
- **Why `n=2` hid this twice.** The same-sign blocks are `2`-state, and every
  `2`-state chain is reversible, so detailed balance is automatic there too.
  Two of the three hypotheses in play are forced at `n=2`.

**Suggested fix.**

1. Generalise `witness.py` to `n` (the projector/twirl route above, no
   superoperator), keeping `N = 2` as the default so every existing test and
   every published number is unchanged.
2. Add `COE_SEED = 101` and a `symmetric_gate()` alongside `entangling_gate()`,
   fixed for the same reason `SEED` is fixed.
3. Add two tests beside the existing pair:
   `test_same_sign_collapse_FAILS_at_n3` — `pair.max() > 1.1*abs(diag).max()` at
   `T=5`, COE gate, `n=3`, pinned in the refuted direction with the same "do not
   relax the bound" comment; and `test_even_depth_collapse_holds_at_n3` —
   `abs(pair.max() - abs(diag).max()) < 1e-10` at `T=2,4,6,8`, COE gate, which
   is `lem:palindrome` (2) tested where it *could* fail.
4. Record the verified range next to both: `q=2`, `n=3`, `T<=8`, `30` COE gates,
   `8` of which fail at odd `T`.

**Caveat I am explicit about:** the COE ensemble is *not* one of the seven
families and is not claimed to be. It is counterexample material, and per the
`witness.py` docstring's own argument it belongs in `tests/`, not the registry.


---

# Review SP4 — 2026-08-31, Sammy Speedster (speed + numerical stability)

**Assignment.** Push `stab_chain.py`'s exhaustive all-`h` argmax sweep from
`n = 64` to `n = 100` inside the 120 s cap, or report the wall.

**Conditions for every number below.** `/opt/miniconda3/envs/rqc-t2/bin/python`
(3.14.7, numpy 2.5.2), Apple M2, 8 cores, 24 GiB. **Load average 1.9-11.5
across the pass, typically 3-7; NOT under load** (the box has run at 200 and
did not here). No competing `python` at the start of any timing. Swap was
already 10.7 GB used of 11.3 GB *before* I started and grew to 12.5 GB of
13.3 GB across the pass; where a run pushed pages out I say so and by how
much. Never timed under `tracemalloc` (SP2's own correction).

### [speed] SF10 — the census memo CAN be shared across `h`, it is 6.2x, and it costs ZERO extra memory. `optimizations.md`'s recorded rejection is wrong about the resource — APPLIED 2026-08-31
**Where:** `families/perfect_matching/stab_chain.py::_census_law` /
`layer_matrix` / `strong_notions` / `stage_argmax` / `stage_deep`;
`families/perfect_matching/optimizations.md`, the "Costs" line of the `(j,i)`
entry.

**The recorded claim.** *"the memo is `O(n^4)` states, which is what caps the
all-`h` sweep at `n = 64`; sharing it across `h` would be 11x faster and needs
1.5 GB, so it is not done."*

**Finding.** The 1.5 GB is the memo with **no eviction** — the union over all
`h`, which I measure at **1.87 GiB** at `n = 64`. That union is never needed at
once, and the licence to evict is exact rather than heuristic:

> `_census_law`'s key `(a,b,c,d)` **does not mention `h`**. `h` enters only
> through which top-level keys are asked for, and the top-level key for
> `(h, j, i)` is `(j, h-j, i, n-h-i)`; a key is reachable from it iff
> `a <= j, b <= h-j, c <= i, d <= n-h-i`. Hence **key `(a,b,c,d)` is used by
> exactly the `h` in `[a+b, n-c-d]` — a contiguous interval** — so on an
> ascending sweep it can be dropped the moment `h` passes `n-(c+d)`.

The live set at `h` is then `{a+b <= h, c+d <= n-h}`, **which is exactly the
set the per-`h` memo already had to hold.** Measured peak live memo, both
routes, `q=2`:

| n | per-`h` memo (before) | shared + evicted | speedup |
|---|---|---|---|
| 32 | 0.008 GiB / 1.74 s | **0.008 GiB** / 0.50 s | 3.5x |
| 48 | 0.070 GiB / 12.46 s | **0.070 GiB** / 2.67 s | 4.7x |
| 64 | 0.351 GiB / 54.21 s | **0.351 GiB** / 9.36 s | **5.8x** |

Identical to the byte. **The rejection weighed the union against a peak.**

**What it gives up: nothing measurable, and that is checked rather than
argued.** A memoised entry is the identical array whichever `h` first asked
for it, so the layer matrices are **bit-identical**, not close —
`test_shared_census_memo_is_bit_identical` compares 264 of them
(`q = 2,3,5`, `n = 4..18`, every `h`) with `np.array_equal`. Re-running every
stage that changed, **every numeric field of `reference/stab_chain.json` is
unchanged bitwise** (396 `argmax` rows, 36 `argmax64`, 35 `deep`, 48 `gate`);
only `cost_seconds` moved, e.g. `argmax64` **53.20 s -> 8.58 s**.

**The control, per the house rule.** `test_shared_census_memo_control_fails`
shares *more* than the licence allows — a memo keyed on `(a+b, c+d)`, the two
array dimensions, which is the natural wrong sharing — and moves the layer by
**1.0**, `O(1)` not `O(eps)`. The bit-identity assertion has been seen to fail.

**Suggested fix:** applied. `optimizations.md`'s Costs line is corrected in the
same commit; the number that was wrong was the resource, not the arithmetic.

---

### [speed] SF11 — `n = 100` IS reachable, in 70.5 s; the wall above it is MEMORY at `h = n/2`, at 96% of the project ceiling, and the cap is not what stops it — APPLIED 2026-08-31
**Where:** `stab_chain.py::stage_argmax100` (new), `peak_memo_bytes` (new).

**Finding.** The exhaustive all-`h` argmax at `n = 100`, `T <= 40`, `q = 2`
runs in **70.5 s** — 59% of the 120 s cap — and `h = 1` attains both maxima at
every recorded depth with `ties = 1` on the relative side. Recorded as stage
`argmax100`.

| n | 64 | 80 | 88 | 96 | 100 |
|---|---|---|---|---|---|
| seconds | 9.36 | 25.54 | 39.10 | 61.63 | **76.75** (70.5 in-stage) |
| peak live memo, GiB | 0.351 | 1.249 | 2.157 | 3.557 | **4.502** |
| peak RSS, GiB | 0.74 | 1.80 | 2.83 | 3.82 | **4.83** |
| swap pushed out | 0 | 0 | 0 | ~1.1 GB | ~0.07-0.66 GB |

**The binding resource is memory and it is at `h = n/2`.** The live set there
is `{a+b <= n/2, c+d <= n/2}` and grows like `n^6` — `n -> n+12` is ~2.3x. On
the 24 GiB reference machine `budget.memory_ceiling()` is 8.0 GiB, and the
counted upper bound is **7.73 GiB at `n = 100`: 96% of the ceiling**, 9.71 GiB
at `n = 104`, 14.97 GiB at `n = 112`. Extrapolating the measured ladder,
`n = 104` would take ~92 s — **inside the cap and refused by memory**, which
is the whole finding: raising the cap buys nothing here.

`peak_memo_bytes(n)` is an `O(n)` closed count of that set, called by
`stage_argmax` through `predict_bytes` *before* allocating. It returns the
enclosing **box** on purpose: this is a refusal, not an estimate (C5 — a bound
is a gate or an error bar, never both), so it must err upward and must not
carry a fitted constant. The reached set is a measured **0.58-0.61** of the
box, flat in `n`, and that ratio is recorded in the docstring for the reader
rather than baked into the return value.

**The guard is demonstrated firing in the commit that adds it**
(`test_the_memory_ceiling_refuses_the_size_it_is_meant_to`): admits `n = 64`
and `n = 100`, refuses `n = 104` and `n = 112`.

**Caveat, stated because it is what my brief asks for.** The `n = 100`
standalone measurement pushed ~0.66 GB to swap on the machine as it stood
(~4.3 GiB available, 0.5 GB of free swap), so **76.75 s is a slight over-read
of a clean number** and the in-stage 70.5 s was taken when more was free.
`n >= 104` on this box would be a swap measurement outright, which is why the
refusal is a byte count and not a stopwatch.

---

### [speed] SF12 — the DEEP all-`h` stage (`T = 4n`) is the binding one now, and it is over the cap at `n = 100` by 9%. The fix is two scripts, not a bigger cap — OPEN
**Where:** `stab_chain.py::stage_deep`, `DEEP_ARGMAX_SIZES`.

**Finding.** The two exhaustive stages have **different walls**, and after
SF10 the deep one binds. `stage_argmax` is `T <= 40` and is build-dominated;
`stage_deep` is `T = 4n`, so its readout grows like `n^6` — one power of `n`
from the depth window on top of the `n^5` of `sum_h states^2` — and the
readout **overtakes the build** between `n = 80` and `n = 100`:

| n | build | deep readout | total | peak RSS |
|---|---|---|---|---|
| 80 | 22.3 s | 11.3 s | **34.3 s** | 1.87 GiB |
| 100 | 63.6 s | 63.9 s | **131.3 s** | 4.52 GiB |

`n = 80` is now recorded (`stage_deep` total 49.6 s against a 47.1 s
prediction). `n = 96` is modelled at ~101 s and **has not been run**. `n = 100`
is measured at 131.3 s — **9% over the cap**, `h = 1` attaining both maxima at
every `T = 1..400`, so the answer exists and only the packaging fails.

**Suggested fix, and it is the cap working as designed rather than an
obstacle:** split the deep sweep into two scripts at `h = n/2`. Each half
shares its own census memo, each is ~70 s, and **the peak memory is unchanged
because it sits at `h = n/2` either way**, so nothing is lost but the
duplicated low-`N` keys. Chaining short scripts is sanctioned; raising the cap
is not — and note `shared/budget.py` currently reads `CAP_SECONDS = 600.0`
(SF14).

**Second, cheaper lever, not taken here because it is not bit-exact.** The
chain has an exact `h <-> n-h` symmetry:
`census_law(a,b,c,d) = census_law(c,d,a,b)^T` (verified `2.2e-16` over
`q = 2,3,5`, `N <= 10`, 1743 cases), which lifts to
`M_{n-h} = P M_h P^T` with `P: (j,i) -> (i,j)`, and the reference `Pi` is
invariant under `P`. So **only `h <= n/2` need be built** — a further ~2x on
the build. It changes the summation order in the matvecs, so the readouts move
at `~1e-16` and the record would no longer reproduce bitwise; it is worth
taking only when someone is prepared to re-baseline the JSON.

---

### [correctness] SF13 — `h_with_observed_tvd_floor` counts the SATURATION PLATEAU, not a round-off floor, it latches on the first hit so it can never see the real one, and the count it reports grows with `n` for that reason alone — OPEN
**Where:** `stab_chain.py::tvd_log_curve`, the `if last is not None and
a >= last and floored is None` clause; consumed by `stage_deep` and recorded
as `h_with_observed_tvd_floor`.

**Finding.** The detector returns the first `T` at which `sum_O |w|` stops
decreasing, and is documented as "past it the curve is round-off". At shallow
depth the row is still completely unmixed and `sum|w|` sits at **exactly
2.000... to 16 digits** — the saturation plateau — so the wobble in the last
bit of a flat sequence trips it immediately. Measured, `h = 1`:

| n | first non-decreasing step | plateau steps | log10 TVD at `T = 4n` |
|---|---|---|---|
| 48 | T = 2 | {2} | -66.4 |
| 64 | T = 2 | {2, 3} | -91.3 |
| 80 | T = 2 | {2, 3, 4} | -116.4 |

**The plateau lengthens with `n`, and that is the entire content of the
recorded `h_with_observed_tvd_floor` going `2 -> 4 -> 80` at `n = 48/64/80`.**
Nothing floored: `h = 1`'s curve is still descending five decades per twenty
layers at `T = 320`, and in the rescaled log gauge there is no float64 floor
at `-116` to hit.

Two consequences, and the second is the serious one:

1. the recorded count is **an upper bound dominated by plateau length**, not a
   numerical-health figure, and it is *worst at the largest `n`*, i.e. exactly
   where a reader would trust it most;
2. because the clause is `and floored is None`, **a plateau hit permanently
   masks any genuine late floor.** Past `n = 80` every `h` is masked. The
   routine's own docstring says "a curve is usable only BELOW `floored_from`",
   which now reads as "usable only below `T = 2`" — the guard has inverted
   from a floor detector into a no-op.

This is C5's shape (named for a stronger property than it tests) crossed with
my own SP1 question *what does this check's answer vary with?* — the answer
here varies with the **plateau**, and the plateau is not the property.

**Suggested fix.** Two clauses, not one. (a) Do not arm the detector until the
curve has left saturation — the first strictly decreasing step, or
`log10 pos < 0`. (b) Do not latch: report the first non-decrease *after*
arming, and make the criterion relative (`a >= last*(1 - 1e-13)`) so a flat
last-bit wobble on a genuinely converged curve is not read as a floor. Then
re-run `stage_deep` and expect the count to fall to something meaningful; the
`h = 1` attains-columns, which is what the label claim rests on, are computed
from `B` and are unaffected either way.

**What I did instead, and why.** I did not change what is computed (my brief
forbids it), but `stage_deep` now records `n = 80` and would otherwise have
written a misleading `80` with an approving unit string. The `unit` text is
rewritten in this commit to say exactly what the number counts and to name the
plateau; **no recorded value moved.**

---

### [speed] SF14 — the 120 s cap is 600 s in the code, and the note that says to put it back has no owner — OPEN
**Where:** `shared/budget.py:105`, `CAP_SECONDS = 600.0`.

**Finding.** `README.md` and every stage docstring in this family reason about
a 120 s cap. The constant they are all checked against is **600.0**, changed
by an "OVERNIGHT LIFT, 2026-08-30 ... temporary budget, not a change of
policy" with the instruction *"Restore 120.0 when the shift ends."* The shift
in question ended.

This is not pedantry here: it is what made SF12 invisible. `stage_deep` at
`n = 100` takes 131.3 s and would pass `hard_cap()` today without a word,
while being 9% over the cap the project reports and designs against. **A cap
that is 5x looser than the one the docstrings cite does not fire on the cases
those docstrings were written to catch**, and the two stage predictions I
found stale (`argmax` 40 s for a 4.7 s job, `gate` 12 s for a 2.5 s one) are
the same thing one level down: nothing re-ran them, so nothing objected.

Every number I report is measured against **120 s**, not 600.

**Suggested fix:** restore `CAP_SECONDS = 120.0` and re-run the stage ladder;
anything that then refuses is a finding of exactly the kind the cap exists to
produce. If the lift is still wanted, it needs a date and an owner, not a
comment. I have not changed it — it is shared infrastructure and it is not
mine to raise or lower.

---

### [speed] SF15 — the `h <-> n-h` symmetry is real, is worth **2.0x on time and 1.12x on memory**, and does **NOT** unlock `n = 128`. The exact peak at 128 is **16.94 GiB** — OPEN, code not landed
**Where:** `families/perfect_matching/stab_chain.py::_census_law`, `census_memo`,
`layer_matrix`, `strong_notions`, `stage_deep`, `peak_memo_bytes`.

**Conditions.** `/opt/miniconda3/envs/rqc-t2/bin/python` 3.14.7, numpy 2.5.2,
Apple M2, 8 cores, 24.0 GiB. Load average **2.9–6.8 for every timing quoted in
§2 and §3, with no competing `python`** — those are **not under load**. Load
rose to **8–46 after 21:01** (another agent's job), and the two numbers taken
in that window (`deep` at `n = 64` and `n = 80`) are **marked as such** and are
not used for any conclusion. Available RAM fell from **6.56 to 6.05 GiB**
across the pass; swap was **12.4–12.8 GB used of 13.3 GB throughout**. Never
timed under `tracemalloc`.

---

#### 1. The symmetry, and where it does and does not apply

`census_law(a,b,c,d) = census_law(c,d,a,b)^T` — verified `2.220e-16` over
**1743 cases** (`q = 2,3,5`, every colour census with `N <= 10`). It lifts, as
predicted, to

    M_{n-h} = P M_h P^T ,   P : (j,i) |-> (i,j)

verified `2.220e-16` at `q = 2,3`, `n = 6,8,10,12`, **every** `h`.

**But `M_{n-h} = P M_h P^T` is a statement about the CHAIN, and the mixed
readouts are NOT symmetric.** `P` carries chain-`h` state `(h,0)` — the query
label `b` — to chain-`(n-h)` state `(0,h)`, which is *not* that chain's query
state `(n-h,0)`. Measured, `T = 4`:

| n | q | h | `tvd_h` | `tvd_{n-h}` | ratio | `\|d_h\|` | `\|d_{n-h}\|` |
|---|---|---|---|---|---|---|---|
| 12 | 2 | 1 | 7.306e-1 | 1.367e-2 | **0.0187** | 3.344e+4 | 3.145e-2 |
| 12 | 2 | 2 | 4.266e-1 | 1.082e-2 | 0.0254 | 1.315e+3 | 2.264e-2 |
| 12 | 3 | 1 | 7.082e-1 | 9.028e-4 | **0.00128** | 2.720e+7 | 1.484e-3 |
| 12 | 2 | 6 | 4.425e-2 | 4.425e-2 | 1 (self-paired) | 7.270e-1 | 7.270e-1 |
| 12 | 2 | 0 | **0** | 1.367e-2 | inf | 0 | 3.145e-2 |

So `tvd_h = tvd_{n-h}` is **false in the mixed sector by up to 53x on the TVD
and 10^6 on the diagonal**, and the `h = 0` row makes it false trivially
(`0` against `1.4e-2`). Iggy's `1.0e-14` at `n = 80` is the **same-sign
additive** readout and does not transfer; it was right not to carry it across.
**The argmax is at `h = 1`, i.e. in the half that would have been the "free"
one, so a route that assumed the readout symmetry would have lost the answer.**

**What IS free, and it is the whole win.** The `n-h` readout can be run on
`M_h` with *no extra build and no extra array*: start the propagation at
chain-`h` state `(0, n-h)` and use **the same reference vector**, because

    Pi_{n-h}[(i,j)] = C(n-h,i) C(h,j) (q^2-1)^{i+j} / Z = Pi_h[(j,i)] ,

and `(0,0)` (the absorbing all-ones class, whose reference is `0`) is fixed by
`P`. So `orbit_reference(n, h, q)` serves both queries unchanged.

---

#### 2. Measured: 2.0x on time, **1.12x on memory** — not the ~2x on memory that was expected

The prototype builds only `h <= n/2`, canonicalises the memo key to
`min((a,b,c,d),(c,d,a,b))` and returns a `.T` **view** on the other
orientation, and evicts on `max(a+b, c+d)` rather than `c+d` (the licence: for
`h in [0, n/2]` a canonical key `{s,t}`, `s<=t`, is dead once `h > n - t`).
Paired runs, same process shape, `q = 2`, `T <= 40`, all-`h` argmax, **not
under load**:

| n | production s | symmetric s | speedup | production peak memo | symmetric peak memo | ratio |
|---|---|---|---|---|---|---|
| 48 | 2.70 | 1.47 | 1.84x | 0.0701 GiB | 0.0621 GiB | 0.886 |
| 64 | 9.22 | 4.47 | **2.06x** | 0.3514 GiB | 0.3131 GiB | 0.891 |
| 80 | 25.20 | 12.80 | 1.97x | 1.2494 GiB | 1.1175 GiB | 0.894 |
| 100 | 76.75 (recorded) | **36.73** | 2.09x | 4.5024 GiB | 4.0392 GiB | 0.897 |

**Why memory does not halve, and this is the part to carry.** Two independent
reasons, both structural:

1. **Building only `h <= n/2` cannot reduce the peak at all**, because the peak
   *is* at `h = n/2` — the live set `{a+b <= h, c+d <= n-h}` is a product of an
   increasing and a decreasing factor, maximised exactly there. Truncating the
   sweep removes only the cheap tail. This was the premise of the brief and it
   is wrong; the ~2x it predicted is real but it is entirely a **time** saving.
2. **Canonicalising the key halves the enclosing BOX and not the REACHED set.**
   The recursion's distinguished-vertex rule (`cv` = first nonzero in the fixed
   order `a,b,c,d`) is not equivariant under the swap, so production's reachable
   key set is not swap-closed and pairing buys only what happens to be doubled.
   Measured as a fraction of `peak_memo_bytes`: production reaches
   **0.615 / 0.600 / 0.590** of the box at `n = 48/64/80`; the canonical route
   reaches **0.544 / 0.534 / 0.528**. That gap — 0.06 of the box — is the entire
   memory saving.

> **A symmetry of the OBJECT is not automatically a symmetry of the WORK.** The
> census law is exactly swap-symmetric; the *recursion that computes it* is not,
> and the memo pays for the recursion. The fix, if a real 2x on memory is ever
> needed, is to make `cv` swap-equivariant (choose the block by the same
> comparison the canonicalisation uses), which would close the reached set under
> the swap. **I did not build that** — it changes the arithmetic everywhere and
> the memory it would buy still does not reach `n = 128` (see §3).

**What the speedup gives up:** bit-identity of the *layer matrices*. 561
matrices (`q = 2,3,5`, `n = 2..18`, every `h`): **431 bit-identical, worst
`|dM| = 3.331e-16`.** Nothing else — see §4, where every recorded row is
reproduced exactly.

---

#### 3. `n = 128`: the answer is **no**, and it is a COUNT, not an extrapolation

A three-point fit is not good enough for a number the user will free RAM on, so
I counted it. Walking the recursion storing **sizes instead of arrays** gives
the exact peak live memo in ~300 MB and 3-7 s per size. Validated against the
measured peaks at five sizes before being used to predict anything:

| n | counted, production | measured | counted, symmetric | measured |
|---|---|---|---|---|
| 48 | 0.0701 | 0.070 | 0.0621 | 0.062 |
| 64 | 0.3514 | 0.351 | 0.3131 | 0.313 |
| 80 | 1.2494 | 1.249 | 1.1175 | 1.118 |
| 96 | 3.5569 | 3.557 | 3.1904 | 3.190 |
| 100 | 4.5024 | 4.502 | 4.0392 | 4.039 |

Exact to every digit recorded. The counted peaks above the reach:

| n | `peak_memo_bytes` (box) | production, EXACT | **symmetric, EXACT** | fraction of 24 GiB | x the 8.0 GiB ceiling |
|---|---|---|---|---|---|
| 104 | 9.712 | 5.6471 | **5.0684** | 0.211 | 0.63 |
| 108 | — | 7.0228 | **6.3074** | 0.263 | 0.79 |
| 112 | 14.968 | 8.6708 | **7.7890** | **0.325** | **0.97** |
| 120 | 22.406 | 12.9368 | **11.6309** | 0.485 | 1.45 |
| **128** | 32.700 | 18.8298 | **16.9369** | **0.7057** | **2.12** |

**`n = 128` needs `MEMORY_FRACTION >= 0.706` for the census memo alone**, and
`>= 0.757` for RSS (the measured RSS/memo ratio at `n = 100` is
`4.825/4.502 = 1.072`). That is **2.12x / 2.27x the current 8.0 GiB ceiling**,
against a machine with **6.05 GiB available and 0.54 GB of free swap** at the
time of writing. **I did not run it.** The guard is shown firing, on both
bounds:

```
n=128 counted box (peak_memo_bytes)   32.700 GiB  REFUSED (409% of a 8.0 GB ceiling)
n=128 EXACT symmetric peak            16.937 GiB  REFUSED (212% of a 8.0 GB ceiling)
n=112 EXACT symmetric peak             7.789 GiB  ADMITTED (97% of a 8.0 GB ceiling)
```

**This is not a fraction question and freeing RAM will not fix it.** 16.94 GiB
is 71% of everything the machine has; the run would need essentially the whole
box, and it would still be one power of `n` from the next plotted size after
that. `MEMORY_FRACTION` is **not mine to raise and I have not touched it.**

**`n = 112` is admitted by the exact bound (97% of the ceiling) and I did not
run it either**, because 7.79 GiB of memo (~8.3 GiB RSS) against **6.05 GiB
available** is not a compute measurement, it is a swap measurement — and with
0.54 GB of free swap it is more likely an OOM. This is the **third** time the
project ceiling has stood above what the machine could supply (SP1: 8.0 vs
5.60; SP2: 8.0 vs 6.3; now 8.0 vs 6.05).

---

#### 4. The re-baseline: **not one recorded row moved**

Re-baselined against the **dense `2^n` route**, not against the old JSON, as
instructed. `gate_dense`, every `h`, both notions, `T in {1,2,4,8,12}`:

| n | q | route | `diagonal_abs` | `tvd_abs` | `rel(live)` | `gram-1` |
|---|---|---|---|---|---|---|
| 8 | 2 | prod / sym | 2.665e-15 / **2.665e-15** | 2.838e-15 / **2.838e-15** | 3.447e-11 / **3.447e-11** | 0 / 0 |
| 8 | 3 | prod / sym | 2.665e-15 / **2.665e-15** | 4.108e-15 / **4.320e-15** | 2.114e-09 / **2.447e-09** | 0 / 0 |
| 10 | 2 | prod / sym | 5.329e-15 / **5.329e-15** | 3.661e-15 / **3.758e-15** | 1.624e-10 / **2.296e-10** | 0 / 0 |
| 10 | 3 | prod / sym | 5.539e-15 / **5.539e-15** | 1.239e-14 / **1.239e-14** | 2.872e-09 / **3.397e-09** | 0 / 0 |
| 12 | 2 | prod / sym | 7.994e-15 / **7.994e-15** | 2.134e-15 / **2.335e-15** | 7.203e-11 / **8.409e-11** | 0 / 0 |
| 12 | 3 | prod / sym | **7.994e-15** / **7.994e-15** | 1.547e-14 / **1.573e-14** | 3.457e-09 / **3.633e-09** | 0 / 0 |
| 14 | 2 | prod / sym | 7.994e-15 / **7.994e-15** | 2.045e-15 / **2.406e-15** | 5.239e-10 / **2.573e-10** | 0 / 0 |

Tolerances: `diagonal_abs 2.22e-13`, `tvd_abs 5.7e-11 .. 3.6e-09`,
`relative_on_live_cells 1e-8`. **The two worsts are unchanged and improved-on:
`diagonal_abs` stays at `7.994e-15` (identical, to every digit, at `n = 12` and
`14`); `tvd_abs` goes `1.547e-14 -> 1.573e-14`, a 1.7% move, 578x inside its
tolerance.** The largest relative move anywhere is `rel(live)` at
`n=12, q=3`, `3.457e-09 -> 3.633e-09` (5%), still 2.75x inside tolerance.
Nothing approaches the dense gate's own tolerance, so no re-baseline was needed
over anything.

**Recorded rows: 0 of 203 moved, bit-for-bit.**

| stage | rows compared | moved | symmetric wall time | symmetric peak memo |
|---|---|---|---|---|
| `argmax` (`n = 8..48`, 11 sizes) | 319 | **0** | 0.00–1.29 s | 0.062 GiB |
| `argmax64` | 29 | **0** | 4.72 s | 0.313 GiB |
| `argmax80` | 29 | **0** | 13.22 s | 1.118 GiB |
| `argmax96` | 29 | **0** | 30.12 s | 3.190 GiB |
| `argmax100` | 29 | **0** | **36.73 s** (was 76.75) | 4.039 GiB |
| `deep` (`n = 8..80`) | 40 | **0** | see note | 1.118 GiB |

Not "agree to tolerance" — **`old == new` as a float equality on every one.**
The reason is structural and worth recording: every value the stages record is
a max, an argmax, a tie count or the margin `d(h=1)/d(h=2)`, and `h = 1` and
`h = 2` are canonical-orientation keys (`(1,0,i,n-1-i)` compares below
`(i,n-1-i,1,0)`), so their arithmetic is untouched. The reassociation the brief
was worried about happens only at `h` near `n/2`, which never attains a max.

*Note on `deep`:* the `n = 64` and `n = 80` `deep` runs were taken **under load
(average 8–46, another agent's job)** and their wall times — 19.4 s and 59.4 s —
are not usable. A paired `n = 64` measurement in the same window gives
production 29.61 s (build 18.09, readout 11.52) against symmetric 19.37 s, i.e.
**the build halves and the readout does not**, which is the expected shape:
the `n-h` readout costs the same as the `h` one, it merely needs no build.
Both are inflated ~2x by the load (production's `n = 64` build is 18.09 s here
against a recorded 9.36 s).

---

#### 5. The separable finding: **`peak_memo_bytes` is 1.72x loose, and that is what stopped production at `n = 100`**

`peak_memo_bytes` returns the enclosing **box** and is documented as erring
upward on purpose (my own SP4: "a refusal should be a counted bound, not a
fitted one"). That was right, and the box is now the binding constraint rather
than the memory:

| n | box (the refusal) | production actually needs | loose by |
|---|---|---|---|
| 100 | 7.728 | 4.5024 | 1.72x |
| 104 | 9.712 → **REFUSED** | **5.6471** | 1.72x |
| 112 | 14.968 → **REFUSED** | 8.6708 | 1.73x |

**`stage_argmax_contiguous` refuses `n = 104` with "peak_memo_bytes(104) =
8.6 GiB is refused against the 8.0 GiB ceiling", and `n = 104` needs 5.65 GiB.**
The exhaustive claim stopped at 100 for a bound, not for a resource.

The dry walk in §3 fixes this **without giving up the "counted, not fitted"
property** — it is an exact count of the same set, it allocates ~300 MB, and it
costs 3–7 s at these sizes (`n=112` production 7.04 s, symmetric 3.41 s), which
is affordable as a pre-flight for a 40–120 s stage. With it as the refusal:

* production alone reaches **`n = 108`** (7.02 GiB) under the current ceiling;
* the symmetry adds **`n = 112`** (7.79 GiB, 97% of the ceiling);
* **`n = 120` and `n = 128` are refused by the exact count, not by slack.**

---

#### 6. Suggested fix, in the order it pays

1. **Land the symmetric build** (2.0x, memory 1.12x, 0 recorded rows moved).
   Three changes and a licence comment: canonicalise the memo key and return
   `.T`; evict on `max(a+b, c+d)`; sweep `h <= n/2` and read the `n-h` query
   off `M_h` at state `(0, n-h)` with the **same** `orbit_reference`. The
   readout asymmetry in §1 must be a comment beside it, or the next reader will
   "simplify" it into `tvd_h = tvd_{n-h}` and lose the argmax.
2. **Replace `peak_memo_bytes` by the exact dry-walk count**, keeping it a
   count. Demonstrate it firing on `n = 128` in the same commit (both bounds
   refuse; §3 has the output).
3. **`n = 112` needs a decision from the user, not from us.** It is inside the
   policy ceiling (97%) and outside what the machine currently has free
   (6.05 GiB). Run it only after RAM is actually freed, and check
   `vm_stat`/`swapusage` immediately before and after — otherwise the wall time
   is a swap measurement.
4. **`n = 128` is out of reach on this machine.** 16.94 GiB counted, 71% of
   physical for the memo alone. It is not a ceiling question. If 128 is
   genuinely wanted, the route has to change — the swap-equivariant `cv` in §2
   is the only untried lever I can see, and even a perfect 2x lands at
   **8.5 GiB**, i.e. still above the ceiling and at 35% of physical.

**Nothing in this entry has been landed.** `stab_chain.py` has another agent
live in it and the prototype is in a session scratchpad; the code sketch above
is the whole of it.

---

# Review C22 — the full-column audit of `perfect_matching`, 2026-08-31, Adam Auditor

*Interpreter `/opt/miniconda3/envs/rqc-t2/bin/python` (3.14.7, numpy 2.5.2).
Suite at start and at end: **421 passed / 10 skipped**, 42.4 s. Everything below
was measured on the records in `families/perfect_matching/reference/` or on this
repo's own code; where I only read, I say so.*

**The shape of this pass.** Nine of the eleven findings are one shape: a claim
whose *conclusion I checked and found true*, stated on evidence that does not
establish it, or stated with a range that is not the range it was measured on.
None of them is a wrong number. That is the family's signature failure and it is
now concentrated in the **documents and the status board**, not in the chains —
which is what a column that is nearly finished should look like.

### [correctness] F55 — `identified_to` promotes a MIXED-SECTOR exhaustive search to a claim about a notion defined as a max over BOTH sectors — OPEN
**Where:** `status/status.json` `identified_to.perfect_matching.{additive_strong,
measurable_strong,relative_strong}`; `families/perfect_matching/README.md:216`
("since `stab_chain.py` it is **the notion** out to `n = 100`");
`families/perfect_matching/stab_chain.py:4` (the file's own first line says
"mixed-sector readouts").

**Finding.** `theory/convergence_notions.tex:98` defines every strong notion as
the **worse of the two sectors**, and its own open-questions list says in so many
words that *"anything that assumes 'mixed wins' is assuming, not knowing"*.
`stab_chain.py` is a mixed-sector chain — `record()` hard-codes
`sector='mixed'` and every one of the 396+180 `argmax*` rows and 40 `deep` rows
carries it. So the exhaustive all-`h` search establishes

> `h = 1` attains the max **over the mixed sector's `n+1` weight classes**

and *not* `h = 1` attains the max over both sectors. The cross-sector step is a
second, independent claim. It is checked — by the dense `2^n` route, at
`n <= 14`, `T <= 12`, and the README's *older* bullet names it correctly
("checked against `all_notions.json`'s argmax, tie count **and winning
sector**"). The new bullet, and `identified_to`, drop it.

`identified_to`'s own `_what` field says the number is "how far it was verified
to BE the notion". At `n = 88, 96, 100` nothing in the repo compares the two
sectors, so `100` is not that number.

**The conclusion is right to `n = 80`, and the records already prove it —
nobody had put them side by side.** Both sectors' additive readouts are
recorded in the *same* unit (`2 max_b TVD`, `prop:add`), both exhaustive over
all weights, `q = 2`:

| | route | reach |
|---|---|---|
| same-sign | `phase13.json:addsweep` (all `n+1` query weights) | `n = 4..80` even, `T in {1,2,3,4,6,8,12,16,24,32,48,64,96}` |
| mixed | `stab_chain.json:argmax*` (`max over ALL h`) | `n = 8..100`, `T in {1,2,4,8,12,20,40}` |

- **Direct overlap: 65 of 65 `(n,T)` cells have mixed > same-sign.** Ratio
  `2.19` at `(8,1)` rising to `3023` at `(80,12)`; the tightest cell on the
  whole overlap is `(80,1)` at **`1.148`**, and it widens in both `n` and `T`.
- **Beyond the overlap, by monotonicity.** The same-sign curve is decreasing in
  `T`, so `mixed(T) > same(T-4) >= same(T)`. Measured: `mixed(T=20) >
  same(T=16)` and `mixed(T=40) > same(T=32)` at **every `n >= 16`** (ratios
  `11.2 -> 537` and `1.11 -> 52.2`). At `n = 8,10,12,14` the interleaved
  comparison is *inconclusive*, not failing — and those sizes are covered
  directly by the dense route.
- **`relative_strong` is not close:** mixed/same-sign is `385` at `n = 8` and
  `1.16e34` at `n = 80` (`phase13.json:sweep` `relative_weak` against
  `stab_chain.json` `relative error, max over label pairs`). This one is safe
  by any reading; it still has no recorded range.

**Suggested fix.** Two edits, both mechanical.
1. In `status.json`, either set `additive_strong` / `measurable_strong` to
   `[80, 40]`, or keep `100` and change the note to name the two steps
   separately, e.g. *"mixed-sector argmax exhaustive over all `h`, `n<=100`,
   `T<=40`; the cross-sector step (mixed beats same-sign) is checked at
   `n<=14, T<=12` on the dense route and at `n<=80, T<=12` by comparing
   `addsweep` against `argmax*`, and is UNCHECKED at `n=88,96,100`"*.
   Add the same sentence to `relative_strong` with its own numbers.
2. In `README.md:216`, "it is the notion out to `n = 100`" -> "it is the notion
   **of the mixed sector** out to `n = 100`; the cross-sector step has its own
   range".
3. Worth landing as a stage rather than a sentence: a five-line
   `stage_crosssector` that loads both JSONs and asserts `mixed > same` on the
   overlap, so the step goes red if either sweep moves. It needs no new
   computation.

### [correctness] F56 — three figure captions in `theory.tex` state a label-claim range that CONTRADICTS the figure they caption — OPEN
**Where:** `families/perfect_matching/theory.tex` lines ~270 (`fig:pmaddweak`),
~350 (`fig:pmaddstrong`), ~425 (`fig:pmrelstrong`), against
`figures/form_pm.py:133-136`.

**Finding.** `form_pm.py` was rewired today to read the claim set from the
records; `theory.tex` was last edited at 17:13 and the figures were regenerated
at 20:50. What the figures actually draw as *verified* (I ran the accessors):

| figure | caption says "not verified" | figure marks "not verified" |
|---|---|---|
| `fig:pmaddweak` | `n > 14` | `n > 80` (and `n = 4`, the exception) |
| `fig:pmaddstrong` | "every size above `n=12`", then "`n in {4,6,8,10,12,14}` only" | `n > 100` |
| `fig:pmrelstrong` | "every size above `n=12`" | `n > 80` |

Three further defects in the same three captions:

- **`fig:pmaddstrong`'s caption contradicts itself** — "every size above
  `n = 12`" and "`n in {4,6,8,10,12,14}`" are not the same set, four lines
  apart.
- **`fig:pmaddweak`'s caption warns against the route that now licenses it.**
  It says the claim "**must not** be inherited from `phase13.json`'s
  `argmax_h`, which reaches `n = 80` but measures the *relative* functional".
  That warning was correct and is now misleading: `phase13.json:addsweep`
  (a different field of the same file) measures the *additive* argmax in its
  own right, and it is exactly what `_addweak_claim_sizes()` reads.
- **`fig:pmrelstrong`'s caption asserts something the project now has a theorem
  against.** It says "`shared/notions.py::relative_error` records that no
  diagonal collapse is licensed in the mixed sector". Half A is now
  `lem:gramcollapse` / `prop:haarlayerpsd`, **[D]**, unconditional in `n,q,T`
  for this family (`status.json:_half_a_is_a_theorem`). The general-case
  docstring is still right *as a general-case docstring*; quoting it as the
  status of PM's own reduction is the seeded item-4 trap with the polarity
  flipped.
- The same caption cites `n = 10, 12` records as "**pending** persistence into
  `reference/`". They are persisted (`mixed_chain.json`, and the README records
  the `stage_sweep_fast` erasure that caused it). A caption that cites evidence
  as not-yet-in-the-repo is a claim a reader cannot check.

**Suggested fix.** Regenerate the three range sentences from the accessors
rather than restating them: each figure already returns `label_claim_sizes` /
`label_claim_range`, and `figures/pm_series.py:865` already prints it. The
minimum edit is to replace "i.e. `n > 14`" / "every size above `n = 12`" with
`min`/`max` of the accessor's set and to delete the two stale warnings. Do not
hand-copy the new numbers — that is how this drifted.

### [correctness] F57 — the two additive-strong figures in ONE subsection mark the same `q=2` points differently — OPEN
**Where:** `figures/pm_series.py:741` (`claim = (4, 6, 8, 10, 12, 14)`, hard-coded
inside `addstrong_zero_depth`) against `figures/form_pm.py:135`
(`CLAIM_SIZES['addstrong']`, read from `stab_chain.json`).

**Finding.** `fig_addstrong` draws small (verified) markers out to `n = 100`;
`fig_addstrong_q`, on the facing page and drawn from the same `addstrong_deep`
rows, draws `n = 16..4096` big and translucent at `q = 2` because its
`label_claim_verified` is a literal `(4,6,8,10,12,14)`. The two figures are
`\includegraphics` two paragraphs apart in `sec:rv-addstrong` and a reader
comparing them sees the same `q=2, n=16` point rendered both ways.

`figures/form_pm.py:133`'s own comment says the set is "Read from the accessor,
never a literal, so the figure cannot drift from the record" — and the accessor
it does not read is the one two functions below it.

Two counting errors in `fig:pmaddstrongq`'s caption while it is open: it says
"**14** sizes `n=4`--`4096`" (`addstrong_deep.json:deep_q2` has **15**:
`4,6,8,10,12,14,16,32,64,128,256,512,1024,2048,4096`) and "which is the **five**
leftmost blue points" for a set of **six**. Every *residual* number in that
caption checks out exactly against the JSON (`-0.0144 / +0.0230 / +0.0482` at
`n=4096, eps=1e-9`; `+0.9472 -> -0.0008`, `+0.9423 -> +0.0166`,
`+1.3101 -> +0.0314` over `n=32..4096` at `eps=1e-20`) — it is only the two
counts and the claim set that are wrong.

**Suggested fix.** Delete the literal at `pm_series.py:741` and give
`addstrong_zero_depth` the same `_stab_h`-derived set `form_pm.py` uses, subject
to F55's cross-sector caveat (which is `n <= 80`, so the honest set for BOTH
figures is `{4,...,14} u {16,20,24,28,32,40,48,64,80}`). Fix the two counts by
reading `len(ns)` and `len(claim)`.

### [correctness] F58 — the additive-weak margin is quoted as an interval that excludes its own extremes, and its trend is stated as a floor — OPEN
**Where:** `families/perfect_matching/README.md:184-186`;
`families/perfect_matching/working_notes.md:3150`.

**Finding.** README: *"margin over the runner-up (`h = 1`) of `1.007`--`1.53` at
`T = 1` and `1.13`--`6.14` at `T = 96`. Tightest cell on the grid: `1.0048`,
`n = 70`, `T = 1`."* The interval and the sentence after it contradict each
other. Measured over `phase13.json:addsweep`, `n >= 6`:

| | min | max |
|---|---|---|
| `T = 1` | **`1.00479` at `n = 70`** | `1.58520` at `n = 10` |
| `T = 96` | **`1.09966` at `n = 74`** | `6.13616` at `n = 14` |

`1.007` and `1.53` are the values at `n = 80` and `n = 8` — the **endpoints of
the `n` range**, quoted as if they were the extremes of the margin. Same for
`1.13`, which is the `n = 80` value and not the minimum.

**The second half matters more.** working_notes says the deep-`T` margin
"settles at `1.13` by `n = 80` and is shrinking slowly". It does not settle: the
margin has a clear **mod-8 oscillation in `n`** superposed on a `1/n` decay.
`(margin - 1) * n` at `T = 96` over `n = 42..80` is
`8.46, 9.66, 13.08, 11.52, 8.01, 9.27, 12.58, 11.07, 7.73, 9.02, 12.24, 10.76,
7.52, 8.83, 11.99, 10.53, 7.38, 8.69, 11.80, 10.36` — bounded in `[7.4, 13.1]`
and drifting down. So the honest extrapolation is

> margin `= 1 + c(n)/n` with `c` in `[7.4, 13.1]` and slowly decreasing, i.e.
> **`~1.007`--`1.013` at `n = 1024`** — positive, but three orders tighter than
> the value quoted at `n = 80`, and this is the row whose data cell is green to
> `n = 1024`.

At `T = 1` the margin is tighter still (`1.0048`) and its minima do not have a
monotone envelope over the swept `n`, so a crossing above `n = 80` cannot be
excluded from the record. `T = 1` is not an operating depth for this row (the
`eps = 0.1` crossing is `8.5` layers at `n = 80`), but `identified_to` states
the range as `T <= 96`, which includes it.

**Suggested fix.** (i) Quote `min`/`max` over the grid, computed, not the
endpoint values. (ii) Add the `1 + c/n` extrapolation and the `n = 1024`
number to the README bullet and to `identified_to.additive_weak`'s note, per the
C21 rule that a monotone margin is what converts "measured at `n <= 80`, used at
`n = 1024`" into an argument. (iii) Consider scoping `identified_to`'s `T` to
`T >= 3` (or stating that `T = 1,2` are inside the claimed window and are its
tightest cells), since no quoted depth is below `8.5` layers.

### [correctness] F59 — the relative-weak dominant-row claim is recorded at ONE depth, is stated with none, and is FALSE at `T = 1` and `T = 2` — OPEN
**Where:** `families/perfect_matching/reference/phase13.json:sweep` — every
`argmax_h`, `argmax_h_ties` and `extremal_row_share` row carries `"T": 16` —
against `theory.tex`'s table "Dominant-label facts, with their verified ranges",
row 1: *"same-sign worst row is `h=n`, tied with `h=0` | **[VERIFIED here]** |
every even `6 <= n <= 72`"*.

**Finding.** Three things wrong with one table row.

1. **No depth.** The record is a single depth, `T = 16`. The row's own quoted
   crossings sit at `8.50 / 11.01 / 13.60` layers at `n = 80`
   (`depth_to_reach_0.1/0.01/0.001`), i.e. **the claim is recorded at a depth
   outside the band it is used at**.
2. **No readout named.** The *additive* argmax is `{0, n}` at every one of 96
   depths (`addsweep`, `argmax_h_sets_seen = 1`); the *relative* argmax is not.
3. **It is false at shallow depth.** I ran `phase13.pair_readouts` over all
   `n+1` weights, `q = 2`, `T = 1..40`:

| `n` | argmax sets seen over `T=1..40` | where it is not `{0,n}` |
|---|---|---|
| 8 | `{4}`, `{1,7}`, `{0,8}` | `T=1` (`h=4`, `4.96x` the `h=0` row), `T=2` (`h=1`, `1.096x`) |
| 12 | `{6}`, `{1,11}`, `{0,12}` | `T=1` (`7.35x`), `T=2` (`1.014x`) |
| 16 | `{8}`, `{0,16}` | `T=1` (`12.19x`) |
| 24 | `{12}`, `{0,24}` | `T=1` (`36.98x`) |
| 32 | `{16}`, `{0,32}` | `T=1` (`115.97x`) |
| 40 | `{20}`, `{0,40}` | `T=1` |

The `T=1` excess **grows with `n`** (`4.96 -> 116` over `n = 8..32`), so this is
not a small-`n` artefact.

**The recorded values are NOT wrong** — `sweep`'s `relative_weak` is the max
over `h` at every depth (checked: `(8,1) = 11.3496` and `(32,1) = 106848` are my
max-over-`h`, not the `h=0` row), and the dense route's own
`anticoncentration_over_relative_weak` ratios (`0.20` at `T=1`, `0.91`-`0.96` at
`T=2`, `1.0000` from `T=3`) say the same thing independently. Only the *label
claim* is wrong, and only below `T = 3`.

4. **The range is stale**: `6 <= n <= 72` where the record reaches `n = 80`.

**Suggested fix.** Rewrite the table row as: *"same-sign **relative** worst row
is `h = 0`, tied with `h = n` | [VERIFIED here] | every even `6 <= n <= 80` at
`T = 16`; extended to `T = 3..40` at `n <= 40` (audit C22); **false at
`T = 1, 2`**, where the argmax is `h = n/2` resp. `h in {1, n-1}`"*, and add the
additive row separately with its own `T = 1..96`. Then make
`stage_sweep` record `argmax_h` at more than one depth — it already propagates
every weight at every depth, so the extra cost is one `argmax` per column, and
the shape to copy is `addsweep`'s `argmax_h_sets_seen`.

### [correctness] F60 — a correction filed in a previous review did not reach `theory.tex`: "under-reporting by 27%" contradicts its own table two lines above — OPEN
**Where:** `families/perfect_matching/theory.tex`, `prop:balance` in
`sec:guards` (~line 838).

**Finding.** The table immediately above records the renormalised-multiplicity
corruption's `eps_r` relative error as **`0.730`**; the proposition below it says
it "under-reports `eps_r` by **`27%`**". `got/truth` is `0.2701`--`0.2861`, so it
reports `27%` **of** the truth and under-reports **by `73%`** — a factor `3.7`.
This exact inversion was recorded in the adjudication pass ("a number described
by its complement is a wrong number") and the fix did not propagate here. The
`-2.35` layers is right and independent of the wording.

**Suggested fix.** "while under-reporting `eps_r` by a factor `3.7` (it reports
`0.27` of the truth)". Prefer the factor: `3.7x low` cannot be misread.

### [correctness] F61 — two live epsilon normalisations in one document, and the ladder's threshold is the ambiguous one — OPEN
**Where:** `theory.tex:1994` (the `Mess` preamble: *"Every `eps` below is
`max_b TVD`, the half normalisation"*) against `sec:rv-addweak` /
`sec:rv-addstrong`, whose boxes and figures are in the notion unit
`eps_a = 2 max_b TVD`; and `sec:ladder`, *"threshold `eta = 0.05` per sector"*.

**Finding.** The document carries both conventions and marks the boundary only
inside the `Mess` preamble, i.e. **below** the sections that use the other one.
The `Mess`'s own sentence ("doubles every prefactor and changes nothing else")
is true and is the thing a reader will not have read yet.

The concrete exposure is `sec:ladder`. `ladder.json:same_sign_ladder` records
`tvd_target: 0.05` **and** `eps: 0.1`, with `readout: "the rung curve is a TVD
and the target is its half, so the depth is the NOTION reaching eps"` — so the
table's `E0 = 4.9754` at `n = 8` is the depth for the **notion** to reach `0.1`.
The prose calls that threshold `eta = 0.05`. A reader who takes `eta` as the
additive error is off by `ln 2 / ln(1/lambda_*) = 0.756` layers — which is the
same factor of two that `pm_series.addweak_depth` records as a live past defect
("the residual was therefore right and the level was `0.76` layers low").

**Suggested fix.** State the unit at the point of use, not in the `Mess`: in
`sec:ladder` write "threshold `eps_a = 0.1`, i.e. `TVD = 0.05`, per sector", and
put one sentence at the head of `Asymptotic forms in full` saying that section
is in the notion unit. A clean factor of two is convention and must never be
carried by a symbol whose definition is 1200 lines away.

### [correctness] F62 — "This family has exactly one fitted constant" is stale; the summary table now has zero — OPEN
**Where:** `theory.tex:79-80` (the comment block above the summary table:
*"RED = FITTED. Everything not in red is derived. This family has exactly one
fitted constant."*).

**Finding.** No entry of the summary table carries `\fitted`, and I reproduced
every constant in it from closed forms on the pinned interpreter:

| printed | is | check |
|---|---|---|
| `1.0914` | `1/ln(1/lambda_inf)`, `lambda_inf = 2/(q^2+1)` | `1.09135667` |
| `2.159` | `gamma(2) = Lambda(q)^2/(q^2-1)` | `2.159339733` |
| `1.172` | `2 Lambda(q)/sqrt(2 pi (q^2-1))` | `1.172470` |
| `0.7907` | `K(2)` from `a(q)`, `C_kappa`, `alpha` | `0.79074302` |
| `2.4495` | `alpha(2) + 1/2` | `2.44953969` |
| `14.64` | `q^{(q^2+1)/ln((q^2+1)/2)}/(q^2-1)` | `14.6335` |

`kappa` survives only in the `Mess`, where it is correctly red. So the curated
preamble and the curated `sec:rv-addstrong` ("and no fitted constant") now
disagree about whether this family has a fitted constant, and the `Mess`'s
symbol table still calls `kappa` "the family's one fitted constant".

**Suggested fix.** Preamble -> "RED = FITTED. **The summary table has none**;
`kappa` appears only in the archived section and is red there." One line, and it
is the line a reader uses to decide what the colours mean.

### [correctness] F63 — "mixed sector dominates the additive error | [VERIFIED] | every `n`, `T` measured" is a range-less row in a table headed "with their verified ranges" — OPEN
**Where:** `theory.tex`, `Dominant-label facts, with their verified ranges`,
last row.

**Finding.** "every `n`, `T` measured" names no `n`, no `T`, no `q` and no
route, in a table whose entire purpose is the third column. It is also the
single load-bearing input to F55. `theory/convergence_notions.tex` lists
"is the mixed sector always the dominant one?" as an **open question** and says
a constructed ensemble has same-sign dominating, so this is not a fact that can
be left unranged.

**Suggested fix.** Replace the third column with the measured range, which now
exists: *"`q=2`; `n <= 14`, `T <= 12` (dense `2^n`, both sectors, includes the
winning-sector check); `n <= 80`, `T <= 12` by comparing
`phase13.json:addsweep` with `stab_chain.json:argmax*`, 65/65, tightest ratio
`1.148`; extended to `T = 20, 40` at `n >= 16` by monotonicity in `T`"*. Two
further rows in the same table are stale and should move with it: "mixed worst
row is the weight-one Pauli" says `even n <= 28, T <= 25` where `stab_chain`
now gives `n <= 100, T <= 40` and `n <= 80, T <= 4n`; and the
"`eps_r` diagonal collapse, *global*" row is tagged **[VERIFIED here]** at
`n <= 8` when it is now **[DERIVED]** unconditionally (`lem:gramcollapse`).
An `n <= 8` measurement recorded against a theorem is the C21 compound-assumption
error in its under-claiming direction.

### [correctness] F64 — `README.md` states and denies the same thing two bullets apart — OPEN
**Where:** `families/perfect_matching/README.md:216` vs `:230`.

**Finding.**

> `- **additive_strong past n = 14 WAS a lower bound; since stab_chain.py it is the notion out to n = 100.**`
> ... (12 lines) ...
> `- **additive_strong past n = 14 is a LOWER BOUND, not the notion.**`

The disclaimer that reconciles them — *"The rest of this bullet is the status of
the OLDER route"* — sits at the end of the **first** bullet and says "this
bullet", while the contradicting sentence opens a **new** bullet. Both are bold,
both are scannable, and a reader who reads bullets rather than paragraphs gets
the contradiction with no disclaimer attached. This is the recorded incident
"a file can contradict itself across sections and read fine locally", one level
tighter.

**Suggested fix.** Make the older-route material a nested sub-bullet under the
disclaimer, or open it with "**Superseded, kept because `mixed_chain.json` still
carries these rows:**". Note that the superseded bullet is the one that names
the cross-sector check (F55), so it must not simply be deleted.

### [correctness] F65 — the `5.32` / `4.3287` disagreement is RECONCILED: two disjoint seed samples, and the "worst ratio" is a property of the sample — RESOLVED, with one action
**Where:** my own C21b notes (`_agents/correctness-auditor/notes.md`, C21 coda)
and `families/perfect_matching/auditor_suggestions.md` F54, both saying
"up to `5.32x`"; `_agents/theorist/log.md:2806` and
`tests/test_witness.py:347,438`, both saying `4.33`.

**Finding.** Reproduced both on this repo's shipped code
(`tests/witness.py::symmetric_gate` + `shared.notions.row_functionals`,
`reference='traced'`, `n=3`, same-sign):

| sample | odd `T` | fails | worst ratio | at |
|---|---|---|---|---|
| seeds `0..29` | `<= 7` | 8/30 | **`4.328685`** | seed 20, `T=3` |
| seeds `0..29` | `<= 11` | 8/30 | **`4.328685`** | seed 20, `T=3` |
| seeds `0..29` | `<= 13` | **9**/30 | `4.328685` | seed 20, `T=3` |
| seeds `2000..2029` | `<= 9` | 8/30 | **`5.317521`** | seed 2006, `T=5` |

My scratchpad script used `np.random.default_rng(2000+s)`. **Theo's number and
mine are both correct and neither is the ensemble's.** Nothing structural
differs — my seeds reproduce through the shipped `symmetric_gate`, so it is not
a construction difference — and the `8 of 30` agreeing across two disjoint
samples is a coincidence, not corroboration.

**Two things to carry, and one is an action.**
1. **A max over a random sample is a property of the sample.** `4.33` and
   `5.32` differ by 23% on 30 gates each. Wherever this number is quoted it
   should read "worst observed over seeds `0..29`", never "worst ratio". Three
   files quote it bare.
2. **`test_even_depth_collapse_holds_across_thirty_coe_gates` asserts
   `nfail == 8` over `T in (1,3,5,7)`, while the sibling test's docstring
   describes the same experiment as "odd `T <= 11`".** Both give 8; **odd
   `T <= 13` gives 9**. So the literal `8` is pinned to the `T` window and not
   to the property, and widening the window — which is more of the same physics
   — turns the test red on correct data. That is the accidental-coupling class
   (C7). The property is "at least one gate fails at odd depth and none at
   even"; assert `nfail >= 1` (with the measured `8` in the docstring beside
   its window), which is the floor the docstring says it wants and cannot rot.
   Also fix the docstring's `T <= 11` to `T <= 7`, which is what the loop does.

### [correctness] F66 — `identified_to` carries no `q`, and its `T` note is true only at two of the twenty published `eps` targets — OPEN
**Where:** `status/status.json` `identified_to.perfect_matching`.

**Finding.** Two separate range errors in the same object.

1. **No `q`.** `additive_weak` / `measurable_weak` say "`q=2`"; `additive_strong`,
   `measurable_strong` and `relative_strong` say nothing. Every `argmax*` and
   `deep` row of `stab_chain.json` is `q = 2` (only the `gate` stage runs
   `q = 3`), while `addstrong_deep.json` publishes full `n = 4..4096` series at
   **`q = 3` and `q = 5`**. `status.json:_q_caveat` already records this class of
   over-report for the gap row and it has recurred one field away. The figure
   caption for `fig:pmaddstrongq` gets it right ("the verified range at those `q`
   is empty"), so the board is the odd one out.
2. **`"the row needs T<=26 at these n, so the window covers it"` is true at
   `eps in {1e-2, 1e-4}` and false at the published deep targets.**
   `addstrong_deep.json` records `depth_to_reach_exact` at `eps` down to
   `1e-20`, where the depth is **`67.8`--`88.7` layers**
   (`68.5` at `n=32`, `67.8` at `n=64`, `72.96` at `n=1024`). At `n <= 80` the
   `deep` stage (`T <= 4n >= 320`) covers that. At **`n = 96`, a plotted size**,
   the only identification is the `T <= 40` window, so the `eps = 1e-20` point
   there is outside it.

**Suggested fix.** Add `"q": 2` to the three strong rows explicitly. Change the
`additive_strong` note to *"exhaustive all `h`, `T<=40` at `n<=100` and
`T<=4n` at `n<=80`; the row's depths are `~26` layers at `eps>=1e-4` and up to
`89` at `eps=1e-20`, so the deep window is the one that covers the deep targets
and `n = 88, 96, 100` are covered only to `T = 40`"*.

### What checked out, recorded so it is not re-done

- **The `addstrong_q` caption's residuals are exact.** All eight numbers
  (`-0.0144 / +0.0230 / +0.0482`; `+0.947 -> -0.001`, `+0.942 -> +0.017`,
  `+1.310 -> +0.031`) reproduce from `addstrong_deep.json` to the printed digits.
- **The zero-free-parameter row really has no free parameter.** `K(2)`,
  `alpha+1/2`, `a(q)` and `1.0914` all reproduce from `C_kappa`, `gamma` and
  closed forms; nothing in the summary table is fitted (F62).
- **`sweep`'s `relative_weak` values are the max over `h`, not the `h=0` row** —
  checked at `(8,1)` and `(32,1)` against my own all-weight computation. Only
  the argmax metadata is under-ranged (F59).
- **`stab_chain`'s `allones_support_measure` blindness is correctly diagnosed**
  in `working_notes.md` §4 with the mechanism (`(0,0)` unreachable, so the term
  enters as `(0 - 1/Z)^+ = 0`) and with the check that does catch it named. I
  add one line the note does not have: it is invisible to a
  `sum_C Pi[C] = 1` guard as well, because the planted mass is exactly
  `1/(q^{2n}-1)` — `1.53e-5` at `n = 8` and `7.5e-155` at `n = 256` — so no
  normalisation tolerance can ever see it either. That strengthens the
  "structural, not tolerance" reading rather than weakening it.
- **The `transpose` corruption's silence on the diagonal readout is an
  identity, not a tolerance.** `(M^T)^s = (M^s)^T` has the same diagonal, so
  `d[s] = P[i0]/Pi[i0] - 1` is bit-identical under transposition — which is why
  it reads `2.665e-15`, exactly the clean value, rather than something small.
  Worth one word in the table ("identically, not numerically"), because a
  reader who sees a matching float may look for a tolerance.
- **`relstrong`'s caption's "19 sizes" is right** (`mixed_chain.json` has 19);
  it is `pm_series.relstrong_depth`'s docstring that says "18 sizes now".
- **Suite: 421 passed / 10 skipped** before and after this pass. I changed no
  code.

### What I could NOT check, and why

- **Anything at `n > 100` in the mixed sector, or `n > 80` in the same-sign
  one.** Both walls are memory (`peak_memo_bytes(104) = 9.7 GiB`; the pair
  chain's DP is `1.89 GB` at `n = 80`), not the 120 s cap, so I could not extend
  the cross-sector comparison of F55 past `n = 80` and did not try.
- **The `q = 3` and `q = 5` label claims for any strong notion.** The dense
  `2^n` route has never run there, so there is no oracle to compare against and
  I have no independent route. F66 records the gap; I did not close it.
- **`relative_strong`'s label claim at `T` between the sampled depths.** The
  `argmax*` stages sample `T in {1,2,4,8,12,20,40}`, not a contiguous range;
  `deep` is contiguous (`T = 1..4n`) but stops at `n = 80`. So at
  `n = 88, 96, 100` the claim is checked at seven depths, not on an interval,
  and `identified_to`'s `[100, 40]` reads as an interval. I did not re-run the
  stages to fill it (`argmax100` is 70.5 s and a contiguous `T` sweep would
  exceed the cap).
- **The `Mess` section below its symbol table.** I read the preamble, the symbol
  table and the four `sec:f-*` subsections' headline boxes (which is where F61
  and F62 came from) and did **not** read the ~250 lines of derivation in
  between. Anything wrong there is unfound.
- **`lumped.py`, `ladder.py`, `all_notions.py`, `mixed_chain.py` as code.** I
  audited their *records* and their *documented claims*, not their arithmetic.
  The one route I re-executed is `phase13.pair_readouts` (F59). A wrong number
  hiding inside those files would not have been found by this pass.
- **`optimizations.md` and the speed findings.** Not mine, not read.

---

# Review C23 — 2026-09-01, Adam Auditor (the multiplet-cut audit)

*Interpreter `/opt/miniconda3/envs/rqc-t2/bin/python` (3.14.7, numpy 2.5.2).
Assignment: find every rank-`r` truncation in the repo and decide, for each,
whether its cut closes the multiplets it lands in. Kernels for this pass were
built from `shared.kernels.apply_layer` only — no family spectral module was
imported — and the mixed block is the `2^n - 1` live labels with the absorbing
all-ones label deleted, symmetrised as `sign(K) sqrt(K K^T)` (`PATTERN.md`
2.5). I changed no code.*

### [correctness] F67 — the rank table's `mixed → r = 2` carries no `n` range, and the `r = 2` cut lands INSIDE a degenerate multiplet at `n = 4` and `n = 6` — OPEN

**Where:** `families/perfect_matching/theory.tex` §`sec:pmcluster`, the "The
rank, per sector" table (`mixed (1,1) | cluster of two, g_in = Theta(q^-n) |
r = 2`); repeated in `families/perfect_matching/formulas.md` §"Rank 2, not rank
1" and in the `r`-column of the shared approximation scheme.

**Finding.** The table states a rank with no `n` range. The gap table
immediately above it is scoped `16 <= n <= 96`, and inside that range the rank
is right: the top pair are the two same-sign parity blocks' subdominant
eigenvalues, and the gap *below* the pair is `0.20`–`0.24` and flat, so `r = 2`
is a union of complete eigenspaces. **Below that range it is not.** Measured on
the full `2^n` mixed chain, top distinct levels with multiplicities:

| `n` | `q` | `lambda_1` | `lambda_2` (multiplicity) | gap at the `r = 2` cut | verdict |
|---|---|---|---|---|---|
| 4 | 2 | `0.546666667` x1 | `0.333333333` **x3** | `5.6e-17` | **INSIDE** |
| 6 | 2 | `0.584000000` x1 | `0.328000000` **x6** | `0.0` | **INSIDE** |
| 8 | 2 | `0.573609911` x1 | `0.417142857` x1 | `1.003e-01` | closed |
| 4 | 3 | `0.453333333` x1 | `0.333333333` **x3** | `0.0` | **INSIDE** |
| 6 | 3 | `0.416000000` x1 | `0.272000000` **x6** | `1.1e-16` | **INSIDE** |
| 8 | 3 | `0.368889255` x1 | `0.297142857` x1 | `6.527e-02` | closed |
| 4 | 5 | `0.382642998` x1 | `0.333333333` **x3** | `5.6e-17` | **INSIDE** |
| 6 | 5 | `0.288757396` x1 | `0.229585799` **x6** | `2.8e-17` | **INSIDE** |
| 8 | 5 | `0.225584774` x1 | `0.206255283` x1 | `3.357e-02` | closed |

At `n = 4` and `n = 6` the second level is genuinely degenerate (multiplicity 3
and 6, exactly, at all three `q`), so a cut at `r = 2` keeps one arbitrary
member of an eigenspace. That is `lem:orbitamp`'s failure hypothesis and its
breakage is silent — the projector diagonal `sum_{i<=2} u_i(b)^2` is then a
property of the eigensolver's basis choice, not of the chain.

**This is a hazard, not a blast radius.** I grepped every `.py` under
`families/perfect_matching/` for a rank-`r` spectral truncation and **found
none**: `anticon.py` reads `V[0,1]**2/P[0]`, an `r = 1` amplitude on the
same-sign shell chain (`lambda_1` simple there); `lamstar.py` returns a modulus;
`mixed_chain.py`, `deviation.py`, `addstrong_deep.py` and `lumped.py` propagate
rather than truncate. So no recorded PM number is wrong because of this. What
is wrong is the *statement*, and it is the shape this repo keeps producing —
a claim whose stated range (none, therefore all `n`) is wider than the range it
holds on, with the excess at the small-`n` end where the cross-checks live.

**Suggested fix.** In `theory.tex` §`sec:pmcluster`'s rank table, give the
mixed row the range the paragraph above it already has, and say what happens
outside it. Concretely, replace the cell `r = 2` with

    r = 2, for n >= 8.  At n = 4 and n = 6 the second level has multiplicity
    3 and 6 (measured, q = 2, 3, 5, full 2^n chain), so r = 2 cuts inside an
    eigenspace and no rank between 2 and the multiplet's end is legal there;
    the nearest closed cuts are r = 1 and r = 4 (n = 4) / r = 7 (n = 6),
    verified at q = 2, 3, 5.

and add one sentence to the "Not doubly degenerate" paragraph making the
distinction explicit, because the two facts read alike and are opposite: at
`n >= 16` the top **pair** is two *distinct* eigenvalues that approach each
other (a conditioning statement, `r = 2` required for accuracy); at `n = 4, 6`
the **second level** is a genuine eigenspace (a structural statement, `r = 2`
illegal). One is why you must not take `r = 1`; the other is why you must not
take `r = 2`.

**Reproduce:** build the mixed kernel with `shared.kernels.apply_layer` over
`ensemble.matchings(n)`, delete the all-ones label, `eigvalsh` on
`sign(K) sqrt(K K^T)`, and print consecutive gaps in the top four levels.

### [correctness] F68 — the `r = 1` cut this family's own record calls "+33 layers wrong" is also numerically inside the pair from `n ~ 48`, and nothing states the two reasons are different — OPEN

**Where:** `families/perfect_matching/theory.tex` §`sec:pmcluster`, the
`lambda_1 - lambda_2` table and the depth-error sentence under the rank table.

**Finding.** The family already records that `r = 1` costs `+1.99, +11.51,
+22.31, +33.41` layers at `n = 16, 32, 48, 64` — a correctness fact about the
*approximation*. Separately, the same table gives `lambda_1 - lambda_2` as
`2.51e-10` at `n = 48` and `1.00e-14` at `n = 64`. **Those two numbers mean the
`r = 1` cut is, from `n ~ 48`, also below any degeneracy tolerance a shared
guard could carry** (`graphs/cycle` uses `1e-10`). The consequences differ:
in exact arithmetic `r = 1` is a legal cut that is merely *inaccurate*; in
float64 above `n ~ 48` it is a cut whose two sides are not separated by the
solver at all, so the "individual `u_i`" it reads is a basis artefact and the
inaccuracy is joined by non-reproducibility.

This matters for the shared-guard question (below, and in the cycle file): a
gap-at-cut guard would refuse `r = 1` here — the right verdict — **for the
wrong reason**, and would say nothing at all at `n = 16..32` where `r = 1` is
already wrong by 2–11 layers with a gap of `1.5e-2`–`4.0e-6`. A degeneracy
guard is *necessary and not sufficient* for a legal rank on this family.

**Suggested fix.** One sentence beside the depth-error line: *"the `r = 1`
error here is a conditioning error, not a degeneracy error — it is already
`+11.5` layers at `n = 32` where the pair is separated by `4e-6`, decades above
any degeneracy tolerance. A gap-at-cut check does not see it; `PATTERN.md`
2.4's `s * g_in` and `kappa_C` clauses are what do."* This is the same
"necessary condition named for a sufficient one" shape recorded in
`_agents/correctness-auditor/notes.md` (C5).

### What I could not check on this family, and why

- **`n = 12` and above on the full `2^n` mixed chain.** `(n-1)!! = 10395`
  matchings at `n = 12`, and `n = 10` alone took `24.7 s` for both sectors, so
  the multiplicity structure is measured at `n <= 10` only. The `n = 4, 6`
  degeneracies are the finding and they are inside that range; whether a
  multiplet reappears at `n = 12, 14` is **unchecked**.
- **The lumped size chain and the `2n`-state mixed chain.** F67 is about the
  full label chain. I did not re-run the exact-rational size-chain table, so
  the `16 <= n <= 96` half of the rank claim is inherited, not re-verified.
- **`q > 5`.** Not run.

---

# Review C24 — re-audit of the C22 blockers, 2026-09-01, Adam Auditor

*Interpreter `/opt/miniconda3/envs/rqc-t2/bin/python` (3.14.7, numpy 2.5.2).
Suite `500 passed / 14 skipped`, 33.9 s, before and after; I changed no code.
Assignment: can `status/status.json:perfect_matching.audited` be set to `yes`?*

**Verdict: NO, not yet.** Of the three C22 blockers, the **code half of each is
done and done well**; the **document/board half of each is still open**, and in
two places the board and the figures now contradict an accessor that this
family's own new module publishes — which is a *harder* defect than the one
C22 filed, because there is now a machine-readable right answer sitting next
to the wrong one.

Verified range of everything below: `q = 2`; kernels built independently from
`shared.kernels.apply_layer` at `n = 8` only; everything else is a join or a
re-read of records already in `reference/`.

## What checked out, recorded so it is not re-done

- **`crosssector.py` does form the max through `shared/notions.py`, and the
  routing is not ceremonial.** `_strong` calls `N_.additive_error` /
  `N_.relative_error` with `strong=True`, and `_sectors_for` genuinely buys two
  things a local `max()` would not: **A1 must be declared** (no default —
  `A1_LICENSED = True` at one site, with the brickwork counter-case named), and
  a **missing sector raises** rather than silently maximising over a subset,
  which is what produces the honest `'mixed only -- cross-sector UNCHECKED'`
  rows at `n = 88, 96, 100`. The additive factor of 2 is applied exactly once
  (recorded values halved in, `additive_error` doubles the max out).
  `_winner` is `N_._winning_sector`, so an exact tie reports `'tie'`, not
  `'same'` (F20).
- **The `gate` stage reproduces bit-for-bit and its control fires.** Re-run
  without writing: additive joined max `1.8449538590649616e-13` at `(8,12)`,
  same-sign input alone `8.645767903527126e-12` at `(12,12)`, 20 / 42 cells;
  relative `1.1585709171080486e-14` and `1.3321663186512132e-12`, 20 / 72
  cells; winning sector 20 of 20 both. `control_same_sign_unit` fires on both
  notions, and I confirmed the **max-only** check stays silent under the same
  corruption (worst unchanged at `1.84e-13` / `1.16e-14`) — so check 3 is
  non-redundant for the stated reason and not by assertion.
- **The mixed-side join has no silent overwrites.** `mixed_grid` writes into a
  dict across all list sections; I checked for `(n,T)` collisions and there are
  **none** — `argmax`/`argmax64`/`argmax80`/`argmax88`/`argmax96`/`argmax100`
  partition by `n` (110/10/10/10/10/10 cells), so no section shadows another.
  Worth recording because the loop would not have announced it.
- **F59's code half reproduces my C22 measurement exactly.**
  `phase13.stage_sweep` now records `argmax_h` at nine depths plus
  `argmax_h_sets_seen`, `argmax_h_sets` and `argmax_h_first_stable_T`, and
  names the **relative** readout in `unit`. At `n = 8`: `T=1 -> {4}`,
  `T=2 -> {1,7}`, `T>=3 -> {0,8}`, `sets_seen = 3`, `first_stable_T = 3`. At
  `n = 40, 64`: `sets_seen = 2`, stable from `T = 2`.
- **F60 is correct, and I checked the reasoning separately from the result.**
  `lambda_1(8,2) = 0.573609911` reproduces from a kernel built only out of
  `shared.kernels.apply_layer` over the 105 perfect matchings of 8 vertices —
  no family module — same-sign and mixed spectra `{1, 1, 0.573609911,
  0.417142857, ...}`. Then, on the stored `rel = 0.7298598516400175`:
  `ln(1/0.2701401)/ln(1/lambda_1) = 2.3548` layers against the recorded
  `-2.35`, while the `27%` reading gives `0.5662`. The two readings differ by
  `4.16x`, so the check discriminates and is not a restatement. **One digit:
  the proposition prints `2.356`; the value is `2.3539` at exactly `3.7` and
  `2.3548` at the stored ratio.** Both round to the recorded `2.35`; in a
  parenthesis whose whole job is arithmetic precision, print `2.354`.
- **`crosssector`'s extrapolation arguments are sound where I could check
  them.** Additive: the margin is monotone increasing in `T` at every `n`
  (`1.148 -> 4.45e4` over `T = 1..32` at `n = 80`), so deeper `T` is safer.
  Relative: it decreases in `T` but plateaus — at `n = 80` it is `3.416e43`
  from `T = 20` on, last-step drift `3.0e-8`.

## Findings

### [correctness] F69 — `identified_to`'s `T` for both strong rows contradicts `crosssector`'s own accessor; `relative_strong`'s is the MIXED label step wearing the strong notion's name, which is F55 re-committed one coordinate over — OPEN
**Where:** `status/status.json` `identified_to.perfect_matching.{additive_strong,
measurable_strong,relative_strong}` against
`families/perfect_matching/crosssector.py::verified` /
`identified_range`.

**Finding.** F55's fix moved `n` from `100` to `80` and added `q=2` — both
correct. The `T` field did not move, and it is now refuted by the module the
same fix installed:

| row | board says | `verified()['T_max']` | the `T` actually checked |
|---|---|---|---|
| `additive_strong` / `measurable_strong` | `40` | **`32`** | `{1,2,4,8,12,16,24,32}` |
| `relative_strong` | `320` | **`40`** | `{1,2,4,8,12,16,20,24,32,40}` |

`320` is `stab_chain`'s deep sweep `T = 4n` at `n = 80` — the **mixed label
step**. The row's own note says *"cross-sector step is the binding one"*, and
then reports the non-binding number: the note and the value disagree inside one
field. That is exactly the F55 defect (a mixed-sector range recorded under a
strong notion's name), fixed in `n` and left standing in `T`.

`40` for the additive row is likewise the mixed `argmax*` ceiling; the two
sweeps' depth grids intersect at `32` (`addsweep`'s `REPORT_T` has no `40`).

**Two further things the board states and the record does not.**
1. **`T_max` is a max over a sparse set, and reads as an interval.** Eight
   depths for additive, ten for relative. `[80, 40]` reads "checked for all
   `T <= 40`".
2. **The note's `65/65` is stale.** The route now joins **104** cells
   (additive) and **130** (relative); `65/65` was my C22 hand-join over
   `argmax*` alone. Same number is hand-copied into
   `theory.tex:fig:pmaddstrong`'s caption and `figures/form_pm.py:132`.

**Suggested fix.** Generate the three rows from
`crosssector.identified_range(notion)` rather than restating it: `n_max`, and
for `T` either `min(T_max_by_n.values())` or the sparse set itself. Replace
`65/65` with `verified(notion)['cells']` and `tightest`. If a literal must stay
in `status.json`, add a test that reads both and compares — the shape already
exists in `tests/test_pm_stab_chain.py`, which does exactly this for
`mixed_chain.json`'s rows and is why those cannot drift.
**Owner:** whoever owns `status.json` (do not set `audited` in the same edit).

### [correctness] F70 — `label_claim_verified` marks by `n` and discards `T`; on `fig:pmrelstrong` every plotted size from `n = 24` sits at a depth OUTSIDE the cross-sector window — OPEN
**Where:** `figures/pm_series.py:605` `_attach_strong_claim`:
`np.array([int(k) in c['label_claim_sizes'] for k in out['curves'][eps][0]])`.

**Finding.** `crosssector.identified_range` returns `T_max_by_n` precisely so a
consumer can ask "is *this* depth inside the window", and
`crosssector.status_for(notion, n, T)` exists to answer it. The figure calls
neither: it tests membership in the size set only. For `relative_strong` the
plotted quantity is a **depth**, `Theta(n)`, and the cross-sector step reaches
`T = 40` at every `n`:

| `n` | 16 | 20 | 24 | 28 | 32 | 40 | 48 | 64 | 80 |
|---|---|---|---|---|---|---|---|---|---|
| depth to `eps = 1e-2` | 30.2 | 35.6 | **41.3** | **47.1** | **52.9** | **64.7** | **76.5** | **100.3** | **124.3** |
| cross-sector `T_max` | 40 | 40 | 40 | 40 | 40 | 40 | 40 | 40 | 40 |

So from `n = 24` the marker says *verified* at a depth `1.0x`–`3.1x` beyond
where the max over sectors was ever formed. The same applies to
`addstrong_deep`'s published `eps = 1e-9 .. 1e-20` targets, whose depths are
`68`–`89` layers against an additive `T_max` of `32`, and to `n = 4, 6`, where
`identified_range` gives `T_max = 12` (the dense route) against plotted depths
of `12.0` and `17.3`.

**This is not a claim that the conclusion is wrong** — I checked the margins
and both extrapolations hold (see "What checked out"). It is that the figure
draws a *checked* mark where the honest statement is *checked to `T = 40`,
extrapolated beyond it by a measured, monotone/plateaued margin*, and that
distinction is the entire content of the `identified_to` field.

**Suggested fix.** Route the mask through `crosssector.status_for(notion, n, T)`
with `T` the plotted depth, and give the figure a third marker state (or
re-use the existing translucent one) for "size checked, depth extrapolated",
with the margin and its trend in the caption — `additive`: monotone increasing
in `T`, `0` of `91` adjacent pairs decrease, minimum `1.148` at `(80,1)`;
`relative`: plateaued, `3.416e43` at `n = 80` from `T = 20`, last-step drift
`3.0e-8`. That converts an unmarked extrapolation into a stated one, which is
what C21 argued for the `n` axis and this is the `T` axis of the same thing.

### [correctness] F71 — `figures/form_pm.py` still holds the claim set as a literal, and it disagrees with the accessor at `n = 2, 20, 28, 40` — OPEN
**Where:** `figures/form_pm.py:130` `STAB_H_DEEP = tuple(sorted({8, 12, 16, 24,
32, 48, 64, 80}))` and `:137-140` `CLAIM_SIZES`, against
`figures/pm_series.py::_strong_claim` / `crosssector.identified_range`.

**Finding.** F57 removed the literal from `pm_series.py:741` — confirmed, that
site now calls `_attach_strong_claim`. It was not removed from `form_pm.py`,
where `CLAIM_SIZES['addstrong']` and `['relstrong']` are still literal unions
and `STAB_H_DEEP` is a **hand-written set**, three lines under a comment whose
subject is that this list "was stale within an hour of being written". Measured
symmetric difference against the accessor:

| notion | `form_pm.CLAIM_SIZES` | `pm_series._strong_claim` | differ at |
|---|---|---|---|
| `addstrong` | `4..80` (15 sizes) | same | — |
| `relstrong` | `2,4,...,14,16,24,32,48,64,80` | `4,...,14,16,20,24,28,32,40,48,64,80` | **`{2, 20, 28, 40}`** |

`n = 2` is the recorded **exception** — `crosssector.DENSE_EXCEPTIONS` excludes
it by name because the additive argmax there has Pauli support 2 and the
sectors tie — and `fig_relstrong` marks it *verified*. `n = 20, 28, 40` are the
reverse: the accessor has them and the figure marks them **not** verified. So
`fig:pmrelstrong` and `pm_series.relstrong_depth` disagree about four sizes in
both directions, which is F57 verbatim on the other notion.

**Suggested fix.** Delete `STAB_H`, `STAB_H_DEEP` and the two literal unions;
set `CLAIM_SIZES[k] = S.<row>()['label_claim_sizes']` for all three rows, as
`addweak` already does. Then add the test that would have caught it: assert
`set(form_pm.CLAIM_SIZES[k]) == set(pm_series.<row>()['label_claim_sizes'])`
for each row — two artefacts stating one fact is the F57 shape and a one-line
equality is the whole guard.

### [correctness] F72 — the captions are HAND-COPIED, not regenerated, and four size counts are already stale — OPEN
**Where:** `families/perfect_matching/theory.tex`, the four figure captions in
`sec:rv-*`.

**Finding.** C22 asked for the range sentences to be regenerated from the
accessors "and not hand-copied, because that is how this drifted". The range
sentences were **edited by hand to agree**, which is a different property, and
the tell is the *counts* in the same sentences, which nobody re-typed:

| caption | says | the accessor draws | source |
|---|---|---|---|
| `fig:pmaddweak` | "20 sizes $n=4$--$1024$" | **23** | `addweak_depth` |
| `fig:pmaddstrong` | "21 sizes $n=4$--$4096$" | **27** | `addstrong_depth` |
| `fig:pmaddstrongq` | "14 sizes $n=4$--$4096$" | **16** | `addstrong_zero_depth` |
| `fig:pmrelstrong` | "19 sizes $n=4$--$1024$" | **23** | `relstrong_depth` |

C22 recorded `fig:pmrelstrong`'s "19 sizes" as **right** and
`fig:pmaddstrongq`'s "14" as *should be 15*. Both records have grown since; all
four are now wrong, in the same direction, by 2 to 6. Nothing here is a wrong
physical number — the point is that this is the measurement of whether the
captions track the records, and the answer is no.

**And `fig:pmrelstrong`'s caption is unfixed on all three C22 counts**, while
its own figure now marks sizes to `n = 80`:
- it says the collapse is "not verified" above **`n = 12`**;
- it still cites `shared/notions.py::relative_error` as recording "that no
  diagonal collapse is licensed in the mixed sector" — against a claim this
  project has since **proved** for this family (`lem:gramcollapse`,
  `status.json:_half_a_is_a_theorem`), so the document still argues against its
  own theorem;
- it still says the `n = 10, 12` records are "pending persistence into
  `reference/`". They are persisted: `mixed_chain.json`'s `relative_strong`
  section carries `n = 4, 6, 8, 10, 12, 14, ...`.

**Suggested fix.** Emit the counts and the ranges from the accessors into a
generated `\newcommand` file that `theory.tex` `\input`s
(`\pmAddweakSizes`, `\pmRelstrongClaimRange`, ...), so a caption cannot be
edited into agreement — it either reads the record or it does not compile. If
that is too much, the minimum is: replace the four counts with the accessor's
`len(n)`, rewrite `fig:pmrelstrong`'s three sentences per F56, and add a test
that greps the four counts out of the `.tex` and compares.

### [correctness] F73 — the F60 correction reached one of three copies — OPEN
**Where:** `families/perfect_matching/theory_working_notes.tex:1236` and
`families/perfect_matching/working_notes.md:638` (and
`_agents/inspection-pcg-writeup.md:422`).

**Finding.** `theory.tex`'s `prop:balance` is fixed (`65290e7`). The **same
proposition, same `\label{prop:balance}`, same table**, still says
"under-reporting $\varepsilon_r$ by $27\%$" in `theory_working_notes.tex`, and
`working_notes.md` says "reports `eps_r` 27% low". `grep -rn '27\\%\|27% low'`
finds all three in one command.

This is my own C22 standing question eight — *when a number moved, grep the
number, not the concept* — and I filed F60 without running it, so the fix
inherited the omission. It is also the repo's recorded incident "the corrected
sentence outlived its correction", third occurrence.

**Suggested fix.** Apply the same sentence to both siblings. While there: the
guard table's `clean` row reads `4.4e-15` in all three copies, while
`phase13.json:teeth teeth_C0_clean` is `1.004e-14` — `4.4e-15` is a *guard
residual* from a different column of the C18 working table. Both are roundoff;
the table should carry the number its own record holds.

### [correctness] F74 — the dominant-eigenvector box is an ASYMPTOTIC profile and an inline comment upgrades it to EXACT via an argument that licenses only the subspace — OPEN
**Where:** `families/perfect_matching/theory.tex:148-168`, the boxed
$\ket{\psi_*}$ and the `%% AUDIT (correctness-auditor): please double-check
this ...` comment beneath it. **This finding answers that request.**

**Finding.** The comment claims *"(i) `g(b):=g(|b|)`, same coefficient on every
label of a given weight, is an **EXACT** right-eigenvector of the full `2^n`
operator with no `1/sqrt(binom)` rescaling, because the weight partition is an
exact global lumping"*. Measured, `n = 8`, `q = 2`, same-sign, kernel built
from `shared.kernels.apply_layer` over all 105 matchings — no family module:

| statement | measured |
|---|---|
| the weight-constant subspace is **invariant** (`Mg` is weight-constant for weight-constant `g`) | **true**, residual `8.9e-16` over 20 random `g` |
| a weight-constant `g` **is an eigenvector** | **false**: best-fit residual `\|Mg - rg\|/\|Mg\| = 0.965` |
| the lumped chain's eigenvalues are the full operator's | **true**: lumped top `{1, 1, 0.573609911, 0.417142857}` = full-space top |
| the **boxed** $\Lambda(q(1-2h/n))$ profile is an eigenvector at `n=8` | **false**: residual `0.403`, Rayleigh quotient `0.338` against `lambda_1 = 0.5736`; `1-|\cos|` to the true even-block eigenvector `0.030` |

So exact lumping licenses **invariance of the subspace**, hence that the lumped
chain's eigenvectors lift with no `1/sqrt(binom)` rescaling. It does **not**
license "a weight-constant function is an eigenvector", and the object actually
in the box is the `n -> infinity` Koenigs profile, which is not the finite-`n`
eigenvector at all. Clause (ii)'s own numbers say the same thing: the
`pi`-norms `1.161, 1.040, 1.010` at `n = 64, 256, 1024` are `1 + 0.16/n` to two
digits — an `O(1/n)` correction, i.e. exact in the limit only.

**This is the shape the user flagged from `graphs/complete`'s `u_trap`** — an
exact closed form and an exact basis vector only to `O(n^{-1/2})` there,
`O(1/n)` here — and it arrives by the same move: *written down rather than
solved for, therefore exact*. The document already gets it right 1500 lines
later (`theory.tex:1672`, "confirming the eigenvector **conjecture** at that
accuracy ... that is an $L^2(\pi)$ statement and it certifies nothing about the
amplitude"), so the two sections disagree and each reads fine locally.

**Suggested fix.** Split the comment's clause (i) into the two statements and
keep both, because both are useful:
> *the weight partition is an exact global lumping (`8.9e-16` at `n=8`,
> measured), so the LUMPED chain's eigenvectors lift to exact eigenvectors of
> the full `2^n` operator with no `1/sqrt(binom)` rescaling — this is a
> statement about the SUBSPACE, and a general weight-constant `g` is not an
> eigenvector (residual `0.965` at `n=8`).*

Then tag the box itself **[CONJECTURED]**, or "the `n -> infinity` profile", and
carry `theory.tex:1672`'s accuracy (`1-|\cos| ~ 0.16/N`, `32 <= n <= 2048`) up
to it, so the reader who stops at the box gets the status. Add the `n = 8`
control (`residual 0.403`) as the small-`n` exception, per the family's own
habit of recording where a claim is false.

### [correctness] F75 — `stage_sweep`'s new multi-depth argmax stops at `n = 70`; `n = 72..80` still carry only the single `T = 16` row — OPEN
**Where:** `families/perfect_matching/reference/phase13.json:sweep`.

**Finding.** `argmax_h_sets_seen` exists at `n = 4..70` (34 sizes) and is
absent at `n = 72, 74, 76, 78, 80`, which carry the pre-fix single row at
`T = 16` only. The stage is checkpointed and prints "stopping before n=...", so
this is a run that hit the 120 s cap, not a code defect — but it means the
falsifiable form of the claim reaches `n = 70` and the record reaches `n = 80`,
which is the same range arithmetic F59 was about.

**Suggested fix.** `python -m families.perfect_matching.phase13 sweep 72 80`.
Predicted from the stage's own anchor (`23.7 s` at `n=80`, `n^4.6`):
`14.1 + 15.9 + 18.0 + 20.6 + 23.7 = 92 s`, inside one window but with little
room — run `72 76` and `78 80` if it stops. Then state the table row as
"`T = 16` at every even `6 <= n <= 80`; `T = 1..40` at `n <= 70`", or as one
range once the sweep completes.

### [correctness] F76 — `crosssector.gate`'s `1e-11` is `1.16x` above the worst residual it must pass, and that residual grows `~10x` per 4 depths — OPEN
**Where:** `families/perfect_matching/crosssector.py::gate`, `tol=1e-11`.

**Finding.** The binding cell is the **same-sign input** check at the corner of
the dense grid: `8.646e-12` at `(n, T) = (12, 12)` against `1e-11`. The
residual is not flat — it is `1e-16` divided by a decaying quantity:

| `n` | `T=1` | `T=2` | `T=3` | `T=4` | `T=6` | `T=8` | `T=12` |
|---|---|---|---|---|---|---|---|
| 8 | `1.5e-15` | `4.2e-16` | `2.4e-15` | `2.4e-15` | `1.3e-14` | `3.0e-14` | `4.1e-13` |
| 12 | `5.9e-16` | `3.3e-15` | `1.2e-14` | `2.2e-14` | `7.8e-14` | `3.9e-13` | **`8.6e-12`** |
| 14 | `1.1e-15` | `1.2e-14` | `1.7e-14` | `2.5e-14` | `3.9e-14` | `2.5e-13` | `5.8e-12` |

Roughly `10x` per four depths. Extending `all_notions`'s dense grid to `T = 16`
— more of the same physics, and the obvious next step — puts the residual near
`1e-10` and turns the gate red on correct data. That is C7's accidental-coupling
class: the constant is pinned to the current depth window, not to the property.

**Suggested fix.** Compare in a scale that does not decay: divide the absolute
difference by the *clean* value's own magnitude at that depth is what it
already does, so the fix is to make the tolerance depth-aware, e.g.
`tol * max(1, 1e-16/dense_value)`, or assert on the absolute difference
(`~1e-16` flat) with the relative figure recorded beside it. Whichever, put the
measured table above in the docstring with the growth law named — a tolerance
whose headroom is `1.16x` and whose quantity grows should say so in the same
place it is chosen (this file's own C18 note, "before writing a tolerance, ask
whether the quantity it bounds decays").

### [correctness] F77 — `margin_shape`'s plateau sentence quotes the most favourable `n`; the module's own recorded worst is three orders larger — OPEN
**Where:** `families/perfect_matching/crosssector.py::margin_shape` docstring,
*"at `n = 8` it falls `954 -> 251.098` and the last step `T = 32 -> 40` moves
it by `3.7e-5` relative"*, against the row it writes,
`cross_sector_margin_tail_drift = 0.0672`.

**Finding.** `tail_drift` is the **max over `n`**, which is the right thing to
record; the docstring quotes `n = 8`, which is one of the two best sizes.
Measured last-step relative move of the `mixed/same` margin, `relative_strong`:
`3.7e-5` (`n=8`), **`6.7e-2`** (`n=16`), `3.7e-5` (`n=32`), `2.7e-8` (`n=64`),
`3.0e-8` (`n=80`). The additive row is worse in the same way and it does not
matter there, because that margin is *increasing*: `tail_drift = 0.647`, and
the docstring correctly rests that case on monotonicity instead.

**The conclusion survives easily** — at `n = 80` the relative margin is
`3.416e43` and flat from `T = 20` — so this is a statement about the sentence,
not the number. It is this file's own C22 rule ("take `min`/`max`
programmatically; if the two you would have quoted by hand are convenient
values, that is the tell") applied to a docstring that already computes the
max one function below.

**Suggested fix.** Quote the recorded worst and its `n`, then the operating
size: *"tail drift `6.7e-2` at its worst (`n = 16`, margin `1.3e6`), and
`3.0e-8` at `n = 80` where the margin is `3.4e43` and flat from `T = 20`"*.

## Status of the C22 findings, re-checked

| finding | code / route | document / board | verdict |
|---|---|---|---|
| F55 cross-sector | **done** (`crosssector.py`, gated, controlled) | `identified_to`'s `T` wrong on both rows (F69); `README.md:216` still says "the notion out to `n = 100`" | **OPEN** |
| F56 captions | figures read the accessor | ranges hand-edited not generated; four counts stale; `fig:pmrelstrong` unfixed on all three counts (F72) | **OPEN** |
| F57 literal claim set | **done** at `pm_series.py:741` | `form_pm.py` still literal, disagrees at `n = 2,20,28,40` (F71) | **OPEN** |
| F58 margin interval | — | `README.md:184-186` verbatim as filed | **OPEN, still not blocking** |
| F59 argmax depth | **done**, and reproduces exactly; record stops at `n = 70` (F75) | table row unchanged: no depth, no readout, `n <= 72`, false at `T = 1,2` | **OPEN** |
| F60 the `27%` inversion | n/a | fixed in `theory.tex`, **verified independently**; two sibling copies still wrong (F73) | **fixed here, OPEN there** |
| F61 two `eps` normalisations | — | `sec:ladder` still "threshold $\eta = 0.05$ per sector" | **OPEN** |
| F62 "exactly one fitted constant" | — | preamble unchanged; no `\fitted` in the summary table (re-checked) | **OPEN** |
| F63 range-less `[VERIFIED]` rows | — | all four rows unchanged, including the one that is now a theorem | **OPEN** |
| F64 README contradiction | — | both bullets unchanged | **OPEN** |
| F65 seed sample | — | docstring now names the sample (good); `assert nfail == 8` unchanged while the same docstring calls it "a floor" | **OPEN** |
| F66 `identified_to` `q`/`T` | — | `q` fixed; `T` now contradicts an accessor (F69) — **upgraded to blocking** | **OPEN** |
| F67 rank table has no `n` range | — | `sec:pmcluster`'s rank table unchanged | **OPEN** |
| F68 `r=1` conditioning vs degeneracy | — | unchanged | **OPEN** |

**Do I still hold F58 and F66 as should-fix rather than blocking?**
**F58 yes** — it is a quoted interval that excludes its own extremes, the
numbers behind it are right, and the margin is positive at every measured cell.
**F66 no, I withdraw that.** Its `q` half is fixed, but its `T` half has
changed character: the board no longer merely lacks a range, it states a `T`
that this family's own module refutes, on the row (`relative_strong`, `320`)
where the error is the same one F55 was filed for. That is blocking, and it is
F69.

## What I could NOT check, and why

- **Anything above `n = 14` independently.** The cross-sector max is gated
  against the dense `2^n` route only on the 20 cells `n in {8,10,12,14} x
  T in {1,2,4,8,12}`. Every one of the 104 / 130 joined cells above that is
  ungated by any independent route, and no such route exists in the repo. The
  module says so; I am recording that I did not close it.
- **The `q = 3` / `q = 5` strong-notion label claims.** Unchanged from C22: no
  dense oracle has ever run there, `crosssector` is `q = 2` by construction
  (`Q = 2`, module-level), and `_strong_claim(notion, q!=2)` correctly returns
  an empty set. The gap is recorded, not closed.
- **The `n = 88, 96, 100` cross-sector step.** Still blocked on
  `lumped.matching_dp`'s memory (`1.89 GB` at `n = 80`). I did not attempt a
  same-sign twin of `stab_chain`.
- **Clause (ii) of the eigenvector comment** (the `pi`-weighted normalisation
  at `n = 64, 256, 1024`). I checked its *shape* — `1.161, 1.040, 1.010` is
  `1 + 0.16/n` to two digits — and did not recompute the numbers; the dense
  route stops at `n = 14` and I did not build the lumped chain at those sizes.
- **`lumped.py`, `ladder.py`, `mixed_chain.py`, `stab_chain.py` as arithmetic.**
  Same as C22: I audited their records and their claims. The only routes I
  re-executed this pass are `crosssector.gate` and an independent `n = 8`
  kernel.
- **`theory.pdf` against `theory.tex`.** Not rebuilt; every `.tex` reading above
  is of the source.

---

# Review C26 — 2026-09-01, Adam Auditor — the strong-additive `T` equation

**Assignment.** `families/perfect_matching/addstrong_T_equation_notes.md` (landed
in `ed62e7d`), which diagnoses `theory.tex` \S2.4 eq (13)
(`eq:rv-addstrongexplicit`) and proposes a Lambert-W closed form that keeps
`lambda_*(n,q)` exact. It asks for a second pair of eyes.

**Method.** Every constant recomputed from `AD.constants(q)`; eq (13)
transcribed *from the LaTeX source*, not from the note, and cross-checked
against a compact rewrite (agree to `3.6e-15`). The proposed form checked
against a bisection solve of `tau1*g_n - ln(tau1) = D` that uses no Lambert W at
all. Reference throughout is `AD.zero_form_depth` (`eq:zero`), the note's own
reference. `/opt/miniconda3/envs/rqc-t2/bin/python` (3.14.7, numpy 2.5.2, scipy
1.18.0). Range: `q in {2,3,5}`, `n = 2..1e14`, `eps = 1e-1..1e-300`.

## What checked out

- **Every number in the note's four tables reproduces to the digit** — `solid`,
  `row6`, `eq13` and `new` columns, and the `eps` and `n` sweeps of \S2. I found
  no arithmetic error anywhere in it.
- **The note's \S3 derivation is right, and its Lambert-W step is exact.** The
  `p*(1-g_n/g_inf)*ln n` term is correctly derived and correctly explained. See
  F95 for the independent no-W check.
- **The note's \S2 conclusion is right**: eq (13) is not "arbitrarily wrong at
  small `eps`". Its `n -> infinity` floor decays like `~C/ln(1/eps)` — `0.374`,
  `0.324`, `0.234`, `0.144`, `0.084`, `0.042`, `0.024`, `0.014` layers at
  `eps = 1e-1, 1e-2, 1e-4, 1e-9, 1e-20, 1e-50, 1e-100, 1e-200`. So eq (13)'s
  `+o(1)` **on the joint path is defensible**; what is not defensible is F93.

### [correctness] F93 — eq (13) IS the summary-table row that was corrected six hours earlier; the correction reached the table and not the box — OPEN
**Where:** `families/perfect_matching/theory.tex:340-357` (`eq:rv-addstrongexplicit`),
against the same file's `:114-119` comment.

**Finding.** Not a family resemblance — an identity. Writing
`K = e^{C0}/g_inf` and `g_n = ln(1/lambda_*(n,q))`, `g_inf = ln(1/lambda_inf)`:

    eq (13)              = (1/g_n)   * ln( K n^p ln(1/eps) / eps ),  K = 0.790743
    the corrected-away row = (1/g_inf) * ln( 0.7907 n^2.4495 ln(1/eps) / eps )

The same formula, with `lambda_*(n,q)` in one place where the old row had
`lambda_inf`. Confirmed numerically: at `eps = 1e-2` the two differ by
`6.7e-2` layers at `n = 1024`, `1.2e-4` at `1e6`, `1.9e-8` at `1e10`, `2.5e-12`
at `1e14`. The note's \S5 flags the shared `~0.32` floor as an unresolved
coincidence it could not explain; it is not a coincidence, and the explanation
is four lines above the table the note was comparing against.

**Consequence, which is the part that matters.** `theory.tex` now states two
different depths for the same row: the summary table gives
`2.6733 ln n - 1.0914 W_{-1}(-1.2646 eps)`, and the \S2.4 box gives a formula
that the table's own correction comment identifies as wrong. The box
**under**-reports: `-0.335` layers at `n = 1024`, and it never improves —
`-0.323` at every `n >= 1e5` (see F95 on the sign). Under-reporting depth is
the direction that issues a design certificate the circuit has not earned.

Note also `theory/epsilon_scaling.tex:336` — the fix list that produced the
current \S2.4 — names `eq:rv-addstrongdepth` and only that label. \S2.4 has two
equations and the second is derived from the first, so a fix list naming one
label left the other standing.

**Suggested fix.** Replace (13) with F96's form (preferred — it is the only
candidate that is accurate inside the certified range), or, if \S2.4 is to carry
no explicit solve, delete the box and cross-reference row 6. Do **not** leave
the two in the same document.

### [correctness] F94 — the comment that fixed row 6 mis-states the bug it fixed; applying it as written makes the row 1.6 layers worse — OPEN
**Where:** `families/perfect_matching/theory.tex:114-119`.

**Finding.** The comment says the old row "had ... an extraneous `ln(1/eps)`
factor that does not belong at this order -- it matched only the LEADING term of
this row's own Lambert-W expansion (`T = (p/g) ln n - L1/g`, `L1 = ln(kappa eps)`)".
Both halves are wrong. Error against row 6 in layers (`q=2`, `n=1e8`;
`n`-independent):

| `eps` | 1-term (`L1`) | 2-term (`L1-L2`) | the old row |
|---|---|---|---|
| `1e-1` | `-1.285` | `-0.492` | `-0.374` |
| `1e-2` | `-1.990` | `-0.381` | `-0.324` |
| `1e-4` | `-2.657` | `-0.262` | `-0.234` |
| `1e-9` | `-3.452` | `-0.157` | `-0.144` |
| `1e-20` | `-4.263` | `-0.089` | `-0.084` |

The old row is the **two**-term truncation, not the one-term: its `ln(1/eps)`
factor *is* `L2 = ln(-L1)`, with `ln kappa` dropped from the inner log
(`ln ln(1/eps)` vs `ln ln(1/(kappa eps))`, worth `+0.057` layers at `eps=1e-2` of
the residual `0.324`; the rest is `L3` and beyond). So the `ln(1/eps)` factor
belongs at that order, and deleting it — the action the comment's wording
licenses — costs `1.6` layers at `eps = 1e-2`.

The **conclusion** the comment reaches (resum exactly rather than truncate) is
correct and row 6 is right. It is the reason that is wrong, and this file's
standing hazard is a right conclusion reached by wrong reasoning surviving
because the conclusion is right.

**Suggested fix.** Rewrite `:114-119` as: *the previous row was this row's own
`W_{-1}` expansion truncated after two terms (`L1 - L2`), with `ln(1/eps)`
standing in for `ln(1/(kappa eps))`; the truncation error is `n`-independent and
decays only like `C/ln(1/eps)` (`0.32` layers at `eps=1e-2`, `0.08` at `1e-20`),
so it never closed at any `n`.*

### [correctness] F95 — the proposed form is correct and its algebra is exact; but the note's error column signs are inverted, and the inversion hides which forms are optimistic — OPEN
**Where:** `families/perfect_matching/addstrong_T_equation_notes.md` \S2, \S4, \S5.

**Finding, three parts.**

**(a) The algebra is exact — independently confirmed.** I solved
`tau1*g_n - ln(tau1) = D` by bisection on the upper branch (`tau1 > 1/g_n`),
using no Lambert W, and compared to the note's closed form over
`q in {2,3,5} x n in {8,16,64,1024,4096,1e6,1e10} x eps in {1e-1,1e-2,1e-9,1e-20}`:
**worst disagreement `2.8e-14` layers.** So the `W_{-1}` step introduces nothing,
and the entire residual of the new form is approximation (1). The note's \S3
claim is upheld, and now also at `q = 3` and `q = 5`, which it did not check
(eq (13) is stated at general `q`, and `fig:pmaddstrongq` draws `q = 3, 5`).

**(b) The signs.** All three columns of \S4 in **one** convention, `form - solid`:

| `n` (`eps=1e-2`) | row 6 | eq (13) | new |
|---|---|---|---|
| `16` | `-3.2418` | `-0.7643` | `+0.1593` |
| `64` | `-0.9073` | `-0.4522` | `+0.0343` |
| `1024` | `-0.0784` | `-0.3352` | `+0.0021` |
| `4096` | `-0.0225` | `-0.3269` | `+0.0005` |
| `1e10` | `-0.0000` | `-0.3235` | `+0.0000` |

The magnitudes are all right. The `eq13` and `new` columns carry the opposite
convention from the `row6` column beside them, and \S2's whole `eps` table is in
the flipped one too. Read as printed, row 6 and the new form appear to err the
same way and eq (13) appears conservative. In fact **the new form is the only
one of the three that over-reports depth; row 6 and eq (13) both under-report.**
Over-reporting is safe here and under-reporting manufactures certificates, so
the sign is the finding, not a presentation detail. Verified positive at every
`(n, eps, q)` I checked: `q=3` and `q=5` give `+0.858/+0.725` at `n=4` down to
`+0.0003` at `n=4096`.

**(c) It needs a domain guard, and without one it returns a plausible number
where the exact solve correctly returns `None`.** At `n = 2`,
`lambda_*(2,q) = lambda_inf + 1 > 1`, so `g_n < 0` and the `W_{-1}` argument goes
**positive** (`+4.56e-4` at `q=2`), outside `[-1/e, 0)`. `scipy`'s `lambertw`
then returns a complex value and `.real` silently yields

    q=2: T = -28.04     q=3: T = -68.42     q=5: T = -223.99

where `AD.zero_form_depth` returns `None`. This is `addstrong_deep.py:236`'s own
stated principle ("a form that silently changes sign is the kind of thing that
ends up plotted") arriving through a different door.

Related, and it applies to any implementation: eq (13) as literally written
forms `n^{alpha+1/2}/eps`. That overflows float64 near `n = 1e126`, and at
`eps = 1e-300` it overflows by `n = 1e12` — I hit it. `addstrong_depth_form`'s
docstring already records this hazard for the same power; keep it in logs.

**Suggested fix.** (a) nothing. (b) restate both tables in `form - solid` and say
in one sentence which forms are optimistic. (c) `return None` unless
`-1/e <= z < 0`, mirroring `zero_form_depth`'s `tau1 <= 0` guard; note
`addstrong_lambertw_depth_form` has the same latent gap (its argument leaves the
branch at `eps > 0.2909` at `q=2`), harmless at the published targets but
undefended.

### [correctness] F96 — the note's remaining open item is already answered by this repo: the residual has a closed form, and folding it in costs one term and makes the closed form exact across the whole certified range — OPEN
**Where:** the note's \S5 bullets 2 and 3; `theory/epsilon_scaling.tex:437`.

**Finding.** The note leaves open whether Lambda's `(1 + g1*delta + ...)`
correction can be captured, and objects that the new form "doesn't buy much over
the plain exact solve in the range that's actually certified" (`n <= 80`). Both
resolve, and the constant needed is already printed in the project.

Measured law, confirmed to 4-5 digits:

    new - solid = -(g1 q^2 / n) / (g_n - 1/tau_1) + O(1/n^2)

`n*(new-solid)` measured vs predicted at `q=2`: `2.52613/2.52144` (`eps=1e-1`,
`n=256`), `2.11442/2.11440` (`eps=1e-2`, `n=1e5`), `1.80949/1.80947`
(`eps=1e-20`, `n=1e5`). The divisor is `g_n - 1/tau_1`, not `g_n` — that is the
`tau1` self-consistency, and it is why the residual is `eps`-dependent
(`2.56/n` at `eps=1e-1` falling to `1.81/n` at `1e-20`).

**`g1` is not a new constant.** In closed form
`g1(q) = -(q^2+1) alpha(q) / (2 q^2 (q^2-1))` = `-0.406154 / -0.190148 /
-0.084985` at `q = 2/3/5`, and `-g1 q^2/g_inf = (q^2+1)/(2(q^2-1) ln m)` =
`1.773036 / 1.063311 / 0.828330` — which is exactly `eq:current`'s `-1.773/n`
term, identified as "`g_1 delta` read in layers" at
`theory/epsilon_scaling.tex:437`. Matches to all printed digits.

**"new+"** — the note's form with the single substitution `C0 -> C0 + g1 q^2/n`:

| `n` (`eps=1e-2`, `q=2`) | 4 | 8 | 16 | 32 | 64 | **80** | 128 | 1024 |
|---|---|---|---|---|---|---|---|---|
| new | `+1.7449` | `+0.4089` | `+0.1593` | `+0.0718` | `+0.0343` | `+0.0272` | `+0.0168` | `+0.0021` |
| new+ | `+0.2862` | `+0.0322` | `+0.0062` | `+0.0014` | `+0.0003` | `+0.0002` | `+0.0001` | `+1e-6` |

`O(1/n^2)` with amplitude `1.29` (`q=2`), `0.63` (`q=3`); `26x` better at
`n=16`, `105x` at `n=64`; flat in `eps` (`+0.0067` to `+0.0055` over
`eps = 1e-1..1e-20` at `n=16`). **At `n = 80` — the top of the verified range —
`new+` is `2e-4` layers from the exact solve**, so inside the certified range
the closed form and the implicit solve stop being two different numbers. That
retires the note's \S5 objection.

`g1` must come from the closed form, not a numerical limit — see F97.

**Suggested fix.** Put `new+` in \S2.4 in place of (13) (F93). Keep row 6 in the
summary table unchanged: it is a function of `eps` alone, which is what a table
row has to be, and \S2.4's box already has room for `lambda_*(n,q)`. The note's
"real complexity jump" objection is fair for the *table* and not for the *box*.

### [correctness] F97 — `C_kappa` is a log-periodic function, not a constant; the `<=1e-10` is a `q=2` number and `q=3`, `q=5` are drawn off the same accessor — OPEN
**Where:** `families/perfect_matching/addstrong_deep.py:208`;
`theory/epsilon_scaling.tex:426-427`.

**Finding.** `constants()` says of the `d = 1e-60` probe: "the limit converges as
a power, so any `d` far below the smallest `q^2/n` in the sweep gives the same
float". It does not converge — it converges to a log-periodic function of
`ln d`. Sampling one period of `ln m` at 24 points, at three probe decades
(`1e-6`, `1e-20`, `1e-60`), the peak-to-peak relative spread of `C_kappa` is

    q=2: 9.6e-11      q=3: 1.8e-6      q=5: 2.7e-4

and it is probe-independent to two digits across those three decades, so it is
the genuine oscillation and not float noise. `epsilon_scaling.tex:427` states
`<=1e-10` **at `q=2`** — correct, correctly qualified, and matched exactly by my
`9.6e-11`. Nothing states the amplitude at the other two `q`, and
`fig:pmaddstrongq` draws them.

**No published number is wrong.** The effect on a depth is `<= 1.0e-4` layers at
`q=5` and `<= 1.1e-6` at `q=3`. I am filing it because of where it does bite: it
destroys any attempt to read Lambda's `O(delta)` coefficient numerically at
`q=5`. `R(delta)/delta` off `log_Lam_boundary` returns `-4.0e-5` at
`delta=1e-3` and `-1.47` at `delta=1e-4`, against the true `g1 = -0.084985` —
wrong by three orders and then by the sign of nothing at all. At `q=3` it fails
from `delta <= 1e-5`. This is why F96's `g1` is quoted from the closed form.

**Suggested fix.** One sentence in `constants()`: the limit is periodic in
`ln delta` with period `ln m`; relative amplitude `9.6e-11 / 1.8e-6 / 2.7e-4` at
`q = 2/3/5`, i.e. `<= 1.0e-4` layers, and **do not** difference against it to
extract sub-leading terms. Same range qualifier on `epsilon_scaling.tex:427`.

### [correctness] F98 — two stale equation labels in the code that names these rows — OPEN
**Where:** `figures/form_pm.py:367`; `figures/pm_series.py:353`.

**Finding.** (a) `fig_addstrong`'s docstring says it draws "eq:rv-addstrongdepth
/ eq:rv-addstrongexplicit". It draws `addstrong_zero_depth_form`
(`= eq:rv-addstrongdepth`) and `addstrong_lambertw_depth_form` (`=` summary table
row 6). **`eq:rv-addstrongexplicit` — the boxed (13) — is not drawn, not
evaluated, and has no verification anywhere in the repo**, while being the only
explicit `T` formula for this row in the results section and therefore the one a
reader copies. That is how F93 survived: the figure that would have caught it
names it and does not plot it.

(b) `addstrong_depth_form`'s docstring opens "eq:rv-addstrongdepth." and then
writes the `eq:current` form (naked `n^{alpha+1/2}`, `-(q^2+1)/(2(q^2-1) ln m)/n`).
Since `1f47af4` rewrote `theory.tex`, that label holds the implicit `eq:zero`.

**Suggested fix.** (a) name the two forms actually drawn, and say `(13)` is
undrawn until F93 is resolved. (b) point at `epsilon_scaling.tex` `eq:current`,
which is the equation the body describes.

## What I could NOT check, and why

- **`eq:zero` itself.** Everything above compares closed forms against
  `AD.zero_form_depth`, the note's own reference. I did not re-run the deviation
  gauge or check `eq:zero` against chain data. Every statement here is "form X
  agrees/disagrees with `eq:zero`", never "`eq:zero` is right".
- **The label claim.** Untouched and unchanged: `new` and `new+` are lower bounds
  on the notion above `n = 80` in exactly the way the solid line is. A more
  accurate closed form for the row does not widen the range the row is the
  notion on, and F96 must not be read as if it did.
- **`q = 3` and `q = 5` against anything but `eq:zero`.** No dense oracle has run
  there; unchanged from C22/C25.
- **`theory.pdf`.** Not rebuilt; all `.tex` readings are of the source.

---

# Review C26b — 2026-09-01, Adam Auditor — the same nine forms, scored by CONVERGENCE DOMAIN

**Why a second pass.** C26 scored every candidate by worst error on a grid
(`n = 16..4096 x eps = 1e-1..1e-20`). The user's actual question is different and
better: **along which joint paths `n -> infinity`, `eps -> 0` does the residual
vanish?** That is the metric the document itself claims in
(`eq:rv-addstrongdepth`'s "asymptotic along the joint path"), and it reorders the
candidates. Method: everything reparametrised by `L = ln(1/eps)` rather than
`eps`, so `L` can scale with `n` without underflow, and every Lambert `W` solved
as the root of `tau*g - ln tau = D` (agrees with `scipy.lambertw` to `2.8e-14`).
Paths `L = n^theta`, `theta = 0..3`. `q = 2, 3, 5`.

## The classification

`theta` in `L = n^theta`. All values `form - solid`, layers.

| form | `n->inf`, `eps` fixed | `eps->0`, `n` fixed | `theta<1` | `theta>=1` | converges on |
|---|---|---|---|---|---|
| A | `-1.73` | diverges | diverges | diverges | **no path** |
| B | `-1.99` | diverges | diverges | diverges | **no path** |
| C | `-0.323` | diverges | `-> 0` | plateau, then diverges | `L->inf` **and** `L=o(n)` |
| D | `-0.012` | diverges | `-> 0` | plateau, then diverges | `L->inf` **and** `L=o(n)` |
| row 6 | **`0` exactly** | diverges | `-> 0` | plateau, then diverges | `L = o(n)` |
| eq (13) | `-0.323` | `-1.21/n` | `-> 0` | `-> 0` | `n->inf` **and** `L->inf` |
| E2 | **`0` exactly** | `-1.21/n` | `-> 0` | `-> 0` | **every path with `n->inf`**, `O(1/n)` |
| E3 | **`0` exactly** | `+1.77/n` | `-> 0` | `-> 0` | **every path with `n->inf`**, `O(1/n)` |
| new | **`0` exactly** | `+1.77/n` | `-> 0` | `-> 0` | **every path with `n->inf`**, `O(1/n)` |
| new+ | **`0` exactly** | `~1.3/n^2` | `-> 0` | `-> 0` | **every path with `n->inf`**, `O(1/n^2)` |

Each closed form for the three failure modes, all measured:

- **row 6's**: `error ~ -T*delta_g/g_inf ~ -L(q^2+1)/(2 n g_inf^2)`. On `L = c*n`
  it plateaus at exactly `-c(q^2+1)/(2 ln^2(1/lambda_inf))` — measured
  `-2.97780` vs predicted `-2.97765` at `c=1`, `-2.06410` vs `-2.06395` at
  `c=ln 2`. Past `theta=1` it diverges like `n^(theta-1)`.
- **eq (13)'s**: `-(C0 + ln tau_inf)/(g_inf L) - delta_g/g_inf^2`. The first term
  is `n`-independent and decays only like `ln ln(1/eps)/ln(1/eps)`
  (`0.374, 0.324, 0.234, 0.144, 0.084, 0.042, 0.024, 0.014` at
  `eps = 1e-1 .. 1e-200`); the second is the `O(1/n)` floor.
- **A and B's**: `-(C0 + ln tau_inf(eps))/g_inf`, which grows like
  `ln ln(1/eps)`: `-1.03, -4.01, -8.95, -19.85` at
  `eps = 0.1, 1e-20, e^-4600, e^-1e8`.

**Three of the four converging forms' floors are one already-documented
constant.** `eq (13)` and `E2` both floor at `-1.206/n`; `E3` and `new` both at
`+1.773/n`. The second is `-g1 q^2/g_inf = (q^2+1)/(2(q^2-1) ln m)`, i.e.
`epsilon_scaling.tex:437`'s own `-1.773/n`; the first is that minus
`delta_g/g_inf`, predicted `-1.2046/n` against measured `-1.206/n`. `new+` is
exactly the form that subtracts it, hence its `O(1/n^2)`.

### [correctness] F99 — summary-table row 6 carries an unqualified `+o(1)`, and it is not `o(1)` on every path — OPEN
**Where:** `families/perfect_matching/theory.tex:102` (and the note at `:109-111`).

**Finding.** The row is written `2.6733 ln n - 1.0914 W_{-1}(-1.2646 eps) + o(1)`
with no path condition. Its remainder is `o(1)` **only if
`ln(1/eps) = o(n)`**. At fixed `n` it diverges linearly in `ln(1/eps)` — rate
`2.915e-3` layers per unit at `n = 1024`, predicted
`delta_g/(g_inf g_n) = 2.917e-3`, so at `ln(1/eps) = 1e7` the row is off by
`29 149` layers. On `ln(1/eps) = c*n` it plateaus rather than vanishing.

**This is the mirror image of F93 and the two should be fixed together.**
`\eqref{eq:rv-addstrongdepth}`/(13) carry the sentence "Both are asymptotic along
the joint path `n->infty`, `eps->0`; neither remainder vanishes in either
direction taken alone" — which is *accurate for (13)* and is the qualifier
**row 6** needs and does not have. So the document states the caveat on the
equation that satisfies it and omits it from the row that does not. F93 remains
correct (the box under-reports by `0.323` layers at every `n` at fixed `eps`, and
two formulas for one row cannot both stand) — but **(13) is not simply a worse
row 6**: it carries `lambda_*(n,q)`, and that is exactly what buys it the fast-
`eps` domain row 6 lacks. Neither dominates.

**Suggested fix.** Add `ln(1/\varepsilon) = o(n)` to the row's remainder, or
quote it as `+o(1)` along the joint path with the same sentence \S2.4 already
carries. **Do not** silently leave it unqualified: an unqualified `o(1)` on a
depth row is an invitation to evaluate it at `eps = 2^{-n}`, where it is `2.06`
layers optimistic at every `n`.

**Not checked, and it is the follow-up rather than a claim.** The other three
`lambda_inf`-based rows in the same table — anticoncentration
(`1.0914 ln(2.159 n/eps)`), additive weak (`1.0914 ln(1.172 sqrt n/eps)`),
relative strong (`1.0914 ln(14.64*4^n/(n eps))`) — have the same exposure *by
construction*, since `1.0914 = 1/ln(1/lambda_inf)` is the `eps`-slope in each
and the true slope is `1/ln(1/lambda_*(n,q))`. I did not score them against
their own references (`ladder.py` same-sign for the weak row, `anticon.py`) and
I am not asserting the defect there.

### [correctness/upgrade] F100 — E2 is domain-equivalent to "new" at one multiplicative factor, and C26 ranked it too low — OPEN
**Where:** the C26 ladder; `figures/pm_series.py` has no implementation of it.

**Finding, including my own error.** **C26's report said E2 shares row 6's
convergence domain. It does not, and I was wrong.** `E2 = (g_inf/g_n) x row 6`
converges on *every* path with `n -> infinity`, at `O(1/n)`, verified at
`theta = 1, 1.5, 2, 3`: `n x error` is `-1.2265, -1.2100, -1.1875` at
`n = 256, 1024, 4096` on `theta = 3`, i.e. the same `-1.21/n` floor it has on
every other path. Row 6 on the same path is `-197053, -3129868, -49986899`.

So the cheapest thing that repairs the domain is **one multiplicative factor on
the row that already exists**, with no new constants and a derivation behind it
(`T_exact/T_row6 -> g_inf/g_n`; measured `1.20446` vs `1.20226` at `n=16`,
`eps=1e-20`). Under the box metric E2 looked like a mediocre middle option
(`0.637` worst vs `new`'s `0.174`); under the path metric it is `new`'s equal in
domain and rate, differing only in the sign of its `O(1/n)` floor — and E2's sign
is the optimistic one, which is the argument for `new+` over it.

**Suggested fix.** If \S2.4 takes `new+` (F96), no action. If statement cost
decides against `new+`, E2 is the fallback and F95(b)'s sign warning applies to
it: `-1.21/n` is optimistic. Do not take E3 as the cheap option — F95 already
records that its accuracy is a cancellation, and its floor `+1.77/n` being
conservative does not make the cancellation a derivation.

## What I could NOT check, and why — C26b

- **Every domain statement above is a numerical guess from traced paths, not a
  proof.** I traced `theta = 0, 0.25, 0.5, 1, 1.5, 2, 3` and the pure-`eps` and
  pure-`n` limits. Nothing here is derived rigorously; the closed forms quoted
  for the three failure modes are leading-order expansions confirmed against the
  traces to 3-4 digits, which is agreement, not proof.
- **Two float floors bound the whole study.** The `form - solid` subtraction
  loses digits once `tau ~ 1e12` (`theta = 3` past `n = 4096` is garbage and is
  excluded from every number above); and `C_kappa`'s log-periodic oscillation
  (F97) caps the reference at `~1e-10` layers at `q=2` and `~1e-4` at `q=5`. No
  claim above rests on a difference below those.
- **`eq:zero` itself**, unchanged from C26.

### Addendum to F93 — eq (13) has no branch guard at the LARGE-`eps` end either, and it is the only form that returns a number there
**Where:** `families/perfect_matching/theory.tex:340-357`.

**Finding.** F95(c) recorded that the proposed forms need a `W_{-1}` domain guard
at `n = 2`. Checking the other end for this addendum: at fixed `n = 1024`, for
`eps > 0.223`, `zero_form_depth` and every `W`-based form correctly return `None`
(the solution would sit at `tau_1 <= 0`, where the row has no content). **eq (13)
returns a finite, positive, monotone number all the way to `eps -> 1`** — `15.91`
at `eps = 0.905`, `13.29` at `0.990`, `8.24` at `0.99990` — because it is a bare
logarithm with no branch structure at all. And it does eventually go negative:
`eq (13) < 0` for `eps > 0.9999999465` at `n = 1024`, `eps > 0.9985826` at
`n = 16`.

The negative regime is not one anybody evaluates. **The regime that matters is
`0.22 < eps < 1`, where eq (13) returns a plausible depth and every other form in
the document refuses.** That is `addstrong_deep.py:236`'s own named hazard, and it
is a second reason (independent of F93's accuracy argument) not to leave the box
standing.

**Suggested fix.** Subsumed by F93 — replacing (13) removes it. If (13) is kept
for any reason, state its validity window (`tau_1 > 0`, i.e.
`T > (alpha+1/2)/ln(1/lambda_inf) * ln n`) beside it.

### Correction to my own C26b table — the column header omitted the quantity
**Where:** my own reporting, not the repo.

The C26b classification table's columns were headed `n->inf, eps fixed` /
`eps->0, n fixed` with cells like `-1.21/n` and `diverges`, and **nowhere in the
header did it say the cells were residuals rather than depths.** Read as depths,
`-1.21/n` says the form predicts a negative depth as `eps -> 0`, which is the
opposite of true: every form's prediction goes to `+infinity`, and a sweep over
`n = 4..65536 x ln(1/eps) = 0.05..1e6` returns **zero** negative depths for all
seven. "row 6 diverges" means a fixed `0.266%` slope error at `n = 1024`
(`1.09135742` against the exact `1.09427234`), so its prediction is
`10 913 603` against `10 942 752` at `ln(1/eps) = 1e7` — `0.27%` low, not
negative.

**This is F95(b) committed by me, one field over.** F95(b) is filed against a
table whose two columns carried opposite *sign conventions*; mine carried no
*quantity label*. Both defects make a correct set of numbers say something false,
and in both cases the numbers themselves were right. Fixed in the artifact: the
table header now names the quantity, and a panel of actual predicted depths sits
above it.

### Correction to F95 — E3 is NOT "accurate by cancellation"; it is `new`'s shift applied outside the Lambert W
**Where:** my own F95 finding, third paragraph.

**What F95 says and why it is wrong.** F95 records that E3 "moves the offset `S`
from `p/g_inf` to `p/g_n`, which eq:zero does not have", concludes "the error that
makes it good is the one that cancels the error it introduces", and tells the
Implementer "do not adopt it as a derived result". The observation is right; the
interpretation is not.

**The identity.** With `nu = p(1 - g_n/g_inf) ln n` and `z = -g_n e^{-C0} eps`:

    S ln n + nu/g_n  ==  (p/g_n) ln n            (exact, algebraically)

so

    new = S ln n - W_{-1}(z e^{-nu})/g_n
    E3  = S ln n + nu/g_n - W_{-1}(z)/g_n

**E3 and `new` are the same correction, applied outside and inside `W_{-1}`
respectively.** Verified as an identity to `1.4e-14` over
`q=2 x n = 8..4096 x eps = 1e-1..1e-20`. Since
`dW_{-1}/d ln(-z) = W/(1+W) -> 1`, applying the shift outside is exact in the
limit and wrong by `~nu/(g_n|W|)` otherwise — measured against predicted:
`0.2475/0.1967` at `(16, 1e-2)`, `0.0640/0.0601` at `(16, 1e-9)`,
`0.0095/0.0079` at `(1024, 1e-2)`.

**So the `p/g_n` prefactor is not an error at all** — it is exactly what carrying
`nu` outside the `W` produces. That also explains the two facts F95 filed as
symptoms of cancellation: E3's `eps -> 0` floor equals `new`'s exactly
(`+1.773/n`, because the shift error vanishes as `|W| -> infinity`), and adding
the `g1` term makes E3 *worse* (`-0.221` vs `-0.088` at `n=16`, `eps=1e-2`) not
because a cancellation broke but because E3 still carries an
`O(nu/(g_n|W|))` error of the opposite sign, and `g1` is the smaller of the two.

**Revised guidance for the Implementer.** E3 *may* be adopted as a derived
result: it is the one-term version of `new`, with a stated error
`~p(1-g_n/g_inf)ln n / (g_n |W_{-1}|)`. It remains the case that (i) it is
two-sided where `new` and `new+` are conservative, and (ii) at the `eps` the
figures actually use it is 2-3x worse than `new` and ~20x worse than `new+`
(`-0.049` vs `+0.027` vs `+0.0002` at `n=80`, `eps=1e-2`). F96's recommendation of
`new+` is unchanged; what changes is that E3's ranking no longer rests on a
defect in its derivation, because there isn't one.

### Presentation forms, verified — the four converging closed forms in one template
Recorded so nobody re-derives them. With `g = ln(1/lambda_*(n,q))`,
`g_inf = ln(1/lambda_inf)`, `p = alpha+1/2`, `S = p/g_inf`,
`kappa = g_inf e^{-C0}`, and `g1 q^2 = -(q^2+1)alpha/(2(q^2-1))`, every form is

    T = (prefactor) * ln n  -  W_{-1}(argument) / (divisor)

| form | prefactor | divisor | argument |
|---|---|---|---|
| row 6 | `p/g_inf` | `g_inf` | `-kappa eps` |
| E2 | `p/g` | `g` | `-kappa eps` |
| E3 | `p/g` | `g` | `-kappa eps (g/g_inf)` |
| new | `S` | `g` | `-kappa eps (g/g_inf) n^{S g - p}` |
| new+ | `S` | `g` | `-kappa eps (g/g_inf) n^{S g - p} e^{-g1 q^2/n}` |

`g` in closed form, no linearizer call:
`g = ln[(q^2+1)(n-1) / (2n + q^2 - 1)]` — checked exactly against
`ladder.lam_star` at `q = 2, 3, 5`.

`n^{S g - p}` is `lambda_*(n,q)^{-S ln n} n^{-p}`, i.e. eq:zero's own
`lambda_*^{T}` with `T`'s offset `S ln n` folded into the target. Every row of the
table above verified against the C26/C26b implementations to `1.4e-14` layers over
`q = 2, 3, 5`, `n = 8..1e6`, `eps = 1e-1..1e-20`. **Printed at 7 significant
figures the rounding costs `<= 5.9e-6` layers; at 4 figures it costs `~4e-4`.**

### [correctness] F101 — against the MEASURED data, the five forms rank almost exactly backwards from how they rank against eq:zero, and row 6 wins the plotted range for the wrong reason — OPEN
**Where:** `figures/form_pm.py:365` (`fig_addstrong`), `theory.tex:366-380` (its caption).

**Finding.** C26 and C26b both scored closed forms against `AD.zero_form_depth`
(`eq:zero`). The statement-of-results figure scores them against the **exact
chain data**, which is a different quantity: it carries `eq:zero`'s own
approximation error on top. Below `n ~ 500` that error dominates everything
this audit has been measuring, and it has the **opposite sign** to row 6's rate
error.

`T_form - T_exact` against `addstrong_depth`'s measured depths, `q=2`,
`eps=1e-2` (layers):

| `n` | E2 | E3 | new | new+ | row 6 | `eq:zero` |
|---|---|---|---|---|---|---|
| 16 | `+2.245` | `+2.532` | `+2.780` | `+2.627` | **`-0.621`** | `+2.621` |
| 64 | `+0.472` | `+0.531` | `+0.621` | `+0.587` | **`-0.321`** | `+0.587` |
| 80 | `+0.361` | `+0.408` | `+0.484` | `+0.457` | **`-0.289`** | `+0.457` |
| 256 | `+0.050` | `+0.064` | `+0.094` | `+0.085` | `-0.183` | `+0.085` |
| 1024 | `-0.074` | `-0.070` | **`-0.061`** | `-0.063` | `-0.141` | `-0.063` |
| 4096 | `-0.113` | `-0.112` | **`-0.109`** | `-0.110` | `-0.132` | `-0.110` |

Two consequences, and the second is the finding.

**(a) The four converging forms are indistinguishable on this figure.** Their
spread is `17%-27%` of `eq:zero`'s own residual at every plotted `n` except
`n = 256` and `1024`, where the residual is crossing zero and the ratio is
meaningless. `new+` reproduces the currently-plotted solid line to `<= 0.006`
layers at every `n >= 16`. **So on the statement-of-results figure there is no
accuracy axis left to trade against readability, and the choice among the four
is a readability choice.** That is a real result and it should be said, not
left for a reader to infer from four overlapping curves.

**(b) Row 6 is the most accurate of the five over `n = 6..256`, and it is the
one with the worst convergence domain (F99).** Its `-0.62` at `n=16` against the
data is `4x` better than any of the four; its `-0.32` at `n=64` is `1.5x`
better. This is not a virtue: row 6 is `-3.24` layers from `eq:zero` at `n=16`
(C26), so what the figure shows is **two errors of opposite sign partially
cancelling**, and the cancellation is what makes the worst-domain form look
best on the plot. The existing caption gets close — "below `n \approx 200`,
tracks the exact data at least as well as the solid line does" — but
"at least as well" understates it (`-0.06` vs `+10.3` at `n=6`) and, more
importantly, **states the observation without stating that it is a
cancellation.** A reader choosing a row off that figure would choose row 6.

**Suggested fix.** Whichever form \S2.4 takes, the caption must say: (i) the
residual panel below `n \approx 500` is dominated by `eq:zero`'s own error and
not by the closed form's, so it does not rank the closed forms; (ii) row 6's
smaller residual there is two errors cancelling and does not survive
`n >= 1024` or `ln(1/eps) \gtrsim n`. This is the same shape as F94 and the E3
correction: **an observation that is right, with a mechanism that is not
stated, pointing the reader at the wrong conclusion.**

**Method note.** Scored with `S.addstrong_depth()` (the accessor `fig_addstrong`
actually uses), `q=2`, `eps = 1e-2` and `1e-4`, `n = 4..4096`, forms typed from
`_agents/correctness-auditor/addstrong_forms.tex` at its printed 7 s.f.

### Amendment to F101 — the figure's purpose is stated, and it changes what the caption has to say (and retires one of my own arguments)
**Where:** F101's suggested fix, clause (i); and my C26c recommendation of `new+`
for \S2.4.

**The purpose, from the user, 2026-09-01:** the figure exists **to show how the
form differs from the real data.** Not to isolate `eq:zero`'s error, not to rank
the closed forms.

**What that retires.** My C26c argument for `new+` in \S2.4 was that it is within
`0.006` layers of `eq:zero`, so the residual panel would show `eq:zero`'s error
alone. That is an argument for a figure with a different purpose than this one
has, and I withdraw it. On the stated purpose the panel should show the residual
of whatever form \S2.4 states, whatever that residual is made of — and the choice
of form is then a readability choice, as the user concluded.

**What it sharpens.** F101 clause (i) said the residual panel "does not rank the
closed forms". Reworded for the stated purpose: **below `n \approx 500` the
panel's content is inherited from `eq:zero` and would look nearly identical for
any of the four candidates** — `eq:zero`'s share of `|E3 - T_exact|` is `99%` to
`112%` at every `n <= 80`. A reader must not read that panel as a measurement of
the closed form's own approximation.

**And E3 specifically is a fine line to plot.** Against the measured data, `q=2`
(layers):

| `n` | 8 | 16 | 80 | 384 | 512 | 1024 | 4096 |
|---|---|---|---|---|---|---|---|
| `E3 - T_exact`, `eps=1e-2` | `+6.384` | `+2.532` | `+0.408` | `+0.006` | `-0.023` | `-0.070` | `-0.112` |
| `eq:zero - T_exact`, same | `+6.395` | `+2.621` | `+0.457` | `+0.022` | `-0.010` | `-0.063` | `-0.110` |

**E3 is at least as close to the data as the exact `eq:zero` solve at every
`n <= 450` (`eps=1e-2`) / `n <= 950` (`eps=1e-4`), and worse above that by at
most `0.008` / `0.003` layers.** So replacing the plotted solid line with E3
does not degrade the figure anywhere; it marginally improves it over the range
the data actually covers.

**Two things the remade caption must carry** (`figstyle.py`: "the sign is a
sentence in the caption, not an axis"):

- **The residual changes sign inside the plotted range, twice, at different
  `n` per target**: `E3 - T_exact` crosses zero at `n \approx 403` at
  `eps=1e-2` and at `n \approx 801` at `eps=1e-4`. On the `|.|`-log panel each
  shows as a downward spike, and a reader with no caption reads a spike as a
  numerical artefact rather than as the form crossing the data.
- **Row 6, if it stays as the dashed reference, is still the F101 trap**: it is
  the more accurate of the two over `n = 6..256` (`-0.29` against E3's `+0.41`
  at `n=80`) by cancellation, and it is the form with the worst convergence
  domain. If the summary table is going to carry something other than row 6,
  the dashed line should follow the table, and the caption should say what the
  dashed line is for.

### [correctness] F102 — `\kappa(q)` is already this family's name for **the one FITTED constant**; reusing it for the derived amplitude block would invert the document's own fitted/derived marking — OPEN
**Where:** proposed \S2.4 notation; collides with `families/perfect_matching/theory.tex:2102`.

**Finding.** \S2.4's E3 form has a block that depends on `q` alone and is worth
naming. The natural name is `kappa`. **It is taken, and by the worst possible
occupant.** `theory.tex:2102`'s symbol table reads:

    kappa(q)   the family's one fitted constant; see \S4   \fitted{20.0876}  \fitted{15.9}

`\kappa` appears **22** times in `theory.tex` (9 as `\kappa(q)`), **73** in
`theory/approximations.tex`, **34** in `theory/epsilon_scaling.tex`, and
`theory/approximations.tex` `rem:kappaunc` is an entire remark about why that
constant's uncertainty does not shrink with data. The block \S2.4 wants to name
is the opposite object: **derived, zero fitted parameters**, which is the whole
claim of the row.

So naming it `\kappa(q)` would put a `\fitted`-marked symbol and an unmarked
derived one under the same letter, three pages apart, in a document that carries
a `\fitted` macro precisely to keep those apart. That is not a style nit: the
row's headline is "no fitted constant", and the symbol would say otherwise.

**`A` is also taken** — it is the amplitude, `A = \kappa(q) n \Lambda(q^2(1-1/n))^2/(q^2-1)`
(`theory.tex:2600`, `epsilon_scaling.tex` `eq:amp`), and the new block is
essentially its reciprocal, so `A` would be actively misleading. `C_\kappa` and
`C_\chi` are taken too.

**Free symbols, swept over every `.tex` in the repo:** `\omega` (0 uses),
`\psi` (0), `\zeta` (0), `\upsilon` (0), `\varrho` (0). `\theta` has 7 uses in
`convergence_reductions.tex`.

**Suggested fix: `\omega(q)`.** Free everywhere; no standard-function collision
(`\psi` sits next to `\Gamma(\alpha)` in this very expression and reads as
digamma; `\zeta` reads as the zeta function); and visually far from `\kappa`,
which matters because the two constants would otherwise be adjacent in the same
section. Add it to `theory.tex`'s symbol table beside `\kappa(q)` **unmarked**,
so the table itself shows the contrast.

    omega(q) = sqrt(2 pi) q^{2 alpha} (q^2-1)^{alpha+3/2} Gamma(alpha)
               / ( 2 beta(q)^2 log(2q^2/(q^2+1)) )

    omega(2) = 1.3801661   omega(3) = 0.2607110   omega(5) = 0.0304283

Verified against `AD.constants(q)`: `omega(q) = e^{-C_0}` to `4.4e-16`,
`8.9e-16`, `1.6e-15` relative at `q = 2, 3, 5`. With it, E3 reads

    T = [ (alpha(q)+1/2) log n - W_{-1}( -omega(q) log lam_*(n,q)^{-1} eps ) ]
        / log lam_*(n,q)^{-1}

and the `q`-only and `n`-dependent halves of the `W` argument sit side by side,
which is the point of naming it. Definition tree goes from 5 nodes to 6.
