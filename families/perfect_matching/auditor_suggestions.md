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
  Dropping `m(C) >= 1` replaces `|P[C]-Pi[C]|` by `|P[C]-Pi[C]|/m(C)`, so a
  multiplicity-dropping route always **under**-reports the TVD, and an
  under-report trivially satisfies an upper bound.  Measured: true TVD
  `1.1866e-1`, multiplicity-dropped `6.9218e-2`, assertion passes at
  `T = 2,4,6,8`.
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

