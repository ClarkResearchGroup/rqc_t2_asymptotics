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
