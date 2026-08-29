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
