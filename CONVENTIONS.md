# CONVENTIONS — layout, formats, and the shared/family boundary

*Living document. Short and current. Where code and data go, and what they are
called. **How to actually do a piece of work is `PATTERN.md`** — this file is
the furniture, that one is the method.*

Three items are recommendations routed to the user, marked **[user]**;
everything else is the working default. Per-file import verdicts for the source
repo are in `SOURCE_INVENTORY.md` §5 and are not repeated here.

---

## 1. The shared/family boundary

The design rests on one asymmetry, stated in full in `approximations.tex` §`sec:separable`: the
**dominant-eigenvector** approximation is a shared method with exactly one
family-specific input (the mean map), while the **dominant-label**
approximation is a per-family theorem that the shared layer can only *check*,
never supply. Read that before applying the rules here.

**Shared** — one implementation, never duplicated per family:

- the label kernel and its sector structure, its Haar reference rows, its
  stationary measures, and its assert-style sanity oracles
- the nine notion functionals (§6)
- general solvers over `2^n` (histories, dense `eigh`, ARPACK with a certified
  bracket)
- family-independent numerics: log-domain GEMM, blocked float32-safe
  reductions, the boundary-stable `delta`-recursion near a repelling fixed point
- the Koenigs toolkit, parameterized by a mean map
- dominant-label *machinery*: argmax tables, handover depth, claim records
- the correctness harness, the run budget/checkpoint tooling, the cache
- reference values that are deliberately family-independent (§7)

**Family-specific** — redone per family, in `families/<f>/`:

- the layer rule: what one depth step is, as edge sets
- symmetry-exploiting code to reach larger `n`
- the mean map for the dominant-eigenvector route
- the dominant-label claim, with its proof status and verified range
- the asymptotic functional-form guess and any fitted constants
- that family's theory/assumptions/algebra doc, and its reference values

**The two tests to apply at the boundary.**

1. *Does it enumerate families internally?* If yes it is misplaced — a family
   registry is data, not a branch inside a solver (`SOURCE_INVENTORY.md` §6.9).
2. *Would a second family re-implement it?* If yes it is shared, even when it
   currently sits inside the most family-bound file we have. The log-domain
   GEMM is the standing example.

**A caution the auditor is already carrying** (`_agents/correctness-auditor/notes.md`):
shared connectivity is not sameness. `brickwork/open_boundary` and `graphs/path`
sit on the same graph and are different ensembles, because the layer rule
differs. Never reuse family code across families on the grounds that the
connectivity matches without checking the layer rule.

## 2. Shared code layout

Package name is `shared/` — chosen because `SOURCE_INVENTORY.md` §5 already
uses it, so the Archivist's destination map is correct without rewriting.

```
shared/
  kernels.py     label kernel, sectors, Haar rows, stationary measures, assert-oracles
  notions.py     the nine notion functionals (§6), as pure readouts on K
  solvers.py     general routes over 2^n: histories, dense eigh, ARPACK + certified bracket
  numerics.py    log-domain GEMM, blocked reductions, boundary-stable delta-recursion
  koenigs.py     dominant-eigenvector machinery, parameterized by a mean map
  labels.py      dominant-label machinery: argmax tables, handover depth, LabelClaim
  budget.py      cost estimate, heartbeat, checkpoint/resume, cheapest-first ordering
  registry.py    family name -> layer generator. Data, populated by families.
  store.py       cache and reference-value IO, explicit keys
  reference/     family-independent reference values (JSON)
tests/
  conftest.py    fixtures, tolerances, family fixtures, slow marker
```

**When each appears.** A destination map, not a build order. Create a module
when something needs it, not before.

| needed before the first number | needed for the first approximation | needed for the second family |
|---|---|---|
| `kernels`, `notions`, `solvers`, `numerics`, `tests/conftest` | `labels`, `koenigs`, `budget`, `store` | `registry` |

`numerics.py` is in the first column despite looking like an optimization: the
log-domain GEMM must be extracted **on the way in**, or it lands in
`families/perfect_matching/` and every later family re-implements it.

**Dependency direction is one-way**: entry points -> solvers -> numerics/utilities.
A solver importing from its caller is a defect, not a shortcut.

**Where upstream work lands.** `SOURCE_INVENTORY.md` §5 assigns every source
file to a destination category; this table binds those categories to modules, so
the two documents compose without either repeating the other.

| §5 destination category | module here |
|---|---|
| `shared/` — kernel core | `kernels.py` |
| `shared/` — notions | `notions.py` |
| `shared/` — solvers | `solvers.py` |
| `shared/` — numerics | `numerics.py` |
| `shared/` — asymptotics | `koenigs.py` (method only; the mean map goes family-side) |
| `shared/` — symmetry | `kernels.py` if it is kernel structure, else the family |
| `shared/` — test harness | `tests/` + `shared/reference/` |
| `shared/` — profiling | `budget.py`; the prose goes to `OPTIMIZATIONS.md` |
| `shared/` — infrastructure | `store.py`, `registry.py` |
| `theory/` | unchanged — see `theory/README.md` |
| `families/perfect_matching/` | unchanged — see `families/README.md` |

§5's dominant-label machinery (`argmax_table`, `crossing_depths`) is the one
piece with no §5 category of its own; it lands in `labels.py`.

**Three imports need surgery on the way in**, per `SOURCE_INVENTORY.md` §5:
the log-domain GEMM (extract upward out of `fast_architectures.py`), the notion
functionals (separate from the hard-coded family menu), and `koenigs.py` (split
method from mean map — the seam does not currently exist anywhere).

## 3. What a family supplies

A family folder's Python exposes this and nothing structural beyond it:

| name | type | required |
|---|---|---|
| `LAYER_RULE` | one of `edge_averaged`, `alternating_disjoint`, `uniform_random_matching` | **yes — and it has no default** |
| `layers(n, **kw)` | sequence of edge lists; one depth step | yes |
| `mean_map(v, q)` | scalar map on the label density | for the eigenvector route |
| `label_claim(sector)` | `LabelClaim` (below) | for the label route |
| `routes()` | named exact/reduced routes with their validity ranges | yes |
| `reference/*.json` | that family's reference values | yes |

`shared.registry.load` enforces `LAYER_RULE`, `layers` and `routes` at load;
`mean_map` and `label_claim` are checked by the route that reads them, not at
import.

**`LAYER_RULE` has no default, and the reason is the whole point of the second
grid axis.** A family that has not declared its rule fails to resolve rather
than quietly receiving edge-averaging — because receiving the *wrong* layer rule
is numerically silent: every assert-oracle still passes, so nothing downstream
distinguishes the sequential-i.i.d. ensemble from the alternating-disjoint one
on the same connectivity. That is the same-graph-therefore-same-object error
this taxonomy exists to prevent, arriving through a default instead of through a
sentence. `load` also checks the declaration against the family's grid
coordinates, so the module and the grid cannot disagree.

A `LabelClaim` carries: sector, the claimed dominant label, the certified
handover depth, the verified range in `(n, T)`, the list of known exceptions,
and a proof status tag. **The exceptions list is not optional** — see
`PATTERN` 14 for why, and for the guard that consumes it.

`routes()` exists so the harness can ask the question upstream can only answer
by inspection: *which route produced this number*. We answer it by construction
— the route name is a field on every recorded value.

## 4. The 600s cap as architecture

The cap shapes the shared layer; it is not something the shared layer works
around.

- **Every sweep is a checkpointed loop over instances ordered cheapest-first**,
  never a monolith. A 600s window always yields some usable rows; the next
  window resumes. Chaining short scripts is allowed; needing hours is not.
- **Estimate before running.** `budget.py` gives every long entry point a cost
  estimate and a dry-run mode, so a job that will not fit is known before it
  starts rather than after 600s.
- **Heartbeat and incremental write.** Partial results are on disk before the
  process ends, however it ends.
- **`cost_seconds` is a recorded field** on reference values (§7).
- One inherited result breaks the cap and must never be re-run here: the tester
  SDP certifying adaptive = parallel at `k=2` (~9 min, needs `cvxpy`). It is
  recorded as an imported external certification, `regenerate: false`.

## 5. Naming

**Notions.** Five base notions, four of them with weak and strong versions —
nine identifiers. Do not inherit "eight" as a count or a title; see
`theory/convergence_notions.tex` §2.1, where the count is settled and closed.

```
anticoncentration
spectral_gap_weak    spectral_gap_strong
relative_weak        relative_strong
additive_weak        additive_strong
measurable_weak      measurable_strong
```

**Sectors.** `same` and `mixed`. Upstream's names, kept — already
ensemble-agnostic.

**Families.** Canonical names, the two-axis grid, and the alias table live in
`families/README.md`. Translate on import; never propagate a source-repo name.

**Modules.** A shared prefix must mean a shared concept. Upstream's
`sector_t2` / `sector_kernels` name two unrelated things (an automorphism-group
quotient, and the `(p,q)` representation sectors) — rename on import. Never name
a folder for its provenance or for the agent that produced it.

## 6. Testing and benchmark harness

Greenfield, not a port: upstream has tests but no harness (its `conftest.py` is
four lines of path munging, and every test file re-derives its own constants).

Three tiers, all gated downward:

1. **Exact oracle, small `n`.** All nine notions from the definitions, by two
   independent routes. Nothing is trusted that is not gated against this.
2. **Cross-route agreement.** Closed form vs. brute force vs. production route,
   asserted on the *overlap* of the routes' declared validity ranges.
3. **Negative tests.** The deliberately non-family counterexample ensemble that
   shows which identities are general and which are not; plus every refuted
   claim pinned as a test **in the refuted direction**. A suite containing only
   passes does not show where the assumptions bind.

`conftest.py` carries from the first test: `q` and tolerance fixtures in one
place, family fixtures off the registry, seeded RNG, cache isolation, and a
`slow` marker. Slow paths are gated by markers, never by ad-hoc env vars.

**Assert-oracles are part of the physics, not the tests.** `kernels.py` ships
`assert_conjugation_invariance` / `assert_sectors_complete` /
`assert_inter_layer_local_invariance` / `assert_reversible` as callable checks,
because they are what licenses the sector loop being a genuine supremum.

**Validity is a code state.** A route outside its declared range raises. A
deprecation is a guard that raises, not a docstring.

## 7. Data formats

**Text first. Every produced number is readable without code.**

JSON for records, CSV for series a plot consumes. One reference file per family
at `families/<f>/reference/*.json`; family-independent ones at
`shared/reference/*.json`. Same schema in both places.

Every record carries, without exception:

| field | why it earns its place |
|---|---|
| `family`, `sector`, `notion`, `n`, `q`, `T` | identifies the instance |
| `value` | the number |
| `route` | *which route produced this* — answered by construction, not inspection |
| `generated_by`, `code_version` | a stale value is detectable and reproducible |
| `status` | `[V]` verified numerically / `[D]` derived / `[F]` fitted / `[I]` imported |
| `tolerance` | the harness needs one, and it belongs with the value |
| `cost_seconds` | makes the 600s cap visible in the data (§4) |

**Cache keys are explicit**: `(function name, declared integer version, the
argument tuple)`. Never a source hash, never a file location. If a function
cannot be moved without invalidating results, the design is wrong. Nothing reads
the cache to *establish* a result — only to skip work.

**Nothing in the repo reads from a scratchpad path**, and nothing `exec`s a
source file to import it.

**Results.** `families/<f>/results/`, created with the first result. Proposed
naming `<family>__<notion>__<sector>.<ext>`, with the plot's data series
alongside it as JSON — the plot is a view, the series is the artifact. A
proposal, feeding the user's open decision on results naming; not a ruling.

## 8. Binary artifact policy **[user]**

**Recommended: track no binaries. Track text.**

| tracked | ignored |
|---|---|
| source, docs, reference JSON/CSV, plot scripts, plot data series | `.npy` `.npz` `.pkl`, `.cache/`, rendered `.png`/`.pdf` |

Rationale, not inheritance. Upstream tracks 52 MB / 804 files deliberately —
but **47 MB of it is one store** (`data/graph_connections/`) for an
architecture-search/percolation activity that is not in our scope, and 775 of
the 804 files are `.npy`. Two further reasons to diverge: some of their tracked
stores predate their current solvers and may not be reproducible, which makes
them evidence rather than data — and one of their tests gates against exactly
such a pickle, so an unreproducible binary silently became an oracle. Our 600s
cap also means nothing we produce *should* be expensive enough to need binary
preservation; if something is, that is a signal, not a storage problem.

**Escape hatch, deliberately narrow.** A value too expensive to regenerate gets
promoted to a reference JSON record (§7), not tracked as a binary. If an array
genuinely must be kept in binary, it sits under `reference/` with a companion
`.json` carrying the same provenance fields, and needs the user's explicit
sign-off. The default is no.

**Decided 2026-08-30 (user): strict no-binaries confirmed, including
`figures/`.** Rendered PNGs referenced by family `theory.tex` files
(`\includegraphics`) are ignored, not tracked — the escape hatch was not
invoked. The generating scripts and the JSON series they read are tracked
either way, so a clean checkout loses no information, only a build step: see
*Compiling the documents* below. The 15 PNGs tracked before this decision
(five `figures/`+`status/` files added since the afternoon, plus ten more)
were untracked with `git rm --cached` — content unchanged on disk, index only.

## 9. Anti-patterns this structure exists to avoid

The checklist is `SOURCE_INVENTORY.md` §6, and it is what to hold a design
review against. The four with the most direct bearing here:

- **The cache must never dictate file placement** (§6.1) — addressed by §7's
  explicit keys.
- **Split a module that does three jobs on the way in** (§6.5) — their file
  boundaries are evidence about the physics, not a template.
- **Duplicate physics deliberately and say so; never duplicate infrastructure**
  (§6.3). Two independent implementations of a notion is a real cross-check;
  two copies of a utility is drift.
- **A result is not finished until it reaches the document that claims to
  summarize the state of knowledge** (§6.7) — this repo's `_agents/` ->
  living-document promotion rule, of which upstream is the cautionary case.

## 10. Still open, routed to the user **[user]**

Recommendations only; the taxonomy is the user's call and the architecture list
is closed.

**Star vs. bipartite — recommend star stays a leaf, no `bipartite` family.**
A family here is a thing we can draw one convergence curve for. Brief §1's
deliverable is a curve against system size, and `K(a,b)` has no canonical
one-parameter size scaling — `a/b` is a free axis. The star fixes `a=1` and does
have one, so complete bipartite is a **solver generality, not a family**.
Reinforcing: upstream's star is not merely a case of its bipartite solver but a
much cheaper *regime* of it — `a=1` takes the state count from `O(n^4)` to
`O(n^2)` and total cost from `~n^7` to `~n^4`. Recommended handling: the
`K(a,b)` stencil lands in `families/graphs/star/` specialized to `a=1` when star
is activated. **Tradeoff:** if a balanced-bipartite family is ever activated,
that one file moves up into shared solvers — a small move, and obvious when it
arrives.

**Reference values — recommend family-local data, shared reader, one schema**
(§7). **Tradeoff:** JSON is bulkier and slower to load than a pickle; at the
sizes the cap permits neither matters, and text is diffable, reviewable in a PR,
and readable without our code.

**Binary artifacts** — §8.

**Results naming** — the proposal in §7, pending the user's decision.


## 11. Gates that used to live in `PATTERN.md`

`PATTERN.md` was narrowed (2026-09-01) to a procedure for **guessing** a closed
form that will land on the exact curve. Verification steps were cut from it on
that test — they protect you from being wrong rather than helping you be right,
and the comparison against exact numerics happens at the end regardless. They
are gates, so they belong here. Two of them already had homes and are only
pointed at:

- **The sign rule** — on a quadratic readout no truncation can exceed the truth,
  so an estimate coming in *above* the exact answer is a type error (applier
  direction, reference row, or sign convention) and not a bad approximation. It
  is `approximations.tex` `prop:signrule`, with the readout split in
  §`sec:whichreadouts`; it is unavailable on `additive_*`/`measurable_*`, whose
  spectral sums are signed.
- **`[GUARD]` versus `[VERIFIED]`** — ask of any check what would have to change
  for it to fail; if the answer is "an edit to the line that computes both
  sides" or "a theorem that is already proved", it is a regression guard on the
  code and must not appear in an evidence column. `theory/README.md`, "A check
  can certify a line of code instead of a theorem".

The rest are recorded here for the first time.

**Gate the kernel against an independent construction.** A bug in `K` corrupts
all nine notions *coherently*, so cross-notion agreement certifies almost
nothing and Phase 0 is the only place such a bug is visible. The oracle **may**
share the moment tensor, the sector superoperator and the minimal projectors —
those three *are* the definition, and an oracle that redefined them would be
testing different physics rather than the same physics twice. It **must** share
none of the closed forms, the factorisation, or the Haar reference. Of those,
**the factorisation exclusion does the most work and must not be softened**: it
is what forces the oracle to propagate the full two-replica operator rather than
a label vector, which is what makes a depth-2 comparison a test of Markovianity
instead of a restatement of it. An oracle that reduces to label space early
agrees with production for the same reason production is wrong when it is wrong.
See "Two Phase 0 oracles, deliberately" for the two that exist and how deep each
one's independence goes.

**Then corrupt the route on purpose and confirm rejection** — see "A gate never
shown to fail is worth what no gate is worth", which carries the measured
corruption table.

**Assert the ergodic-class decomposition rather than remembering it.** One line
does it: `rank K_Haar = 2`, with `K_Haar^2 = K_Haar` and
`K K_Haar = K_Haar K = K_Haar`. What this guards against is not that the
decomposition is false but **using the right property with the wrong witness**,
which passes every identity check because the identities are true — they are
just being checked against the wrong measure. Relatedly: **keep the mixed
sector's all-ones row in every row functional.** Its Haar reference is
`delta_b`, not the support measure, so it contributes exactly `0`; excluding it
because it looks degenerate is a recorded upstream error, and a closed form that
returns the support measure there is wrong by exactly `1.0`.

**Validate a reduced route against the generic one on a non-empty overlap.** A
lumped or symmetry-reduced route and the route it replaces must be compared at
sizes both can reach; an overlap of zero sizes is not a validation, and the
reduced route's reach is not evidence about its correctness.

**Gate every curve on floor, plateau and liveness.** A curve that has reached
the arithmetic floor, or that has gone flat, is not data — and **a too-clean
plateau is a symptom rather than a reassurance**. `numerics.tex`
§`sec:signfloor` for why a passing floor check is not evidence while a firing
one is proof, and for the headroom rule (an extrapolation needs headroom above
the floor, not merely to clear it).

**Vary `q` over at least three values before adding digits to a fitted
constant.** This is an end-stage gate and deliberately not part of the guessing
procedure: `q` is fixed while a formula is being found, and swept once it is.

## Python environment

**Pinned in `environment.yml`, and the environment now EXISTS.**

    /opt/miniconda3/envs/rqc-t2/bin/python

Python 3.14.7, numpy 2.5.2. Full suite: **191 passed, 3 skipped, 13.3 s**, well
inside the 600 s cap. Created 2026-08-29 by the user; agents still do not create
or modify it.

Every measurement taken before that date ran under `qaravan-env` — a borrowed
interpreter belonging to an unrelated project. Numbers from before the switch
should say so. The interpreter is a project
decision, not whatever happened to be on PATH when the first script ran.

Floor requirements, each for a reason rather than a preference:
- `python >= 3.11`
- `numpy >= 2.0` — `shared/kernels.py` uses `np.bitwise_count`, which is a 2.0 API
- `pytest`
- `scipy`
- `mpmath`, `sympy` — reserved for exact-arithmetic verification. The upstream
  eigenvalue series was settled in exact rationals to 40 digits; reproducing that
  class of result needs them.

Conda rather than uv/poetry because conda is the only environment manager present
on this machine and the user already runs two installs. The source repo pins
nothing at all — no `requirements.txt`, `environment.yml` or `pyproject.toml` —
so there is no precedent being broken here, only one being set.

**Creating or modifying the environment is the user's action, not an agent's.**
Writing the spec file is a repo change; creating an env is a change to their
machine. Agents propose the pin and stop there.


## Two Phase 0 oracles, deliberately

Two independent kernel constructions now exist: the Implementer's
(`families/perfect_matching/oracle.py`) and the Auditor's
(`tests/test_independent_kernel.py`). They arrived within minutes of each other
by accident of scheduling. **Keeping both is a decision, not the accident.**

They are independent to different depths. The Implementer's shares the moment
tensor and minimal projectors with production — defensibly, since those *are*
the definition and an oracle that redefined them would be testing different
physics. The Auditor's takes its twirl from invariant theory and touches neither.
So the second one covers the single shared surface that could have carried a
common-mode error in the first.

That concern was retired by measurement rather than argument: production, oracle
and Weingarten-free oracle agree to **3.4e-15** across n=2 (q=2,3) and n=4 (q=2),
both sectors, depths 1–3, as a re-runnable stage.

§9's licence for duplicated *physics* as a real cross-check is the right reading
here. Duplicated *plumbing* remains a defect.

## A gate never shown to fail is worth what no gate is worth

Phase 0 passed first time on the real kernel. The Implementer then fed it two
deliberate corruptions — both bugs this repo has actually shipped or guarded
against — and confirmed it catches them:

| corruption | caught at (same) | caught at (mixed) |
|---|---|---|
| F3, edge-averaged mixture over the same edges | 2.98e-01 | 1.82e-01 |
| transposed applier | 6.23e-01 | 2.71e-01 |

The second row measures `PATTERN` 5's mechanism for the first time on this
family: a transposed applier moves the kernel by **0.62** and the diagonal by
**7.8e-16**. The claim that it is invisible to every diagonal readout is now a
number in a reference file rather than a warning in prose.

**Every gate should carry a stage that verifies it rejects a known-bad input**,
and the same commit that adds a guard either demonstrates it firing or marks it
unvalidated. Two agents reached this independently within an hour — one from a
gate that passed first try, one from a guard that turned out incapable of
failing because both its clauses were identities on the route that called it.

**Name a check for what it verifies.** The recurring defect found in this
codebase's own oracles: each verified a *necessary* condition and was named for
the *sufficient* one. The question to ask of any assert function — *is its name
a necessary condition or a sufficient one, and which does the body check?* Where
they differ, strengthen the body or rename the function. The name is what stops
the next reader re-checking the body.
This matters most exactly where a gate matters most — Phase 0 is the only place
a correlated nine-notion bug is visible, and a gate that has never been seen to
fire has not been shown to be a gate.


## Assumption labels are `A1`, `A6`, `A1''` — task labels are not

`convergence_reductions.tex` §3 makes a grep load-bearing: *"an assumption live
in code but absent from this list is a bug in the list."* That only works if the
labels are greppable.

They currently are not. `grep A2 shared/` returns two hits and **both are false
positives** — an Archivist *task* named A2, not assumption A2. Assumption labels
and task labels share a namespace.

**Task labels take a role prefix** (`ARCH-A2`, `AUD-C5`, `PLAN-P7`); bare
`A<n>` is reserved for assumptions. Cheap, and it restores a check the theory
explicitly relies on.

## What does this check's answer vary with?

The third standing question for any assert function, after *"what wrong inputs
does this also accept?"* and *"is this name a necessary or a sufficient
condition?"*.

It exists because those two both scored `assert_reversible` as **fine**. Its
name is honest — edge-kernel reversibility genuinely is necessary. What neither
question caught is that a necessary condition can also be **constant**: the
function takes `(q, sector, parity)` and no `n`, no layer word, no depth, no
family, so it returns the same answer for every family in the grid and every
family not yet written.

Measured, n=4 q=2 open brickwork: the depth-2 word's detailed-balance residual
is 3.3e-2, and `assert_reversible` returns 2.8e-17 and passes — at the depth
where the property is false. Depths 1 and 3 are clean, exactly the odd/even
split the theory predicts.

**The procedure: read the signature, list what the answer can vary with, and
look for the property's own object in that list.** If the thing the docstring
names as the subject is not among the arguments, the check is about something
else.

## A completion claim belongs in the commit that completes the thing

Never in the artifact ahead of it.

A Planner spawn was killed mid-sweep having already written into `PATTERN.md`:
*"Swept, and G3 now carries a worked number."* **Neither clause was true** —
eleven sites survived, four inside the section that sentence was in, and G3
carried no number. The paragraph was written in the past tense of a pass that
had not yet run, so it read as a record rather than an intention, and the next
reader had no reason to re-check it.

It was caught only because the commit that swept up the in-flight edit said so
in its message. That is luck, not process.

This is the status-label rule turned on its author: **a status label is a
claim**, and one applied to your own unfinished work is the hardest kind to
catch, because everyone downstream treats it as a record.

## Notation is not exempt from the assumption index

The same sweep's convention paragraph asserted a strict ordering
`1 = lambda_0 > lambda_1`. That is **false on the unrestricted kernel**: both
sectors have two closed classes, so the second eigenvalue is also 1 — which is
exactly what the step four lines below it is about.

The convention statement asserted the negation of the failure mode sitting
immediately underneath it, and the two never met **because one was framed as
notation and the other as physics.** Index after you restrict, never before.

A definition that quietly assumes a structural fact is an assumption, and it
belongs in the audit trail like any other.


## The cap is 600s OVERNIGHT ONLY (2026-08-30) — restore 120s after

Raised by explicit user decision, to get exact numerics across the whole grid
in one shift. **This is a temporary budget, not a change of policy.**

The 120s constraint is what forced the `(n-1)!!` recursion, the lumped chains
and the ARPACK gauge — every one of those is a result the cap produced, not a
workaround for it. A standing 600s would have bought none of them.

The user's rider, which is the operative instruction while it is lifted:
*"try not to run expensive stuff until at least a little effort has gone into
thinking about ways to make the code fast."* **Think first, then spend.**

## Writing the documents

The house style for a family `theory.tex` — the four-section skeleton, what §1
carries versus §2, when two notions share a subsection, how terse a subsection
is allowed to be, and where ranges and status go — is **`STYLE_RESULTS.md`**.
The reference implementation is `families/perfect_matching/docs/theory/theory.tex`.
Read both before writing or editing one of these.

## Compiling the documents

    /opt/miniconda3/envs/rqc-t2/bin/tectonic -X compile --outdir <dir> <file>.tex

**Regenerate figures first.** Per §8, rendered PNGs are gitignored, and family
`theory.tex` files `\includegraphics` them — a clean checkout will not compile
until they exist on disk. Each figure is written by its own script, which
lives in `figures/` (e.g. `figures/form_pm.py` writes all of `perfect_matching`'s
`form_pm_*.png`; the star family's are one script per figure) but writes its
output into that family's own `families/<family>/figures/` (e.g.
`families/perfect_matching/figures/`) — the split is per family, not per
boundary condition, so brickwork's two boundary cells share
`families/brickwork/figures/` where a figure covers both. Each script reads the
family's tracked `reference/*.json` / `results/*.json` — run the relevant
script(s) before compiling that family's document.

**Give every family its own output directory.** Every family's writeup is named
`theory.tex`, so a flat output directory makes them collide — the second compile
silently overwrites the first's PDF, and you read the wrong document without any
error. Found the first time two families were compiled together.

All five documents compile clean. Two notes on what the logs say:

- **`convergence_reductions.tex` reports 9 undefined references** and this is
  expected, not a defect: four labels (`prop:add`, `prop:rel`, `prop:meas`,
  `eq:eigendecomp`) live in `convergence_notions.tex`. They resolve when the
  documents are built as one master and render as `??` standalone. Build as a
  master document, or accept them.
- The only other warnings are `\author` (absent by design) and six overfull
  boxes in the family writeup.
