# PATTERN — shared vs. family-specific structure

*Living document. Short and current. The design the shared layer is built to,
and the order in which a family's work is done. Working notes are in
`_agents/planner/log.md`; per-file import verdicts are in `SOURCE_INVENTORY.md`
§5 and are not repeated here.*

Status: first pass, written before any code exists. Four items are recommendations
routed to the user, marked **[user]**; everything else is the working default.

---

## 1. The thesis

Every convergence notion in this project is a readout on **one object**: the
label kernel `K^(p,q)(b,a)`, row-stochastic on `2^n` labels, in two sectors
(`same`, `mixed`). Upstream's `tools/sector_kernels.py` already computes it with
signature `(edges, q, sector)` and no ensemble anywhere inside it.

So the shared layer is: **build the kernel, read notions off it, and provide the
machinery each approximation needs.** A family supplies its layer structure, its
symmetry reductions, and one function.

## 2. The asymmetry the design is built on

The two approximation techniques are **not** two instances of one thing, and the
shared layer must not present them as such.

| | dominant-eigenvector | dominant-label |
|---|---|---|
| what it is | a method | a per-family theorem |
| shared part | the whole pipeline: mean map -> Koenigs/Schröder linearizer -> amplitude -> readout | only the *shape* of the argument |
| family part | **exactly one object: the mean map** | the claim, its proof, its verified range, its exceptions |
| upstream state | one file (`strong_pcg/koenigs.py`), method and PCG map fused with no seam | reimplemented per route in at least five places, proved separately where proved at all |
| known failures | — | PCG same-sign has a documented `n=4` exception; `derivation.md` A6 is **false at large depth**; complete-graph collapse verified only to `N<=24`, two proof routes both incomplete |

**Rule.** The shared layer provides machinery to *state and check* a
dominant-label claim — full argmax tables, certified handover depth, recorded
verified range and exceptions. It never provides the claim. No shared code path
takes a label shortcut by default; a family opts in with a claim, and the call
**refuses** outside that claim's verified range rather than extrapolating.

## 3. The shared/family boundary

**Shared** — one implementation, never duplicated per family:

- the label kernel and its sector structure, its Haar reference rows, its
  stationary measures, and its assert-style sanity oracles
- the nine notion functionals (§9)
- general solvers over `2^n` (histories, dense `eigh`, ARPACK with a certified
  bracket)
- family-independent numerics: log-domain GEMM, blocked float32-safe reductions,
  the boundary-stable `delta`-recursion near a repelling fixed point
- the Koenigs toolkit, parameterized by a mean map
- dominant-label *machinery* (argmax tables, handover depth, claim records)
- the correctness harness, the run budget/checkpoint tooling, the cache
- reference values that are deliberately family-independent (§10)

**Family-specific** — redone per family, in `families/<f>/`:

- the layer structure: what one depth step is, as edge sets
- symmetry-exploiting code to reach larger `n`
- the mean map for the dominant-eigenvector route
- the dominant-label claim, with its proof status and verified range
- the asymptotic functional-form guess and any fitted constants
- that family's theory/assumptions/algebra doc, and its reference values

**The two tests to apply at the boundary.**
1. *Does it enumerate families internally?* If yes it is misplaced — a family
   registry is data, not a branch inside a solver (`SOURCE_INVENTORY.md` §6.9).
2. *Would a second family re-implement it?* If yes it is shared, even when it
   currently sits inside the most family-bound file we have. The log-domain GEMM
   is the standing example.

## 4. Shared code layout

Package name is `shared/` — chosen because `SOURCE_INVENTORY.md` §5 already
uses it, so the Archivist's destination map is correct without rewriting.

```
shared/
  kernels.py     label kernel, sectors, Haar rows, stationary measures, assert-oracles
  notions.py     the nine notion functionals (§9), as pure readouts on K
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

**When each appears.** This is a destination map, not a build order. Create a
module when something needs it, not before.

| needed before the first PCG number | needed for the first approximation | needed for the second family |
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
piece with no §5 category of its own; it lands in `labels.py`, per §2.

**Three imports need surgery on the way in**, per `SOURCE_INVENTORY.md` §5:
the log-domain GEMM (extract upward out of `fast_architectures.py`), the notion
functionals (separate from the hard-coded family menu), and `koenigs.py` (split
method from PCG mean map — the seam does not currently exist anywhere).

## 5. What a family supplies

A family folder's Python exposes this and nothing structural beyond it:

| name | type | required |
|---|---|---|
| `layers(n, **kw)` | sequence of edge lists; one depth step | yes |
| `mean_map(v, q)` | scalar map on the label density | for the eigenvector route |
| `label_claim(sector)` | `LabelClaim` (below) | for the label route |
| `routes()` | named exact/reduced routes with their validity ranges | yes |
| `reference/*.json` | that family's reference values | yes |

A `LabelClaim` carries: sector, the claimed dominant label, the certified
handover depth, the verified range in `(n, T)`, the list of known exceptions,
and a proof status tag. **The exceptions list is not optional.** PCG same-sign's
`n=4` and A6's large-depth failure are the reason this field exists.

`routes()` exists so the harness can ask the question upstream can only answer
by inspection: *which route produced this number*. We answer it by construction
— the route name is a field on every recorded value.

## 6. Testing and benchmark harness

Greenfield, not a port: upstream has tests but no harness (its `conftest.py` is
four lines of path munging, and every test file re-derives its own constants).

Three tiers, all gated downward:

1. **Exact oracle, small `n`.** All nine notions from the definitions, by two
   independent routes. Nothing is trusted that is not gated against this.
2. **Cross-route agreement.** The three-way discipline — closed form vs. brute
   force vs. production route — asserted on the *overlap* of the routes'
   declared validity ranges. Generalize the shape, not the contents.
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
because they are what licenses the sector loop being a genuine supremum. The
time-reversal-symmetry standing fact (brief §4) enters here as a **checked
precondition**, never as an assumption baked into a kernel construction — see
§13.1.

**Validity is a code state.** A route outside its declared range raises. A
deprecation is a guard that raises, not a docstring.

## 7. The 120s cap as architecture

The cap shapes the shared layer; it is not something the shared layer works
around.

- **Every sweep is a checkpointed loop over instances ordered cheapest-first**,
  never a monolith. A 120s window always yields some usable rows; the next
  window resumes. Chaining short scripts is allowed; needing hours is not.
- **Estimate before running.** `budget.py` gives every long entry point a cost
  estimate and a dry-run mode, so a job that will not fit is known before it
  starts rather than after 120s.
- **Heartbeat and incremental write.** Partial results are on disk before the
  process ends, however it ends.
- **`cost_seconds` is a recorded field** on reference values (§9), so "can we
  regenerate this?" is answerable from the data.
- One inherited result breaks the cap and must never be re-run here: the tester
  SDP certifying adaptive = parallel at `k=2` (~9 min, needs `cvxpy`). It is
  recorded as an imported external certification, `regenerate: false`.

## 8. Naming conventions

**Notions.** Use *five base notions, four of them with weak and strong versions*
— nine identifiers. Do not inherit "eight" as a count or a title; the source's
own table has nine rows under an eight-notion heading.

```
anticoncentration
spectral_gap_weak    spectral_gap_strong
relative_weak        relative_strong
additive_weak        additive_strong
measurable_weak      measurable_strong
```

**Sectors.** `same` and `mixed`. Upstream's names, kept — they are already
ensemble-agnostic.

**Families.** Canonical names and the alias table live in `families/README.md`.
Translate on import; never propagate a source-repo name.

**Modules.** A shared prefix must mean a shared concept. Upstream's
`sector_t2` / `sector_kernels` name two unrelated things (an automorphism-group
quotient, and the `(p,q)` representation sectors) — rename on import. Never name
a folder for its provenance or for the agent that produced it.

## 9. Data formats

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
| `status` | `[V]` verified numerically / `[D]` derived / `[I]` imported / `[R]` reconstruction |
| `tolerance` | the harness needs one, and it belongs with the value, not in a test file |
| `cost_seconds` | makes the 120s cap visible in the data (§7) |

**Cache keys are explicit**: `(function name, declared integer version, the
argument tuple)`. Never a source hash, never a file location. If a function
cannot be moved without invalidating results, the design is wrong. Nothing reads
the cache to *establish* a result — only to skip work.

**Nothing in the repo reads from a scratchpad path**, and nothing `exec`s a
source file to import it.

**Results.** `families/<f>/results/`, created with the first result. Proposed
naming `<family>__<notion>__<sector>.<ext>`, with the plot's data series
alongside it as JSON — the plot is a view, the series is the artifact. This
feeds the user's open decision on results naming; it is a proposal, not a
ruling.

## 10. Binary artifact policy **[user]**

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
such a pickle, so an unreproducible binary silently became an oracle. Our 120s
cap also means nothing we produce *should* be expensive enough to need binary
preservation; if something is, that is a signal, not a storage problem.

**Escape hatch, deliberately narrow.** A value too expensive to regenerate gets
promoted to a reference JSON record (§9), not tracked as a binary. If an array
genuinely must be kept in binary, it sits under `reference/` with a companion
`.json` carrying the same provenance fields, and needs the user's explicit
sign-off. The default is no.

## 11. The order of experiments and approximations

The written pattern brief §6 asks for. Applies to every family.

| stage | what | approximation introduced |
|---|---|---|
| 0 | Exact, tiny. Full `2^n`, both sectors, all nine notions from the definitions, `n` small. Gate against the shared oracle. | none |
| 1 | Exact, symmetry-reduced. The family's own reduction to reach larger `n`. Gate against stage 0 on the overlap. | none |
| 2 | Dominant-label. Full argmax table, handover depth, verified range, exceptions. Reduced-label routes unlock only inside that range. | first |
| 3 | Dominant-eigenvector. Supply the mean map; take linearizer, `lambda_*`, amplitude, readout. Check *structure* — the slope `dT/d ln n` — before fitting anything. | second |
| 4 | Ablation. Turn off one approximation step at a time against stage 1/2 to find which step costs the accuracy. | none — it removes them |
| 5 | Fit only what survives ablation. Every fitted constant declared with the range it was fitted over. | — |
| 6 | The deliverable: semi-empirical formula converging to the exact calculation as `n` grows (brief §1). | — |

Five rules across the stages:

1. **Never introduce two approximations in one step.** If accuracy degrades you
   must be able to name which one.
2. **Every stage is gated against the previous stage on the overlap**, and the
   overlap must be non-empty before proceeding.
3. **Stage 2 before stage 3.** The argmax table is nearly free from stage 1 —
   the whole row is already computed, and keeping it costs one extra `O(2^n)`
   reduction on a step that already costs `O(|E| 2^n)`. Doing it first also
   means the eigenvector work runs on the *right* label.
4. **Ablate before fitting.** A free constant introduced before stage 4 absorbs
   the diagnosis and you learn nothing.
5. **Each stage's cheapest instance must fit in 120s.** If it does not, that is
   a speed problem for that stage — not a reason to skip to the next.

## 12. Anti-patterns this structure exists to avoid

The checklist is `SOURCE_INVENTORY.md` §6, and it is the thing to hold a design
review against. The four with the most direct bearing here:

- **The cache must never dictate file placement** (§6.1) — addressed by §9's
  explicit keys.
- **Split a module that does three jobs on the way in** (§6.5) — their file
  boundaries are evidence about the physics, not a template.
- **Duplicate physics deliberately and say so; never duplicate infrastructure**
  (§6.3). Two independent implementations of a notion is a real cross-check;
  two copies of a utility is drift.
- **A result is not finished until it reaches the document that claims to
  summarize the state of knowledge** (§6.7) — which is this repo's `_agents/` ->
  living-document promotion rule, and upstream is the cautionary case for it.

## 13. Where I think the brief or the taxonomy is wrong

1. **Brief §4, "bake time-reversal symmetry into shared code from the start",
   is a hazard as written.** The most visible apparent instance in the PCG work
   is a rank collapse, not TRS. A shared kernel construction that *assumes*
   reversibility fails silently on the first family that is not reversible.
   Recommend TRS enter shared code as `assert_reversible(K, pi)` plus a recorded
   per-family status, never as a construction-time assumption. That is correct
   whether or not the standing fact survives Theo's check (task T2), and costs
   one function.
2. **Brief §6's "reference values are family-specific" is not quite true.** The
   most valuable negative-test material is deliberately *nobody's* family — the
   counterexample ensemble exists precisely to not be one. Hence §9's two
   locations under one schema.
3. **Brief §6 over-assigns the asymptotic guess to the family.** The Koenigs
   finding means the *search space* is shared: a family supplies a mean map and
   the functional form falls out of shared machinery. The genuinely
   family-specific part is narrower than the brief implies — the mean map and
   the closure approximation, not the whole form.
4. **"Boundary condition" is not a third axis** (§14, Q2). `open_boundary` is
   path connectivity and `periodic_boundary` is cycle connectivity, so our own
   taxonomy names two objects twice — the alias hazard of `SOURCE_INVENTORY.md`
   §6.2, appearing inside our own tree rather than at the import boundary.
   Belongs in the alias table.
5. **The five-file family template is missing one entry.** A family cannot be
   checked without its reference values, so the template gains `reference/`
   alongside `results/` — created on first use, not pre-made. Nothing else needs
   adding: `routes()` is code and belongs in the family's Python file, not a
   sixth document.

## 14. Recommendations routed to the user **[user]**

Recommendations only. The taxonomy is the user's call and the architecture list
is closed.

### Q1 — Star vs. bipartite: **star stays a leaf; `bipartite` does not become a family.**

A family here is *a thing we can draw one convergence curve for*. Brief §1's
deliverable is a curve against system size, and `K(a,b)` has no canonical
one-parameter size scaling — `a/b` is a free axis. The star fixes `a=1` and does
have one. So complete bipartite is a **solver generality, not a family**.

Reinforcing, from reading the upstream code: the star is not merely "a case of"
the bipartite solver, it is a much cheaper *regime* of it — `a=1` collapses the
state count from `O(n^4)` to `O(n^2)` and the whole cost from `~n^7` to `~n^4`.
Carrying the generality is not free.

Recommended handling: the `K(a,b)` stencil lands in `families/graphs/star/`
specialized to `a=1` when star is activated, and `families/README.md`'s alias
table gains a line recording that upstream implements the star as the degenerate
`K(1,n-1)`. **Tradeoff:** if a balanced-bipartite family is ever activated, that
one file has to move up into shared solvers. Cost of the move is small and the
need for it is obvious when it arrives — which is the right shape of bet under
"lightest thing that works".

### Q2 — Three axes at one level: **accept the flattening, document the grid.**

There are two axes, not three — boundary condition dissolves into connectivity
(§13.4). The seven leaves are seven filled cells of a **connectivity x layer
rule** grid:

| connectivity \ layer rule | edge-averaged single gate | alternating disjoint layers | uniform random matching |
|---|---|---|---|
| path (open chain) | `graphs/path` | `brickwork/open_boundary` | — |
| cycle (periodic chain) | `graphs/cycle` | `brickwork/periodic_boundary` | — |
| complete | `graphs/complete` | — | `perfect_matching` |
| star | `graphs/star` | — | — |

Any tree with one root has one nesting order, so *no* restructuring can carry
two axes — the grid has to be a table whatever the folders look like. Once the
table exists, "is X a sibling of Y?" is answered mechanically (distinct cells
are siblings) and folder paths become mere addresses. It also corroborates the
user's settled ruling: `perfect_matching` and `graphs/complete` share
connectivity and differ in layer rule, which is exactly why they are siblings.

The payoff is not tidiness. The grid **is the registry schema** (§4): a family
is specified to shared code by its coordinates, which is the fix for upstream's
hard-coded family menu inside a solver.

**Tradeoff:** restructuring instead would churn every path citation in
`SOURCE_INVENTORY.md` §5, the family READMEs and `_agents/TASKS.md`, and still
lose an axis. Recommend the table goes into `families/README.md` and the folder
tree stays as it is.

### Q3 — Reference values: **family-local data, shared reader, one JSON schema.**

Location: `families/<f>/reference/*.json`, discovered by the shared harness at a
fixed relative path. Family-independent values (the counterexample ensemble,
Haar references, the inherited SDP certification) at `shared/reference/*.json`
under the identical schema.

Format and required fields are §9. The four fields that make this worth doing
rather than hard-coding numbers in test files: `route` (answers "where did this
number come from" by construction), `code_version` + `generated_by` (a stale
value is detectable and reproducible), `status` (epistemic state legible at a
glance), and `cost_seconds` (whether regenerating fits the cap).

**Tradeoff:** JSON is bulkier than a pickle and slower to load. At the sizes the
120s cap permits, neither matters — and text is diffable, reviewable in a PR,
and readable in ten years without our code. If a value ever gets large enough
for that tradeoff to bite, §10's escape hatch covers it.

### Q4 — Binary artifacts: **track no binaries** — §10, with the rationale there.

---

*Re-run this document once the Archivist's port lands (brief §7): the shared
layout above is asserted against a survey, not against ported code.*
