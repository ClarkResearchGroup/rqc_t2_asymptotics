# Source inventory — `graph_t2_simplified`

What exists in the sibling repo `../graph_t2_simplified`, what we would take
from it, what we would deliberately leave, and what we do not yet understand.

Written for someone who has never opened that repo. Survey date **2026-08-29**,
against HEAD `67ab9b8` with 15 uncommitted files. **Nothing has been copied.**
This document is a description, not an import.

Verdicts used throughout:

| verdict | meaning |
|---|---|
| `SHARED-CANDIDATE` | logic that plausibly generalizes across circuit families |
| `PCG-SPECIFIC` | belongs under `families/pm_pcg/` |
| `THEORY-SHARED` / `THEORY-PCG` | `.tex` / notes, with a topic tag |
| `SUPERSEDED-OR-JUNK` | dead ends, stale experiments, superseded versions |
| `UNCLEAR` | genuinely cannot tell yet |

`UNCLEAR` is used freely and on purpose. An honest unknown is cheap; a wrong
classification becomes load-bearing.

**A note on names.** This document deliberately uses the *source repo's* names
(`PCG`, `pm_ensemble`, `complete`, `linear`) because its job is to describe that
repo, and a reader must be able to find the files it cites. Our canonical names
and the translation table live in `families/README.md`; `PCG` is our
`perfect_matching`. Translate on import — see §9 for what the alias actually
denotes, which is not what the name suggests.

---

## 1. Orientation — what that repo actually is

One sentence: *second moments (t = 2) of random circuits on graphs — how many
gates a given graph needs before its circuit ensemble looks like a 2-design,
reduced to one non-negative transfer operator in the Hadamard (domain-wall)
basis, plus a collection of routes for evolving that operator cheaply.*

Four things to know before reading any verdict below.

**It is one week old.** First commit 2026-08-22, HEAD 2026-08-29, 22 commits
total. Nothing there is legacy in the usual sense. What looks stale is a
week-old dead end, not accumulated history. This is why so much of it is
recoverable.

**Its documentation is much better than its structure.** Their `README.md` is a
real repo map with per-module tables. `strong_designs_code/README.md` is a
per-file table with phase numbers and acceptance gates. `ideas/eight_notions_plan.md`
is 1039 lines with proofs and a table naming the script that verifies each
proposition. Module docstrings deliberately carry the mathematics.

This inverts the porting risk. The danger is *not* that we cannot tell what
their code does. It is that their prose is good enough to make copying their
layout feel safe. The mess is structural, and §6 is where it lives.

**Their vocabulary is not our brief's vocabulary.** Our brief names two
techniques: *dominant-eigenvector approximation* and *dominant-label
approximation*. The first phrase appears verbatim exactly once in that repo, in
a note written on the survey date. **The second appears nowhere, in any form.**
Their term is **"max-over-labels"**, plus context-specific phrasings ("which row
wins", "worst-label crossing", "the argmax over h"). Anyone grepping that repo
for our brief's words will wrongly conclude the technique is absent. It is
pervasive and load-bearing.

**Much more of our PCG phase is already done there than the brief assumes.**
See §2 and §9. This is the finding with the largest consequences for sequencing.

---

## 2. The four questions, answered

### 2.1 "Strong measurable error" — pinned down, proved, and computed

Our brief §9 lists this definition as an open question and task I1 as
formalizing it. **It is already formalized over there, with a proof and two
independent numerical certifications.**

The definition. Everything reduces to the **label kernel**

```
K^(p,q)(b, a) = Tr[Pi_a Phi^(p,q)(Pi_b)] / Tr Pi_b,     Pi_c = (x)_i Pi_{c_i}
```

a row-stochastic `2^n x 2^n` Markov kernel on the minimal projectors of the
local commutant. At k = 2 there are exactly two sectors:

- **same-sign** `(2,0)`: `Pi_0 = (I+S)/2`, `Pi_1 = (I-S)/2`. This is the operator
  the repo has computed since day one.
- **mixed** `(1,1)`: `Pi_1 = |Om><Om|`, `Pi_0 = I - Pi_1`. The Pauli-support
  chain; per-edge rule `(3/5, 1/5, 1/5)` at q = 2.

`(0,2)` is *not* a third sector — but only because the Haar gate ensemble is
closed under complex conjugation, which is a property of the gate set and is
therefore asserted rather than assumed. **Weak** = same-sign alone; **strong** =
worse of the two. Then

```
strong measurable error  =  Err_2^full  =  eps_a  =  2 max_sector max_b TVD( K^T(b,.), K_Haar(b,.) )
```

an **equality, not a bound**. Three propositions carry it, all in
`ideas/eight_notions_plan.md` §1.2–1.4:

1. **Prop 1** — the quantity computed is exactly the strong *additive* (diamond)
   error, for any ensemble invariant under independent single-site Haar
   unitaries on both sides. Proof by splitting the trace norm over orthogonal
   `Pi_a`; equality achieved at `rho = Pi_b*/Tr Pi_b*`.
2. **Prop 2** — the *relative* error is a max over **pairs** `(b,a)`, not a
   diagonal. It collapses to `a = b` in the same-sign sector, and for PCG in
   both, but **not in general** — they exhibit a locally invariant non-PCG
   ensemble whose mixed sector beats the diagonal by 5.7x at T=1.
3. **Prop 3** — **measurable error = additive error at k = 2.** The measurable
   error is a supremum over adaptive combs, an SDP over the tester
   (Chiribella–D'Ariano–Perinotti / Gutoski–Watrous) cone. Twirling the tester
   collapses the adaptive cone onto the parallel one, because the memory
   operator `Xi_1` sees two copies of `V_1^T` but only one of `V_2`.

**This is a k = 2 accident and they say so loudly.** At k >= 3 the memory
operator carries two `Y` copies, its commutant becomes `span{I,S}`, and the
argument fails. Do not quote it for higher moments.

Certification: `tester_sdp.py` solves the SDP head-on and confirms
adaptive = parallel to `1e-8`, with two non-vacuity gates (it reproduces
`0.5*||id - D||_diamond = 0.75` at k=1, and on a generic objective the adaptive
cone beats parallel by 33–48%, so the code really does encode adaptivity).

**Consequence for task I1: it is not a formalization task any more.** It is a
*port-and-restate* task. The Implementer's real first job should be re-deriving
this in our structure with the sector abstraction explicit from the start.

### 2.2 The eight convergence notions — enumerated

Our brief §9 says the notions are unenumerated. **They are fully enumerated
over there**, as functionals of the single kernel `K`, with computational status
per notion. Writing `R_b = K^T(b,.)` for the row and `pi_b` for its Haar
reference:

| # | notion | formula | needs |
|---|---|---|---|
| 1 | anticoncentration | `R_0(0)/pi_0(0) - 1`, same-sign | one entry |
| 2 | spectral gap, **weak** | `lambda_2(K^same)` | an eigenvalue |
| 2' | spectral gap, **strong** | worst sector of `lambda_2` | mixed kernel |
| 3 | relative, **weak** | `max_{b,a} \|R_b(a)/pi_b(a) - 1\|`; collapses to `a=b` | diagonal |
| 4 | relative, **strong** | same, worst sector; **no diagonal collapse in mixed** | full pair max |
| 5 | additive, **weak** | `2 max_b TVD(R_b, pi_b)`, same-sign | the whole row |
| 6 | additive, **strong** | same, worst sector | mixed rows |
| 7 | measurable, **weak** | `= #5`, by Prop 3 | nothing extra |
| 8 | measurable, **strong** | `= #6`, by Prop 3 | nothing extra |

The count is 8 because anticoncentration is single and gap/relative/additive/
measurable pair into weak+strong (`1 + 1 + 2 + 2 + 2 = 8`; #2 and #2' are the
gap pair). **All eight are exactly computable with no SDP in the production
path** — the SDP is demoted to a validation oracle that certifies #7 = #5 and
#8 = #6 at small n.

The structural insight worth carrying: their existing routes computed one
number per label (the diagonal `K^T(b,b)`) and **threw the rest of the row
away**. Keeping the whole row costs one extra `O(2^n)` reduction per depth on a
step that already costs `O(|E| 2^n)` — and buys the additive error, which is
also the measurable error. That is why notions 5–8 came almost free.

**Eight or nine?** Our `theory/convergence_notions.tex` skeleton hedges at
"eight-or-nine". **Their plan settles it at eight, and the count is principled
rather than arbitrary**: anticoncentration is a single notion, and the other four
(spectral gap, relative, additive, measurable) each split weak/strong, giving
`1 + 2 + 2 + 2 + 2 = 9`… which is why the arithmetic is worth stating carefully.
Their table numbers the rows `1, 2, 2', 3, 4, 5, 6, 7, 8` — **nine rows under an
eight-notion title**, because `2` and `2'` are numbered as one notion (the
spectral gap) in two versions while `3`–`8` are numbered individually. So the
honest statement is: **five base notions, of which four have weak and strong
versions, giving nine distinct computable quantities that they label as eight.**

Recommendation for `theory/convergence_notions.tex`: **do not inherit the count
as a title.** Structure the document as *five base notions × {weak, strong}
where applicable*, which is unambiguous, and note that the source calls this
"eight". This is a case where lifting their framing would import an off-by-one
that they absorbed by convention and we would inherit as confusion.

**Is their enumeration clean enough to lift the structure from? Yes — with one
change.** Each row already carries exactly the fields our skeleton's Section 2
asks for: the definition as a functional of one object, what it needs
computationally, and its status. What their table lacks is our skeleton's field
(b), *what each notion is sensitive to and blind to* — that has to be written,
not lifted. Their §1.2–1.4 propositions supply the relations for our Section 3
(`measurable = additive` at k=2; `eps_a <= eps_r` within a sector and **false**
across sectors; the diagonal collapse and its hypothesis), which is the section
our skeleton says earns the document.

The single most important structural idea to lift is the framing itself: **all
notions are functionals of one label kernel `K`**. That is what makes the
document a set of readouts on a shared object rather than a list of unrelated
definitions, and it is what lets a rate in one notion convert to another.

### 2.3 The two approximation techniques — both have working examples

**Dominant-eigenvector approximation.** Worked example in
`pm_ensemble/findings.md` §2.2 (the largest section there), formalized in
`pm_ensemble/pcg_formula.tex` and `pcg_notes.tex` §3, coded in
`pm_ensemble/pm_core.py` and standalone in `pm_ensemble/pcg_formula.py`, and
extended to the measurable error in
`strong_designs_code/strong_pcg/koenigs.py`.

The mechanism: the layer's **mean map** on the label density is the quadratic
`F(v) = (v^2 + q^2)/(q^2 + 1)`, and the dominant eigenvector is identified as
its **Koenigs (Schröder) linearizer** `Lam`, the unique analytic solution of
`Lam(F(v)) = lam_inf Lam(v)`, `Lam(v) = (v-1) + O((v-1)^2)`. Every label reads
**one analytic function at a different point**: `gamma(q)` is not a separate
constant, it is the amplitude `A(h)` evaluated at `h = 0`.

**Entanglement with PCG: separable, and the seam is clean.** The *method* —
mean map, Koenigs linearizer, amplitude `A = N Lam(v)^2/(q^2-1)`, readout —
is family-independent. What is PCG-specific is exactly one object: **the
particular quadratic `F`**, which follows from a uniformly random perfect
matching on the complete graph. A different family supplies a different mean
map and everything downstream re-runs. This is the strongest candidate for a
genuine shared abstraction in the whole survey: *shared* = the Koenigs
toolkit parameterized by a mean map; *family-specific* = the mean map.

Two refinements worth inheriting. The `L1`-vs-`L2` readout distinction: the
relative error is a pointwise functional of the top mode so it exponentiates
(`eps_r = e^D - 1`), while the measurable error is an `l1` functional so it
*error-functions* instead (`Err = erf(sqrt(D/2)/2)`), with the **same**
one-parameter family `D(t) = A lam_*^{2t}`. And the boundary problem: the mixed
sector's extremal label sits at `v = q^2(1 - 1/N)`, a distance `q^2/N` from the
**repelling** fixed point `v = q^2`, where `Lam` blows up like `delta^-alpha`.
`koenigs.py` handles this with an exact `delta`-recursion that is stable to
`delta = 1e-300`, which `pm_ensemble/pcg_formula.Lam` cannot do. That numerical
technique is family-independent and is the kind of thing that is expensive to
rediscover.

**Dominant-label approximation.** Worked examples in `pm_ensemble/findings.md`
§2.3/§2.4/§2.4b, `ideas/complete_max_over_labels_proofs.md`, and the "two facts
that make the production run cheap" in `strong_designs_code/README.md`.

**Entanglement with PCG: much worse, and this is the important asymmetry.**
There is no single file that *is* this technique. It is a recurring move
reimplemented per route — `tools/fast_filter.py` (conservative prefilter),
`tools/spectral_modes.py:162` (bracketed version), `tools/fast_architectures.py:974`,
`plots_for_paper/fig_fast_architectures.py`, the `h`-argmax inside `strong_pcg`
— and proved separately, per family, wherever it is proved at all. Each
instance carries its own domain of validity:

- **Complete graph**: max-over-labels collapses onto the all-zeros curve past a
  handover depth `t0(N)`. Verified exhaustively only to `N <= 24`. Two proposed
  proof routes (dual Hahn polynomials; a weight-ordering argument), **neither
  completed**. Payoff if proved: an `O(N^4)` solver becomes `O(N)`.
- **PCG, same-sign**: worst row is `h = n`, *exactly* tied with `h = 0`, for
  every even `n >= 6`. **`n = 4` is a documented exception** — `h = 2` wins
  there by 34%.
- **PCG, mixed**: worst row is the weight-one Pauli `h = 1`, verified over all
  `h` for every even `n <= 28` and `T <= 25`.
- **`derivation.md` assumption A6** — max over labels attained at `k = 0` — is
  the one assumption in that document that is neither definition nor proof, and
  is **false in the large-depth regime**.

So: the dominant-eigenvector approximation has one shared skeleton and one
family-specific input. The dominant-label approximation is, on current evidence,
**a family-specific theorem each time**, with only the *shape* of the argument
shared. Our shared layer should provide the machinery to state and check a
dominant-label claim (compute the full argmax table, certify a handover depth,
record the verified range); it should not provide the claim itself.

**Trap, flagged.** For PCG the `h <-> N-h` tie is **not** a flip or
time-reversal symmetry, and `findings.md` §1.6 warns against reading it as one.
The mechanism is a **rank collapse** (`F K_M = K_M` for a site-covering layer)
which, with per-gate detailed balance, forces `eps_abar(t) = eps_a(t)`.
`pcg_formula.tex` makes the same point algebraically: `A(h) = A(N-h)` because
`f` is even, hence `L` is even in `v` — "the algebraic shadow of the
rank-collapse identity, *not* a time-reversal assumption". Our own README and
brief §4 tell us to bake time-reversal symmetry into shared code from the
start. That standing fact may well be true of the moment operators; the point
is that the most visible symmetry in the PCG work is **not an instance of it**,
and reaching for TRS to explain the label tie would import a wrong
justification for a right answer. See §8.

### 2.4 Volatility — where the live sessions are working

Measured from mtimes and `git status` at survey time. All 15 dirty files were
touched between 12:13 and 12:58 on the survey date; three of them within
minutes of the survey starting.

| area | state | trust now? |
|---|---|---|
| `strong_designs_code/` **asymptotics track** — `asymptotics.py`, `ablation.py`, `figures_asymptotics.py`, `test_asymptotics.py`, `strong_pcg/koenigs.py`, `strong_pcg/fastchains.py`, `pcg_asymptotics_2026-08-29.md` | **being authored right now** | **No.** Snapshot only. Re-survey at port time. |
| `strong_pcg/reduced_notions.py` + `tests/test_reduced_notions.py` | new, untracked, Phase F | **No.** |
| `tools/eight_notions.py`, `tests/test_eight_notions.py`, `ideas/eight_notions_plan.md` | modified today; plan amended 3x in 8 days | **Conclusions yes, line numbers no.** The propositions are stable; the numbers have already been corrected once (HEAD is literally a magnitude correction). |
| `tools/sector_kernels.py`, `tools/eight_notions_reference.py` | committed today, Phases B/C, not dirty | **Mostly.** Landed but young. |
| `pm_ensemble/` **excluding** `strong_designs_code/` | one commit `207e13a` (2026-08-28), untouched since | **Yes.** Closed, self-consistent. |
| `pm_ensemble/fable_review/` | finished 2026-08-26, never touched since | **Yes** — it is finished, though unintegrated (§6.7). |
| `tools/` core solvers, `plots*/`, root scripts | last touched 2026-08-22 to 08-25 | **Yes.** |

Rule of thumb for the A2 port: **anything under `strong_designs_code/` is hot;
everything else has settled.** The hot part is unfortunately also the part that
matters most to us.

---

## 3. Code verdicts

### 3.1 `tools/` — the library (25 modules, ~8,800 lines)

**The shared core.** These are what a family-independent layer would be built
from.

| file | lines | verdict | why |
|---|---|---|---|
| `sector_kernels.py` | 510 | **SHARED-CANDIDATE — highest value** | The unified label-kernel API for both k=2 sectors. Signature is `(edges, q, sector)`; no ensemble anywhere in it. Derives the per-edge kernels from the Weingarten moment tensor rather than hand-writing them, and ships `assert_conjugation_invariance` / `assert_sectors_complete` / `assert_inter_layer_local_invariance` — the sanity oracles that license the sector loop being a genuine supremum. This is the piece to build our shared layer around. |
| `multiplicative_errors_t2.py` | 442 | **SHARED-CANDIDATE** | The t=2 transfer kernel itself; generic over edge lists. Caveat: the `sector='same'` branch (l.145–163) is a hand-written fused path kept bit-for-bit **for cache stability**, so the two sector branches are structurally asymmetric for a non-physics reason. Port the physics, drop the asymmetry. |
| `eight_notions_reference.py` | 730 | **SHARED-CANDIDATE** (with surgery) | The small-n exact oracle: all eight notions from the definitions, by two independent routes. Self-contained by design, and that is the point — it is what every fast route is gated against. Our brief §6 asks for exactly this ("unit tests against small-system exact reference implementations"). **But** it also carries an appended proposition-checking harness, and contains genuinely unreachable duplicate definitions (§6.3). Take the oracle; leave the seam. |
| `eight_notions.py` | 506 | **SHARED-CANDIDATE** (with surgery) | All eight notions on the full `2^n` for any architecture, plus `argmax_table` / `crossing_depths` / `decay_amplitudes` — `argmax_table` is precisely the dominant-label *machinery* we want shared. Contaminated by a hard-coded family menu `architectures(n)` at l.109–120 and a `pcg_layers` that asserts `n` even. Separate the functionals from the menu. |
| `parity_t2.py` | 146 | **SHARED-CANDIDATE** | Clean single-concern module: parity-block structure and the ARPACK subdominant eigenvalue with a safety margin. Good model for what a shared module should look like. |
| `fast_histories.py` | 429 | **SHARED-CANDIDATE** | The live general production route; generic over edge lists. Batched CSR, parity blocks, depth halving, label retirement. |
| `spectral_t2.py` | 186 | **SHARED-CANDIDATE** | Dense `eigh` per parity block, exact, N <= 14. Complementary to `spectral_modes`, not superseded by it. |
| `spectral_modes.py` | 293 | **SHARED-CANDIDATE** | ARPACK partial decomposition with a **certified bracket** via Parseval/interlacing. The certification is the valuable part. Blemish: imports *upward* into `graph_convergence` (§6.4). |
| `sector_t2.py` | 285 | **SHARED-CANDIDATE**, low priority | General `Stab(label)` quotient solver, basis by BFS. Generic and sound, but used by exactly one figure script and one test — stranded rather than dead. **Name is a hazard** (§6.2). |
| `status.py` | 80 | **SHARED-CANDIDATE** | Route guards: calling a REFERENCE or ARCHIVED route raises instead of being silently slow. Excellent idea, zero dependencies. **Under-applied even there** — 2 call sites against at least 4 deprecations. |
| `file_cache.py`, `np_cache.py` | 151 + 85 | **UNCLEAR** | We want disk memoization. We emphatically do **not** want *their* memoization, whose key-hashing semantics have leaked out and now dictate file placement across the repo (§6.1). Take the idea, not the implementation, and settle the key policy before writing a line. |
| `mc_store.py` | 155 | **SHARED-CANDIDATE** | Append-only, concurrency-safe chunk store for Monte Carlo realizations. Dependency-free. Keys on `kind` but the code is kind-agnostic. |
| `graphs.py` | 184 | **SHARED-CANDIDATE** | Graph constructors + name→generator table. |
| `graph_census.py` | 112 | **SHARED-CANDIDATE**, low priority | Enumerate graphs up to isomorphism, validated against OEIS A000088/A001349. Only used by `search_graphs.py`. Relevant only if graph-family search re-enters scope. |
| `figure_common.py` | 225 | **SHARED-CANDIDATE**, cautiously | Figure *policy* — route table, size caps, crossing helpers. Correctly one-directional (nothing in `tools/` imports it) and deliberately holds no cached functions. Good boundary, wrong contents: hard-codes family names at l.161–171. |
| `graph_convergence.py` | 176 | **UNCLEAR / do not port shape** | The four cached entry points are the real public API, and generic. But the file is half API and half pure re-export shim, pinned immovable by cache-key hashing. The *functions* are portable; the *file* is an artifact of their caching bug. |
| `connectivity.py` | 721 | **UNCLEAR** | Three unrelated jobs in one module (§6.5): percolation Monte Carlo, numba mirrors of the same, the shared path helper `get_base_data_dir()`, and four legacy pickle stores with atomic-save/merge/retry. Its own docstring slates the store half for retirement. Percolation is not obviously in our scope at all. |
| `fast_filter.py` | 176 | **UNCLEAR** | Conservative all-ones-label prefilter, no false negatives — generic code, but the *justification* is calibrated on 8-node connected graphs. Whether that calibration transfers is exactly the kind of thing we cannot tell from reading. |

**Family-bound solvers.** Generic-looking, hard-coded inside.

| file | lines | verdict | why |
|---|---|---|---|
| `fast_architectures.py` | 1165 | **PCG-SPECIFIC** (and needs splitting) | PCG / PB / PBFE exact Hamming-weight chains — `KINDS = ('PCG','PB')` at l.75, branch-on-kind at l.560–585 and l.1137. The heaviest module in the repo and the one `pm_ensemble/` leans on. Also mixes at least three concerns (§6.5): log-domain GEMM numerics, three chain constructions, eigenstructure work, a cached curve API, a multiprocessing worker layer, and a pair-basis MC sampler. **The log-domain GEMM inside it is family-independent numerics and should be extracted upward, not carried into `families/pm_pcg/` with the rest.** |
| `complete_graph_t2.py` | 401 | **UNCLEAR** — family-bound but to a *different* family | Hard-coded to `K_N`. Correct and valuable, but the complete graph is not PCG and is not currently in our scope. It is the natural second family if one is ever wanted; until then it has no home in our layout. |
| `bipartite_t2.py` | 277 | **UNCLEAR** — same reason | Hard-coded to complete bipartite `K(a,b)`; also serves the star as `K(1,n-1)`. Same homelessness. |
| `legacy_canonicalizers.py` | 167 | **SUPERSEDED-OR-JUNK**, but load-bearing | Explicitly superseded — its own docstring records three incompatible contracts under one signature, and that plain functions all hash to `md5("")` so the cache cannot tell canonicalizers apart. Yet still imported by `graph_convergence`, `graphs`, `run_full_search.py`, `plots_for_paper/_common.py` and a test. Live by inertia. **Do not port; re-derive the interface.** |
| `curves.py` | 282 | **SUPERSEDED-OR-JUNK** | FROZEN 2026-08-21, superseded by `figure_common._route`, still imported by 10 plot scripts + a test. Kept only for its cost model and cache keys. |
| `mps_t2.py` | 934 | **SUPERSEDED-OR-JUNK** | ARCHIVED and guarded; docstring says revive only for one known label at n >= 20. Contains two parallel stacks (ungraded and Z2-graded). With its 629-line test file this is ~18% of `tools/`+`tests/` maintained for a route nobody may call. |

### 3.2 `pm_ensemble/` — the PCG eigenstructure study

Frozen since 2026-08-28 and internally coherent. This is the cleanest body of
work in the repo and the direct ancestor of our `families/pm_pcg/`.

| file | lines | verdict | why |
|---|---|---|---|
| `pcg_formula.py` | 195 | **PCG-SPECIFIC — port first** | Stdlib-only (`fractions`, `math`), **zero repo dependencies**, deliberately built to hand to someone else. `Lam`, `gamma`, `lam`, `error`, `depth`, `amplitude`. The most portable artifact in the entire source repo; it can move essentially intact. |
| `pm_core.py` | 670 | **PCG-SPECIFIC**, with extractable parts | 40 functions: closed-form `Kbar` entries, brute-force cross-check, character-basis `S_N` isotypic blocks, the shell chain, and the Koenigs/hydrodynamic layer. Imports only `tools.multiplicative_errors_t2`. **Extract upward:** the `S_N`/Schur–Weyl block machinery and the Koenigs utilities (`koenigs`, `koenigs_v`, `x_star`, `lambda_infinity`) apply to any exchangeable ensemble with a scalar mean map. **Leave family-side:** every closed form, all of which assume a uniformly random perfect matching. |
| `checks.py` | 262 | **PCG-SPECIFIC**; **the pattern is SHARED-CANDIDATE** | 8 validation checks: closed form vs brute force, row sums, `S_N` commutation, reversibility, block well-definedness, spectrum reassembly with multiplicity, agreement with the production route. The three-way *closed form vs brute force vs production route* discipline is exactly the correctness harness our brief §6 asks for — generalize the shape, not the contents. |
| `experiments.py` | 571 | **PCG-SPECIFIC** | 12 named experiments reproducing the tables and figures of `findings.md`. |
| `README.md` | 131 | **PCG-SPECIFIC** (orientation) | Folder map plus a T1–T15 target checklist with tick state. The best single orientation document there; encodes what is proved vs open. |

### 3.3 `pm_ensemble/strong_designs_code/` — the strong measurable error

**The most directly relevant code in the survey, and the most volatile.**

| file | lines | verdict | why |
|---|---|---|---|
| `strong_pcg/moments.py` | 68 | **SHARED-CANDIDATE — already migrated upstream** | Now a **re-export shim**; the real content moved to `tools/sector_kernels.py`. Take the destination, not the shim (§6.6). |
| `strong_pcg/chain.py` | 249 | **PCG-SPECIFIC**, thin | Full `2^n` chain; the PCG layer as an exact average over all `(n-1)!!` matchings by prefix-sharing recursion. The recursion is PCG; the surrounding readouts (`additive_error`, chi², `relative_error`) are generic and already partly re-exported from `sector_kernels`. |
| `strong_pcg/lumped.py` | 179 | **PCG-SPECIFIC** | The `(i,j) = (\|A_T ∩ B\|, \|A_T \ B\|)` chain by sequential-exposure DP. Good to n ~ 40. Symmetry-exploiting family code, exactly per brief §6. |
| `strong_pcg/fasth.py` | 216 | **PCG-SPECIFIC** | `h=1` (mixed) and `h∈{0,n}` (same-sign) specializations, `O(n)` states, n ~ 1000. Retained as the oracle for `fastchains.py`. |
| `strong_pcg/koenigs.py` | 268 | **SHARED-CANDIDATE (method) + PCG-SPECIFIC (map)** — the key split | The Koenigs toolkit: `Lam`, `gamma`, boundary exponent `alpha`, `C_kappa`, `lam_star`, three predicted depth slopes. Its **boundary-stable `delta`-recursion** — `delta_{k+1} = delta_k(2q^2 - delta_k)/(q^2+1)`, stable to `1e-300` near the repelling fixed point, accumulating `log Lam` to avoid overflow — is family-independent numerics of real value. The quadratic `F(v) = (v^2+q^2)/(q^2+1)` it is applied to is PCG. **This one file is where our shared/family boundary should be drawn, and it is currently drawn nowhere.** |
| `strong_pcg/fastchains.py` | 498 | **PCG-SPECIFIC** — **HOT** | `fasth.py` refactored to `O(n^2)` flops/layer (n=8192 in 26 s), propagated as a renormalised log-space deviation so nothing floors. Modified during the survey. |
| `strong_pcg/reduced_notions.py` | 340 | **PCG-SPECIFIC** — **HOT, untracked** | All eight notions on the lumped `(i,j)` chain to n ~ 40. Brand new. |
| `verify_identities.py` | 319 | **SHARED-CANDIDATE — high value** | Rebuilds the additive- and relative-error identities from invariant theory **on a deliberately non-PCG ensemble**, importing no `strong_pcg`. It is the counterexample generator that proves the diagonal collapse is not general. Precisely the kind of family-independent correctness asset our brief §6 wants, and it already exists. |
| `tester_sdp.py` | 254 | **SHARED-CANDIDATE**, opt-in | The measurable error as a tester SDP; certifies adaptive = parallel at k=2. Needs `cvxpy`; **~9 min, the only thing in the repo that breaks our 120s cap.** It is a one-time validation oracle, not a production path, so we inherit its *result* and re-run it only if we ever doubt it. |
| `test_plan_claims.py` | 284 | **SHARED-CANDIDATE** (harness) | 26 checks in 0.9 s covering every plan claim not checked elsewhere: `PT_2` conjugacy of the sectors, the `eps_r` squeeze, commutant dimensions behind the k=2-only collapse, which sector dominates. |
| `test_strong_pcg.py` | 316 | **PCG-SPECIFIC** (harness) | Every phase gate, 8–22 s. |
| `asymptotics.py` | 260 | **PCG-SPECIFIC** — **HOT, untracked** | Phases M2–M6: closed form vs exact chains, `fit_kappa`, the q sweep. |
| `ablation.py` | 328 | **PCG-SPECIFIC** — **HOT, untracked** | Which approximation costs the mixed sector its missing constant. Answer: the fluid closure, and only during the growth phase — the erf readout and the Koenigs linearisation are free. **Methodologically this is a model to copy**: an explicit ablation over the steps of an approximation. |
| `test_asymptotics.py` | 275 | **PCG-SPECIFIC** — **HOT, untracked** | 27 checks / 30 s, **including the four the data refuted, pinned in the refuted direction.** Also a practice worth stealing. |
| `production.py`, `figures.py`, `figures_asymptotics.py`, `compare_strong_weak.py` | 123 + 90 + 199 + 210 | **PCG-SPECIFIC** | Depth-vs-n tables and the headline figures. `figures_asymptotics.py` produces the *exact* deliverable shape our brief §1 names: semi-empirical formula converging to exact calculation as n grows. |

### 3.4 `pm_ensemble/fable_review/` — a completed, unintegrated review episode

23 files, 1711 lines, all written within a ~5-hour window on 2026-08-26,
committed once, never touched since. **Nothing outside the folder references
it.** A Claude instance independently re-derived every claim in an external note
and reported back.

| file | verdict | why |
|---|---|---|
| `report_for_fable.md`, `README.md` | **THEORY-PCG** (topic: verification record) | The deliverable and the working record. 15-row verdict table. Read these before touching anything else in the folder. |
| `sdpi_const.py` (51) | **SHARED-CANDIDATE** | Closed form for the Rényi-2 SDPI constant, `rho(q) = log[q(q+1)/(q^2+1)] / log[2q/(q+1)]`. The cleanest theorem-shaped output of the folder. |
| `sdpi.py` (69), `sdpi_full.py` (63) | **SHARED-CANDIDATE** | Powell optimisation of `sup_mu D2(muA)/D2(mu)` over the simplex. The harness is ensemble-agnostic once given a stochastic matrix. |
| `cycle_family.py` (44) | **SHARED-CANDIDATE** | Orthonormal wall bases and principal-angle cosines via `2^k`-dim bases instead of `2^n × 2^n` matrices. Real algorithmic machinery; produced a new two-index dispersion formula. |
| `exp15d.py` (71) | **SHARED-CANDIDATE** | A general `L^p → L^2` fixed-point power-iteration for hypercontractive norms. |
| `verify_props.py` (69), `verify_propB.py` (35) | **SHARED-CANDIDATE** (as regression tests) | Assertion-style validators, same role as `checks.py`. |
| `exp5.py`, `exp5_threeway.py` | **SUPERSEDED-OR-JUNK** | The falsification runs for the repeat-pair mechanism, which came out **false** (residual `O(1/N)`, not `O(1/N^2)`). `_threeway` supersedes `exp5`. Historical value only — but *record the refutation*. |
| `exp15b.py`, `exp15c.py` | **SUPERSEDED-OR-JUNK** | A strict refinement chain into `exp15d`, which establishes the maximiser is `S_N`-invariant so the shell chain suffices. b and c remain only as the small-n validation justifying d's invariance assumption. |
| `exp11.py` → `exp11_closed.py` | **SUPERSEDED-OR-JUNK** | The closed form `g(0) = -(N/2) log p` supersedes the numerical version. |
| `cycle_angles.py`, `cycle_spectrum.py` | **SUPERSEDED-OR-JUNK** | Superseded by `cycle_family.py`, which does the same without `2^n × 2^n` matrices. |
| `exp9_collapse.py` vs `exp9b.py` | **UNCLEAR** | *Not* supersession — different gauges (log-safe shell chain vs row-stochastic `S = D^{-1} M D` to dodge conditioning). Which is right depends on the regime. |
| `exp13.py`, `gap_program.py`, `regauge.py`, `breakage.py` | **SUPERSEDED-OR-JUNK** | One-shot probes. **But preserve one finding**: `breakage.py` locates where `tools.fast_architectures.pcg_label_curve` stops being trustworthy in the large-`eps` burn-in regime. The script is disposable; the boundary it found is not. |

**Do not port any of `exp9b.py`, `exp11_closed.py`, `breakage.py` as-is** — see
§6.8.

### 3.5 `tests/` (12 files, 2839 lines)

| file | verdict | why |
|---|---|---|
| `conftest.py` (4) | **SUPERSEDED-OR-JUNK** as a harness | Four lines of `sys.path` munging. No fixtures, markers, seeding, cache isolation or slow-test gate. There is effectively no harness — every file re-derives its own `Q`, `THRESH`, label generators and dense reference builders. Our brief §6 asks for a real shared harness; **this is a greenfield, not a port.** |
| `test_eight_notions.py` (397) | **SHARED-CANDIDATE** | The most family-generic test: linear/star/circle/complete/pcg/brickwork, gates Phase D against the Phase B oracle, and pins `eps_a <= eps_r` **within** sectors and explicitly *not* across. |
| `test_eight_notions_reference.py` (244) | **SHARED-CANDIDATE** | Gates the oracle itself against two independent routes. |
| `test_sector_kernels.py` (286) | **SHARED-CANDIDATE** | Pins `sector='same'` bit-for-bit against the old routes and both against the oracle. |
| `test_kernels.py` (225) | **SHARED-CANDIDATE** | Pins the readout semantics that a bad restore once silently flipped. Worth having for that reason alone. |
| `test_route_guards.py` (83) | **SHARED-CANDIDATE**, partly | Checks the guards fire. Its second half exists only to keep three copy-pasted exception classes in sync — a test compensating for a missing base class (§6.3). Port the first half; delete the reason for the second. |
| `test_routes_agree.py` (71) | **UNCLEAR** | Cross-route agreement is exactly what we want, but it depends on a pre-2026-08-22 pickle on disk (`data/graph_t2/graph_multerrs.pkl`). A test whose oracle is an opaque binary is only as portable as the binary. |
| `test_float32.py` (149) | **SHARED-CANDIDATE** | Guards blocked summation in `_coldot` — naive float32 reduction moved a crossing by **20 layers**. A hard-won numerical lesson; carry the test even if the code changes. |
| `test_log_matmul.py` (346) | **PCG-SPECIFIC** | Log-domain GEMM and its refuse-rather-than-lie guard. Follows `fast_architectures`. |
| `test_complete_chain.py` (152) | **UNCLEAR** | Complete-graph bound; homeless for the same reason as `complete_graph_t2.py`. |
| `test_reduced_notions.py` (253) | **PCG-SPECIFIC** — **HOT, untracked** | Sits in the shared `tests/` tree while importing `pm_ensemble.strong_designs_code.strong_pcg` (§6.9). |
| `test_mps_t2.py` (629) | **SUPERSEDED-OR-JUNK** | 629 lines testing an ARCHIVED module. |

### 3.6 Root scripts and generated artifacts

| path | verdict | why |
|---|---|---|
| `run_full_search.py` (338) | **SHARED-CANDIDATE** | The only recently-touched root script and well-engineered: cost estimate, dry-run mode, heartbeat, incremental writes, Ctrl-C reporting, and a documented float32-vs-float64 validation. **Its cost-estimate-and-heartbeat pattern is directly relevant to our 120s cap** — it is how you find out a job is too big before running it. |
| `scan_families.py` (97), `search_graphs.py` (130) | **UNCLEAR** | Dormant but valid graph-family sweeps, unmodified since import. Relevant only if graph search re-enters scope; not PCG. |
| `get_data.py` (42), `make_plots.py` (63) | **SUPERSEDED-OR-JUNK** | Spyder `#%%` cell scripts from the original author's workflow, never modified since the initial commit, superseded by `plots_for_paper/`. Both carry a `try/except ImportError` dual-import dance no newer script uses. |
| `__init__.py` (1) | **SUPERSEDED-OR-JUNK** | "Minimal share package for graph plot reproduction" — a fossil of when this repo was a distribution bundle. |
| `plots/` (40 `.py`), `plots_for_paper/` (~14 `fig_*.py`) | **UNCLEAR** | Split by remit (exploratory vs published-figure reproduction), which is a defensible boundary. The `check_*.py` scripts in `plots/` are the independent cross-route agreement checks and are arguably **SHARED-CANDIDATE** misfiled as figure scripts. |
| `data/` (52 MB, 804 of 827 files **tracked in git**) | **UNCLEAR — needs a policy decision** | Deliberate, stated policy: expensive stores tracked, figures not. We should decide our own consciously; 52 MB of binaries in git is a choice, not a default. |
| `.cache/` (292 MB, 19,907 pickles, untracked) | **SUPERSEDED-OR-JUNK** (regenerable) | Pure memoization. Never port; note only that their cache is 5x the size of everything else combined. |

---

## 4. Theory verdicts, with topic tags

Per brief §3, each file gets a rough tag: which approximation it justifies, and
which assumptions it uses. This is what makes the later collation pass tractable.

| file | lines | verdict | topic tag |
|---|---|---|---|
| `ideas/eight_notions_plan.md` | 1039 | **THEORY-SHARED — the single most valuable document** | *Justifies:* the whole error-notion framework; all eight notions as functionals of one label kernel. *Contains:* Prop 1 (additive = diamond), Prop 2 (relative as a max over pairs), Prop 3 (measurable = additive at k=2). *Assumptions:* two-sided single-site local Haar invariance; inter-layer local invariance for `K^T = (K)^T`; conjugation-invariance of the gate set for `(0,2)` not to be a third sector; **k = 2 exactly** for Prop 3. *Caveat:* amended 3x in 8 days, HEAD is a magnitude correction. Conclusions stable, numbers less so. |
| `theory/claude/additive_vs_measurable_2026-08-29.tex` | 389 | **THEORY-SHARED** | *Justifies:* the same three identities, in `.tex` form. *Notable practice worth copying:* explicit per-claim status tags — **[V]** verified numerically, **[D]** derived here, **[I]** imported from a source paper, **[R]** reconstruction. *Assumptions:* as above, plus the `PT_2` conjugacy of the two sectors, which is why weak `eps_r` does not bound the strong error. |
| `theory/belkin_2designs.tex` | 1141 | **THEORY-SHARED** | The user's own paper (Belkin, Allen, Clark) — *"Apparent Universal Behavior in 2nd Moments of Random Quantum Circuits"*. *Justifies:* the **dominant-eigenvector approximation** in its general form — §219–230 give the small-`eps` behaviour as the norm of the projection of `vec(rho_a)` onto the dominant eigenspace, and explain why gap-only estimates are loose (they straighten the "elbows"). Also **Theorem 1**, the diagonal-collapse theorem cited throughout the repo. *Assumptions:* local invariance, and a PSD vectorisation `vec(Phi_E - Phi_Haar) >= 0` — hypothesis (ii), which is exactly what fails in the mixed sector at odd depth. |
| `pm_ensemble/pcg_notes.tex` | 909 | **THEORY-PCG** | Full paper-shaped writeup with a **three-tier confidence discipline** (Propositions proved / Observations exact-and-verified-but-unproven / Conjectures asymptotic). *Justifies:* both approximations for PCG. *Assumptions:* the rank collapse and complementation identity; Schur–Weyl / permutation symmetry; Fourier–Walsh degree filtration. **§5 "Two approaches that do not work"** (Mehler kernel; Feshbach split by degree) is worth its weight — carry the refutations. *Caveat:* its open-problems list is **stale** relative to `fable_review/` (§6.7). |
| `pm_ensemble/pcg_formula.tex` | 99 | **THEORY-PCG** | Compact, self-contained, no preamble — a drop-in fragment. *Justifies:* the dominant-eigenvector approximation only. *Key point:* `gamma(q)` is not a separate constant, it is `A(h)` at `h=0` — all labels read one analytic function at different points. *Assumptions:* `A(h) = A(N-h)` from `f` even ⇒ `L` even in `v`, the algebraic shadow of the rank collapse — **explicitly not a time-reversal assumption**. *Caveat:* the series is centred at `v=1`, not the symmetry centre, so its disc of convergence is lopsided; at `q=2`, `h=N` sits exactly on the radius and diverges. |
| `pm_ensemble/derivation.md` | 313 | **THEORY-PCG** | *What the existing code computes*, not a results document. **§4 "Assumptions, collected"** is a table A1–A8 with a status column and is the most directly reusable object in the folder. *Notable:* A2 (matchings i.i.d. across layers, so depth `t` is `Kbar^t`) is explicitly flagged **false for PB**; A6 (max over labels at `k=0`) is the only entry that is neither definition nor proof and is **false at large depth**. |
| `pm_ensemble/findings.md` | 1313 | **THEORY-PCG** | The results log. *Justifies:* **dominant-eigenvector** (§2.2, dominant eigenvector = Koenigs linearizer of `phi(x) = 2c x(1-x) + r`) and **dominant-label** (§2.3/2.4/2.4b, all-zeros and all-ones exactly tied from depth 1, by rank collapse — §1.6 warns this is *not* a flip symmetry). §2.10–2.12 test and **reject** the Mehler/Ornstein–Uhlenbeck alternative. §2.13 records that a Feshbach split on degree was tested and fails. |
| `ideas/claude_pcg_measurable_asymptotics_2026-08-29.md` | 420 | **THEORY-PCG** (method partly shared) | *Justifies:* the **dominant-eigenvector approximation for the measurable error** — the only place our brief's phrase appears verbatim. *Two shared ideas inside:* the `L1`-vs-`L2` readout (`eps_r = e^D - 1` vs `Err = erf(sqrt(D/2)/2)`, same `D(t) = A lam_*^{2t}`), and the repelling-fixed-point boundary analysis with exponent `alpha(q) = ln((q^2+1)/2)/ln(2q^2/(q^2+1))`. *Caveat:* written the survey day; explicitly says "no numerics were run". |
| `pm_ensemble/strong_designs_code/pcg_asymptotics_2026-08-29.md` | 267 | **THEORY-PCG** — **HOT** | The *results* of the above. **This is our project's deliverable shape, already achieved for PCG**: closed form exact in the same-sign sector (residual `-0.004` layers at n=8192, `→0` like `N^{-1/2}`), right in structure but low by one constant `kappa` in the mixed sector (`kappa(q=2) = 20.1`, N-independent, the only free parameter). Both slopes `dT/d ln n` confirmed to better than 1%. Modified during the survey. |
| `pm_ensemble/strong_designs_code/pcg_measurable_2026-08-28.tex` | 487 | **THEORY-PCG** | The exact-computation results write-up. |
| `pm_ensemble/strong_designs_code/strong_irrep_reduction_2026-08-28.tex` | 549 | **UNCLEAR** | Nominally *the* document defining what the strong measurable error is — but `eight_notions_plan.md` §1.5 says this file "is not in the repo" while a file of that name exists at this path. Stale pointer, later authorship, or two different documents; **not resolved** (§7). Not load-bearing for us either way, since §1.2–1.4 supply the same identities in checked-in-code form. |
| `pm_ensemble/strong_designs_code/pcg_measurable_workplan.md` | 255 | **THEORY-PCG** (process) | The seven-phase work order the package implements. Valuable as a *template for how to sequence this kind of project*, less so for content. |
| `theory/mele_strong.tex` | 2715 | **DO NOT PORT — third-party** | *"Strong unitary designs in optimal depth and space"*, **Teodor Parella-Dilmé** et al. This is an **outside paper draft**, not the user's work. It is the source of the mixed-sector `(3/5,1/5,1/5)` support rule the repo builds on. Keep as a citation; **do not copy the source into our `theory/`** without the user confirming provenance and permission (§8). |
| `ideas/complete_max_over_labels_proofs.md` | 103 | **THEORY-SHARED** (method) / not-our-family (content) | *Justifies:* the **dominant-label approximation**, for the complete graph. Two proof routes (dual Hahn polynomials; weight-ordering), **neither completed**. Verified exhaustively `N <= 24` only. The *shape* of the argument — reduce a max-over-labels to one label past a handover depth — is what generalizes. |
| `ideas/pcg_irrep_block_routes.md` | 373 | **SUPERSEDED-OR-JUNK** | Carries its own STATUS header saying it is superseded by `pm_ensemble/`, and `findings.md` §2.5 refutes two of its hypotheses. Honest self-marking; take the marking, leave the file. |
| `ideas/free_fermion_determinant_formulas.md` | 338 | **UNCLEAR** — different family | Linear graph as free fermions (domain walls). Self-marked VERIFIED at N=6..7. Not PCG. Contains one operational warning worth extracting: the `kernel_matrix` convention keys weights on the **destination** pair value and "this cost an hour to pin down, do not simplify". |
| `ideas/mps_shared_background.md` | 178 | **SUPERSEDED-OR-JUNK** | Design record for `tools/mps_t2.py::apply_layer_shared`, which is ARCHIVED. |
| `ideas/prompt_tester_reduction.md` | 228 | **THEORY-SHARED** (open work) | A work order for the symmetry-reduced tester problem and the **k=3 adaptive gap** — i.e. what to do where Prop 3's k=2 accident stops applying. Not yet executed. Relevant only if we ever go past t=2, which our repo currently does not. |
| `OPTIMIZATIONS.md` | ~1050 | **SHARED-CANDIDATE** (methods) | *"Why the code is fast: one entry per idea, with the measurement that justifies it."* Several sections self-marked **paper-worthy**: the Hadamard/domain-wall basis, symmetry sectors (exponential→polynomial), one diagonalization for every label and depth, stacked iteration, and three exact mathematical reductions. Includes **§6 "Tried and rejected"** and §5d "What has NOT been propagated". Directly serves our brief §6 "profiling / speed-improvement tooling" and the Speed Auditor when spun up. |
| `TODO.md` (~440), `WORKING_NOTES.md` (~3400, 47 headings) | **UNCLEAR** | The live question list and the long-form running log. `WORKING_NOTES.md` is 122 KB. Both are *their* working record, the equivalent of our `_agents/` tier — **by our own two-tier rule these should not be promoted into our living documents at all.** Mine them for specific facts; never port wholesale. |

---

## 5. Destination map — where each thing would land

Verdicts against the actual taxonomy in `families/README.md`. `shared/` is a
placeholder for whatever the Planner names the shared code layer in `PATTERN.md`
— the *split* is asserted here, the *name* is not.

### Into the shared layer

| source | destination | note |
|---|---|---|
| `tools/sector_kernels.py` | `shared/` — kernel core | The spine. Already `(edges, q, sector)`; no family inside it. |
| `tools/multiplicative_errors_t2.py` | `shared/` — kernel core | Drop the cache-driven fused `same` branch (§6.1). |
| `tools/parity_t2.py` | `shared/` — kernel core | Clean as-is. |
| `tools/eight_notions.py` (functionals only) | `shared/` — notions | **Split required**: functionals shared, `architectures()` menu becomes a registry (§6.9). |
| `tools/eight_notions_reference.py` (oracle only) | `shared/` — test harness | **Split required**: oracle shared, appended proposition harness separate, dead duplicates dropped (§6.3). |
| `strong_designs_code/verify_identities.py` | `shared/` — test harness | The non-PCG counterexample generator. Family-independent by construction. |
| `strong_designs_code/test_plan_claims.py` | `shared/` — test harness | 26 claim checks, 0.9 s. |
| `pm_ensemble/checks.py` (**pattern only**) | `shared/` — test harness | Port the closed-form vs brute-force vs production-route discipline, not the PCG contents. |
| `tools/fast_histories.py`, `spectral_t2.py`, `spectral_modes.py` | `shared/` — solvers | The general routes. Fix the upward import in `spectral_modes` (§6.4). |
| `tools/sector_t2.py` | `shared/` — solvers | **Rename on import** (§6.2). |
| `strong_pcg/koenigs.py` (**method only**) | `shared/` — asymptotics | Koenigs linearizer + boundary-stable `delta`-recursion, parameterized by a mean map. The mean map itself goes family-side. |
| `pm_core.py` Schur–Weyl / `S_N` block machinery | `shared/` — symmetry | Applies to any exchangeable ensemble. |
| `fast_architectures.py` log-domain GEMM | `shared/` — numerics | **Extraction required** — currently buried in the most family-bound file in the repo (§6.5). |
| `tools/status.py`, `mc_store.py`, `graphs.py` | `shared/` — infrastructure | Small and clean. |
| `tools/file_cache.py` | `shared/` — infrastructure | **Idea only, not the implementation** (§6.1). |
| `run_full_search.py` cost-estimate + heartbeat pattern | `shared/` — profiling | Directly serves the 120s cap. |
| `OPTIMIZATIONS.md` | `shared/` — profiling notes | Raw material for the Speed Auditor. |

### Into `theory/` (shared, family-independent)

| source | destination |
|---|---|
| `ideas/eight_notions_plan.md` §0–§2 + Props 1–3 | `theory/convergence_notions.tex` §2–§3 |
| `theory/claude/additive_vs_measurable_2026-08-29.tex` | `theory/convergence_notions.tex` §3, + its **[V]/[D]/[I]/[R]** status-tag convention adopted project-wide |
| `theory/belkin_2designs.tex` §219–230 + Theorem 1 | `theory/` — dominant-eigenvector approximation, general form |
| `ideas/complete_max_over_labels_proofs.md` (**argument shape only**) | `theory/` — dominant-label approximation, general form |
| `ideas/prompt_tester_reduction.md` | `theory/` — deferred; only if we go past t = 2 |

### Into `families/perfect_matching/`

| source | destination |
|---|---|
| `pm_ensemble/pcg_formula.py` | `families/perfect_matching/` — moves essentially intact |
| `pm_ensemble/pm_core.py` (closed forms) | `families/perfect_matching/` — after the Schur–Weyl extraction above |
| `strong_pcg/{chain,lumped,fasth,fastchains}.py` | `families/perfect_matching/` — symmetry-exploiting family code per brief §6 |
| `strong_pcg/koenigs.py` mean map `F(v) = (v^2+q^2)/(q^2+1)` | `families/perfect_matching/` — the one family-specific input to the shared Koenigs toolkit |
| `strong_pcg/reduced_notions.py`, `asymptotics.py`, `ablation.py`, `production.py`, `figures*.py` | `families/perfect_matching/` — **all HOT, re-survey first** |
| `pcg_notes.tex`, `pcg_formula.tex`, `derivation.md`, `findings.md`, `pcg_measurable_2026-08-28.tex`, `pcg_asymptotics_2026-08-29.md` | `families/perfect_matching/` — its theory/assumptions/algebra doc, collated (they are six overlapping documents, not six sections) |
| `tests/test_log_matmul.py`, `test_reduced_notions.py` | `families/perfect_matching/` — family tests leave the shared tree (§6.9) |
| `fable_review/` general machinery (`sdpi_const`, `sdpi`, `cycle_family`, `exp15d`, `verify_props`) | **UNCLEAR** — the SDPI/hypercontractivity results are stated for this ensemble but the harnesses are ensemble-agnostic. Needs a judgement call at port time. |

### Into `families/graphs/*` — but note the caveat

`complete_graph_t2.py` → `families/graphs/complete/`;
`bipartite_t2.py` → `families/graphs/star/` (it serves the star as `K(1,n-1)`);
`test_complete_chain.py` → `families/graphs/complete/`;
`ideas/free_fermion_determinant_formulas.md` → `families/graphs/path/`;
`ideas/complete_max_over_labels_proofs.md` (PCG-free content) → `families/graphs/complete/`.

**Caveat, and it is why I previously marked these `UNCLEAR`:** these folders now
exist, so these files technically have destinations — but none of these families
is in scope, and porting into an empty folder is how a repo acquires unmaintained
code. Recommend these stay *inventoried and not ported* until their family is
actually activated. The destination is settled; the timing should not be.

One genuine surprise: **`bipartite_t2.py` is the star's real implementation.**
`families/graphs/star/` and `families/graphs/complete/` are siblings in our
taxonomy, but in their code the star is a *degenerate case of complete
bipartite*, which our taxonomy has no folder for. Flagged for the Planner.

### Deliberately not ported

`curves.py`, `legacy_canonicalizers.py`, `mps_t2.py` + `test_mps_t2.py`,
`get_data.py`, `make_plots.py`, root `__init__.py`,
`ideas/pcg_irrep_block_routes.md`, `ideas/mps_shared_background.md`,
`fable_review/exp5*`, `exp11`, `exp15b/c`, `cycle_angles`, `cycle_spectrum`,
`.cache/`, and `WORKING_NOTES.md` / `TODO.md` as documents.

### Architectures found outside the closed list — a finding, not a folder

Per the Manager's instruction, reporting rather than adding. The source repo has
working code for architectures our taxonomy does not name:

- **`PB` (permuted brickwork) and `PBFE`** — `tools/fast_architectures.py`,
  `KINDS = ('PCG','PB')`, plus `data/fast_arch_mc/` Monte Carlo stores. These are
  the closest relatives of `perfect_matching` in the repo and they matter
  theoretically: unlike plain brickwork they **correlate their layers**, which
  breaks the collapse of the 16 orientation words onto two sectors. Their
  `derivation.md` assumption A2 (layers i.i.d., so depth `T` is `K^T`) is
  explicitly flagged **false for PB**. So PB is the counterexample that shows
  which of our shared assumptions are load-bearing — valuable even if we never
  study it.
- **Fixed graphs beyond our four**: lollipop, hourglass, bridge, tree,
  Ramanujan (`tools/graphs.py`), plus circulants, complete multipartite and
  random regular sweeps (`scan_families.py`), and general `K(a,b)`.
- **Whole-graph census work** — `graph_census.py`, `search_graphs.py`,
  `run_full_search.py`, and 47 MB of `data/graph_connections/`. This is a
  *search over architectures*, an activity our taxonomy has no place for at all.

None of this needs a folder. The PB/PBFE point is the one I would not let drop.

---

### The same thing in one paragraph

**Take:** `tools/sector_kernels.py` as the spine of the shared layer; the
eight-notions framework and its three propositions as shared theory; the small-n
exact oracle (`eight_notions_reference.py`) and the non-PCG counterexample
generator (`verify_identities.py`) as the correctness harness our brief §6 asks
for; the Koenigs method (minus its PCG mean map) plus its boundary-stable
`delta`-recursion; `pcg_formula.py` essentially intact into `families/pm_pcg/`;
the `checks.py` three-way validation *pattern*; `status.py`'s route-guard idea;
`run_full_search.py`'s cost-estimate-and-heartbeat pattern; and
`OPTIMIZATIONS.md` as raw material for shared speed tooling.

**Leave:** every deprecated-but-still-imported module (`curves.py`,
`legacy_canonicalizers.py`, `mps_t2.py` and its 629-line test); their
`file_cache` key-hashing scheme and every structural constraint it imposes;
`connectivity.py`'s three-jobs-in-one shape; the `plots/` vs `plots_for_paper/`
split until we have figures to split; 52 MB of tracked binaries; and all of
`WORKING_NOTES.md` / `TODO.md` as documents.

**Do not yet know:** whether the non-PCG solvers (`complete_graph_t2`,
`bipartite_t2`) have any home in our layout; whether `fast_filter`'s calibration
transfers; what `strong_irrep_reduction_2026-08-28.tex` is.

---

## 6. Structural anti-patterns — do not reproduce

A checklist to hold the new structure against. Each item names files. The point
is to leave the mess behind deliberately rather than by luck.

### 6.1 The caching layer dictates file placement

**The single most damaging pattern in the repo, and the mechanism by which its
structure froze.** `tools/file_cache.py` keys its disk cache on the *hashed
source of the defining module*. The consequences are documented all over their
own code as hard constraints:

- `graph_convergence.py` — the four cached wrappers "must stay physically in
  this file" and must not be "edited for cosmetic reasons", because moving or
  editing them orphans the cache.
- `figure_common.py` — records that a function could **not** be moved there for
  the same reason.
- `legacy_canonicalizers.py` — plain functions all hash to `md5("")`, so the
  cache cannot distinguish one canonicalizer from another.
- `sector_t2.py` — was designed to pass symmetry as block *data* specifically to
  work around this.
- `multiplicative_errors_t2.py:145-163` — the `sector='same'` branch is a
  hand-written fused duplicate kept bit-for-bit **for cache stability**, making
  the two sector branches structurally asymmetric for a non-physics reason.

An infrastructure concern has become a physics-layer constraint, and refactoring
now costs recomputation. **Our rule:** cache keys must be explicit and
content-addressed by *arguments and a declared version*, never by source
location. If we cannot move a function without invalidating results, the design
is wrong.

### 6.2 Names that mislead

- **`sector_t2.py` vs `sector_kernels.py`** — a shared prefix over **unrelated
  concepts**. `sector_t2` is the quotient by the graph's automorphism group
  `Stab(label)`. `sector_kernels` is the `(p,q)` *representation* sectors of the
  k=2 commutant. Nothing warns the reader; anyone skimming will merge them.
- **`subdominant_eigenvalue`** — one name, two different contracts:
  `parity_t2.py:123` (ARPACK, deflated, with a safety margin) and the plain
  dense version in the `eight_notions*` pair.
- **`apply_layer`** — `mps_t2.py:460` (MPS) and `eight_notions_reference.py:266`
  (operator). Unrelated meanings.
- **`__init__.py`** — "Minimal share package for graph plot reproduction",
  describing a purpose the repo outgrew.
- **`fable_review/`** — named after *who reviewed it*, not what it is about.
  Unfindable by subject.

**Our rule:** a shared prefix must mean a shared concept. Name folders for
content, never for provenance or for the agent that produced them.

**Checked and clear: no synonym drift inside the source repo.** The Manager
asked whether that repo treats `linear`/`path` or `circle`/`cycle` as different
objects, or duplicates logic across them. It does not — `tools/graphs.py:171-177`
and `tools/eight_notions.py:109-120` both use `linear` and `circle` exclusively,
with no `path`/`cycle` spelling anywhere. **The alias hazard is entirely at our
import boundary, not inside their code**, which makes it a translation problem
rather than a reconciliation one. Cheaper than feared, and worth stating so
nobody goes looking for a merge that isn't needed.

The real version of "two names for one thing" in that repo is one level up, in
**routes rather than names**: the complete graph is reachable both through the
dedicated `complete_graph_t2.py` stencil and through the generic
`single_edge_layers(complete_graph(n))`, and the star through both
`bipartite_t2.py` as `K(1,n-1)` and the generic route, with
`figure_common._route` hard-coding which one a figure gets. This is deliberate
and documented — multiple correct implementations gated against each other is a
genuine strength — but it means **"which route did this number come from" is a
question their repo can always be asked, and ours should answer by construction.**
Record the route alongside the result.

### 6.3 Copy-paste where a shared definition belongs

- `class ErrorOverflow(OverflowError)` is duplicated **verbatim with its 10-line
  docstring** into `bipartite_t2.py:36`, `complete_graph_t2.py:46` and
  `sector_t2.py:43` — and `tests/test_route_guards.py:77-83` exists *only* to
  assert the three copies stay in sync. **A test compensating for a missing base
  class is a structural smell, not a safety net.**
- `subdominant_eigenvalue` in `eight_notions.py:205` and
  `eight_notions_reference.py:495` are **byte-for-byte identical bodies** with
  docstrings differing by two words.
- `kernel_from_operators` and `haar_kernel_from_operators` are each defined
  **twice in the same file** (`eight_notions_reference.py` at `:289`/`:600` and
  `:314`/`:615`). Lines 289–325 are **unreachable dead code** left at the seam
  where a refactor was appended. This is a live defect: an editor patches the
  wrong one.
- `spectral_t2.stationary` is subsumed by `sector_kernels.stationary`, yet the
  old one is still what `parity_t2` and `fast_filter` import.
- The parity-block restriction is implemented twice **with opposite bit
  conventions** (`spectral_t2.parity_transfer_dense` LSB, `parity_t2.parity_block`
  MSB), safe only because π depends on Hamming weight alone — a coincidence
  doing load-bearing work.
- `perfect_matchings` exists in `eight_notions.py:73`,
  `eight_notions_reference.py:404`, and a third generator in
  `fast_architectures.py`.
- Root-directory resolution is computed three times against three different env
  vars (`RCC_CACHE_DIR`, `RCC_MC_DIR`, `RCC_DATA_DIR`).

Note the distinction we must preserve: `eight_notions.py` vs
`eight_notions_reference.py` having *independent implementations of the physics*
is deliberate and good — two routes agreeing is a real cross-check. But
duplicating a **utility** (`subdominant_eigenvalue`, `perfect_matchings`) buys
nothing and drifts. **Our rule:** duplicate physics deliberately and say so;
never duplicate infrastructure.

### 6.4 Layering inversions

`tools/spectral_modes.py` — a *solver* — imports `no_symmetry` and
`symmetric_labels` **upward** from `graph_convergence.py`, the cached
entry-point layer that sits above it. The dependency arrow points the wrong way,
and it is only there because §6.1 pinned those helpers in place.

`tools/graph_census.py` imports the path helper `get_base_data_dir()` from
`tools/connectivity.py` — a percolation Monte Carlo module. A shared path
utility living inside a physics module means every consumer of paths now depends
on percolation.

**Our rule:** dependencies point one way, from entry points down to solvers down
to utilities. A solver importing from its own caller is a defect.

### 6.5 Modules that do three jobs

- **`connectivity.py` (721 lines)** — percolation Monte Carlo, *plus* numba
  mirrors of the same functions, *plus* the repo-wide path helper, *plus* four
  legacy pickle stores with atomic-save/merge/retry logic. Its own docstring
  admits the store half is slated for retirement.
- **`fast_architectures.py` (1165 lines)** — at least three modules' worth:
  log-domain GEMM numerics, three separate exact chain constructions, the
  Hermitian/probability kernel eigenstructure work, a file-cached curve API, a
  multiprocessing worker layer, and a pair-basis Monte Carlo sampler. **This one
  matters to us specifically**: the log-domain GEMM is family-independent
  numerics buried inside the most PCG-bound file in the repo. Split on the way
  in, or it lands in `families/pm_pcg/` and every later family re-implements it.
- **`eight_notions_reference.py` (730 lines)** — the oracle *plus* an appended
  proposition-checking harness, with the dead duplicate definitions sitting
  exactly at the seam.
- **`graph_convergence.py`** — half public API, half pure re-export shim,
  immovable by §6.1.

**Our rule:** when a source file mixes concerns, the note says so and we split
it on import. Their file boundaries are evidence about the physics, not a
template.

### 6.6 Extraction left a shim instead of updating callers

`strong_pcg/moments.py` is now a **re-export shim** whose own docstring says the
Weingarten machinery moved to `tools/sector_kernels.py` "so that
`pm_ensemble/strong_designs_code` keeps importing it under its old name". The
right refactor was done and then not finished. The shim will outlive everyone's
memory of why it exists.

**Our rule:** when we lift something into the shared layer, update the callers
in the same change. No compatibility shims inside a one-week-old codebase.

### 6.7 Deprecation by prose, and results that never flow back

**Three separate deprecations, none completed, only two enforced in code.**
`status.py` guards exactly `error_histories` and `mps_t2.run`. Meanwhile
`curves.py` is "FROZEN" in a docstring yet imported by 10 plot scripts and a
test; `legacy_canonicalizers.py` is "on the way out" in prose yet still backs
every figure; `connectivity.py`'s pickle stores are "slated for retirement" in a
docstring. A deprecation that only exists in prose is a comment, not a state.

The same failure at the level of *results*: `pm_ensemble/fable_review/` proved
real things — two open problems closed, a closed form for the Rényi-2 SDPI
constant, the repeat-pair mechanism refuted — and **none of it was folded back**.
`findings.md` and `pcg_notes.tex` contain zero mentions of SDPI, Rényi, or χ².
The consequence: **`pcg_notes.tex`'s open-problems list is stale**, listing as
open things that were settled three days earlier in a sibling folder.

**Our rule:** deprecation is a code state (a guard that raises), not a docstring.
And a result is not finished until it has moved into the document that claims to
summarize the state of knowledge — which is exactly our two-tier `_agents/` →
living-document promotion rule. This repo is the cautionary case for it.

### 6.8 Committed code depending on uncommitted temp files

`fable_review/exp9b.py`, `exp11_closed.py` and `breakage.py` each
`open(...).read()` and **`exec`** a file from a **Claude session scratchpad
path** under `/private/tmp/claude-501/...`. That path is session-scoped and will
vanish. Three committed scripts depend on a temp file that is not in the repo —
and `exp11.py` was *both* committed here and left in the scratchpad, so the
committed copy is not the one they read.

**Our rule:** nothing in the repo may read from a scratchpad path. Scratchpad is
for intermediate work that is thrown away; if a script needs it, it belongs in
the repo. Also: never `exec` a source file to import it.

### 6.9 The shared/family boundary drawn in the wrong place, or not at all

- `tests/test_reduced_notions.py` sits in the **shared** `tests/` tree while
  importing `pm_ensemble.strong_designs_code.strong_pcg` — family-specific test
  code in the shared test directory.
- `tools/eight_notions.py` is a genuinely generic set of functionals
  contaminated by a hard-coded family menu at l.109–120 and a `pcg_layers` that
  asserts `n` even. The functionals are shared; the menu is a registry and
  belongs elsewhere.
- `tools/figure_common.py` gets the *direction* right (nothing in `tools/`
  imports it) but hard-codes family names in `_route` at l.161–171.
- `strong_pcg/koenigs.py` mixes a family-independent method (Koenigs
  linearization, boundary-stable `delta`-recursion) with a PCG-specific mean map
  `F(v) = (v^2+q^2)/(q^2+1)`, in one file, with **no seam at all**.

**Our rule:** a family registry is data, not a branch inside a solver. Generic
functionals take the family as an argument and never enumerate families
internally.

### 6.10 No test harness, only tests

`tests/conftest.py` is **four lines** of `sys.path` munging — no fixtures, no
markers, no seeding, no cache isolation, no slow-test gating. Every test file
re-derives its own `Q`, `THRESH`, label generators and dense reference builders.
Meanwhile the slow paths are gated by ad-hoc environment variables
(`RCC_SLOW_SDP`, `RCC_SLOW`) rather than pytest markers.

**Our rule:** the shared harness of brief §6 is a *greenfield build*, not a
port. Reference implementations, tolerances, family fixtures and a slow-test
marker belong in `conftest.py` from the first test.

### 6.11 Two `.tex` files in one folder stating different formulas

`pcg_formula.tex` uses `lam = 2/(q^2+1) + 1/N` (accuracy 0.006 layers);
`pcg_notes.tex` uses `1/(N-1)` (accuracy 0.02 layers). `pcg_notes.tex`'s own
abstract acknowledges the divergence, which makes it a known-and-tolerated
inconsistency rather than an oversight. Whoever ports must choose, and should
know they are choosing.

**Our rule:** one canonical statement of a formula per family, in that family's
theory doc. Alternatives are recorded as alternatives, with the reason.

### 6.12 Documentation quality masking structural debt

Worth stating plainly, because it is the trap most specific to this port. Their
prose is genuinely good — the module docstrings carry real mathematics, the
READMEs are accurate maps, `eight_notions_plan.md` names the verifying script
for every proposition, and `pcg_notes.tex` runs a three-tier confidence
discipline we should copy outright.

Every item in §6.1–6.11 is **documented in their own source**, accurately, by
the people who created it. Documenting a problem is not fixing it, and prose
this good makes the layout feel safer to copy than it is. **The measure of this
port is not whether we understood their code. It is whether our file boundaries
differ from theirs where the concerns differ.**

---

## 7. What we do not yet understand

Kept explicitly, per the `UNCLEAR` discipline.

1. **`strong_irrep_reduction_2026-08-28.tex`.** `eight_notions_plan.md` §1.5
   says the derivation document "is not in the repo" and was unavailable to the
   Phase-7 run; a 549-line file of that name exists at
   `pm_ensemble/strong_designs_code/`. Stale pointer, later authorship, or two
   different documents — unresolved. Low stakes: §1.2–1.4 supply the same
   identities in checked-in-code form.
2. **~~Where the non-PCG solvers go.~~ Resolved by the taxonomy** — see §5.
   `complete_graph_t2.py`, `bipartite_t2.py` etc. now have destinations under
   `families/graphs/*`. What remains open is *when*, not *where*: porting into a
   folder for a family nobody is studying is how a repo acquires unmaintained
   code. Recommend inventoried-not-ported until the family is activated. The one
   genuine structural unknown left is that **the star is implemented as a
   degenerate complete bipartite graph** `K(1,n-1)`, and the taxonomy has no
   `bipartite` folder.
3. **Whether `fast_filter.py`'s no-false-negative guarantee transfers.** The
   code is generic; the calibration is on 8-node connected graphs.
4. **Whether percolation/connectivity is in our scope at all.** 47 MB of
   `data/graph_connections/` and a 721-line module suggest it mattered to the
   paper. It has no obvious relation to convergence-rate asymptotics.
5. **`exp9_collapse.py` vs `exp9b.py`.** Different gauges, not supersession.
   Which is correct depends on a regime we have not characterized.
6. **How much of the mixed-sector `kappa = 20.1` is physics.** It is currently
   the single free parameter in the whole asymptotic picture, fitted and
   N-independent. `ablation.py` attributes the gap to the fluid closure during
   the growth phase. Whether a first-principles `kappa` is reachable is open,
   and it is the most interesting open question we would inherit.
7. **Whether their `data/` stores are reproducible from current code.** 804
   tracked binaries, some predating the current solvers; `test_routes_agree.py`
   gates against a pre-2026-08-22 pickle. If they are not reproducible, they are
   evidence rather than data.

---

## 8. Decisions this survey surfaces

Flagged for the Manager, not decided here.

1. **Task I1 is mis-scoped.** It is written as "formalize the strong measurable
   error, whose definition is not pinned down". It *is* pinned down — proved,
   SDP-certified, and computed to n = 8192. I1 should be rewritten as a
   port-and-restate task with the sector abstraction explicit.
2. **Brief §9's "unenumerated convergence notions" is answered.** The eight
   notions (§2.2) should be promoted into our shared theory now, because the
   shared code will otherwise be built implicitly assuming there is only one —
   which is precisely the risk §9 names.
3. **The time-reversal-symmetry standing fact needs a theory check.** Our README
   and brief §4 say to bake TRS into shared theory and code from the start. The
   PCG `h <-> N-h` tie is **not** TRS — it is a rank collapse, and the source
   repo warns against the confusion explicitly. The standing fact may still be
   true; the point is that its most visible apparent instance is not one. This
   is a Theorist question and is currently load-bearing on a deferred role.
4. **Sequencing: most of the PCG cell may already be done.**
   `pcg_asymptotics_2026-08-29.md` reports a closed form reproducing exact
   depths to 0.004 layers (same-sign, no free parameter) and 0.5 layers (mixed,
   one fitted constant), with both slopes confirmed to better than 1% out to
   n = 8192 — which is the deliverable shape our brief §1 describes. If so, the
   PCG phase's value is mostly as a **workflow test and a restructuring
   exercise**, and the research frontier is either `kappa` from first principles
   or the second family. Worth deciding deliberately rather than discovering
   halfway through.
5. **`theory/mele_strong.tex` is third-party.** *"Strong unitary designs in
   optimal depth and space"*, Parella-Dilmé et al. — an outside paper draft, not
   the user's work, and the source of the mixed-sector support rule. Copying it
   into our `theory/` needs the user's confirmation on provenance. Cite by
   default; copy only if asked.
6. **Binary-artifact policy.** They track 52 MB / 804 files of `.npy`/`.pkl`
   under `data/` deliberately, and ignore a 292 MB cache. We should set our own
   policy in `PATTERN.md` rather than inherit theirs by copying a `.gitignore`.
7. **A2 timing.** `strong_designs_code/` was being actively written *during*
   this survey. Everything else has settled. The hot region is also the most
   relevant region, so A2 should wait for it specifically — and §2.4's table is
   the thing to re-check first.

---

## 9. `perfect_matching` vs `graphs/complete` — the taxonomy question, settled

The user has since settled this directly: **PM and PCG are synonyms for the
perfect-matching ensemble, and `perfect_matching/` is a sibling of
`graphs/complete/`, not nested in it.** The evidence below was gathered
independently and **corroborates that ruling**, so this section is kept as the
supporting detail rather than as an open question — in particular it supplies
*why* they are siblings, which is the part that has to survive into `PATTERN.md`.

**The acronym is never expanded anywhere in that repo.** Searched every `.py`,
`.md` and `.tex`. `PCG`, `PB` and `PBFE` are used as bare labels throughout —
`KINDS = ('PCG', 'PB')` in `tools/fast_architectures.py:75`, with `PBFE`
excluded there for a stated technical reason. **Recommendation: do not adopt the
acronym.** It is undefined even at its source, and it actively invites the wrong
guess ("perfect matching on the complete graph"), which is the reading the user
has ruled out. `perfect_matching` is clearer and already canonical.

**Why they are siblings rather than nested.** The definitive statement is
`tools/eight_notions.py:86`:

> PCG: one layer is a uniformly random perfect matching of all n sites

with `assert n % 2 == 0`. So a PCG layer applies **n/2 disjoint gates
simultaneously**, the pairing drawn uniformly from all `(n-1)!!` perfect
matchings. Whereas the graph routes — including `complete` — define one depth
step as the **average over the edges** of the pair map, i.e. an edge-averaged
single-gate map, not a simultaneous disjoint layer.

Same underlying all-to-all vertex set; **different transfer operators**, and the
repo treats them as such throughout: `complete_graph_t2.py` builds `K_N` as a
seven-point stencil / birth-death weight chain, while `fast_architectures.py`
builds the PCG Hamming-weight chain separately, and `pm_ensemble/checks.py`
validates `pm_core` against `fast_architectures.pcg_chain` — never against
`complete_graph_t2`. Mele/Parella-Dilmé independently name it "the
perfect-matching ensemble, whose layers pair the qubits uniformly at random".

So `perfect_matching/` and `graphs/complete/` are genuine **siblings**: the
complete graph is the *connectivity* both share, and what distinguishes them is
the *layer structure* — simultaneous disjoint matching vs edge-averaged single
gate. The current taxonomy needs no correction.

One caveat worth carrying into `PATTERN.md`: since connectivity and layer
structure are independent axes, a taxonomy that folds them into one tree will
keep producing this question. `families/brickwork/{open,periodic}_boundary/`
splits on boundary condition, `families/graphs/*` splits on connectivity, and
`perfect_matching` splits on layer structure — three different axes at the same
level. That is workable now and worth revisiting before the second family lands.

---

*Living document, owned by the Archivist. Raw findings, dead ends and the
narrative of how this was assembled live in `_agents/archivist/log.md`.*
