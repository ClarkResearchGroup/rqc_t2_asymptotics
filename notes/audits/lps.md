# Auditor suggestions — LPS graphs

*Written by the auditors, worked by the Implementer. Per
`Planning/agent-team-layout.md`.*

Entry format:

> ### [correctness] <short title> — OPEN | APPLIED | REJECTED
> **Where:** file and line.
> **Finding:** what is wrong, and the concrete case that shows it.
> **Suggested fix:** or "unclear — needs discussion".

---

# Review C27 — 2026-09-02, Adam Auditor

*Scope: `shared/orbits.py` and `tests/test_orbits.py` (new, committed today),
against `shared/kernels.py` and `theory/convergence_reductions.tex`
`lem:equivariance`. `/opt/miniconda3/envs/rqc-t2/bin/python` (3.14.7, numpy
2.5.2). I did not edit `shared/orbits.py`; findings only.*

### [correctness] F117 — `shared/orbits.py`'s site convention disagrees with `shared/kernels.apply_layer`'s, by a bit-reversal, and `tests/test_orbits.py`'s dense-vs-lumped check cannot see it because every family it tests happens to be reversal-symmetric — APPLIED (confirmed 2026-09-02, second pass)

*Status update, second pass: `shared/orbits.py`'s module docstring, `bit_permute`
and `build_lumped_chain` now consistently use `n-1-i` for "site `i`"
(commit `6cd4fcb`, docstring cites this finding by name), the module
docstring records the derivation, and `families/graphs/lps/lumped.py`'s
`validate_against_reference` adds a star-graph fixture specifically chosen
NOT to be symmetric under `i -> n-1-i`, asserting so before using it
(`lumped.py:150-156`). `tests/test_orbits.py` passes (34/34). This closes
F117 as filed; see F118 below for a related gap the fix did not close.*

**Where:** `shared/orbits.py` module docstring (lines 6–12, "site 0 is the
LSB") and `build_lumped_chain` (uses `(rep >> i) & 1` for "site `i`"), against
`shared/kernels.apply_layer`/`_spread` (`np.moveaxis(cur, (i, j), (0, 1))`,
site `i` = axis `i`) and its docstring "sites leading, site 0 the leading
axis" (kernels.py:696).

**Finding.** `orbits.py` states its bit convention is "matched to
`shared/kernels.py`": label bit `i` (value `2**i`) is site `i`, site 0 = LSB.
This is true of `edge_kernel`'s own 2-bit indexing, but **not** of how
`apply_layer` turns a graph's `edges` list (the same list every family's
`ensemble.edges(n)` hands to both `apply_layer` and, via `orbits.py`, to
`build_lumped_chain`) into label integers. Measured directly: reshaping
`S` of shape `(2,)*n + (1,)` to `(2**n, 1)` (exactly what
`tests/test_orbits.py::_dense_row` does, and the standard way to read a
label out of the array) gives axis `0` weight `2**(n-1)` and axis `n-1`
weight `2**0` — i.e. **axis `i` (= "site `i`" in every `edges` list
consumed by `apply_layer`) is bit `n-1-i` of the label integer, not bit
`i`.** Confirmed with an independent from-scratch computation (star graph
on `n=4` centred at site 0, `edges=[(0,1),(0,2),(0,3)]`, NOT symmetric under
`i -> n-1-i`): `apply_layer`'s row for `b=1` is
`{1: 0.7667, 8: 0.1667, 11: 0.0333, 13: 0.0333}`; the row built by
`orbits.py`'s own convention (`(rep>>i)&1`, `edge_kernel` local indexing) is
`{1: 0.5, 2: 0.1667, 4: 0.1667, 8: 0.1667}` — different labels, different
values. They agree exactly once "site `i`" is reinterpreted as bit `n-1-i`
on the independent side.

**Why the test suite passes anyway.** `tests/test_orbits.py`'s only
dense-vs-lumped oracle (`_check_lumped_matches_dense`, used by
`test_lumped_matches_dense_cycle/_path/_hypercube`) calls `apply_layer` for
"dense" and `build_lumped_chain` for "lumped" on the **same** `edges(n)`.
Because `cycle`, `path` (reflection `i -> n-1-i` is literally the `gens`
used) and `hypercube`'s edges are all set-invariant under `i -> n-1-i` (ring
symmetry, path reflection symmetry, and the bit-complement automorphism of
`Q_3` respectively), the bit-reversal that separates the two conventions is
itself a symmetry of every graph the check has ever been run on, so it is
invisible to all three validated families and to the `n=6,8,10` /
`n=8,16` sweeps. The check genuinely certifies "mass coordinates propagate
correctly under `build_lumped_chain`'s own convention" (i.e. the
`lem:equivariance` item-1 mass-propagation algebra itself looks right); it
does **not** certify "`build_lumped_chain`'s graph is the family's graph as
`apply_layer` would build it" for a non-palindromic edge list, which is the
LPS graph's actual case.

**This is live, not hypothetical, for `graphs/lps`.** `families/graphs/lps/
lumped.py` calls `shared.orbits.build_lumped_chain` at `n=24` on the LPS
Cayley graph's `edges(p, r)` — a generic, non-vertex-symmetric-under-simple-
reversal edge list (vertices are canonical `PSL`/`PGL(2,r)` matrix
representatives in enumeration order; there is no reason for the LPS graph's
adjacency to be invariant under reversing that enumeration index). The
LPS-side check that sounds like a dense cross-validation —
`_validate_vectorized_matches_dense` in `families/graphs/lps/lumped.py` —
does **not** call `apply_layer` at all; it compares `_build_lumped_chain_
vectorized` against `shared.orbits.build_lumped_chain` (both consumers of
the *same* `(rep>>i)&1` convention) on the `n=8` hypercube fixture, so it
validates a speed optimisation, not correctness against `apply_layer`'s
graph. **No dense route has ever been run against a real (small `p,r`) LPS
graph**, so whether the `n=24` lumped chain currently matches what
`apply_layer` would compute on the same `edges(p,r)` is, as far as I can
tell from the repo, unknown.

**Blast radius, stated precisely.** `graphs/complete` and `graphs/star`
(both fully site-symmetric — every permutation of sites is an automorphism)
are unaffected regardless: any relabelling, including reversal, is already
in their `gens`. `graphs/prism` (new, uncommitted) has not been checked here
and should be, since a prism graph's two-cycle structure is not obviously
reversal-invariant under an arbitrary vertex-index assignment. Any future
family whose `edges(n)` vertex numbering is not deliberately palindromic
inherits this silently.

**Suggested fix — pick one, both are cheap, but "trust the label
`b`/`edges` at all" depends on it:**
1. Make `shared/orbits.py` consume the *actual* `apply_layer` site
   convention (axis `i` = bit `n-1-i`) instead of documenting a convention
   that only matches `edge_kernel`'s free-standing 2-bit indexing. This is
   a one-line change in `build_lumped_chain`'s `bi/bj/base/a` computation
   (use `n-1-i`/`n-1-j` in place of `i`/`j`) and in `bit_permute`. Every
   existing test still passes (the reversal cancels identically), and it
   would now ALSO catch a genuinely asymmetric graph.
2. Add one test in `tests/test_orbits.py` that is deliberately **not**
   reversal-symmetric (e.g. the star-centred-at-0 example above, or any
   small LPS fixture with `n_qubits(p,r) <= 12`) to `_check_lumped_matches_
   dense`. Given the current code this test would fail today — which is the
   point: it is the check this class of family actually needs, and its
   absence is why F117 went uncaught in a suite whose stated purpose is
   exactly "no notion goes onto a reduced route until it has reproduced the
   full-space route" (`tests/test_orbits.py::_dense_row`'s own docstring).

Either fix needs the other's test to be believed: (1) without a non-
symmetric regression test is unverified; (2) alone pins the bug without
removing it. I recommend both, in either order, before `graphs/lps/lumped.
py`'s `n=24` numbers are treated as validated. **This is the single
highest-priority item — everything else below is secondary.**

---

### What I checked and found correct

Recorded so it is not re-derived.

- **The mass-propagation derivation itself (`lem:equivariance` item 1,
  `build_lumped_chain`'s `M[o,o'] = sum_{a' in o'} K(rep_o, a')` claim) is
  implemented correctly**, independent of F117. Since the dense-vs-lumped
  check passes to `1e-12` on cycle/path/hypercube even though it is exercising
  a *reversed* copy of those (symmetric) graphs, the underlying mass algebra
  cannot itself be wrong by a coincidence of that magnitude — the two
  independent site conventions would have to cancel by more than luck. F117
  is a graph-identity bug, not an arithmetic one.
- **`pi_mass` reuses `shared.kernels.haar_row` verbatim** (`build_lumped_
  chain` line ~349), so the same-sign parity split and the mixed sector's
  absorbing all-ones exception are inherited from the one audited closed
  form rather than re-derived — this is exactly the discipline my notes'
  "Class 3 — wrong object standing in for Haar" section asks for, done
  right. The absorbing label is always a Stab_G(b)-singleton orbit for
  every `b` (any bit-permutation fixes the all-ones label), so it cannot
  straddle two closed classes under any subgroup.
- **`lumped_row_curve`'s `tvd`/`pair_max` match `shared.notions`'s
  definitions exactly, algebraically, not just numerically.**
  `shared.notions.row_functionals` computes `tvd = maximum(K-H,0).sum(axis=1)`
  (no factor of 2) — `lumped_row_curve`'s `sum_o max(d_o, 0)` is the same sum
  regrouped by orbit, since `K` and `H` are both constant on Stab(b)-orbits
  (`lem:equivariance` item 3) and `max(c*x,0)=c*max(x,0)` for `c=|o|>0`. For
  `pair_max`: mass ratio `d_o/pi_mass_o = (|o| K(b,rep_o) - |o| pi(rep_o))
  /(|o| pi(rep_o)) = K(b,rep_o)/pi(rep_o) - 1`, the `|o|` cancels exactly, so
  it is `pair_functional`'s `|K/H - 1|` read at the orbit representative.
  `valid_rows`'s mixed-sector exclusion is (correctly) left to the caller —
  `lumped_row_curve` computes one row at a time and does not itself max over
  `b` — and every call site in `tests/test_orbits.py` that maxes over `b` in
  the mixed sector does filter the all-ones label explicitly.
- **`test_orbits.py`'s necklace/bracelet oracles are genuinely independent**
  (`_totient`/`_necklace_count`/`_bracelet_count` use only `math.gcd`/
  arithmetic, no call into `orbits.py`), and the corruption tooth
  (`test_corruption_drop_orbit_size_from_pi_mass`) does exercise the
  claimed defect: it drops exactly the `|o|` factor `CONVENTIONS.md`
  §11/`PATTERN.md` item 10 warns about, confirms the corrupted `pi_mass`
  actually differs from the good one before using it, and the resulting TVD
  error (`> 0.05` at every depth checked) is not a rounding-sized deviation.
- **No overflow/dtype risk found at `n=24`.** `_min_uint_dtype(24) =
  uint32`; `canon` is `2**24 * 4` bytes = 64 MB, `orbit_of` is `2**24 * 8`
  bytes = 128 MB (int64, as the docstring says an `np.unique` inverse index
  needs) — both fit comfortably and match the docstring's own accounting
  scaled from its `n=20` example. `bit_permute`'s python-int `perm[i]`
  values never approach `uint32` range at `n<=32`. I did not run the actual
  `n=24` LPS job (out of scope / would need `close_group` on the LPS
  automorphism group, whose order I have not characterised here) — the
  assembly loop's `O(n_orbits * |E|)` Python double loop is exactly what
  `families/graphs/lps/lumped.py`'s own docstring already measured and
  replaced with a vectorized version for that reason, so I did not re-time
  it.

### What I could not check, and why

- Whether the LPS graph at any `(p,r)` small enough to eigendecompose
  densely is, by chance, reversal-symmetric in the vertex-enumeration order
  `_group_elements` produces (which would make F117 currently harmless for
  LPS specifically, though still a latent hazard for the next non-symmetric
  family). I did not run `families/graphs/lps/ensemble.py`'s group
  enumeration — it is `O(r^3)`–`O(r^4)`, and checking this properly means
  building the smallest fixture and running `apply_layer` against
  `build_lumped_chain` on it, which is exactly recommended fix (2) above
  and belongs to whoever owns `graphs/lps/lumped.py` next.
- `families/graphs/prism/ensemble.py` — out of the stated scope (only
  `shared/orbits.py` + `tests/test_orbits.py` plus what's needed to check
  them), not read.

---

# Review of commit `6cd4fcb` — 2026-09-02, Adam Auditor

*Scope: `families/graphs/lps/autgroup.py`, `families/graphs/lps/lumped.py`, the
`relax` strategy and vectorized `build_lumped_chain` in `shared/orbits.py`,
`results/lumped_b0_{same,mixed}.json`, `working_notes.md`'s matching entry.
`/opt/miniconda3/envs/rqc-t2/bin/python` (3.14.7, numpy 2.5.2). I did not edit
any code; findings only.*

### [correctness] F118 — the `[V]`-tagged `n=24` results carry `code_version=3`; the committed code that "generated" them stamps `2` — the headline number is not regenerable from what's in the repo — APPLIED (2026-09-02)

**Status (2026-09-02):** `CODE_VERSION` bumped to 3. Added a `refit`
subcommand (`python -m families.graphs.lps.lumped refit <path...>`) that
reloads a results JSON and re-derives `flat_rate`/`flat_T`/
`entry_flat_rate`/`entry_flat_T`/`pair_max_flat_rate`/`lambda_eff`/
`n_times_one_minus_lambda_eff` from the stored raw curves using the
committed `_flat_from`, then rewrites the JSON with `code_version =
CODE_VERSION`. Ran it on both `lumped_b0_same.json` and
`lumped_b0_mixed.json`: no field changed (every value matches the
previously stored one to 1e-12). See `working_notes.md`'s 2026-09-02 entry.

**Where:** `families/graphs/lps/lumped.py:56` (`CODE_VERSION = 2`) vs.
`families/graphs/lps/results/lumped_b0_same.json` / `lumped_b0_mixed.json`
(`"code_version": 3`, `"generated_by": "families/graphs/lps/lumped.py"`,
`"status": "[V]"`).

**Finding.** `working_notes.md`'s last entry ("Flat-rate scan fixed and
rerun on the stored curves") says the flat-rate/`lambda_eff`/
`n_times_one_minus_lambda_eff` fields (including the reported
`n(1-lambda_eff) = 1.086`) were **not** produced by running `lumped.py`
end-to-end a second time — they were recomputed from the already-stored raw
curves (`depths`..`local_rate`) by a repair pass after a crashed write, and
the JSON's `code_version` was bumped to `3` in that process. But
`lumped.py`'s own `CODE_VERSION` constant, as committed in `6cd4fcb`, is
still `2`; there is no commit anywhere in this family's history (checked
`git log --oneline -- families/graphs/lps/lumped.py`) that ever set it to
`3`, and no recovery/recompute script is committed either (`find` for
`*recover*`/`*recompute*` under the repo returns nothing). So: (1) running
`python -m families.graphs.lps.lumped --b 0` today would write
`code_version: 2`, not `3` — the stored artifact cannot be reproduced
byte-for-byte from the code that supposedly generated it; and (2), more
substantively, **there is no committed code path that takes the raw
`tvd`/`local_rate` curves already in the JSON and produces the stored
`flat_rate`/`lambda_eff`/`n_times_one_minus_lambda_eff` values** — the
`_flat_from` in the committed `lumped.py` may or may not be byte-identical
to whatever ad hoc script did the repair; nothing pins that. This is exactly
my own notes' standing question from C14/C17 ("is it regenerable from
committed code today?") and it answers "no" for the single most-quoted
number in this commit (`n(1-lambda_eff) = 1.086`).

I did not find evidence the *value* is wrong — `_flat_from` as committed is
internally sound (see below) and independently re-deriving `flat_rate` from
the stored `tvd` curve with the committed `_flat_from` would settle this in
under a minute, but T_MAX=660/640 steps means the recomputation itself (not
a rerun of the whole `n=24` propagation) is cheap and I recommend it be done
and the JSON rewritten by the actual committed function before the number is
cited further.

**Suggested fix:** either (a) rerun `_flat_from` on the stored raw curves
programmatically (no re-propagation needed — cheap, seconds) and rewrite the
JSON with `CODE_VERSION` bumped to match in the same commit that does it, or
(b) if the ad hoc repair script still exists somewhere uncommitted, commit
it as the tool that produced these numbers. Either way, `CODE_VERSION` in
the file and `code_version` in every JSON it claims to have generated must
agree before the number is treated as checked-in.

### [correctness] F119 — the A7 guard `lumped.py` runs is not the one `theory_working_notes.tex` prescribes for this family, and the one it does run does not establish "two closed classes" — APPLIED (2026-09-02) — A7 [VERIFIED]

**Status (2026-09-02):** Added `closed_class_count(chain)` to `lumped.py`:
builds the directed graph of nonzero `chain.M` entries, counts strongly
connected components with no outgoing edge to another component
(`scipy.sparse.csgraph.connected_components(connection='strong')`), and
cross-checks with the count of eigenvalues of `M` within `1e-10` of 1 via
shift-invert `eigs`. Validated on a small fixture first (star `n=6`), then
run on the actual `n=24`, `b=0` lumped chains, both sectors: same-sign 2
closed classes (sizes 9453/9232) and 2 unit eigenvalues; mixed 2 closed
classes (sizes 18684/1, the size-1 class the all-ones/identity-Pauli orbit)
and 2 unit eigenvalues. Both sectors give exactly 2 and 2, so **A7 is
marked [VERIFIED]** (not [GUARD]) for this family in `working_notes.md`.
Results recorded in both JSONs (`closed_classes`, `unit_eigenvalue_count`,
`closed_class_sizes`) via `refit(path, extra=...)`, same rewrite as F118.
`_forbidden_orbit_mask`/`max_A7_leak` kept unchanged (still a real, useful
mass-conservation guard, now backed by this independent structural check
rather than standing in for it).

**Where:** `families/graphs/lps/lumped.py:66-79` (`_forbidden_orbit_mask`)
and `:212,256,273-275` (the leak accumulation and `assert max_leak < 1e-9`),
against `families/graphs/lps/theory_working_notes.tex:76-97` (the A7
section, `[GUARD]`).

**Finding.** `theory_working_notes.tex` is explicit and specific about what
is needed here: A7's two-closed-class decomposition is verified only at
`n<=5` for other families, `graphs/lps` was never on that list, and `n=24`
is past the reach of a dense `2^24 x 2^24` `K_Haar` construction that would
let anyone check it directly — so the doc prescribes, "one line": assert
**`rank(K_Haar) == 2`** with `K_Haar^2 == K_Haar` and
`K @ K_Haar == K_Haar == K_Haar @ K`, "by any route on this family that
reads `haar_row` or a per-class `pi_b`" (this is the same guard my own notes
file records as validated against all three recorded Class-3 incidents —
"C1 Class 3", `_agents/correctness-auditor/notes.md`). `lumped.py` calls
`haar_row` (`shared/orbits.py:476`, via `build_lumped_chain`) and never runs
this check, anywhere. What it runs instead — `_forbidden_orbit_mask` plus
`max_A7_leak < 1e-9` — is a **different, weaker property**: it assumes the
two-class decomposition (same-sign parity of `|a|`, mixed all-ones-vs-rest)
and checks only that mass started in `b`'s assumed class never crosses into
the complementary set under this run's own dynamics. A zero leak is
consistent with the decomposition being exactly right, but it is equally
consistent with, e.g., the true ergodic decomposition having *more* than
two classes (mass would still never leave `b`'s own class, and the "leak"
mask — built from the same two-class assumption — would not know to look
for a third class) or with the complementary set being a union of several
classes rather than one. It cannot distinguish "the decomposition is right"
from "the decomposition I assumed happens not to be contradicted by where
`b`'s mass goes." So `_forbidden_orbit_mask`'s docstring claim ("each sector
has two closed classes... mass started inside one must never appear in the
other") is doing double duty as *definition* and *verification*, and only
the second half is actually checked.

**Suggested fix:** add the doc-prescribed `rank(K_Haar) == 2` /
idempotence / absorption check as its own assertion in `lumped.py` (or in
`shared/orbits.py`/`shared/kernels.py` next to `haar_row`, so every caller
gets it), using the same `haar_row(n, Q, sector, b)` object `build_lumped_chain`
already reads — at `n=24` this is a check on a `q^{n}`-length vector times a
small number of matrix-vector products against the *lumped* chain (not a
dense `2^24 x 2^24` object), so it should be affordable at this route's own
scale even though the direct dense check is not. Keep
`_forbidden_orbit_mask`/`max_A7_leak` too — it is a real, useful guard, but
its docstring should say what it actually establishes ("mass conservation
within the assumed decomposition"), not "two closed classes," which is a
claim about the object's structure that this check cannot see.

### What I checked and found correct

- **`autgroup.py`'s structural argument is sound and independently
  reproduced.** Left translations unconditionally automorphisms; right
  translation by `s` an automorphism iff `s^{-1} S s == S` (code computes
  exactly `s^{-1} t s` for `t in S`, matching the docstring's derivation from
  the edge `{v, vs}`); inversion tested, not assumed, against the same edge
  list. `_is_automorphism` checks every seed against `ensemble._build`'s own
  `edges` list, so the two modules' edge conventions cannot silently
  disagree — `autgroup.py` never re-derives an edge convention, it consumes
  `ensemble.py`'s directly. Re-ran the module's own `__main__` demo logic
  independently: `automorphism_generators` gives 13 verified seeds,
  `structural_automorphisms` closes to order 1152, `exhaustive_automorphisms`
  (a genuinely independent distance-preserving-bijection search, each
  candidate re-checked edge-preserving before being kept — so it verifies
  `Aut` exactly, not an upper bound left unchecked) agrees at 1152 exactly,
  confirmed in ~1s wall time. The `48` vs `1152` resolution (48 = the `n=8`
  hypercube fixture's order, transcribed by mistake, never measured on an
  LPS graph) is consistent with everything checkable here: no commit history
  shows `48` ever being computed from `X^{5,3}`'s own edges.
- **`shared/orbits.py`'s `relax` strategy converges to the true orbit
  minimum.** The docstring's argument is sound: for a *finite* group,
  positive words in the generators alone (no inverses needed) reach every
  group element, since `g^{-1} = g^{ord(g)-1}`; so the digraph with edges
  `a -> g(a)` is strongly connected within each orbit using only the given
  generators, and `canon[a] <- min(canon[a], canon[g(a)])` is monotone
  non-increasing and bounded below, hence converges, and its fixed point is
  the orbit min by the strong-connectivity argument. `reduce_generators`
  cannot silently under-generate: it recomputes `close_group` after every
  accepted element and only returns once the running closure's order equals
  `target_order`, raising `AssertionError` otherwise (no default that lets a
  short generating set pass quietly). `tests/test_orbits.py` passes 34/34,
  including the `'relax'`-vs-`'sweep'` cross-check.
- **The vectorized `build_lumped_chain` sums duplicate `(row, col)` entries
  correctly** via `coo_matrix(...).tocsr(); M.sum_duplicates()`, same
  mechanism the reference loop relies on implicitly; `lumped.py`'s own
  `validate_against_reference` pins the two to `<1e-14` including on an
  **asymmetric** star-n=6 fixture, which is the fixture that matters (F117
  is only invisible on reversal-symmetric graphs). Ran this validation
  myself; it passes.
- **The `n(1-lambda_eff) = 1.086` reading needs no `edge_averaged`
  conversion factor.** `graphs/lps`, `graphs/path`, `graphs/cycle`,
  `graphs/complete`, `graphs/star`, `graphs/prism`, `graphs/hypercube` all
  declare `LAYER_RULE = 'edge_averaged'` (grepped every family's
  `ensemble.py`), i.e. one layer is one gate in every family the
  `working_notes.md` comparison table cites — this is a same-convention
  comparison, not a PM-style "one layer is n/2 gates" case, so no factor of
  2 or n/2 needs to be applied or is being silently absorbed.
- **`_flat_from`'s roundoff exclusion is correctly wired**, and is the fix
  the `working_notes.md` entry describes: `exclude` is applied *before* the
  tail median is taken (not just before the scan start), and the kept
  `rate`/`depths` arrays are compacted so a later window slice cannot let an
  excluded (post-`tvd<1e-11`) index back in through `rate[idx:]` on the
  unfiltered array. This is a real fix for the specific bug class C18/C18b
  of this notes file documents (a guard whose tolerance is calibrated
  against a decaying/roundoff-noisy quantity without excluding the noise
  floor first).
- **The orthogonality and A7-leak assertions run over the whole recorded
  history** (`max(...)` over every step to `T_reached`, not just the final
  step), so a transient violation earlier in the run would not be masked by
  a good final value; `max_orth < 1e-9` and `max_leak < 1e-9` are checked
  before results are written, not merely reported.
- **The mixed-sector all-ones handling in `_forbidden_orbit_mask` is
  correctly branched**: for `b != all_ones`, forbidden = the all-ones orbit
  (mass must never leak into the absorbing identity label); for
  `b == all_ones`, forbidden = everything else (once started at the
  absorbing state, mass must stay a fixed point). Both branches were
  exercised in the stored run (`b=0 != all_ones` at `n=24`), and
  `max_A7_leak = 0.0` exactly in both sectors — see F119 for what this does
  and does not establish.

### What I could not check, and why

- **Whether the `flat_rate`/`lambda_eff`/`n_times_one_minus_lambda_eff`
  values stored in the JSON actually match what the *committed*
  `_flat_from` produces on the stored raw curves.** This is directly
  checkable (read `depths`/`tvd` from the JSON, call the committed
  `_flat_from`, compare) and I would have done it, but it is subsumed by
  F118: until `CODE_VERSION` and the JSON's `code_version` agree, a match
  would only show "the current code happens to reproduce a number stamped
  with a version it never had," not that the number is trustworthy
  provenance-wise. Whoever applies F118 should run this comparison as part
  of the fix.
- **The `rank(K_Haar) == 2` guard F119 asks for, on the actual `n=24`
  object.** I did not implement or run it — it needs a decision about
  where it lives (per-call in `lumped.py`, or once in `shared/`) that is the
  Implementer's, not mine to make unasked, and the LPS route only ever
  materialises `haar_row` as a length-`2^24` vector (never a dense
  `2^24 x 2^24` matrix), so the check needs to be phrased in terms of the
  lumped chain `M`, not the dense `K_Haar` the theory doc's "one line" was
  written against — that translation is itself worth a sentence of theory
  before it is coded.
- **`families/graphs/prism/ensemble.py`** and the new, uncommitted
  `sweep.py`/`evec_shape.py`/`sweep_*.json` files — out of scope per the
  task (told to ignore `sweep_*` results; the others were not part of the
  assignment) and not read.

### Ranked summary

1. **F118 (provenance)** — the headline `n(1-lambda_eff)=1.086` result is
   currently not regenerable from committed code (`CODE_VERSION` mismatch,
   no committed recovery script). Not evidence the number is *wrong*, but
   it is currently unverifiable from the repo as it stands. Cheap to fix.
2. **F119 (A7 guard gap)** — the family's own theory doc prescribes a
   specific, cheap structural check (`rank(K_Haar)==2`) for exactly this
   situation (`n` too large for the direct check) and it is not run;
   what runs instead is weaker than its docstring claims. Not evidence of a
   wrong number either (the guard that does run passed, and passing a
   weaker guard is not failing), but it means A7 is still effectively
   `[GUARD]` for this family at `n=24`, not `[V]`, contrary to what a reader
   of `lumped.py`'s docstring (which cites "the A7 guard" as if checked)
   would conclude.
3. Everything under "What I checked and found correct" is genuinely fine —
   F117's fix, the `autgroup.py` structural argument, the `relax` strategy's
   convergence argument, and the vectorized assembly's duplicate-summing are
   all sound and, where checkable in the 120s budget, independently
   reproduced.

**Nothing here is a "the number is wrong" finding** — both F118 and F119
are gaps in what has actually been verified versus what the commit message
and docstrings claim has been verified, which is this project's recurring
failure shape (a plausible number whose backing check either doesn't exist
in the form claimed, or checks a weaker property than its name says).
