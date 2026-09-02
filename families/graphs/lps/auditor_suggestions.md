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

### [correctness] F117 — `shared/orbits.py`'s site convention disagrees with `shared/kernels.apply_layer`'s, by a bit-reversal, and `tests/test_orbits.py`'s dense-vs-lumped check cannot see it because every family it tests happens to be reversal-symmetric — OPEN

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
