# Working notes — Complete graph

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

## 2026-08-30 — Iggy Implementer (complete) — Phase 0 + 0b, PASSED

Interpreter `/opt/miniconda3/envs/rqc-t2/bin/python`. Cap 600 s tonight
(temporary, per `CONVENTIONS.md`). Script `phase0.py`, one run, **26.31 s**
against a **predicted 7.9 s** — the cost model (borrowed from `graphs/path`'s
`SEC_PER_TWIRL_MB = 8.6e-3`) runs **3.3x low** here. Recorded rather than
retuned: the path calibration was made on a mixture of size `n-1` and this
family's is `C(n,2)`, so per-twirl overhead that path amortised over 3 edges is
amortised over 6..28 here. Not a wrong prediction about what it modelled; a
prediction transplanted across families without re-measuring.

**Ensemble.** `LAYER_RULE = edge_averaged`; `layers(n) = [[e] for e in
combinations(range(n), 2)]` — one uniformly random EDGE per layer, i.i.d. across
depth, so `K_T = K^T`. One layer is ONE gate, so `s = T` for this family
(`PATTERN.md` 0.7) and any comparison against `perfect_matching` at equal `T` is
`T` gates against `Tn/2`.

**Phase 0 gate** — production (`shared.kernels.apply_layer`) vs the independent
construction (`tests/test_independent_kernel.py`, invariant-theory twirl on the
full `q^{4n}` two-copy operator). Entrywise `|dK|_max`, both sectors:

| n | q | depths | worst `|dK|_max` | tol |
|---|---|---|---|---|
| 3 | 2 | 1,2,3 | 2.22e-16 | 1.1e-13 |
| 4 | 2 | 1,2,3 | 4.44e-16 | 2.3e-13 |
| 3 | 3 | 1,2 | 7.11e-15 | 1.1e-13 |

**Assert-oracles**, both sectors, `n=3,4 q=2` and `n=3 q=3`: `rank K_Haar = 2`
(A7) exactly; `K_Haar^2 - K_Haar <= 1.7e-16`; `K K_Haar - K_Haar <= 2.2e-16`;
`|K^Tmix - K_Haar| <= 2.8e-14` against a mixing-time-derived power; detailed
balance of `K^5` against **both** parity stationary measures `<= 4.2e-17` (so
**A6 holds for this family at every depth** — the layer word is a single
repeated layer, trivially a palindrome).

`lam_1` (subdominant, `PATTERN.md` 0.6 item 7 indexing, **unrestricted** kernel
so this is the max over the two closed classes): n=3 q=2 **0.600000**, n=4 q=2
**0.753729**, n=3 q=3 **0.533333** — identical in the two sectors at every
instance, as G2's similarity theorem requires.

**S_n-invariance measured here, not inherited.** `max_s ||P_s^T K P_s - K||`
over adjacent transpositions: **0.0e+00 to 1.1e-16** at every instance. This is
the fact every reduction in this family rests on, so it is a gate in `phase0.py`
rather than a sentence.

### Phase 0b — the teeth. Both corruptions caught; the second column is the finding

Corruption 1 is **not** the one `PATTERN.md` names. "An edge-averaged mixture
over the same edges" IS this family, so that corruption is a no-op here — the
same defect (PLAN-D7) the `graphs/path` implementer filed, now on a **second**
family and for the opposite reason. The live wrong rule on `K_n` is
`uniform_random_matching` (= `perfect_matching`): same graph, same edges, one
matching per layer.

`q=2`, margins as `full / diagonal`:

| n | sector | T | wrong layer rule | transposed applier |
|---|---|---|---|---|
| 4 | same | 2 | 5.78e-01 / 2.18e-01 | 2.31e-01 / **4.44e-16** |
| 4 | same | 4 | 2.97e-01 / 1.04e-01 | 3.60e-01 / **4.44e-16** |
| 4 | mixed | 2 | 2.80e-01 / 2.80e-01 | 2.20e-01 / **1.67e-16** |
| 6 | same | 2 | 5.72e-01 / 3.83e-01 | 9.60e-02 / **0.0e+00** |
| 6 | mixed | 4 | 2.86e-01 / 2.86e-01 | 1.46e-01 / **0.0e+00** |
| 8 | same | 4 | 3.87e-01 / 3.87e-01 | 8.67e-02 / **0.0e+00** |
| 8 | mixed | 2 | 5.79e-01 / 5.79e-01 | 1.15e-01 / **0.0e+00** |

(n=4 against the independent oracle; n=6, 8 against the already-gated production
route, labelled as such in `reference/phase0.json`.)

Two things worth reading off:
1. **`PATTERN.md` 0.6 item 1's blindness is now a number for this family, and it
   is `0.0e+00`** at n=6 and n=8 — not merely "at machine epsilon" but bit-exact.
   No tolerance will ever catch a transposed applier on a diagonal readout here.
   The transposed applier moves the full kernel by `9.6e-2 .. 3.6e-1`.
2. **The transposed margin SHRINKS with n** (2.3e-1 at n=4 -> 5.2e-2 at n=8,
   same sector, T=2) while the wrong-layer-rule margin does not. Worth knowing
   before anyone picks a fixed absolute tolerance for a large-`n` gate.

Third tooth, for the *other* gate in the file (`T -> infinity` gives Haar):
fed the auditor's C1 Class 3 corruption — the stationary/trace measure standing
in for the Haar row. Residual against the wrong reference **2.98e-01** (same) and
**1.00e+00** (mixed), against a `4.5e-13` tolerance, and the wrong reference has
**rank 1** where Haar has rank 2. Caught on both.

Record: `families/graphs/complete/reference/phase0.json`.

## 2026-08-30 — Iggy Implementer (complete) — the reduced route, GATED

`chains.py` (route) + `gate.py` (its gate). **0.05 s** for the whole gate; the
dense side at n=8 is what costs, and it is under a second.

### The reduction, stated so it can be checked rather than believed

The layer averages over ALL `C(n,2)` edges, so it commutes with `S_n` (measured
in `phase0.py` at `0.0e+00 .. 1.1e-16`). Therefore:
- `delta_b` is `Stab(b) = S_h x S_{n-h}`-invariant, so `K^T(b,.)` is constant on
  `Stab(b)`-orbits at every depth. An orbit is `(k,l)`: `k` = `|a ∩ b|`,
  `l` = `|a ∩ b^c|`. **`(h+1)(n-h+1)` states.**
- `K` commutes with `Stab(b)`, so the orbit process is **strongly lumpable** and
  its transition matrix is exact.
- Only **`n+1` distinct rows**, one per `h`.

So label-resolved quantities for the whole family cost `O(n^3)` per depth.
`h=0` collapses to the `n+1`-state **Hamming-weight chain** (`O(n)` per depth) —
that is the anticoncentration/single-label curve and NOT the max over labels.

**`orbit_transition` is derived by counting pairs**, from the 4x4 edge kernel:
each of the `C(n,2)` edges is classified by its two endpoints' (region, bit),
four categories `B1,B0,Z1,Z0`. Not read off a dense matrix, so the gate below is
a real comparison of two constructions rather than a restatement.

### The gate — reduced vs dense `2^n`, n=6 and n=8, both sectors, depths 1..6, all h

Worst over `h = 0..n` and `T = 1..6`:

| n | sector | `W` | masses | within-orbit spread | TVD | eps_r (relative) | tol |
|---|---|---|---|---|---|---|---|
| 6 | same | 3.3e-16 | 1.9e-15 | 4.2e-17 | 7.8e-16 | 4.4e-15 | 9.1e-13 |
| 6 | mixed | 3.3e-16 | 6.7e-16 | 2.8e-17 | 3.3e-16 | 1.8e-15 | 9.1e-13 |
| 8 | same | 7.8e-16 | 2.1e-15 | 4.2e-17 | 8.9e-16 | 5.6e-15 | 3.6e-12 |
| 8 | mixed | 7.8e-16 | 2.0e-15 | 1.7e-17 | 1.1e-15 | 4.8e-15 | 3.6e-12 |

**The within-orbit spread column is the licence, measured**: `<= 4.2e-17`. If the
dense row were not constant on orbits the lumping would be illegal however well
the masses agreed.

**A tolerance-scale finding, recorded because it looked like a route failure.**
The first run failed at `n=8, same, h=8, T=1` with `4.55e-12` against
`tol(8) = 3.6e-12`. It was `eps_r`, compared ABSOLUTELY: both routes give
`eps_r = 3288.6` and they differ by `4.5e-12`, i.e. a **relative** `1.4e-15`.
The masses are probabilities `<= 1`; `eps_r` is their ratio to a reference whose
smallest supported class mass is `3.0e-5` at n=8, so the same absolute error
lands `3.3e3` times larger. An absolute tolerance on `eps_r` is a tolerance on a
different object. Fixed by comparing `eps_r` relatively and everything else
absolutely, with the mechanism written at the assert. **The tolerance was
diagnosed, not loosened** — and the amplification factor `1/Pi_min` is the thing
to carry, not a constant.

### Structure, from the same run

- `sum_O m(O) = 2^n` to `2.3e-13` (n=8), for every `h`, both sectors.
- **Detailed balance of the lumped chain against the lumped reference:
  `<= 4.2e-17` (same), `<= 1.7e-16` (mixed)**, every `h`, n=6 and 8. This is THE
  guard for a mass-carrying lumped route.
- **Weight bandwidth `|w - w'|`: exactly 2 in same-sign, exactly 1 in mixed**,
  every `h`, both sizes. Confirms upstream's "exactly tridiagonal, decoupled
  even-h and odd-h chains" for same-sign — and records that **the mixed sector
  is tridiagonal in steps of ONE and therefore does NOT decouple by parity.**
  Upstream's tridiagonality statement is same-sign only; do not carry it across.

### Teeth on this gate — multiplicities dropped (audit C1 Class 1)

Ran the reduced route carrying per-representative values instead of class masses,
n=6, q=2, `h = 0, 2, 3`, both sectors, T=1..6:

| sector | h | T | true TVD | dropped | under-report | mass sum |
|---|---|---|---|---|---|---|
| same | 0 | 2 | 4.6552e-01 | 2.4850e-01 | 1.87x | 0.8283 |
| same | 3 | 6 | 1.4822e-01 | 4.7203e-02 | **3.14x** | 0.2884 |
| mixed | 0 | 6 | 1.2588e-01 | 4.3122e-02 | 2.92x | 0.3373 |
| mixed | 3 | 2 | 6.7400e-01 | 3.2318e-01 | 2.09x | 0.4215 |

Always an **under-report** (1.4x to 3.1x), as the direction argument requires —
so no upper-bound assertion can catch it, and the under-report is the direction
that manufactures design certificates. **The normalisation guard `sum_O P[O] = 1`
fires at every single instance**, at 0.83 down to 0.29. That is the guard.

Records: `families/graphs/complete/reference/reduced_gate.json`.

## 2026-08-30 — Iggy Implementer (complete) — THE HEADLINE: g_out(1), both sectors, n = 4..80

`spectral.py`, **1.47 s** for everything below (predicted 1 s). Reach is `n = 80`
inside a second, and it is not near any wall.

### The route: the whole distinct `2^n` spectrum off one `O(n^2)` matrix

`K` commutes with `S_n`, and `{0,1}^n` as an `S_n`-set is `(+)_h M^{(n-h,h)}`, so
**only two-row irreps appear**. `S^{(n-j,j)}` sits in `M^{(n-h,h)}` iff
`j <= min(h, n-h)`, with multiplicity one because `(S_n, S_h x S_{n-h})` is a
Gelfand pair. So the `Stab(b)`-invariant subspace is `K`-invariant and
`spec(K|W_b) = ∪_{j <= min(h,n-h)} spec(B_j)`, each value once. **At
`h = floor(n/2)` every distinct eigenvalue of the `2^n` kernel appears in an
orbit chain of `(n/2+1)^2` states.**

Measured, not asserted (`stage_gate`): the dense `2^n` kernel at n=6 (64 states)
has **15** distinct eigenvalues and the 16-state orbit chain has the same 15,
worst mismatch **0.0e+00**; at n=8 (256 states) **24** distinct against the
25-state chain's 24, worst mismatch **0.0e+00**. Both sectors.

Multiplicities are lost this way and the distinct values are not — recorded
because `PATTERN.md` 0.6 item 7 asks for `(value, multiplicity)` pairs; the
multiplicity is `dim S^{(n-j,j)} = C(n,j) - C(n,j-1)` from the branching rule.

### A7's restrictions, per sector, asserted in code

- same-sign: the two **parity blocks of `|a|`**. In orbit coordinates `|a|=k+l`
  and the chain moves it by 0 or ±2, so it is a mask.
- mixed: the **absorbing all-ones label** (orbit `(h, n-h)`) and its complement;
  delete that one row and column. No parity decomposition exists in this sector.
Both restrictions carry an assert that `lambda_0 = 1` and `lambda_1 < 1`.

### SAME-SIGN — `g_out(1)` decays like `1/n`, and that is the DEPTH NORMALISATION, not a continuum

| n | `lambda_1` (even) | `lambda_2` | `g_out(1)` | `n(1-lambda_1)` | `n*g_out` | `(lam1-lam2)/(1-lam1)` |
|---|---|---|---|---|---|---|
| 4 | 0.753729 | 0.500000 | 0.3366 | 0.9851 | 1.3465 | 1.030 |
| 8 | 0.882438 | 0.795293 | 0.0988 | 0.9405 | 0.7900 | 0.741 |
| 16 | 0.929558 | 0.900156 | 0.0316 | 1.1271 | 0.5061 | 0.417 |
| 32 | 0.963387 | 0.950020 | 0.0139 | 1.1716 | 0.4440 | 0.365 |
| 64 | 0.981457 | 0.975002 | 0.0066 | 1.1867 | 0.4209 | 0.348 |
| 80 | 0.985131 | — | 0.0052 | 1.1895 | 0.4166 | ~0.350 |

**Read the last three columns, not the third.** Both `1 - lambda_1` and
`g_out(1)` decay like `1/n`, and they decay **together**:

- `n(1 - lambda_1) -> 1.19` and still creeping up at n=80. Plausibly `6/5`.
- `n * g_out(1) -> 0.417` and still creeping down.
- `(lambda_1 - lambda_2)/(1 - lambda_1)` — `PATTERN.md` 0.3's diagnostic, "how
  much faster the second mode decays per relaxation time" — **converges to
  ~0.35, plausibly 1/3. It is a CONSTANT.**

**This is not the path's third case.** On `graphs/path` the same diagnostic is
`~29.6/n^2` and goes to zero: the top of the spectrum is a continuum and no rank
is legal. Here it is flat. **`graphs/complete`'s same-sign top of spectrum is
ISOLATED in the only scale-free sense there is, and `r = 1` is legal.**

### The headline the family was scoped to answer

The question: is `g_out` flat like `perfect_matching`'s (⟹ the path/cycle
continuum is about **connectivity**) or decaying like `graphs/path`'s (⟹ it is
about the **layer rule**)?

**The answer is that the raw comparison was miscalibrated, and once it is
calibrated the answer is: connectivity.** `graphs/complete` and
`perfect_matching` sit on the same graph `K_n`; the only difference is that a PM
layer is `n/2` gates and a `graphs/*` layer is **one** (`PATTERN.md` 0.7). So
complete's relaxation time in *layers* is `n/2` times PM's, and its raw `g_out`
per layer must decay like `1/n` for that reason alone. Convert to PM's units —
`g_out_per_gate = 1 - (lambda_2/lambda_1)^(n/2)`:

| n | 8 | 16 | 24 | 32 | 48 | 64 | 80 |
|---|---|---|---|---|---|---|---|
| `g_out(1)` per GATE | 0.3403 | 0.2267 | 0.2076 | 0.2003 | 0.1936 | 0.1904 | 0.1885 |

**PM's measured band is `0.20`–`0.24`, flat in `n`.** Complete lands at `0.19`,
drifting down by `0.002` per doubling of `n` from n=32. Same graph, different
layer rule, **same isolated top of spectrum once the gate count is divided out.**

So: the `graphs/path` / `graphs/cycle` continuum is a fact about the
**connectivity** (a 1D chain's spectral density is continuous at the top), not
about the one-gate layer rule. `graphs/complete` is the control that separates
them, and it comes down on the connectivity side. **Verified range: `q = 2`,
`n = 4..80`, same-sign sector, both parity blocks.**

*Caveat, stated because it is the interesting half:* `g_out_per_gate` is not
constant — it falls from 0.34 to 0.19 over n=8..80 and is still falling. So the
statement "complete = PM modulo the depth normalisation" is **leading-order and
not an identity**, which is exactly what the Archivist's caveat predicted (a PM
layer is a *disjoint* matching; `n/2` complete layers are `n/2` independent
edges that may **collide**).

### MIXED — a near-degenerate top pair, `g_out(1) = Theta(2^-n)`. This is PM's mechanism (ii), in a SECOND family

`lambda_1(mixed) = lambda_1(same, even block)` and
`lambda_2(mixed) = lambda_1(same, odd block)`, exactly, at every `n` — G2's
sector similarity seen per class. So the mixed sector's `g_out(1)` **is** the
gap between the two same-sign parity blocks, and it collapses:

| n | 8 | 12 | 16 | 20 | 24 | 28 | 32 | 40 | 48 |
|---|---|---|---|---|---|---|---|---|---|
| `lam_1(even) - lam_1(odd)` | 3.64e-2 | 6.16e-3 | 7.20e-4 | 6.58e-5 | 5.40e-6 | 4.18e-7 | 3.11e-8 | 1.61e-10 | 7.85e-13 |

Ratio per unit `n`: 1.87 (n=20->24), 1.90, 1.91, 1.935 (32->40), **1.945**
(40->48) — rising toward `q = 2`. **`Theta(q^-n)`, and the split is measured, not
assumed.** `PATTERN.md` 2.4 mechanism (ii) says: "any family whose mixed sector
splits into two parity blocks differing by an `O(q^-n)` normaliser is a
*candidate*, and nobody has looked at a second one." **This is the second one,
and it confirms.**

Consequences, in `PATTERN.md`'s own vocabulary:
- **The mixed sector of `graphs/complete` is case 2 (exponentially tight pair),
  not case 1 and not case 3.** `r = 2` is required; `r = 1` is true and vacuous.
- The pair is **tight and isolated**: `g_out` from the pair *down* is the
  same-sign `g_out`, i.e. `0.42/n` per layer / `0.19` per gate, so there IS a
  boundary to cut at.
- Treating the pair as exactly degenerate costs `s * g_in = s * O(2^-n)`, below
  every numerical floor here.

**Verified range for the split: `q = 2`, `n = 4..48`.** At `n >= 56` the split is
`2.8e-15`, `3.7e-15`, and **`-6.7e-16` at n=80** — i.e. it has reached the
float64 floor and the sign has gone negative. That is the floor, not a physical
crossing, and n=56 upward must not be quoted. This is the third-resource failure
the Archivist named, arriving early and quietly; the cure if the exponent is ever
wanted past n=48 is exact/extended arithmetic, not a bigger matrix.

### Gauge — measured, not remembered (audit C1 Class 2)

`|symmetrised eigh - stochastic eigvals|` on the top 4, mixed sector,
complement-of-absorbing restriction: **3.9e-15 (n=8), 2.4e-13 (16), 1.3e-11 (24),
9.5e-9 (32)** — growing roughly `1.6^n`. Same-sign is flat at `1e-15 .. 7e-15`
over the same range.

**And the divergence is the STOCHASTIC solve degrading, not the symmetrised
one.** `eigh` on a real symmetric matrix returns eigenvalues accurate to
`eps ||M||` unconditionally; a general `eigvals` in the stochastic gauge has
eigenvalue error `~ kappa(V) eps` with `kappa(V) = sqrt(pi_max/pi_min) = e^O(n)`.
So for **eigenvalues** the symmetrised gauge is the accurate one and the
stochastic one is the ceiling. `PATTERN.md` 0.6 item 4's ceiling is about
eigenvector **tails**, which is the opposite direction and a different readout —
**carry the readout with the number.** `S_ij = sqrt(W_ij W_ji)` is built from the
kernel, never from `pi`.

### A cap incident, recorded rather than fixed quietly

The first version of `spectral.py` ran the gauge stage at `n = 128, 256`:
`(n/2+1)^2` = 4225 and 16641 states, a **2.2 GB** dense matrix and a general
eigensolve on it. **Killed at 600 s.** The prediction it printed covered
`stage_gaps` and not `stage_gauge` — the *identical* failure recorded in
`families/graphs/path/phase0.py`, on a different family, by a different agent,
within a day. The prediction was not wrong about what it modelled; it did not
model the stage that blew the cap. Now `predict()` derives from every stage and
the gauge sizes are bounded with the reason written at the constant.
