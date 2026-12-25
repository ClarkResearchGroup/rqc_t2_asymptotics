> Working record, kept for transparency and not maintained. It may contain superseded
> statements and refer to files that are not in this repository. Current results:
> `summary_table/` and this family's `theory.tex`.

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

Interpreter `python`. Cap 600 s tonight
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

## 2026-08-30 — Iggy Implementer (complete) — Phase 1: exact curves to n=256, and 5/6 EXPLAINED

`phase1.py`, **36.8 s** for everything below: all `n+1` rows, both sectors,
`n = 4..64`, plus a single-row amplitude sweep to `n = 256`.

**The optimisation that made it possible.** The lumped kernel has **at most 9
nonzeros per row at every `n`** — the steps are `(0,0), (±2,0), (0,±2), (±1,±1)`
in same-sign and `(0,0), (±1,0), (0,±1), (±1,∓1)` in mixed. A dense matvec at
n=64 does `1089^2 = 1.2e6` multiplies to accomplish `9*1089 = 1.0e4` of work.
Going to CSR is a measured **100x** and is the whole difference between reaching
n=32 and reaching n=256. The dense prediction for the n<=64 sweep was 3409 s;
the sparse run took 7.7 s.

### 1.1 — depth to reach, both sectors (relative error, max over all n+1 rows)

| n | same `T(1e-1/1e-2/1e-3)` | mixed `T(1e-1/1e-2/1e-3)` | same `T/n` at 1e-3 |
|---|---|---|---|
| 8 | 29.1 / 47.5 / 65.9 | 75.5 / 93.7 / 112.0 | 8.234 |
| 16 | 69.5 / 100.1 / 131.4 | 279.7 / 311.1 / 342.4 | 8.214 |
| 32 | 151.2 / 211.1 / 272.6 | 1128.0 / 1189.7 / 1251.4 | 8.517 |
| 48 | 240.6 / 330.7 / 422.8 | 2561.4 / 2653.7 / 2746.1 | 8.808 |
| 64 | 334.9 / 455.1 / 577.8 | 4581.8 / 4704.8 / 4827.9 | 9.028 |

**The two sectors scale differently, and it is not a constant.** Same-sign is
`Theta(n log n)` layers; **mixed is `Theta(n^2)`**. Mechanism: the mixed
dominant row is `h = n-1`, whose own reference mass is `~3/4^n`, so its initial
relative deviation is `~4^n/3` and `ln A ~ n ln 4`, against a gap `~1.2/n`. So
`T ~ (n ln 4/1.2) n = 1.16 n^2` — predicted 4776 at n=64 against **4828**
measured. The mixed sector is not the same curve with a worse constant.

### 2.1 — the argmax table, with tie counts. Every tie count is 1

**Same-sign.** `argmax h = n` (all-ones) at n=4 and n=6; **`argmax h = 0`
(all-zeros) for every `n = 8, 12, 16, 20, 24, 32, 40, 48, 64`**, tie count 1
throughout. So for `n >= 8` the relative-error curve and the anticoncentration
curve are the **same curve** (they agree to the last digit in the table above).

`PATTERN.md` section B records the crossover as "the all-zeros collision label
takes over only for `n >= 7`". Measured here: **`n >= 8`, with `n = 6` a
definite exception** (all-ones wins there). Upstream verified the handover to
`N <= 24`; this is `n = 8..64` and it is the same answer.

**Mixed.** `argmax h = n-1` at every `n >= 4`, tie count 1. Never all-zeros,
never all-ones (the all-ones row contributes exactly 0 — see below).

**The ADDITIVE argmax is a different label, and it separates at n=20.**
`PATTERN.md` section C 2.1–2.2 says the additive argmax is empirically a
different label and that reusing the relative claim is "the single most likely
error in reusing this playbook". Measured, mixed sector, at the depth where
`eps_r = 1e-2`:

| n | 8 | 12 | 16 | 20 | 24 | 32 | 40 | 48 | 64 |
|---|---|---|---|---|---|---|---|---|---|
| relative argmax `h` | 7 | 11 | 15 | 19 | 23 | 31 | 39 | 47 | 63 |
| additive argmax `h` | 7 | 11 | 15 | **6** | **7** | **9** | **11** | **13** | **17** |

The additive argmax is **`h = n/4 + 1` exactly** for `n = 20..64` (6, 7, 9, 11,
13, 17). In the same-sign sector the two agree (both `h = 0` for `n >= 8`).
**So `graphs/complete` is a family where the two claims coincide in one sector
and diverge in the other**, which is the cleanest possible demonstration that
they are different claims. Tie count 1 in every cell.

### The two standing guards, demonstrated rather than asserted

**Reprojection (0.6 item 6).** Same curve with the reprojection removed:

| n | sector | floor with | floor without | tail flatness with | without |
|---|---|---|---|---|---|
| 8 | same | 1.188e-17 | 6.311e-17 | 2.32 | 0.95 |
| 16 | same | **5.557e-20** | **1.054e-15** | **1.38** | **0.00** |

`19000x` at n=16 — and the second pair of columns is the finding: the
un-reprojected tail flatness is **0.00**, a perfectly clean constant, where the
correct route's is 1.38, i.e. noise. *A too-clean plateau is a symptom.* This is
`PATTERN.md`'s claim reproduced as a measurement on this family.

**The mixed all-ones row (0.6 item 5).** Included, not excluded, and asserted to
contribute exactly zero: `max eps_r = 0.0e+00` and `max TVD = 0.0e+00` over
T=1..20 at n=6, 8, 12, 16. Bit-exact, because its Haar reference is `delta_b`.

### Floor and plateau, the amplitude, and a structural caveat about the elbow

`eps_r(T)/lambda_1^T` on the same-sign `h = 0` row (the dominant label for
`n >= 8`), in **two** windows:

| n | `lambda_1` | `A` | `A/n` | plateau spread, deep `[1e-9,1e-6]` | shallow `[1e-4,1e-1]` | handover depth |
|---|---|---|---|---|---|---|
| 8 | 0.882437615 | 3.7845 | 0.4731 | 3.1e-10 | 5.5e-04 | 89 |
| 16 | 0.929558369 | 14.6818 | 0.9176 | 6.8e-05 | 8.5e-02 | 287 |
| 32 | 0.963386875 | 25.9782 | 0.8118 | 2.4e-06 | 8.1e-02 | 659 |
| 64 | 0.981457397 | 49.6950 | 0.7765 | 9.6e-07 | 6.0e-02 | 1396 |
| 128 | 0.990675280 | 97.5898 | 0.7624 | 6.8e-07 | 5.4e-02 | 2869 |
| 256 | 0.995324885 | 193.5432 | 0.7560 | 5.8e-07 | 5.2e-02 | 5816 |

**The amplitude is linear:** `A/n -> 0.75`, and `n(A/n - 3/4)` runs 1.695, 1.624,
1.590, 1.559, **1.544** at n=64..256 — converging to `3/2`. So

> **`A(n) = (3/4)(n + 2) + O(1/n)`**, `[F]` fitted, verified `n = 32..256`,
> `q = 2`, same-sign, `h = 0`. At n=256: predicted 193.500 vs measured 193.543.

**The caveat is the two windows.** The shallow band is exactly the `eps` band
`PATTERN.md` 0.7 says to run the self-check in and exactly the band the
deliverable is quoted in — and there the plateau spread is **5–8%, not 1e-6**.
The handover depth `ln(R/eta)/ln(lambda_1/lambda_2)` (at `R/eta = 1e4`) is
**~2.2x the depth to reach `1e-3`, at every `n` from 32 to 256**. So:

> **For `graphs/complete`, the deliverable's own `eps` band sits INSIDE the
> elbow, by a factor of ~2.2 in depth, at every `n`.** The single-exponential
> form is a lower bound there (quadratic readout, 0.4's sign rule) and it is
> low by ~5%. Fitting `A` in the deliverable band would have returned a
> contaminated amplitude and a plateau test that *fails* — which is the honest
> outcome, and it is why both windows are reported.

### **5/6 IS NOT A FIT. It is `1/lim n(1-lambda_1)`, and that limit is 6/5**

The dominant mode lives in the **trivial `S_n`-isotypic**, so `lambda_1` of the
same-sign parity block comes off the `n+1`-state **Hamming-weight chain** as a
symmetric **tridiagonal** solve. Checked against the full spectrum (the `h=n/2`
chain) at `n = 6, 12, 24, 48, 64, 80`: agreement `<= 2.7e-15`. Cost `O(n^2)`, so:

| n | 64 | 128 | 256 | 512 | 1024 | 2048 | 4096 | 8192 |
|---|---|---|---|---|---|---|---|---|
| `n(1-lambda_1)` | 1.18672658 | 1.19356416 | 1.19682941 | 1.19842621 | 1.19921594 | 1.19960867 | 1.19980451 | **1.19990230** |
| `n[n(1-lam_1) - 6/5]` | -0.8495 | -0.8238 | -0.8117 | -0.8058 | -0.8029 | -0.8014 | -0.8007 | **-0.80036** |

> **`n(1 - lambda_1) = 6/5 - (4/5)/n + O(n^-2)`**, verified `q = 2`,
> `n = 32..8192`. Equivalently `1 - lambda_1 = 18/(5(3n+2)) + O(n^-3)`.

Now put it with the amplitude. One layer is one gate, so gates-per-site is `T/n`:

```
eps_r(T) = A(n) lambda_1^T        =>        T/n = [ln A(n) + ln(1/eps)] / [n(1-lambda_1)]
A(n) ~ (3/4) n   =>   d(T/n)/d ln n  ->  1 / (6/5)  =  5/6
```

**So upstream's conjectured `s_inf = 5/6` is exactly `1/lim n(1-lambda_1)`, and
it needs the amplitude to be LINEAR in `n` — which it is, measured, `A ~ 3n/4`.**
Both halves are now measured independently of any slope fit: the gap to n=8192
and the amplitude to n=256. Upstream's `0.834 +- 0.002` was an extrapolation of
a fitted slope; this is the same number from the spectrum.

**And the plateau warning is confirmed and sharpened.** Measured local slope
`d(T/n)/d ln n` on the same-sign 1e-3 curve:

| n range | 8→12 | 12→16 | 16→20 | 20→24 | 24→32 | 32→40 | 40→48 | 48→64 |
|---|---|---|---|---|---|---|---|---|
| local slope | +0.081 | **-0.185** | +0.198 | +0.456 | +0.612 | +0.699 | +0.738 | **+0.766** |

**Over `n <= 20` the slope is ~0 and at one point NEGATIVE.** It reaches 0.766 by
n=64 and is heading for 5/6 = 0.8333. The Archivist's warning ("the published
`N <= 20` window is a plateau, not the asymptotics") is confirmed, and in a
stronger form than it was stated: upstream quotes 0.2–0.4 over `N <= 20` where
this notion gives ~0. *The difference is probably the notion/`eps` — mine is the
relative error to `1e-3`, and the two should not be compared without saying so.*
**Nothing here may be fitted on `n <= 20`.**

## 2026-08-30 — Iggy Implementer (complete) — Phase 2.5/2.6/2.7/2.9: the composed formula

`amplitude.py`, **0.5 s**.

### 2.5 — the amplitude argmax and the curve argmax COINCIDE here

The dominant mode is in the trivial `S_n`-isotypic, so `u_1` is a function of
Hamming weight and the whole label-space eigenvector is the `n+1`-vector
`v(h) = phi_1(h)/sqrt(Pi[h])` off the tridiagonal weight chain. Then
`c_1(b) = v(|b|)^2` and `A_b = |v(|b|)| max_h |v(h)|`, so both argmaxes are
`argmax_h |v(h)|`.

**Measured: `argmax_h |v(h)| = 0` (all-zeros), tie count 1, at every
`n = 8, 12, 16, 24, 32, 48, 64, 96, 128, 192, 256`.** And `max_h |v| = |v(0)|`,
so `A = c_1(0) = v(0)^2` exactly.

The *curve* argmax (measured exhaustively in `phase1.py`) is also `h = 0` for
`n = 8..64`. **So for `graphs/complete` same-sign the two claims agree — but
they are still two claims with two verified ranges**: amplitude `n = 8..256`,
curve `n = 8..64`, both with `n = 4, 6` as exceptions.

### 2.7 — the eigenvector amplitude against the exact curve, in layers

| n | `A` from eigenvector | `A` from exact curve | ratio | residual |
|---|---|---|---|---|
| 16 | 14.681598 | 14.681832 | 0.999984 | +0.0002 layers |
| 64 | 49.694976 | 49.694983 | 0.99999986 | +0.0000 layers |
| 256 | 193.543202 | 193.543218 | 0.99999992 | +0.0000 layers |

Exact, as it must be — this is a consistency check on the expansion, not a fit.
**The fitted form `3(n+2)/4` residual, in layers:**

| n | 8 | 12 | 16 | 24 | 32 | 48 | 64 | 96 | 128 | 192 | 256 |
|---|---|---|---|---|---|---|---|---|---|---|---|
| layers | **-5.47** | -0.59 | +1.15 | +0.77 | +0.50 | +0.29 | +0.21 | +0.134 | +0.098 | +0.064 | **+0.048** |

**Shrinking in `n`, like `12.5/n` layers** (`0.048*256 = 12.2`,
`0.098*128 = 12.6`, `0.21*64 = 13.4`). `PATTERN.md` 2.3's criterion: a residual
flat or shrinking in `n` is a constant you can fit; this one is shrinking, so it
is not hiding a structural defect. `n = 8` at `-5.47` layers is the small-`n`
anarchy, and it is the same `n` at which the argmax changes identity.

### 2.6 + 2.9 — the fully semi-empirical formula

```
eps_r(T)  =  A(n) lambda_1(n)^T        [same-sign, all-zeros label]
A(n)      =  (3/4)(n + 2)                                        [F] n = 32..256
lambda_1  =  1 - 6/(5n) + 4/(5n^2)                               [F] n = 32..8192
```

Depth to reach `eps`, formula minus exact, **in layers**:

| n | `lam_semi/lam_exact - 1` | residual at `1e-3` | of which the eigenvalue fit | residual at `1e-8` |
|---|---|---|---|---|
| 16 | -1.54e-03 | -3.914 | -2.694 | -7.103 |
| 32 | -1.10e-04 | -1.329 | -0.797 | -2.200 |
| 64 | -1.23e-05 | -0.629 | -0.380 | -0.994 |
| 128 | -1.47e-06 | -0.354 | -0.192 | -0.482 |
| 256 | **-1.79e-07** | **-0.264** | -0.099 | **-0.241** |

Two things to read off, and the second is the one to carry:

1. **The residual shrinks in `n` at both targets** — `-3.9 -> -0.26` layers over
   `n = 16..256` at `1e-3`. Against a depth-to-reach of ~2600 layers at n=256
   that is `0.01%`. The eigenvalue fit contributes `-0.099` of the `-0.264`;
   the rest is the amplitude fit plus the elbow.
2. **The sign is negative at every `n`, and that is not noise.** The truncation
   is a lower bound on `eps_r` (quadratic readout, `PATTERN.md` 0.4), so the
   formula reaches any target *sooner* than the truth and therefore
   **under-reports the depth required**. That is the direction that certifies a
   design which has not been certified. It is small and shrinking here, but it
   must be quoted with the formula rather than as an error bar.

**Two targets are reported on purpose.** `1e-3` is the deliverable's band and it
sits inside the elbow for this family; `1e-8` is above the handover depth, where
the residual is what the two fits are actually worth. Quoting only the first
blames the fits for the elbow; quoting only the second quotes an accuracy nobody
can use.

**Box:** `q = 2`; same-sign sector; all-zeros label; `n = 32..256` for the
amplitude, `n = 32..8192` for the eigenvalue; `eps` in `[1e-8, 1e-3]`. Nothing
outside the box is validated. `n <= 20` is inside the pre-asymptotic plateau and
nothing was fitted there.

## 2026-08-30 — Iggy Implementer (complete) — PATTERN.md §0.7's three readings, run in full

`readouts.py`, **0.5 s**, same-sign sector, all-zeros row (the measured argmax
for `n >= 8`, so one row legitimately serves both readouts). `eps_r = max_a
|R_b(a)/pi_b(a) - 1|`; `eps_a = 2 TVD_b = sum_O |P[O] - Pi[O]|`, which is §C's
definition (`TVD = sum (R-pi)^+`, `eps_a = 2 max_b TVD`).

§0.7 says of reading 3: *"Nobody has run this yet; it is the cheapest
outstanding check in this section."* All three are run here.

### Reading 1 — PASSES exactly. One power, not two

Fitting `ln eps_r` and `ln eps_a` against `T` separately over
`eps_r in [1e-10, 1e-8]`, both come out at `ln lambda_1` to **six decimals** at
every `n = 8..128`. E.g. n=64: `ln lam_1 = -0.018717`, relative slope
`-0.018717`, additive slope `-0.018717`.

### Reading 2 — the RATIO IS FLAT, and its value is exactly HALF the prediction

`eps_r/eps_a` over the deep window, and its spread:

| n | 16 | 32 | 64 | 96 | 128 |
|---|---|---|---|---|---|
| `eps_r/eps_a` | 5.0483 | 6.5193 | 8.9287 | 10.8305 | 12.4476 |
| spread in `T` | 4.1e-06 | 3.6e-08 | 1.1e-08 | 8.3e-09 | **7.2e-09** |
| `sqrt(2 pi A)` | 9.6045 | 12.7760 | 17.6704 | 21.5078 | 24.7624 |
| ratio to prediction | 0.5256 | 0.5103 | 0.5053 | 0.5036 | **0.5027** |

**Flat in `T` to `7e-9` — so the form is right — and off by a clean factor of
exactly 2, converging to `1/2` like `O(1/n)`.**

§0.7's own rule applies and I followed it: *"If a slope comes out a clean
multiple of a prediction, check the prediction before touching the convention."*
My convention is not free-floating — it is §C's, written out above. So the
prediction is what is wrong, and §0.7's `Err` denotes **TVD**, not
`eps_a = 2 max_b TVD`. See the repaired diagnostic below, which settles it
independently.

### Reading 3 — FAILS, and it is structurally unavailable to this whole row of the grid

`dT/d ln n` on the two readouts, predicted to stand in the ratio exactly 2:

| n window | at `eps=1e-3` | at `eps=1e-6` |
|---|---|---|
| 8→12 | 1.338 | 1.190 |
| 16→24 | 1.239 | 1.132 |
| 32→48 | 1.273 | 1.153 |
| 64→96 | 1.300 | 1.172 |
| 96→128 | **1.313** | **1.180** |

Not 2, and drifting **up** slowly with `n` rather than converging. **The reason
is in §0.7 itself, two paragraphs earlier.** With `T(eps) = [C + ln(1/eps)]/g`,
`g = -ln lambda_1`, `C_rel = ln A` and `C_add = (1/2)ln A + const`,

```
dT/d ln n  =  (dC/d ln n)/g  +  (C + ln(1/eps)) * d(1/g)/d ln n
```

and the predicted ratio of 2 comes from the **first term alone**. It needs the
second to vanish, i.e. `lambda_*` to have stopped moving with `n`. **For every
`graphs/*` family one layer is one gate, so `g ~ 1.2/n` and
`d(1/g)/d ln n ~ n/1.2` — the second term never stops dominating.** Predicted
ratio from the two-term expression at n=128, `eps=1e-3`: `1.388` against
`1.313` measured; at `eps=1e-6`: `1.211` against `1.180`.

§0.7 says reading 3 "holds only insofar as `lambda_*` has stopped moving with
`n`, so at finite `n` it is a convergence diagnostic rather than an identity."
**On a one-gate-per-layer family that condition is never met at any `n`** — the
gap goes to zero like `1/n` for ever. So this is not "not converged yet"; it is
a check that is unavailable to `graphs/path`, `graphs/cycle`, `graphs/star` and
`graphs/complete` **by construction**, and reporting a drifting ratio from it
would look like a normalisation bug.

### The repaired diagnostic — and it settles the factor of 2

The `g` in the denominator is **common to both readouts**, so take the
difference rather than the ratio:

```
(T_rel(eps) - T_add(eps)) * (-ln lambda_1)  =  ln (eps_r/Err)     exactly
```

for every `eps` and every `n`, with **no requirement on `lambda_*`**. Measured:

| n | measured | vs `ln sqrt(2 pi A)` | vs `ln[sqrt(2 pi A)/2]` |
|---|---|---|---|
| 16 | 1.6191 | -0.6431 | +0.0500 |
| 32 | 1.8748 | -0.6728 | +0.0204 |
| 64 | 2.1893 | -0.6826 | +0.0105 |
| 128 | 2.5215 | **-0.6878** | **+0.0053** |

And it is **independent of `eps` across three decades**: at n=128 the measured
value is 2.522093, 2.521526, 2.521525 at `eps = 1e-3, 1e-6, 1e-9`.

`ln 2 = 0.693`. The residual against §0.7's form is `-ln 2` and converging;
against the halved form it is `+0.0053` and **halving with each doubling of
`n`**, i.e. `O(1/n) -> 0`. Settled.

> **`eps_r / eps_a = sqrt(2 pi A) / 2`**, where `eps_a = 2 max_b TVD_b`.
> Equivalently `eps_r/TVD = sqrt(2 pi A)`, i.e. §0.7's `Err` is **TVD**, not
> `eps_a`. Verified `q = 2`, same-sign, all-zeros label, `n = 16..128`,
> `eps in [1e-9, 1e-3]`, residual `O(1/n)`.

**Two proposals for `PATTERN.md`, neither of which I can make** (§0.7 is not
mine): reconcile `Err` in §0.7 with `eps_a` in §C, which differ by exactly 2;
and add the difference form above as the diagnostic to use when `lambda_*` moves
with `n`, naming the one-gate-per-layer families as the case where reading 3 has
no valid instance.

### §C Phase 1b — the `chi^2` bridge holds, with the slack recorded

`max over T of eps_a(T)/sqrt(chi2_diag(2T))`, which must be `<= 1`:

| n | 8 | 16 | 32 | 64 | 96 | 128 |
|---|---|---|---|---|---|---|
| worst ratio | 0.7987 | 0.7590 | 0.7819 | 0.7899 | 0.7925 | **0.7939** |

Holds at every depth and every `n`, with **~21% slack, flat in `n`**. The
diagonal ratio needs no special handling here: `b`'s own orbit `(h,0)` has
multiplicity `C(h,h)C(n-h,0) = 1`, so its class mass *is* the per-label
probability. Recorded with its scope: this catches a transposed applier and
nothing else — it provably cannot catch a dropped multiplicity (under-report
satisfies an upper bound) and is blind to a wrong reference on both sides.
`gate.py` runs the positive guards for those.

### The convention the §0.7 defect report stands on, gated

Because that report asserts a factor-of-two defect in a living document, the
convention it argues from must be the project's and not mine. `readouts.py`
stage `definition_gate` compares my mass-carrying `eps_a = sum_O |P[O] - Pi[O]|`
and `eps_r = max_O |P[O]/Pi[O] - 1|` against `shared.notions.row_functionals`
computed on the **dense `2^n` route** (`tvd = sum (K-H)^+`, `eps_a = 2 max_b
tvd`), all-zeros query row, `n = 6, 8`, both sectors, `T = 1..6`:

| n | sector | additive | relative |
|---|---|---|---|
| 6 | same | 3.4e-15 | 4.4e-15 |
| 6 | mixed | 4.4e-16 | 2.7e-15 |
| 8 | same | 3.9e-15 | 7.5e-15 |
| 8 | mixed | 1.2e-15 | 2.0e-15 |

So the factor of 2 is not in my readout.

## 2026-08-30 — Iggy Implementer (complete) — SP2-a/SP2-b/SP2-j, and the priority question first

### The question that touched a published result: n=4096/8192 against the n=2404 wall

**Answer: independent routes. The headline stands.** `n(1-lambda_1) = 6/5 -
(4/5)/n` is quoted at n=4096 and n=8192 and the masking bug's answer wall is at
n=2404, so this had to be settled before anything was touched.

The mask lives in `phase1.row_curve` and `readouts.curves` — the depth
propagation. The eigenvalue comes from `spectral.stage_gap_scaling` ->
`spectral.weight_chain_gap`, whose whole call graph is

    chains.orbit_transition -> chains._orbit_triples -> shared.kernels.gate_weights
    chains.orbit_states
    spectral.symmetrised            (S_ij = sqrt(W_ij W_ji))
    scipy.linalg.eigvalsh_tridiagonal

`_orbit_triples` builds the kernel from `gate_weights(q)` and integer pair
counts. `symmetrised` builds the gauge **from the kernel, not from `pi`**. So no
reference measure is ever formed and there is no support test to get wrong.

*Evidence rather than reading.* Monkeypatched `log_reference_masses`,
`reference_masses`, `structural_support`, `max_log_ratio`, `relative_error_row`,
`tvd`, `propagate`, `log_multiplicities`, `initial_masses` to raise on call, then
ran `weight_chain_gap` at n=256, 4096, 8192. **Zero tripwires fired**, all three
completed, values reproduce `reference/spectral.json` bit-for-bit.

Route independence is necessary and not sufficient, so the number itself was
checked three more ways:

1. **A posteriori certificate.** For real symmetric `S` the nearest eigenvalue to
   `rho = u'Su` is within `||Su - rho u||`. Measured `5.65e-16 / 3.79e-16 /
   4.34e-16` at n=256/4096/8192 — so `n(1-lambda_1)` at n=8192 is pinned to
   `3.6e-12`. Block row-stochasticity `2.22e-16` at all three.
2. **Cross-gauge, cross-solver.** ARPACK on the *unsymmetrised* sparse stochastic
   block agrees: `1.11e-16` (n=32), `2.65e-14` (256), `3.48e-13` (4096),
   `1.58e-12` (8192) — the last being ARPACK's own `tol=0` convergence, not
   production's error. This is the axis `PATTERN.md` 0.6 item 4 warns about, and
   this family's symmetrisation is the safe form of it.
3. **The Richardson series is smooth through the largest n.** With
   `n(1-lambda_1) = 6/5 - (4/5)/n + c/n^2`, the fitted `c` runs

   | n | 32 | 64 | 128 | 256 | 512 | 1024 | 2048 | 4096 | 8192 |
   |---|---|---|---|---|---|---|---|---|---|
   | c | -3.4611 | -3.1679 | -3.0448 | -2.9877 | -2.9602 | -2.9467 | -2.9400 | -2.9367 | -2.9356 |

   monotone, geometric, `-> ~-2.935`. A corrupted large-n value would not sit on
   it. The residual against the two-term form at n=8192 is `-4.374e-8`, which is
   **1.2e4 times the certified error** — so it is real structure, and the quoted
   form should be read as two terms of a series with a live `-2.94/n^2` under it,
   not as a fit with an unexplained residual.

**Recorded for whoever maintains `spectral.py`:** the safety is *structural*, not
a matter of where the sweep stops. Switch `symmetrised` to the literal
`D^{1/2} K D^{-1/2}` form and it evaporates, without anything in the code saying
so. That is now in the route note in `ensemble.py`.

### A RETRACTION: my own "the naive fix is worse" was comparing two different things

My last line before being killed was: *"the naive repair (exact-zero mask) has an
**earlier** wall than the bug — n=538, not 2404 — so it has to be the log
support."* **That is withdrawn.** It compared the exact-zero mask's *support-set*
wall against the absolute mask's *answer* wall.

A mask has **two** walls and they are not the same number:

- **support-set wall** — first n at which it discards *any* structurally
  supported state. A defect in the object.
- **ANSWER wall** — first n at which it discards the **argmax**. A defect in the
  number. *Only this one changes an answer.*

Bisected, q=2, h=0, T=1, same / mixed:

| mask | support-set wall | ANSWER wall |
|---|---|---|
| `Pi > 1e-12*Pi.max()` | 24 / 25 | **105 / 105** |
| `Pi > 1e-300` | 504 / 504 | **2404 / 2402** |
| `Pi > 0` (exact zero) | 544 / 543 | **2593 / 2591** |
| `isfinite(log Pi)` | none | none |

So on the axis that changes a number the exact-zero mask is **better** than the
absolute mask it would replace, by 189 in n, not worse by a factor of four. Both
of my numbers were true and the comparison was still wrong; it survived a review
because each half checked out on its own.

**The general form, which is the transferable part and is the speed auditor's,
not mine:** *a dynamic-range wall is only a wall if the argmax is on the wrong
side of it, and which side is a measurement.* `perfect_matching`'s shell chain
loses 60% of its classes to silent underflow from n=538 and its answer survives,
because its argmax sits at the one class that does not underflow. On this family
the argmax is the home class `(0,0)`, whose reference mass is `~10^(-0.125n)` —
the **smallest in the row** — so here every mask on the linear `Pi` eventually
removes exactly the state carrying the answer.

### So what is the case for the log route?

Not reach. Between n=2471 and n=2593 it reaches *less* far than an exact-zero
mask would. The case is:

- it has **no support wall of either kind**, so the object is never wrong;
- its remaining wall is on a **different resource** — the representability of the
  *answer*, `eps_r ~ 10^(0.125n)`, bisected at **n=2471 (same) / 2470 (mixed)**;
- and there it **raises `DynamicRangeExceeded` naming the resource**, where every
  linear mask returns a plausible number. Measured symptom of the old code:
  n=2400 -> `3.208e+299` (correct), n=2500 -> `1.000e+00` against `10^312`,
  n=3000 -> `1.000e+00` against `10^374`.

**A guard that raises beats one that silently returns 1.0.** That is the whole
argument, and it does not need the reach claim I had built it on.

### The fix, and the regression check on it

`chains.structural_support` (`isfinite(log Pi)`), `chains.max_log_ratio` (ratio by
log subtraction, and with `detail=True` it returns the argmax and
`log(Pi[argmax]/Pi_max)` — `PATTERN.md` 0.6 item 6's coordinate), and
`chains.relative_error_row(w, log_pi, sup, n)` which raises above
`LOG_RANGE_NATS = 709.78`. Signature **changed**, not defaulted, so no caller
keeps the old behaviour by not being updated. `detailed_balance_residual`'s
`Pi > 0` moved to the same convention — inert at the n it runs at, fixed because
two support conventions in one module is how the gate came to validate a mask
production did not use.

**No published number moved.** Re-ran phase1 (n=4..64 sweep + n<=256 single row),
readouts, spectral, amplitude and diffed every field of the reference JSONs:

| file | worst relative change |
|---|---|
| `phase0.json` | 0 |
| `spectral.json` | 0 |
| `reduced_gate.json` | 0 |
| `amplitude.json` | 1.4e-5 (a residual sitting at 3.07e-10 layers) |
| `phase1.json` | 1.0e-5 (a plateau spread sitting at 3.06e-10) |
| `readouts.json` | 4.4e-16 -> 0.0 (a machine-zero becoming exact) |

Direct `eps_r` comparison, old mask against new route, h=0 same-sign, T=1:

| n | 8 | 16 | 32 | 64 | 128 | 256 |
|---|---|---|---|---|---|---|
| relative diff | 9.1e-16 | 9.1e-16 | 1.9e-15 | 1.9e-15 | 3.7e-15 | 7.5e-15 |

i.e. the difference between dividing and subtracting-in-logs, and nothing else.

### `gate.py`: the two sides can now disagree, and there are teeth at sizes that bite

`stage_compare` gave **both** routes the same `rtol = 1e-12` mask, so the gate
agreed with itself about a mask whose answer wall is n=105. Now each side gets
the test its own reference's provenance dictates (`PATTERN.md` 0.6 item 2):
relative tolerance for the dense `Hrow`, which is *traced from the kernel*;
structural support for `Pi`, which is a *closed form*. Then the two support sets
are compared **as sets** — dense aggregated to orbits, with `any == all` asserted
so the aggregation is itself checked. Plus the positive count gate in logs,
`logsumexp(log m over support) == log(class size)`, which is `PATTERN.md` 0.6
item 2's provenance-independent gate and fires at any n.

That still runs at n=6,8 where every mask is inert, so `stage_support_walls` is
new: it carries the query row one step at n = 8, 64, 104, 105, 400, 543, 544,
2403, 2404, 2470, 2471, 3000 in both sectors and records, per retired mask,
whether it keeps the argmax and whether it keeps all of the support. It asserts
the structural convention keeps the argmax everywhere, the count gate, and that
`relative_error_row` **raises** above the representability wall rather than
returning a number. 0.16 s for the whole gate.

Sample of what it prints (same-sign):

    n=  105  eps_r = 10^  12.8  pi(argmax)/pi_max = 8.48e-13  repr    rel:DROP abs:K exa:K
    n= 2404  eps_r = 10^ 300.0  pi(argmax)/pi_max = 2.36e-299 repr    rel:DROP abs:DROP exa:K
    n= 3000  eps_r = 10^ 374.5  pi(argmax)/pi_max = 0.00e+00  RAISES  rel:DROP abs:DROP exa:DROP

`pi(argmax)/pi_max = 0.00e+00` at n=3000 is the honest reading: the argmax's own
reference mass has underflowed while the log route still knows where it is.

### SP2-j — "always under-reports" removed from four places

It was in `chains.py`'s module docstring, `theory_working_notes.tex`'s "Class masses, not
representatives" remark, `optimizations.md`, and `gate.py` twice (the
`under_report_factor` field name and `stage_teeth`'s docstring, which used the
claim to argue the chi^2 bridge's uselessness was a theorem). All four now say
the direction is measured, not assumed: **1.4x–3.1x downward at every instance
measured on this family** (n=6, both sectors, h=0,2,3, T=1..6), against
`graphs/star` at n=8 where it goes **up** in same-sign (0.645 v 0.609). The
field is now `true_over_corrupted` with a separate `direction` string. Detailed
balance is the guard; the normalisation guard is what `stage_teeth` asserts,
because that one is direction-blind.

### `ensemble.routes()` — one name was covering two routes

`weight_chain` covered both the depth propagation and the eigensolve, whose walls
differ by a factor of five and sit on different resources. **That ambiguity is
exactly what made the priority question above a question rather than a lookup.**
Split:

| route | valid_n | wall | measured |
|---|---|---|---|
| `weight_chain_curve` | (2, 2470) | dynamic range, **raises** | n=16384 in 28.2 s / 0.099 GiB — time and memory both idle |
| `weight_chain_spectrum` | (2, 12000) | memory, `(n+1)^2` dense | 0.11/0.43/0.90 s and 0.31/1.21/2.39 GiB at n=4096/8192/12000 |

`orbit_chain` also corrected, 400 -> 230 (SP2-e2): the all-rows sweep measures
0.13/0.68/5.31/20.76/67.87/136.09 s at n=25/50/100/150/200/250, so the 120 s cap
is **bracketed** — n=200 inside, n=250 outside — not extrapolated.

### One thing `PATTERN.md` does not cover, reported rather than routed around

§0.6 item 2 picks the support test by the reference's provenance: relative
tolerance for computed, exact-zero for closed form. **It has no branch for a
closed form evaluated at a size where its own nonzero values underflow**, which
on this family starts at n=544 and is a third case, not a variant of either. The
item's own decision table sends you to the exact-zero test and that test is
wrong there. Also: the item, and 0.6 item 6, together contain everything needed
to see that a mask has two walls — item 2 is about the support set and item 6's
`pi(argmax)/pi_max` is about the argmax — but neither says they are different
walls with different values, and I got the comparison backwards with both items
in front of me. A one-line statement in item 2 that *the wall that matters is the
argmax's, and it is later than the support set's* would have prevented it.

Neither is mine to write. Filed for the Planner.

---

## 2026-08-30 — Iggy Implementer (complete) — `PATTERN.md` 2.5b: the dominant EIGENVECTOR

`eigenvector.py`, **1.9 s**, writes `reference/eigenvector.json`. Everything
below is the same-sign sector, the `h = 0` weight chain, parity block of `|a|`.

### The form, and where it came from

    u_1(a) = sqrt(n) G(y),   y = |a|/n,   s = (q-1)/(q+1),  ybar = s/(1+s) = (q-1)/(2q)
    G(y) = c A(y)/B(y),   A = (1+s)y - s,  B = (1-s)y + s,  c = 2 sqrt(s)/(1+s)
         = [ (y-ybar)/sqrt(ybar(1-ybar)) ] * Psi(y),   Psi(y) = B(ybar)/B(y)
                                                              = (q^2-1)/(q(2y+q-1))

i.e. **the degree-1 Krawtchouk mode times a Moebius tilt**, orthonormal in
`L^2(pi)` of the label's own parity block. One approximation (the profile is
smooth on the scale `1/n`), no fitted constant: `c` from `int G^2 dpi = 1`, the
exponent `1` on `A/B` from smoothness at the node.

Derivation, five lines. `up_h = r C(n-h,2)/C(n,2)`, `dn_h = p C(h,2)/C(n,2)`,
and `r = s^2 p` identically (`gate_weights`: `p=(1+2c)/2`, `r=(1-2c)/2`,
`c=q/(q^2+1)`, so `r/p = (q-1)^2/(q+1)^2`). Expanding `Wu = lambda u` with
`lambda = 1 - theta/n` to `O(1/n)` leaves only the drift term,

    F'/F = theta / (2 D(y)),      D(y) = p y^2 - r (1-y)^2 = p A(y) B(y),

whose partial fractions give `F = (A/B)^(theta/(4ps))`. `D` vanishes at `ybar`
— the drift's equilibrium, which is *also* where `pi` peaks — so `F` vanishes
there and smoothness quantises the exponent to a positive integer `j`.

### What fell out that was not put in

1. **The eigenvalue, and it is the family's load-bearing number.**
   `n(1-lambda_j) -> j * 4ps = j * 2(q^2-1)/(q^2+1)`; at `q=2` that is `6/5`,
   measured here to `n = 8192` and previously underivable. Measured
   `n(1-lambda_1)` at `n=1024`: `1.19922 / 1.59961 / 1.76448 / 1.84600` against
   `1.2 / 1.6 / 1.76471 / 1.84615` at `q = 2,3,4,5`. `j = 2` at `n=1024`:
   `2.39451 / 3.19530 / 3.52504 / 3.68809` against `2j`-scaled predictions.
   `j = 3` is converging more slowly (`3.58587` against `3.6` at `q=2`).
2. **The amplitude, by evaluation and not by a second guess.**
   `A(b)/n -> G(|b|/n)^2`, so at the all-zeros label `A/n -> c^2 = 1 - q^-2`.
   Measured `A/n` at `n=1024`: `0.751475 / 0.889979 / 0.938358 / 0.960706`
   against `0.75 / 0.888... / 0.9375 / 0.96`. This **derives the `3/4` in the
   fitted `A(n) = (3/4)(n+2)`**.
3. **The subleading modes free**, as on `graphs/star`:
   `u_j -> He_j(sqrt(n) G)/sqrt(j!)` in the *same* profile (`G` is 0.5's Koenigs
   linearizer). `j=2` residual `2.78e-2` at `n=512`, `q=2`, falling like `1/n`
   (`n x` flat at `14`-`15`); `j=3` at `7.97e-2`, still falling faster than
   `1/n` at these sizes, so **`j=3` is checked but not yet in its asymptotic
   regime**.

### The three constraints, run together (2.5b says not cheapest-first)

**(a) The eigenvalue equation componentwise**, `[(Wu)(h)-u(h)]/u(h)` against the
exact `lambda_1 - 1`, on `|y-ybar| >= 0.1` (a relative rate is `0/0` at the
node). `n x deviation`, `n = 32..1024`:

| q | 32 | 64 | 128 | 256 | 512 | 1024 |
|---|---|---|---|---|---|---|
| 2 | 2.92 | 3.09 | 3.21 | 3.27 | 3.30 | 3.32 |
| 3 | 1.89 | 1.92 | 1.94 | 1.95 | 2.01 | 2.01 |
| 4 | 1.21 | 1.23 | 1.36 | 1.45 | 1.45 | 1.45 |
| 5 | 0.88 | 0.94 | 1.04 | 1.09 | 1.13 | 1.14 |

**Flat**, i.e. the deviation itself falls like `1/n`. **No fast coordinate here
and none needed** — every site has the same degree, one layer touches 2 of `n`
sites, and the lumped chain is already one-dimensional. That is the contrast
with `graphs/star`, where the hub is a degree-`Theta(n)` site and the same table
stalls at `4.9`-`7.3` until the back-reaction is added.

**(b) The pointwise residual at the dominant label** — never an `L2` distance.
`|v/u_form - 1|` at the all-zeros label, `n x` it, `n = 32..1024`: `1.29, 1.12,
1.06, 1.03, 1.01, 1.01` at `q=2`; `-> 0.63 / 0.47 / 0.38` at `q=3,4,5`. At the
all-ones label: `-> 1.67 / 0.88 / 0.60 / 0.46`. Profile-wide on
`|y-ybar| >= 0.1`, `n x` is `2.15 / 1.50 / 1.11 / 0.89`. So the residual is
`O(1/n)` **uniformly down to and including both extremal labels**.

**(c) Vary `q` before adding digits.** Everything above is `q = 2,3,4,5`. Two
teeth exist specifically because of this rule:
- the **exponent measured, not assumed**: reading `alpha` back off the exact
  eigenvector at `y = 1` against `y = 1/2` gives `0.99800 / 0.99876 / 0.99906 /
  0.99921` at `n=1024`, `q=2,3,4,5`, converging to `1` like `1 - 2/n`. The
  star-shaped alternative exponent `1/q^2` (`0.25` at `q=2`) is refuted at every
  `q`.
- **the star's tilt and this family's tilt are the same Moebius factor with
  different exponents**: `Psi_star = [q(2y+q-1)/(q^2-1)]^(-1/q^2) =
  Psi_complete^(1/q^2)`. Two families, one factor, exponents `1` and `1/q^2` —
  which would have been indistinguishable had either been checked at one `q`.

### The ablation, and it is quantitatively predicted

Dropping the tilt (`Psi -> 1`, the plain degree-1 Krawtchouk):
- componentwise `n x deviation` **grows linearly** — `33.6, 65.4, 129, 257,
  513, 1025` at `q=2` — i.e. the deviation *stalls* at `O(1)`;
- and the stall is not a constant factor but a **function of `y`**, equal to
  `1/Psi(y) - 1` exactly: predicted `(1-s)/2 = 1/(q+1)` at all-zeros and
  `(1-s)/(2s) = 1/(q-1)` at all-ones, measured `0.333/0.250/0.200/0.167` and
  `1.001/0.500/0.334/0.250` at `q=2,3,4,5`;
- while its **`L2` overlap with the truth goes to 1** (`1 - 6.6e-4` at `n=512`,
  `q=2`) and its amplitude at the all-zeros label is wrong by the factor
  `(q/(q+1))^2` — `0.4427` measured against `0.4444` predicted, i.e. **`2.26x`
  low**. This is `PATTERN.md` 0.3's warning with a number on it, in this family.

**A nuance for whoever owns 2.5b.** Its dichotomy reads *deviation stalls ->
look for a fast coordinate; deviation grows -> the profile is condemned*. Here a
**wrong profile** produces a *stalling* deviation, because its error is a
function of `y` that happens to be `O(1)` at the order the eigenvalue lives at.
The tell that separates the two cases is not the size but the **shape**: a
missing fast coordinate is a roughly constant factor, a wrong profile is
`y`-dependent. Reported, not routed around.

### The end-to-end gate, against a route with no eigensolve in it

`A` from the exact depth-propagated curve (`phase1.row_curve`, plateau spread
`5.8e-7`) against the form:

| q | n | A(curve) | A(eigenvector)/A(curve) - 1 | A(form)/A(curve) - 1 | layers |
|---|---|---|---|---|---|
| 2 | 64 | 49.69498 | -1.4e-07 | -0.0341 | +1.85 |
| 2 | 256 | 193.54322 | -8.6e-08 | -0.0080 | +1.71 |
| 3 | 256 | 228.68834 | -7.7e-08 | -0.0050 | +0.79 |

The form's deficit is exactly the `O(1)` term it does not carry: `-2/n` at
`q=2`, matching `n(A/n - 3/4) -> 1.5` from the other side.

### THE `+2` IN `(3/4)(n+2)` IS A `q=2` ARTEFACT

`n(A/n - c^2)` at `n=1024` reads `1.511 / 1.116 / 0.879 / 0.723` at
`q=2,3,4,5`. The `q=2` value is `3/2`, which is exactly `(3/4) x 2` — so the
fitted `(3/4)(n+2)` is right at `q=2`. But `(1-q^-2)(n+2)` would need `1.778` at
`q=3` against a measured `1.116`. **So `A(n) = (1-q^-2)(n+2)` is refuted; the
leading constant is derived and the `O(1)` term is not, and it is not `2c^2`.**
I did not fit it — that is the next order in `1/n` and would be a second
approximation on top of the first.

### A route wall this step found, and a published number it does *not* invalidate

`amplitude.dominant_mode` reads `v = phi/sqrt(Pi)` off a dense `eigh`. The
correctness auditor's C1 **class 2** refusal bound (validated on a birth-death
chain of exactly this shape), `2 eps ||phi||/|phi_i|`, applied at the all-zeros
component, `q=2`:

| n | 32 | 64 | 128 | 192 | 256 | 384 |
|---|---|---|---|---|---|---|
| refusal bound | 6.1e-15 | 4.4e-13 | 3.2e-09 | 2.6e-05 | **2.2e-01** | inf |
| true error (vs the recurrence) | 1.3e-14 | 4.3e-12 | 2.5e-11 | 7.1e-12 | 1.8e-11 | **1.0** |

So **the published `n = 256` amplitude is right** (`1.8e-11`, and independently
`8.6e-8` against the depth curve) but was **not certifiable from inside its own
route**, and `n = 384` would have been silently wrong — the entry is then pure
noise and the eigh route returns `1.0` relative error without complaint. The
bound is conservative here by ~6 orders (the block is tridiagonal, where LAPACK
does far better than `eps ||.||` componentwise), and per the auditor's own note
it is **a refusal, not an error bar**. The all-ones component goes first: `inf`
already at `n = 64`, `q = 2`.

This is a **third** wall in this family, distinct from both recorded ones. It is
not the `n=2470` dynamic-range wall of `weight_chain_curve` (representing
`eps_r`) and not the memory wall of `weight_chain_spectrum` (`(n+1)^2`): it is
about *reading an eigenvector entry `O(n)` nats below the vector's own norm*.
The second route added here (`shoot`) has no such wall — its self-mismatch is
`~1e-11` flat to `n=1024` — and is gated against `eigh` at `<= 2.2e-11` over the
components `eigh` certifies, `q=2,3,4,5`, both parities, `n=24,48,96`.

### The one thing the form does NOT decide: which end wins

`|G(0)| = |G(1)| = c` identically, so **the two extremal labels have the same
amplitude at leading order** and the dominant-label claim is decided entirely at
`O(1/n)`. Measured `|v(n)/v(0)| = 1 - 2.68/n` (`0.904525, 0.955682, 0.978539,
0.989430, 0.994754, 0.997386` at `n=32..1024`, `q=2`; `-> 1 - 1.50/n` at `q=3`,
`1.07/n` at `q=4`, `0.84/n` at `q=5`). All-zeros wins at every `n >= 8` measured,
by a margin that vanishes. This is the leading-order explanation of the
`n = 4, 6` argmax flip recorded in the Dominant-label proposition, and it says
the flip is a genuine near-degeneracy rather than small-`n` noise. **The
deliverable is insensitive to it** — either label gives the same `A/n` limit —
but the claim "`argmax` is all-zeros, tie count 1" is `O(1/n)` and the form
cannot derive it. `graphs/star`'s equivalent margin was `Theta(1)` and *was*
derived, from the hub back-reaction; there is no such term here.

### What these checks could NOT have seen

- **Anything at the wrong order.** Every number above is leading order in `1/n`.
  The `O(1)` amplitude term, the `O(n^-2)` gap term (`-2.94/n^2`, already
  recorded), and the `q=2` `+2` are all in the *unchecked* order.
- **The mixed sector.** Nothing here touches it. The eigenvalues transfer (the
  mixed spectrum is the union of the two same-sign parity blocks) but the
  eigenvectors and the `1/pi`-scale amplitudes do not, and `relative_strong`
  stays untouched.
- **The non-trivial `S_n` isotypics.** The weight chain is the trivial
  isotypic only. The rank claim (`r=1` same-sign) still rests on the label's
  stabiliser and on `spectral.py`'s measurement, not on this.
- **The exponentially small parity splitting.** Both parity blocks have the
  *same* continuum limit here, which is consistent with the recorded
  `Theta(q^-n)` splitting but says nothing about its exponent.
- **Whether the smoothness ansatz is legitimate.** It is an ansatz. What is
  established is that one form with no free constant reproduces the eigenvalue
  equation componentwise, the eigenvalue and its `j`-ladder, the amplitude at
  both extremal labels, the exponent read back off the data, and the ablation's
  exact failure profile, at `q=2,3,4,5` over `n=32..1024`.
- **`n > 1024`, and `n < 32`.** Nothing was checked outside that window in this
  step (the two gates run at `n=6..96`). `n <= 20` remains inside the
  pre-asymptotic plateau and nothing here was fitted anywhere.

### Also noticed, not fixed (not this task)

`phase1.py:82-84`'s docstring repeats the sentence auditor finding **F38** marks
false — *"the argmax sits at the SMALLEST reference mass in the row"*. F38 names
`chains.py:76-78` and `PATTERN.md` 0.6 item 2; `phase1.py` is a third copy and
should be corrected in the same pass.

## 2026-08-31 — Iggy Implementer (complete) — `PATTERN.md` §C: `additive_weak` and `additive_strong`

`additive.py`, **9.0 s**, writes `reference/additive.json`. Suite 420 passed /
10 skipped after (baseline 407/10 — the extra 13 are other agents'; nothing
red). `q = 2` unless stated; `q = 3` run on every claim that is not a fitted
constant.

**Unit, stated once and carried on every row below:** `eps_a = 2 max_b TVD_b`,
the diamond-norm distance, **not** the TVD. `readouts.definition_gate` already
gates this against `shared.notions.row_functionals` on the dense `2^n` route
(worst `3.9e-15`, `n = 6, 8`, both sectors), so the convention is the project's.
`PATTERN.md` §0.7's `Err` is the other one and is half of this.

### THE HEADLINE: the additive amplitude is DERIVED, and the `erf` closure is not in it

`PATTERN.md` §C's rank-`r` estimate is
`eps_a = 2 lambda_1^T max_b ||(sum_{i<=r} u_i(b) u_i)^+||_{L1(pi)}`. At `r = 1`
the bracket is **a scalar times a fixed vector**, and `<pi, u_1> = 0` forces
`||u_1^+||_{L1(pi)} = ||u_1^-||_{L1(pi)} = (1/2) E_pi|u_1|`, so

    eps_a(T)  =  lambda_1^T * max_b |u_1(b)| * E_pi|u_1|

Substituting this family's derived `u_1(a) = sqrt(n) G(|a|/n)` (2.5b, above):
`max_b|u_1(b)| = sqrt(n) c` with `c^2 = 1 - q^-2` (both extremal labels, `|G|`
is monotone between them), and `u_1` is the degree-1 mode normalised to
`E_pi u_1^2 = 1` while `|a|` concentrates, so `E_pi|u_1| -> E|N(0,1)| =
sqrt(2/pi)`:

> **`eps_a(T) -> sqrt( 2 (1 - q^-2) n / pi ) * lambda_1(n)^T`**, same-sign,
> all-zeros label. At `q = 2`: `sqrt(3n/2pi) lambda_1^T = 0.690988 sqrt(n)
> lambda_1^T`, with `lambda_1 = 1 - 6/(5n) + 4/(5n^2)`. **No fitted constant
> and no `erf`.**

Measured plateau `B(n) = eps_a(T)/lambda_1^T`, `h = 0`, deep window
(`eps_a in [1e-9, 1e-6]`), plateau spread `2.3e-5` at `n = 16` falling to
`3.8e-8` at `n = 128` (the shallow window `[1e-4, 1e-1]` — the deliverable's
band — spreads `3.4e-2` to `8.7e-4`, i.e. it has *not* flattened, which is this
family's elbow and is reported rather than averaged over):

| n | 16 | 24 | 32 | 48 | 64 | 96 | 128 |
|---|---|---|---|---|---|---|---|
| `B` | 2.90824 | 3.49683 | 3.98481 | 4.83640 | 5.56576 | 6.79776 | 7.84007 |
| `B/sqrt(n)` | 0.72706 | 0.71379 | 0.70442 | 0.69808 | 0.69572 | 0.69379 | **0.69297** |

against `sqrt(2(1-q^-2)/pi) = 0.690988`, approached like `O(1/n)`
(`n*(B/sqrt(n)/lim - 1) = 0.835, 0.792, 0.622, 0.492, 0.438, 0.390, 0.367`).
At `q = 3` the limit is `0.752253` and `B/sqrt(n)` reads `0.8317, 0.7525,
0.7724, 0.7508, 0.7687, 0.7512, 0.7572` over the same `n` — the oscillation is
`n mod 3` and is real, see the discreteness note below.

### The four levels, one approximation at a time (rule 1), residual in layers

`layers = ln(B_hat/B)/ln(1/lambda_1)` = the shift in the depth at which the
estimate crosses a target. **Negative means the formula reaches the target
sooner, i.e. it UNDER-REPORTS the depth required** — the direction that
certifies a design which has not been certified. Section 0.4's free sign check
is *not* available on this readout and was deliberately not run.

| level | what is switched on | `q=2, n=128` | layers, `n = 16 -> 128` |
|---|---|---|---|
| (i) `exact_u1` | rank-1 truncation only, exact numerical `u_1`, exact `E_pi\|u_1\|` | `1.0000000` | `+0.0001 -> -0.0000` |
| (ii) `form_u1` | + the closed-form `u_1` (shape only; scale from the discrete `L2(pi)`) | `0.974706` | `-3.206 -> -2.735` |
| (iii) `erf_closure` | + `E_pi\|u_1\| -> sqrt(2/pi)`, exact `max_b\|u_1\|` | `1.005362` | `+0.684 -> +0.571` |
| (iv) `closed_form` | (ii) and (iii) together — the delivered formula | `0.997139` | `-0.697 -> -0.306` |

**Level (i) is the result.** `eps_a(T) = lambda_1^T max_b|u_1(b)| E_pi|u_1|`
reproduces the measured plateau to **`1.000000` at seven `n` and both `q`** —
`+0.0001` layers at `n = 16` and `0.0000` everywhere else. The two sides share
no code: `B` comes from `chains.orbit_transition_sparse` propagated in the
deviation gauge, the estimate from `eigenvector.shoot`'s three-term recurrence
on the analytic block, with the eigenvalue from two different functions. So
**§C's rank-1 `l1` identity is not just licensed here, it is exact to
measurement**, and the entire remaining error is the eigenvector form's known
`O(1/n)` deficit.

**Level (ii)'s residual is `O(1/n)` in ratio and FLAT in layers** —
`n(1 - ratio) = 3.340, 3.398, 3.325, 3.276, 3.258, 3.244, 3.238` at `q = 2`.
Flat-in-`n` is `PATTERN.md` rule 5's *fittable* branch, and the constant it
would fit is the `O(1)` amplitude term this family has already recorded as
underived (the `+2` in `(3/4)(n+2)` being a `q=2` artefact). **I did not fit
it**: it is the same open item, not a new one, and fitting it here would put a
free constant on top of a derivation that currently has none.

**A discreteness effect, at `q = 3` only, and it is not noise.** Level (ii)'s
`n(1 - ratio)` at `q = 3` reads `1.310, 1.848, 0.702, 1.769, 1.223, 1.737,
0.706` over `n = 16..128` — three values, keyed to `n mod 3`: `1.74`-`1.85` for
`n = 0 mod 3`, `1.22`-`1.31` for `1`, `0.70` for `2`. The node of `G` sits at
`ybar = (q-1)/2q = 1/3`, so `n ybar` is an integer exactly when `3 | n`, and the
`O(1/n)` correction depends on where the lattice falls relative to the node. At
`q = 2` (`ybar = 1/4`) every `n` in the table is divisible by 4 and the
oscillation is invisible — **which is why a `q = 2`-only check would have
recorded a clean `1/n` and missed a three-branch structure.** Rule 21 earning
its place on a term nobody was looking at.

### The `erf` closure, ablated — and it is the SAME approximation as the Gaussian step

Not a coincidence, an identity. `eps_a = 2 erf(sqrt(D(2T)/2)/2)` with
`D = A lambda^s` and `A = max_b u_1(b)^2` has small-argument limit
`sqrt(2A/pi) lambda^T = max_b|u_1(b)| sqrt(2/pi) lambda^T`. So the `erf`
closure **replaces `E_pi|u_1|` by `sqrt(2/pi)` and changes nothing else**; it
is level (iii) reached from a CLT argument about the label distribution instead
of from the eigenvector.

The ablation (§C 2.8: the closures are a third approximation, and the one
worked ablation in this project found the whole gap living in one):

- **the `l1` route without it: `0.000` layers**, seven `n`, two `q`;
- **with it: `+0.571` layers at `n = 128` and FLAT in `n`** (`+0.684, +0.539,
  +0.546, +0.557, +0.562, +0.568, +0.571`), i.e. `E_pi|u_1| = sqrt(2/pi)
  (1 - 0.686/n)` at `q = 2`.

Half a layer is small, and the point is not its size: it is that **the closure
is the only thing in the delivered formula that is not derived from the
eigenvector, it is separable, and it is now measured rather than absorbed.**
`perfect_matching`'s `kappa` is what this looks like when it is not.

### 2.1–2.2 — the ADDITIVE argmax, measured in its own right

`additive.tvd_rows` propagates **every** query weight to a common `tmax` with
no early stop and no padding, so the max is over live rows at every depth.

**Claim (additive dominant label), `[V]`.** Tie counts are in **query
weights** — there are `n+1` distinct rows because the layer commutes with `S_n`
— and the label count is given beside them.

| | same-sign | mixed |
|---|---|---|
| argmax | `h = 0` (all-zeros) | `h = n-1` |
| tie count | 1 weight = **1 label** | 1 weight = **`n` labels** |
| `pi(argmax)/pi_max` | **1.00** (the top of the reference measure) | `(q^2-1)^{1-n}`: `10^-7.16` at `n=16`, `10^-30.06` at `n=64` |
| from depth | `T_settle ~ 2.5n` (10, 26, 25, 44, 64, 109, 160 at `n = 8..64`) | `T = 2` |
| verified range | `n = 8..64`, `q = 2`; `n = 8..32`, `q = 3`; every `T` in `[T_settle, T(eps_a = 1e-5)]` | `n = 4..64`, `q = 2`; `n = 8..32`, `q = 3` |
| exceptions | **`n = 4` and `n = 6`** (all-ones wins at every depth); **`T < T_settle`** at every `n` (all-ones wins) | none found |

`T_settle` is **before** the depth at which `eps_a` first reaches `1e-1` at
every `n` measured (`10 < 22`, `26 < 34`, `25 < 46`, `44 < 72`, `64 < 99`,
`109 < 156`, `160 < 215`), so the claim covers the whole deliverable band with
margin. Every reading is at `eps_a` between `1e-1` and `1e-5`, i.e. twelve
orders above the floor.

The `n = 4, 6` exceptions are exactly the relative readout's recorded
exceptions, independently reproduced.

### RETRACTION — the `h = n/4 + 1` additive argmax was a padding artefact

Registered as **`WC8`** in `_agents/withdrawn-claims.md`.

The entry above of 2026-08-30 records *"the additive argmax is `h = n/4+1`
exactly for `n = 20..64` (6, 7, 9, 11, 13, 17)"* and concludes that
`graphs/complete` is *"the cleanest possible demonstration"* that the additive
and relative dominant-label claims are different claims. **Both are withdrawn.**

The table was read off `phase1.sweep_n`'s **padded** array: each row stops at
`eps_r < 1e-5` and is then held at its last value, and the reading was taken at
the depth where `eps_r = 1e-2`, which in the mixed sector is `T ~ n^2` — far
past where the light rows had stopped. Frozen rows overtake live ones. Measured
against the unpadded truth at the same depths:

| n | 20 | 24 | 32 |
|---|---|---|---|
| depth read at | 475 | 677 | 1189 |
| claimed `h` | 6 | 7 | 9 |
| true `h` | 19 | 23 | 31 |
| TVD(true)/TVD(claimed) | **5.29e3** | **9.81e3** | **2.53e4** |

**The tell was in the same array and was read as structure.** The recorded
`tie_count_additive` runs `1, 2, 6, 11, 16, ... 55` with depth at `n = 64`;
that is `PATTERN.md` rule 11's floor/validity gate firing.

**The dependent conclusion is deleted, not re-grounded.** On this family the
additive and relative argmaxes **agree in both sectors** — and at `r = 1` in
same-sign that agreement is now *derivable* rather than observed: the rank-1
`l1` amplitude is `|u_1(b)| * E_pi|u_1|`, a `b`-dependent factor times a
`b`-independent one, so `argmax_b` of it and of `u_1(b)^2` are the same argmax
by inspection. **This does not license reusing a relative claim as an additive
one anywhere.** It is a derivation on one family at one rank; §C 2.1's warning
stands, and the argmax was measured here regardless of it.

**What generalises is not "padding is bad".** The measurement was taken at a
depth chosen by *another notion's* curve and read off an array whose validity
window is a property of *this* notion's rows. Both halves were individually
reasonable. An argmax read past where some rows stopped is not an argmax.

### `additive_strong` — the mixed sector, and its shape is NOT `amplitude x lambda^T`

`additive_strong = max(same-sign, mixed)`, and **mixed attains the max from
`T = 1` at every `n = 16, 24, 32, 48`** (checked, not assumed): the ratio at
`eps_a = 1e-3` is `105, 224, 337, 563`.

Mixed is `PATTERN.md` §0.3's third case here — `lambda_1(mixed) =
lambda_1(same,even)`, `lambda_2(mixed) = lambda_1(same,odd)`, inner splitting
`delta = Theta(q^-n)`. The two modes carry **nearly opposite coefficients at
`h = n-1`**, so the `l1` readout of their sum is a near-cancellation whose
residual grows with depth, and the curve is

> **`eps_a^mixed(T) = lambda_1(n)^T * b(n) * (T - T_0(n))`**, valid for
> `T << 1/delta = Theta(q^n)` — i.e. at every accessible depth for `n >= 24`.

That is exactly the shape §2.3 names for an unresolved cluster,
`lambda^T (delta + c eps T)`. Fitted `b, T_0` by least squares on
`eps_a/lambda_1^T` over `eps_a in [1e-13, 1e-5]`, and then checked against the
**independent** local-rate identity `rho(T) = lambda(1 + 1/(T - T_0))`, which
has no freedom left in it once `b, T_0` are fixed:

| q | n | `delta` | `b` | `T_0` | fit residual | `rho` measured vs predicted |
|---|---|---|---|---|---|---|
| 2 | 16 | 7.199e-04 | 2.0065 | 6.3 | 1.9e-2 | 0.931262647 / 0.931429857 |
| 2 | 24 | 5.403e-06 | 4.2180 | 88.4 | 2.5e-4 | 0.953068894 / 0.953070296 |
| 2 | 32 | 3.114e-08 | 5.4361 | 131.7 | **1.3e-6** | 0.964460458 / 0.964460466 |
| 2 | 48 | 7.816e-13 | 7.3194 | 223.3 | **3.0e-7** | 0.976102016 / 0.976102016 |
| 2 | 64 | *1.1e-16, float64 noise* | 8.8294 | 321.4 | **2.1e-7** | 0.982004900 / 0.982004900 |
| 3 | 24 | 1.523e-09 | 12.8342 | 78.8 | 5.1e-7 | 0.936056371 / 0.936056371 |
| 3 | 48 | *3.3e-16, noise* | 20.3812 | 186.2 | 1.9e-7 | 0.967824899 / 0.967824899 |

The `n = 16` row is the one place the linear form is visibly wrong (`1.9e-2`),
and correctly so: `delta T` is not small there, and the saturating two-mode form
`C[lambda_e^T - lambda_o^T]` takes over. Run to `T = 4000` at `n = 12` and `16`,
`eps_a/lambda_1^T` converges to `210.008` and is still climbing at `3172` —
`1/delta` is `1.5e3` and `1.4e3` there.

**Two consequences, and they are the deliverable.**

1. **No constant amplitude exists at accessible depth, and fitting one is
   `kappa` again.** `eps_a/lambda_1^T` covers a factor **`2.34`–`2.35`** across
   the very window a least-squares would be taken on, at every `n >= 24` and
   both `q`. A fit there returns a stable-looking number whose digits record
   the window. **Diagnosed, not fitted around.**
2. **The depth-to-reach is `Theta(n log n)`, not `Theta(n^2)`.** The `1.16 n^2`
   on record for this sector is the **relative** strong error, whose amplitude
   is `Theta(q^n)`; `eps_a <= 2` by definition and carries only the linear
   factor. Measured `T(eps_a = 1e-3) = 173, 274, 379, 595` at
   `n = 16, 24, 32, 48` against same-sign's `110, 165, 223, 341` — ratio
   `1.573, 1.661, 1.700, 1.745`, drifting slowly. **The two strong notions
   scale differently in kind in this sector**, which is worth stating because
   the `n^2` figure is the one that gets quoted about "the mixed sector".

**WHERE THIS STOPS, named rather than fitted past.** `b(n)` and `T_0(n)` are
`[F]`. Deriving them needs the mixed sector's dominant **eigenvector**, and
this family does not have one — `eigenvector.py` is the same-sign weight chain
only, and §2.5 forbids transporting a same-sign eigenvector through the sector
similarity (`cond = 2.618^n`, `5.6e26` at `n = 64`). What is derived is the
**shape**; what is verified is the local-rate identity to 9 digits; what is
fitted is two constants. Measured tables, `q = 2`: `b = 2.007, 3.398, 4.218,
5.436, 6.441, 7.319, 8.829` and `T_0 = 6.3, 63.2, 88.4, 131.7, 176.5, 223.3,
321.4` at `n = 16, 20, 24, 32, 40, 48, 64`; `q = 3`: `b = 8.984, 11.304,
12.834, 15.795, 18.257, 20.381, 23.942`, `T_0 = 45.4, 58.4, 78.8, 113.4, 149.3,
186.2, 262.5`. `b` is sublinear and I did **not** recognise a decimal in it;
`T_0/(n ln n)` reads `1.157, 1.185, 1.202, 1.207` at `n = 24, 32, 48, 64`
(`q = 2`) and `1.033, 1.023, 1.002, 0.986` at `q = 3`, which is suggestive and
is not a claim.

### §C 2.3b — `C/A` is not computable by a licensed route, and here is what is

Reported instead, per sector, `q = 2`:

| n | same `r` | same `g_out(1)` | same `D(1)` | mixed `r` | mixed `g_in` | mixed `g_out(2)` |
|---|---|---|---|---|---|---|
| 16 | 1 | 0.04481 | 0.6276 | 2 | 7.745e-04 | 0.04481 |
| 32 | 1 | 0.03318 | 0.9046 | 2 | 3.233e-08 | 0.03318 |
| 64 | 1 | 0.01782 | 0.9608 | 2 | 9.050e-16 | 0.01782 |
| 128 | 1 | 0.00916 | 0.9820 | 2 | 5.603e-16 | 0.00916 |

`A` (same-sign) is `max_b|u_1(b)| E_pi|u_1| -> sqrt(2(1-q^-2)n/pi)`; `A`
(mixed) is not a constant, per above. `C` needs **every** eigenvector above the
cut, which §0.3 and §2.5 forbid forming; no proxy was substituted and the line
was not dropped. Note `g_in` at `n >= 64` is the float64 floor, not the
splitting — the splitting is `Theta(q^-n)` and left float64 by `n ~ 56`, as
this family already recorded.

### Three defects and one absence, reported not worked around

1. **`phase1.sweep_n` pads.** Fixed for the additive readout by
   `additive.tvd_rows`; `phase1.py`'s own `argmax_h`/`argmax_h_additive`
   columns in `reference/phase1.json` remain valid only where every row is
   live, which the file does not currently record. The relative argmax claim
   (`h = 0` same-sign for `n >= 8`, `h = n-1` mixed) is **unharmed** — it was
   read at `eps_r = 1e-2`, shallow enough — and I re-derived both from the
   unpadded rows.
2. **My own cost model was 9.8x high** on its first run — 99 s predicted, 10.1 s
   measured — because the state-depth rate was carried from a dense-matvec loop
   into a sparse one. `shared.budget` calls that a defect in the cost model and
   it is the same shape as `PATTERN.md` Phase 0's "do not transplant another
   family's cost constants", one level down: *do not transplant your own
   family's constant across a change of route.* Re-measured at `3e7/s`,
   prediction now 10 s against 9.0 s measured.
3. **`shared/budget.CAP_SECONDS` reads 600**, from an un-restored overnight
   lift. Every prediction here is printed against **120 s** explicitly and says
   so; nothing in this work was sized against 600.
4. **There is no LaTeX on this machine** (`pdflatex`, `xelatex`, `latexmk`,
   `tectonic` all absent). `theory_working_notes.tex` is edited; its `.pdf` is
   stale and I could not rebuild it. Not a defect in the work, but the `.pdf`
   in the folder no longer matches the `.tex`.

### The padding fix, and what it did NOT corrupt

`phase1.sweep_n` now records `argmax_valid_to_T` — the depth to which every row
that can move is still live — and `_argmax_at` prints `INVALID` rather than a
number past it. (Rows whose curve is identically zero are excluded from the
minimum: that is the mixed all-ones row, whose Haar reference is `delta_b`, so
padding an exact zero with an exact zero is exact and counting it would collapse
every mixed window to `T = 1`.) Re-run, `37.8 s`.

The window is narrow in the mixed sector and the readings this project has
taken are past it: `argmax_valid_to_T = 164, 223, 345, 471, 722, 972` at
`n = 12, 16, 24, 32, 48, 64` against the `eps_r = 1e-2` depths `184, 311, 677,
1190, 2654, 4705`. **Same-sign is inside its window at every `n`**, so the
relative same-sign claim was never at risk.

**The mixed RELATIVE argmax claim is re-measured unpadded and CONFIRMED**:
`h = n-1`, tie count 1, at `n = 12, 16, 24, 32, 48`, with the runner-up behind
by `2.32, 2.87, 3.41, 3.74, 4.20` nats. So the padding corrupted the additive
argmax and not the relative one, and the reason is the margin: the mixed
relative readout is dominated by one row by orders of magnitude, while the
TVDs of neighbouring rows sit within a factor of a few and a frozen row can
overtake. **"The padded table gave the right answer for the relative readout"
is therefore not evidence that the method was sound** — it is evidence about
the margin, on one notion.

Also corrected in the same pass: `phase1.row_curve`'s docstring was the **third
copy** of finding F38's false sentence (*"the argmax sits at the SMALLEST
reference mass in the row"*), after `chains.py:76-78` and `PATTERN.md` §0.6
item 2. Replaced with F38's measured statement (`10^-2.266` home against
`10^-13.717` lightest at `n = 24`).

**A timing note, because a wall-time number without a load figure cannot be
acted on.** The first re-run of `phase1.py` took `103 s` at load average `29`
(other agents running); the second took `37.8 s` at load `20`, matching the
`37 s` on record. Nothing changed in the code between them but the `valid_to`
line. The `103 s` was the machine.

## 2026-08-31 — Iggy Implementer (complete) — `PATTERN.md` §D: `relative_strong`

`relative_strong.py`, **2.7 s**, writes `reference/relative_strong.json`.
`q = 2..5`. Suite 421 passed / 10 skipped.

§D is deliberately not a phase list because for a general family the label step
is a max over `4^n` **pairs** with no dominant-pair theorem and no
approximation. **It is a phase list here**, for the reason §D itself gives:
*"wherever the diagonal collapse IS licensed, this notion becomes
`relative_weak` with a sector max, and the label step, the sign, and the free
check all return together."*

### Half A — the global pair max is on a diagonal. A theorem here, not a measurement

This family is `edge_averaged`: one Haar two-site gate per layer, i.i.d. across
depth. A layer is a uniform average of tensor products of orthogonal
projectors, so `Phi^T` is PSD at every `T` and the `pi`-symmetrised label kernel
is a Gram matrix. Unconditional in `n`, `q` and `T`, odd depths included.
(`theory/convergence_reductions.tex`, the Gram-collapse lemma and its gate-rule
corollary; established for this cell by `fix-shared-notions` today, who also
measured pair/diagonal `= 1` to the last bit at `q = 2,3`, `n = 4..12`,
`T <= 80`.)

Re-measured in-family, dense `2^n` route, both sectors, including the mixed
all-ones row: **`pair_max - diag_max` is exactly `0.0`** at `n = 4, 6, 8`
(`q = 2`, `T <= 6`) and `n = 4` (`q = 3`). This is the global statement; nothing
here reduces per row, and `pair[b] == diagonal[b]` is a different and false
claim.

**And the gate was fed a case where it must fail** (§0.8 rule 4). Both of Phase
0b's standing corruptions are **inert against this particular gate**, which is
worth recording as an instance of rule 15's shape:

- the wrong layer rule (`perfect_matching` on the same graph) is **also** PSD,
  so it satisfies the collapse and the corruption is a no-op;
- a transposed applier moves the pair max by **exactly zero**, because
  reversibility makes the `pi`-symmetrised ratio matrix symmetric.

The live corruption has to break the hypothesis the theorem uses — PSD of
`Phi^T` — so the control is `tests/witness.py` at `n = 3` with the COE gate at
**odd** depth, where `lem:palindrome` gives `A1''` at even `T` only. Measured
pair/diagonal:

| sector | T=4 | T=5 | T=6 | T=7 |
|---|---|---|---|---|
| same-sign | 1.000000 | **1.134665** | 1.000000 | **1.054965** |
| mixed | **3.2e3** | **4.2e4** | **2.6e5** | **2.7e6** |

Both branches fire. The same-sign row reproduces the witness module's own
`1.1347 / 1.0550` independently; the mixed row is §0.2's third rider (the
collapse genuinely fails in the mixed sector off our grid) with numbers on it.

**One difference between routes worth naming.** The mixed all-ones row
contributes `1.11e-16` on the **dense** route where `phase1.stage_allones` gets
exactly `0.0` on the **lumped** one — the lumped reference *is* `delta_b` by
construction, the dense one forms `1.0/1.0 - 1` through an accumulated `2^n`
propagation. So "the all-ones row contributes exactly zero" is a claim about a
route, and the assertion here is against `row_functional_floor(n)`.

### Half B — WHICH diagonal. The measurement, with its range

Read on the lumped route, unpadded, **both sectors at one common depth** (the
same-sign sector's `eps_r = 1e-2` depth, which is the earlier of the two and so
inside both curves). *Reading each sector at the depth where its own curve
crosses a target and then comparing them is a comparison of two different
experiments — it returns "0.0 nats apart" by construction. That is what the
first version of this stage did and it is why the number is stated with the
depth convention beside it.*

| n | 12 | 16 | 24 | 32 | 48 |
|---|---|---|---|---|---|
| same-sign argmax | `h = 0` | 0 | 0 | 0 | 0 |
| its margin over the runner-up | 0.41 | 0.32 | 0.17 | 0.12 | **0.08** nats |
| mixed argmax | `h = n-1` | n-1 | n-1 | n-1 | n-1 |
| its margin | 2.60 | 3.13 | 3.75 | 4.14 | **4.65** nats |
| mixed − same-sign | 10.7 | 16.0 | 26.7 | 37.5 | **59.2** nats |

Tie count **1 in query weights** at every cell; in **labels** that is `1`
(same-sign, all-zeros) and `n` (mixed, the weight-1 Paulis).
`pi(argmax)/pi_max` is `1.0` same-sign and `10^-5.2 .. 10^-22.4` mixed, i.e.
`(q^2-1)^{1-n}` — exponentially deep in the tail, which is where the
exponentially large amplitude comes from.

**The mixed sector attains the max at every `n`, by a margin growing like `n`.**
So `relative_strong = eps_r^mixed`, and the same-sign half never binds.

**Read the two margin rows against each other.** The same-sign margin is
*shrinking* — it is the `O(1/n)` all-zeros/all-ones near-degeneracy the
eigenvector form already predicted and cannot decide (`|G(0)| = |G(1)| = c`
identically). The mixed margin is *growing*. So half B is a much stronger claim
in the sector that actually carries the notion, and a much weaker one in the
sector that does not — and it is the weak one that a spot check at small `n`
would look at.

### The amplitude, as the rank-2 cluster projector

> **`eps_r^strong(T) = A_mix(n) lambda_1(n)^T`** with
> **`A_mix(n) = [1/(n pi_b(b))] (1 - kappa_q/n + O(n^-2))`**,
> `pi_b(b) = (q^2-1)/(q^{2n}-1)`, `b` = any weight-1 Pauli, and
> `lambda_1 = 1 - 6/(5n) + 4/(5n^2)` at `q = 2`.

`n pi_b(b) A_mix` measured `0.8799, 0.9251, 0.9612, 0.9736, 0.9839, 0.9884,
0.9925, 0.9945, 0.9964, 0.9973` over `n = 12..256` at `q = 2`, and closer at
every larger `q`. **The leading form has no fitted constant.**

**What `1/(n pi_b(b))` says.** `n pi_b(b) A_mix` *is* the cluster's `L2(pi)`
mass on the weight-1 Pauli shell (the shell is `n` labels each carrying
`pi_b(b) A/2` per mode) — the same number, recorded twice on purpose and **not**
as corroboration. So the content is: **the top-2 cluster puts exactly one of its
two units of `L2(pi)` mass on the `n` weight-1 Paulis, equally divided by
symmetry.** Measured to `0.997` at `n = 256`, `q = 2`. *Why exactly half* is not
proved and is the natural Theorist question here; the candidate is that the
cluster is the two same-sign parity blocks' `lambda_1` seen through the sector
similarity, one from each block.

**`kappa_q` is `[F]` and recognised, not derived.** Measured `kappa` converges
from above to `2/(q^2-1)`:

| q | 2 | 3 | 4 | 5 |
|---|---|---|---|---|
| `kappa` at `n = 256` | 0.6845 | 0.2556 | 0.1362 | 0.0851 |
| `2/(q^2-1)` | 0.6667 | 0.2500 | 0.1333 | 0.0833 |
| `n x` excess, `n = 128 / 192 / 256` | 4.70 / 4.61 / 4.57 | 1.47 / 1.44 / 1.44 | 0.74 / 0.72 / 0.72 | 0.45 / 0.44 / 0.44 |

A decimal recognised at one `q` is worth nothing (rule 21); one `q`-dependent
expression matching **four** `q` with a flat `O(1/n)` excess is what that rule
says buys standing. **It is still `[F].**

**Never two amplitudes and a difference** (§0.3), demonstrated rather than
obeyed: the cluster is degenerate to float64 from `n ~ 48`, so the solver's
basis inside the eigenspace is arbitrary. At `n = 64`, `q = 2` the two returned
modes carry `0.000316` and `0.015127` of the mass at `b`; at `n = 128` it is
`0.007770` and `0.000000`. **The split flips with `n` and means nothing; their
sum is `1/n` at both.** Every amplitude here is the projector quantity.

**Two routes, gated on the overlap, and the licence to treat the cluster as
degenerate is itself measured.** The eigen route (dense `eigh` on the
symmetrised `2n`-state block) against the propagated deviation curve:

| n | 16 | 24 | 32 | 48 | 64 |
|---|---|---|---|---|---|
| nats apart | 1.7e-1 | 2.6e-3 | 2.5e-5 | 1.2e-9 | **2.5e-12** |
| `s g_in` at the reading depth | 3.7e-1 | 5.3e-3 | 4.9e-5 | 2.5e-9 | 6.1e-13 |
| plateau spread | 3.0e-2 | 3.9e-4 | 3.0e-6 | 1.8e-10 | 2.3e-13 |

The two routes track `s g_in` — the cost of treating the cluster as exactly
degenerate (§2.4) — and not each other's noise. **That cost is not
automatically below the floor here, and the window in which it is OPENS with
`n` rather than closing**, because `g_in = Theta(q^-n)`: the degeneracy is
licensed from `n = 32` (`5e-5`) and *not* at `n = 16` (`0.37`), where the curve
is legitimately reading `c_1 + 0.7 c_2` while the eigen route reads `c_1 + c_2`.
A fixed tolerance on this gate would have passed vacuously at large `n` and
failed at `n = 16` for a reason that is not a disagreement.

### The depth law, and a recorded number that does not reproduce

`T(eps) = [ln A_mix + ln(1/eps)] / ln(1/lambda_1)`, nothing fitted, against the
propagated curve at `eps = 1e-3`:

| n | 16 | 24 | 32 | 48 | 64 |
|---|---|---|---|---|---|
| predicted | 344.2 | 723.8 | 1251.4 | 2746.1 | 4827.9 |
| measured | 342.4 | 723.8 | 1251.4 | 2746.1 | 4827.9 |
| error | +0.50% | +0.006% | **+0.000%** | **+0.000%** | **+0.000%** |
| leading-order `(ln q^2/theta_1) n^2` | 295.7 | 665.4 | 1183.0 | 2661.7 | 4731.9 |
| leading term alone | −13.6% | −8.1% | −5.5% | −3.1% | **−2.0%** |

**`Theta(n^2)` stands** — `T ~ [ln(q^2)/theta_1] n^2 = (ln 4)/(6/5) n^2 =
1.155245 n^2` at `q = 2`, with `theta_1 = 2(q^2-1)/(q^2+1)` derived in 2.5b.

**But the recorded prediction does not reproduce, and the measurement is not
what is wrong.** `theory_working_notes.tex` carries *"Predicted `1.16 n^2 =
4776` layers at `n = 64`; measured `4828`"*. Two separate problems:

1. `1.16 x 64^2 = 4751`, and the derived constant is `1.155245`, giving
   `4731.9`. **`4776` is reproducible from neither**, so the figure quoted as
   "predicted" did not come from the constant quoted beside it.
2. The leading term is not the prediction. `ln A_mix` carries a
   `-ln((q^2-1) n)`, the target carries a `ln(1/eps)`, and `ln(1/lambda_1)` is
   not `theta_1/n`. Put those three in and it is `4828.4` against `4827.9`.

**The `1.1552` is complete's own number, arrived at by complete's own gap, and
it does not come from `graphs/star`.** The same derivation runs there with that
family's `theta_1 = 3/4` and gives `(4/3) ln 4 = 1.848392 n^2`. The two
constants differ because the gaps differ. *Nothing transfers between the two
families except the argument* — which is a better result than a transferred box
and is why I did not transplant one.

### Where `relative_strong` stops, and on which resource

**Not a memory wall.** §D's wall is the `2^n x 2^n` pair array; half A removes
it, and the `S_n` symmetry then reduces the surviving max over `2^n` diagonals
to `n+1` lumped chains. What binds is **dynamic range of the answer**:
`eps_r^strong ~ q^{2n}/((q^2-1) n)` leaves float64 at **`n = 518` (`q = 2`)**
and **`n = 327` (`q = 3`)**, where `chains.relative_error_row` **raises**
`DynamicRangeExceeded` rather than returning a plausible number.

That is a third distinct wall for this family, and it is *further out* than the
`n = 2471` one recorded for the same-sign depth curve — different amplitude,
same resource. The eigen route reaches `n = 256` in this run because `AMP` stops
there, not because anything stops it.

### Status tags, so the row is legible

| claim | tag | range |
|---|---|---|
| pair max = diagonal max (half A) | **[D]** theorem, `edge_averaged` gate rule | unconditional in `n, q, T`; re-measured `n = 4,6,8`, `q = 2,3`, `T <= 6`, residual `0.0` |
| mixed sector attains the sector max | **[V]** | `n = 12..48`, `q = 2`, margin `10.7 -> 59.2` nats |
| argmax `h = n-1`, tie 1 weight (`n` labels) | **[V]** | `n = 12..48`, `q = 2`, margin `2.60 -> 4.65` nats |
| `lambda_1 = 1 - 6/(5n) + 4/(5n^2)` | **[D]** (2.5b) | `n = 32..8192` |
| `A_mix = 1/(n pi_b(b))` leading | **[V]** | `n = 12..256`, `q = 2,3,4,5` |
| `kappa_q = 2/(q^2-1)` | **[F]** recognised | `q = 2,3,4,5`, `n <= 256`; excess flat in `n` |
| `T(eps)` two-term | **[V]** | `n = 24..64`, `q = 2`, `eps = 1e-1..1e-3`, `<= 0.006%` |
| "the cluster puts half its mass on the weight-1 shell" | **[V], mechanism open** | as above; escalate |

---

## 2026-09-01 — Iggy Implementer — HANDOVER / the MIXED-sector dominant eigenspace (`PATTERN.md` 2.5b, mixed)

*Written early and deliberately, as a handover that survives my process. Read
the `## STATE` block at the bottom first if you are picking this up cold.*

### The answer, in one block

The mixed top is an `r = 2` cluster and **its two members are both class
functions of the Hamming weight `|a|`** — the user's hypothesis is right about
the symmetry and wrong about the count. Neither member is a smooth profile on
its own account; the cluster projector splits canonically as

    P_cluster = |u_bulk><u_bulk| + |u_trap><u_trap|          (in L^2(pi))

    u_trap(a) = 1{|a| = n-1} / sqrt(pi(shell)),   pi(shell) = n(q^2-1)/(q^2n - 1)
    u_bulk(a) = sqrt(n) c_q (q^2 y - 1) * n/(n - |a| - 1),   y = |a|/n,
                c_q = sqrt(q^2-1)/q^2

`u_trap` is the normalised **indicator of the weight-1 Pauli shell** — exact,
closed form, no approximation, exponentially large at the one shell it lives on.
`u_bulk` is a degree-1 Krawtchouk mode times a Moebius tilt, `ybar = q^-2`, with
**one approximation and no fitted constant**.

**Why they are degenerate — the mechanism, and it is an identity not a fit.** In
`m = n - |a|` the chain's escape rate from shell `m` is `2 m w0/n + O(n^-2)` with
`w0 = (q^2-1)/(q^2+1)`, and its up-rate is `O(n^-2)`. So the `m = 1` shell leaks
at exactly `2 w0/n`, and

    theta_1 = lim n(1-lambda_1) = 2(q^2-1)/(q^2+1) = 2 w0     EXACTLY, every q

— the trap's escape rate **is** the bulk relaxation rate. Measured to `1e-12` at
`q = 2,3,4,5`, `n = 16..128` (`stage_trap`). It repeats up the spectrum: shell
`m = j` leaks at `j theta_1/n`, which is level `j`'s bulk rate, so **every level
of the mixed top is doubly degenerate** — measured for `j = 1..8` at `q = 2,3`,
`n = 64,128,256`, the two members of each pair agreeing to all four printed
digits (`stage_ladder`).

**Where the `n-|a|-1` comes from — derived, not fitted.** In the boundary region
`m = O(1)` the eigenvalue equation is, to leading order,
`m(f(m+1) - f(m)) = -nu f(m)` with `nu = theta/(2 w0)`. At `nu = j` its two
solutions are `f(m) = Gamma(m-j)/Gamma(m)` (poles at `m = 1..j`, matching the
bulk's `(n/m)^j`) and the solution supported on `m <= j`. At `j = 1` those are
`1/(m-1)` and `delta_{m,1}` — **the bulk member and the trap fall out of one
boundary recursion.** That is also why the bulk's tilt has its pole *on* the
label range at `y = 1`, one step past the trap, where the same-sign sector's
pole sits at `y = -(q-1)/2`, off the range.

### What is measured, with ranges — `families/graphs/complete/mixed_eigenvector.py`, 0.34 s

| claim | tag | verified range |
|---|---|---|
| both cluster members are in the trivial `S_n`-isotypic (class functions of `|a|`) | **[V]** | dense `2^n` route, `n = 6,8`, `q = 2,3`: top pair vs the weight chain `<= 3.7e-15`, pair simple and separated by `1.05e-2`–`3.6e-2` |
| `v(|a|)` is an eigenvector on the `2^n` label space | **[V]** | same, `|Ku - lam u|/max|u| <= 1.3e-15` |
| `u_bulk` pointwise, **including the extremal live shell `|a| = n-2`** | **[D]** form, **[V]** check | `q = 2,3,4,5`, `n = 32..256`: `n x` max rel dev **flat** at `5.1->5.5 / 3.4 / 2.7->2.8 / 2.5` |
| eigenvalue equation componentwise | **[V]** | same box: `n x` dev flat at `2.6->2.8 / 1.2 / 0.5 / 0.36`. **No fast coordinate** — falls like `1/n`, as `eigenvector.py` predicted for this family |
| `n(1-lambda_j) -> j theta_1`, `theta_1 = 2(q^2-1)/(q^2+1)` | **[D]** from the *mixed* chain's own ODE | `q = 2,3`, `n = 64..256`, `j = 1..8` |
| every level doubly degenerate | **[V]** | as above |
| `r = 2` cut is outside a multiplet: `n(lambda_2-lambda_3) -> theta_1` | **[V]** | `1.12->1.18` (`q=2`), `1.53->1.58` (`q=3`) |
| trap weight `||P e_{n-1}||^2 -> 1` (half the cluster's two units) | **[V]** | `q = 2,3,4,5`, `n = 32..256` |
| **`kappa_q = 2/(q^2-1)` is the trap's leak out of the cluster** | **[D]**, was `[F]` | `n(1-||Pe||^2)/kappa_q` = `1.27/1.14/1.07/1.04` (`q=2`) and `1.196/1.090/1.043/1.021` (`q=4`) over `n = 32..256` — `1 + O(1/n)` |
| `P = bb^T + tt^T` with `b` the Dirichlet bulk, `t = Pe/||Pe||` | **[V]** | residual `<= 2.6e-8` and bounded **by the pair splitting**, not by eps |

`kappa_q` was `relative_strong`'s one fitted constant. Second-order
perturbation theory on the symmetrised gauge gives it with nothing free:
`1 - ||P e||^2 = S[n-1,n-2]^2/(theta_1/n)^2 = 2 w1/(w0 n) = 2/((q^2-1)n)`.
**Promote it in `relative_strong.py` / `theory.tex` from `[F]` to `[D]`** — I
have not yet edited those files (see STATE).

### Two ablations, both refuted, and they are the load-bearing part

`stage_pointwise` / `stage_equation` run the form beside two ablations.
**Both fail with `n x deviation` GROWING linearly**, i.e. the deviation is `O(1)`
and does not shrink — `PATTERN.md` 2.5b's "condemns the profile" shape:

- **continuum tilt** `1/(1-y)` instead of `n/(n-|a|-1)`: correct in the bulk,
  wrong by exactly `m/(m-1)` in the boundary layer — a factor `1.92` at `m = 2`,
  `n = 128`, converging *up* to `2` as `n` grows. The `n x` equation deviation
  runs `8.2, 19.0, 40.4, 83.1` over `n = 32..256`. So the naive continuum
  profile is **not** uniformly valid down to the extremal label, which is the
  exact criterion 2.5b insists on, and it would have been invisible in any `L2`
  or bulk-only check.
- **untilted Krawtchouk** (`Psi -> 1`): `n x` runs `28, 61, 125, 254`.

### Things I got wrong on the way, so nobody repeats them

1. **I first read the individual eigenvectors `u_1`, `u_2` off `eigh` and looked
   for a profile in them.** Both come back as `~50/50` mixtures of bulk and trap
   with opposite signs at the trap, and at `n >= 32` (`q=2`) the pair is at the
   float64 floor so the basis is arbitrary. **Do not look for the profile in
   `u_1`.** This is the brief's hazard 3, met head on: the pointwise numbers are
   basis-dependent, the projector's are not.
2. **Defining the bulk member as "the cluster vector orthogonal to `e_{n-1}`"
   works but is not the thing to compute.** The clean definition is the top
   eigenvector of the chain **killed at the trap shell** (Dirichlet at
   `|a| = n-1`) — a *simple* eigenvalue gapped by `theta_1/n`, hence well
   conditioned. The two agree to `2e-15` once the pair splitting is below that
   (`stage_projector`); at `n = 32, q = 2` they agree only to `2.6e-8` because
   **the splitting itself is `3.1e-8`**, which is correct behaviour and not a
   bug. My first version asserted a flat `1e-9` there and failed; the assertion
   is now against `10 x` the splitting, with the reason in the code.
3. **`eigh` cannot read the bulk member's tail.** `v = phi/sqrt(Pi)` with
   `Pi ~ q^-2n` at large `|a|`: at `q = 5, n = 128` only `31/127` components
   clear the refusal bound. Everything pointwise here therefore uses `shoot()`
   (two-sided three-term recurrence, matched at the peak of `pi` at `|a| =
   n/q^2`). **That route has its own wall and it is `q`-dependent**: self-
   mismatch `1.2e-12` at `q=2, n=256`, `1.4e-4` at `q=5, n=256`, and **`3.6e-1`
   at `q=5, n=512` — refuse there**.
4. **`ybar` collides at `q = 2`.** Same-sign `ybar = (q-1)/2q = 0.25`; mixed
   `ybar = q^-2 = 0.25`. They are equal *only at `q = 2`* (at `q=3`: `1/3` vs
   `1/9`). Anyone comparing the two sectors at `q = 2` alone would conclude the
   two profiles are the same object. They are not. This is `PATTERN.md` 2.5b's
   *vary `q` before adding digits* firing on a new pair of quantities.
5. **`theta_1` is genuinely the same in both sectors at every `q`** (checked
   `q = 2,3,4,5`), which is *not* a `q=2` artefact — but I derived the mixed one
   from the mixed chain's own drift ODE, and nothing here is transported.

### What I did NOT do

- No `C(n)` (the mixed/same additive amplitude ratio). It was the brief's
  fallback and it is no longer the cheapest route: the eigenvector landed, so
  `additive_strong`'s `b(n)` and `T_0(n)` should now come from
  `lambda^T (alpha u_bulk + beta u_trap)` with the `l1` functional of
  `PATTERN.md` §C, not from a ratio fit. **That is the next concrete step**: read
  `b(n)`, `T_0(n)` off the two-member cluster at `q = 2`, `n = 32, 64`, and
  check against `additive.py`'s fitted `2.1e-7`-relative form at `n = 64`.
- No edit to `relative_strong.py`, `additive.py`, `theory.tex` (not mine),
  `README.md`. The `kappa_q` promotion and the README row are pending.
- No `figures/` entry, no registry entry for the new file.

### STATE at the time of writing

- **New file, complete and passing:** `families/graphs/complete/mixed_eigenvector.py`
  (`0.34 s`, eight stages, three assert-gated). Writes
  `families/graphs/complete/reference/mixed_eigenvector.json`.
- Reproduce with
  `python families/graphs/complete/mixed_eigenvector.py`.
- Nothing else in the tree touched by me. Full suite not yet re-run at the time
  of this line; run it before committing anything further.

### 2026-09-01 (later, same entry) — what the cluster does to `additive_strong`

The handover above said `C(n)` was no longer the cheapest route and that the
next step was to read `b(n)`, `T_0(n)` off the two-member cluster. I did that
far enough to say what is closed and what is not. `stage_additive_shape` and
`stage_gaussian_limit` in `mixed_eigenvector.py`; `q = 2`, `n = 12..24`,
`T = 20n, 30n, 40n`.

**Closed.**

- `sum_{i<=2} lambda_i^T u_i(a) u_i(b)` summed in `l1` against `pi` reproduces
  `additive.mixed_curve` to **`1.0000`** at every `(n, T)`. The `r = 2`
  truncation *is* `additive_strong` in this sector at these depths — asserted,
  not just printed. (`PATTERN.md` 0.4: an `l1` readout has no sign rule, so this
  had to be measured rather than bounded, and it is the check that says the
  whole notion is the object in item 4b.)
- The argmax `b` sits **in the trap shell**, so the shell's own contribution is
  `lambda_1^T beta_1^2 + lambda_2^T beta_2^2`, `beta_i = <e_{n-1}, u_i>`, and
  that reproduces the exact on-shell mass to **`1.0000`**. With
  `beta_i^2 -> 1/2` this is the `(lambda_1^T + lambda_2^T)/2` half of the shape.
- `E_pi|u_bulk| -> sqrt(2/pi)`: `0.9972` (`q=2`), `0.9994` (`q=3`), `0.9999`
  (`q=5`) at `n = 256`. The bulk profile is asymptotically standard Gaussian
  under `pi` — which is what its `L^2` normalisation buys, and it is the one
  integral the cross term needs. Same constant as the same-sign additive
  amplitude, arrived at independently.

**Not closed, and this is where I stopped.** The off-shell half. The naive
prediction

    off(T) = |a_1 beta_1| (lambda_1^T - lambda_2^T) E_pi|u_bulk| / sqrt(pi(shell))

over-predicts by `0.873/0.900` (`n=12`), `0.847/0.898` (16), `0.828/0.885` (20),
`0.814/0.876` (24) at `T = 20n / 40n`. **The ratio moves with `T`**, so it is
not a constant anyone may absorb, and I did not fit one.

*The diagnosis, which is the useful part.* I originally wrote the cluster as
`span{u_bulk, e_{n-1}}` and that is wrong at the `O(sqrt(kappa_q/n))` level: the
cluster's trap direction is `t = P e/||P e||`, not `e`. `u_bulk` **is** exactly
in the plane (Dirichlet, verified to `1e-15`), `e` is not — it is out by
`sqrt(kappa_q/n)`, `0.22` at `n = 20`. So off-shell there is a second piece,
proportional to `t`'s tail and to `(lambda_1^T + lambda_2^T)` rather than to the
difference, and inside the `l1` it partly cancels the cross term. That is the
missing third, and the next concrete step is:

> **compute `t`'s tail at first order in the same perturbation that produced
> `kappa_q`** — i.e. `t = e + (S e)_perp/(theta_1/n) + ...` in the symmetrised
> gauge — **and redo the off-shell `l1` with both pieces. `q = 2`, `n = 12, 16,
> 20, 24`, `T = 20n and 40n`, against the ratios above.** If the ratio goes to
> `1.0000` and stops moving with `T`, `b(n)` and `T_0(n)` are `[D]` and the
> relation `T_0 = -1/b` (which the two-term expansion predicts and which I have
> NOT checked against `additive.py`'s fitted pair) becomes a free test.

*A dead end recorded so it is not re-walked.* I first predicted
`eps_a = (lambda_1^T + lambda_2^T)/2 + (lambda_1^T - lambda_2^T)
sqrt(2/pi)/(2 sqrt(pi(shell)))` — the clean two-line form with `beta = 1/sqrt2`
and `t = e`. It comes out `1.16`–`1.46` times the exact curve over the fitted
window at `q = 2, 3`, `n = 12..32`, drifting with `T`. Both of its two
idealisations are wrong at the same order and the error is **not** dominated by
`beta_i^2 -> 1/2` (that is a `5%` effect at `n = 20`); it is the `t`-vs-`e`
substitution. Do not re-derive the clean form and expect it to work.

### 2026-09-01 (later still) — an exact whole-spectrum coincidence, found and not used

While checking that the mixed top pair is in the trivial isotypic I compared the
mixed weight chain's whole spectrum against the two same-sign parity blocks'.
They coincide:

    spec(mixed weight chain, |a| <= n-1)  u  {1}
          =  spec(same-sign even block)  u  spec(same-sign odd block)

`n` values against `n+1`, the difference being exactly the second copy of
`lambda_0 = 1`. Every mixed value's distance to its nearest same-sign value is
`<= 5.6e-16`, `q = 2, 3`, `n = 8, 10, 12, 16, 20`
(`mixed_eigenvector.stage_spectral_coincidence`, assert-gated at `1e-13`).

The recorded fact `lambda_1(mixed) = lambda_1(same,even)` /
`lambda_2(mixed) = lambda_1(same,odd)` is the top two rows of this.

**I did not use it and it should not be used yet.** No intertwiner is
exhibited; the trap-plus-bulk mechanism explains why the mixed spectrum is
*doubly degenerate* and says nothing about why the doubled values are the two
same-sign ladders. And equal eigenvalues are not equal eigenvectors — the two
chains carry different reference measures and different nodes (`ybar = q^-2`
mixed against `(q-1)/2q` same-sign, equal at `q = 2` and nowhere else), and this
sector has a trap the other does not. Anyone who reads the coincidence as a
licence to carry `eigenvector.G` into the mixed sector will get the `q = 2`
answer and be wrong at `q = 3`. If someone does find the intertwiner it would
give the mixed eigenvectors exactly rather than to `O(1/n)`, which is why it is
worth someone's time — but as a derivation, not as a transplant.

### 2026-09-01 — STATE, superseding the STATE block above

Everything committed. Four commits, tree clean apart from another agent's
untracked `tests/orbit_cut.py` / `tests/test_orbit_cut.py` (one failure of its
own, unrelated — it imports nothing of mine).

- `families/graphs/complete/mixed_eigenvector.py` — ten stages, `~1 s`, five
  assert-gated. `reference/mixed_eigenvector.json` beside it.
- `tests/test_complete_mixed_eigenvector.py` — 17 tests, two of them negative.
- `README.md` items 3, 4b, 7 and the two "what is not done" bullets rewritten;
  `relative_strong.py`'s `kappa_q` comment and headline docstring; `ensemble.py`
  gains the `mixed_cluster_eigenvectors` route with both of its walls.
- Suite **475 passed / 10 skipped** (baseline was 458/10; the 17 are mine),
  excluding the untracked file above.

**The next concrete step is the one named two entries up**: `t`'s tail at first
order, `q = 2`, `n = 12, 16, 20, 24`, `T = 20n` and `40n`, against the
`0.81`–`0.90` off-shell ratios. Nothing else in this cell is blocked on me.

### 2026-09-01 — `C(n)`, the mixed/same additive amplitude ratio, is not a fallback target. Measured.

I was offered `C(n) = eps_a^mix/eps_a^same` at a common rate as a smaller
target if the eigenvector did not yield, with lower bounds on record: `4.09` at
`n = 6` (said to be converged by `T ~ 40`), `>= 10.3` at `n = 8`, `>= 23.8` at
`n = 10`, both still climbing at `T = 80`. **The eigenvector yielded, so I did
not need it — but the numbers are worth recording, because the object is not
what the bounds make it look like.** `q = 2`, same-sign `eps_a` taken as the max
over all `n+1` query rows, mixed at `h = n-1`, both by the production lumped
chains, `T <= 400`:

| `n` | `lambda_1 - lambda_2` | `1/split` | `C(20)` | `C(40)` | `C(80)` | `C(160)` | `C(320)` |
|---|---|---|---|---|---|---|---|
| 6 | `0.0870` | 11.5 | 3.772 | 4.049 | **4.091** | **4.092** | — |
| 8 | `0.0364` | 27.5 | 5.371 | 8.299 | 10.270 | **10.705** | — |
| 10 | `0.0155` | 64.5 | 6.336 | 13.663 | 23.838 | 32.133 | 34.839 |
| 12 | `0.0062` | 162.3 | 4.590 | 11.626 | 28.305 | 54.341 | 78.561 |

**`C(n)` is a constant only above the cluster's resolve time, and that time is
`Theta(q^n)`.** Below it the numerator is `lambda^T b (T - T_0)` and the
denominator is `A lambda^T`, so the ratio grows **linearly in `T`** and any
number read there records the window. That is why `n = 6` looks converged
(`1/split = 11.5`, so `T = 40` is already three resolve times) and `n = 10, 12`
do not: the recorded `>= 23.8` at `n = 10, T = 80` is one resolve time in, and
the plateau is nearer `35`; at `n = 12` the plateau is past `T = 320`.

So the three recorded values are **not three samples of one function** — the
first is the resolved-cluster regime and the other two are the unresolved one,
and they are different objects. `PATTERN.md` 0.3's "true and vacuous at every
depth anyone will compute" applies to `C(n)` exactly: it exists, and it is
available only at `Theta(q^n)`. **Do not fit `C(n)`.** Anything wanted from the
mixed/same comparison at usable depths has to come from the two-mode shape,
which is what the entries above are about.

### 2026-09-01 — CORRECTION, prompted by Percy's questions: the basis wall was wrong by eight decades

Percy asked, of my "basis-dependent noise past `n ~ 32` (`q = 2`)", whether it
was the splitting reaching the float64 floor and what `g_in` actually is at
`n = 32` and `n = 64`. It is the splitting reaching the floor, and **my `n` was
wrong.** Measured (`stage_basis_wall`, `lambda_1 - lambda_2` on the mixed weight
chain, with the eigenvector rotation `eps_mach/split` it implies):

| `q` | `n=16` | 24 | 32 | 40 | 48 | 56 | 64 |
|---|---|---|---|---|---|---|---|
| 2 | `7.2e-4` | `5.4e-6` | **`3.1e-8`** | `1.6e-10` | `7.8e-13` | `3.7e-15` | `0.0` |
| 3 | `5.8e-6` | `1.5e-9` | `3.3e-13` | `1.1e-16` | floor | floor | floor |
| 4 | `1.3e-7` | `3.4e-12` | `1.1e-16` | floor | floor | floor | floor |
| 5 | `6.6e-9` | `2.8e-14` | `2.2e-16` | floor | floor | floor | floor |

`1 - lambda_2/lambda_1` differs from these by under 10% and tells the same
story. The basis is **determined** (rotation `< 1e-2`) up to `n = 48` at
`q = 2`, `32` at `q = 3`, `24` at `q = 4`, `16` at `q = 5`; it is arbitrary from
`56 / 40 / 32 / 32`. My sentence said `32` at `q = 2` — where the splitting is
`3.1e-8`, **eight decades above the floor** — and `16` at `q >= 4`, where it is
`1.3e-7`. I had taken it from `auditor_suggestions.md` F78's table and misread
the row: F78 says `n ~ 56` is the `q = 2` figure and gives `3.1e-8` at `n = 32`
in the same table. Corrected in the module docstring and `README.md` item 4b.

**Nothing published moved**: no number anywhere in this cell is read off an
individual mode — that is the whole design of the file — so the defect was the
sentence, not a result. It is exactly `SH5`'s shape (a threshold against a
quantity exponential in two parameters quoted as one number) committed while
citing the finding that names it.

### Same date — the trap member now has its own componentwise check, and it returns `kappa_q` a second way

Percy also asked whether the trap member has a check corresponding to the bulk
member's. It did not; it does now (`stage_trap_equation`). Three results:

- the Rayleigh quotient of `e_{n-1}` in the symmetrised gauge is
  `1 - theta_1/n` **exactly** — difference `0.0e+00` at `q = 2,3,4,5`,
  `n = 32..256`. Trivially so, once seen: `S[n-1,n-1] = 1 - up[n-1] - dn[n-1]`
  with `up[n-1] = 0`.
- the residual `||S e - rho e||` equals `sqrt(up[n-2] dn[n-1])` exactly (one
  off-diagonal neighbour), and for a real symmetric `S` that is a
  **certificate**, not an estimate.
- `n^{3/2} x residual` is flat at `0.98 / 0.80 / 0.65 / 0.53`
  (`q = 2,3,4,5`), so the residual is `Theta(n^-3/2)` and the trap's **angle to
  the cluster plane** is `residual/(theta_1/n) = Theta(n^-1/2)`.

And the constant in that angle is `kappa_q` again: `sqrt(n) x angle` reads
`0.818 / 0.501 / 0.366 / 0.289` against
`sqrt(kappa_q) = sqrt(2/(q^2-1)) = 0.8165 / 0.500 / 0.3651 / 0.2887`. So
`kappa_q` is now measured **twice from different objects** — as
`1 - ||P e||^2 = kappa_q/n` inside the cluster projector, and as the squared
angle from a residual norm with no eigensolve in it at all.

**Say it correctly**: `u_trap` is *not* an exact eigenvector of the chain, the
Dirichlet chain, or anything else. It is an exact basis vector of the cluster
plane to `O(n^-1/2)`, with the rate certified. The bulk member is the one that
is an exact eigenvector (of the Dirichlet-killed chain).

## 2026-09-01 — Iggy Implementer (complete) — `additive_strong`'s `b(n)` is DERIVED; `c_2` is not `sqrt(pi/2)`

Task as given: run `q = 4, 5`, fit `c_q`, decide whether `b(n) = sqrt(n)(c_q +
d_q/n)`'s constant has a closed form. Mid-task redirect: the real unknown is the
splitting, and `b = delta E_pi|u_bulk|/sqrt(pi_sh)`. **Both are now settled, and
the answer is not the one the fit suggested.**

### The result, in one block

    lambda_1 - lambda_2 = 2 sqrt(pi_sh) dn[n-1] |u_bulk(n-2)|          [D]
    b(n)   = dn[n-1] |u_bulk(n-2)| E_pi|u_bulk| / lambda_1             [D]
           -> c_q sqrt(n),  c_q = 2 (q^2-1)^{5/2} sqrt(2/pi) / (q^2 (q^2+1))
    c_q    = 1.243779 / 3.209612 / 5.112453 / 6.927632   at q = 2,3,4,5

`dn[n-1] = 2 w0/n` exactly; `u_bulk(n-2)` from item 4b's closed form, normalised
to `E_pi u^2 = 1`; `E_pi|u_bulk| -> sqrt(2/pi)`. **No fitted constant anywhere.**
`T_0` is untouched and still `[F]`.

The derivation is three lines and it uses only what item 4b already had. The two
canonical members have **equal diagonals** in the effective `2x2` — that IS the
degeneracy identity (`theta_1 = 2 w0`) — so the eigenvectors are `(u_bulk +-
u_trap)/sqrt2` with no mixing angle to find and the splitting is twice the
off-diagonal `V = <u_trap, K u_bulk>_pi`. Because `u_trap` is the shell
indicator, `V = sqrt(pi_sh) (K u_bulk)(n-1)`, and because `u_bulk` satisfies the
Dirichlet condition at that shell and `up[n-1] = 0`, that is a **single term**,
`sqrt(pi_sh) dn[n-1] u_bulk(n-2)`.

Then the `l1`. With `u_bulk` and `u_trap` on disjoint supports and `T delta << 1`,

    eps_a(T)/lambda^T = |B delta T| E_pi|u_bulk|  +  B E_pi|u_trap| + ...
                        B = u_trap(b*) = 1/sqrt(pi_sh)

so `b = delta E_pi|u_bulk|/sqrt(pi_sh)` (the redirect's formula, re-derived
here) and **the `sqrt(pi_sh)` cancels against the one inside `delta`**. `b` is a
product of an `O(1/n)` rate, an `O(n^{3/2})` boundary value and an `O(1)`
integral — nothing exponential in it at all.

### Verified, with ranges

| what | range | result |
|---|---|---|
| splitting vs `eigh` (`stage_tunnelling`) | `q=2` `n<=48`, `q=3` `n<=34`, `q=4` `n<=26`, `q=5` `n<=22` — the whole list where `eigh` still sees it | `pred/meas = 1 + 1.4/n` (`q=2`), `1 + 0.20/n` (`q=5`); exact-`u_bulk` level `1 + 0.4/n` |
| `b` derived vs fitted (`stage_b_derived`) | `q = 2,3,4,5`, `n = 24..256` | `1 + O(1/n)`; `1.0023` at `q=2,n=256`, `1.0016` at `q=4,n=256` |
| `c_q` flatness ablation | `q = 2`, `n = 24..256` | `n(1-b/(c_2 sqrt n))` = `7.40, 7.28, 7.21, 7.18, 7.17` |
| same with `sqrt(pi/2)` | same | `7.52, 7.46, 7.64, 8.10, 9.07` — **drifts** |

### `sqrt(pi/2)` is refuted, and the refutation had to be a flatness test

`sqrt(pi/2) = 1.25331` against the derived `c_2 = 1.243779` is `0.77%`. That is
inside the residual of the `sqrt(n)(c + d/n)` fit that suggested it, so **no
amount of extra `n` in that fit could have settled it** — at `n = 256` the raw
`b/sqrt(n)` is still `2.8%` below its limit, so the constant is being read out of
an extrapolation four times longer than the effect being tested. The test that
does work is the one above: substitute the candidate constant and ask whether the
`1/n` coefficient sits still. Rule 21's *vary `q` before adding digits* would
also have caught it — `sqrt(pi/2)` carries no `q` — which is why the redirect's
instinct (test the mechanism, do not curve-fit) was right.

### The finding I did not expect: `b(n)/sqrt(n)` is PERIODIC in `n`, period `q^2`

`b/sqrt(n)` at `q = 4`, `n = 30..72`, rises from `frac(n/16) = 0` to a maximum at
`frac = 1/2` and falls to a minimum near `frac = 7/8`, then jumps back —
**5% peak-to-trough, exactly period 16, at every period in range**. `q = 5` has
period 25 and `q = 3` period 9; `q = 2` has period 4 and is invisible on any
`n ≡ 0 (mod 4)` grid.

Mechanism: `pi` peaks at `|a| = n/q^2` and that is exactly where `u_bulk`'s node
sits, so `E_pi|u_bulk|` is a lattice sum of a **kinked** integrand centred on the
peak of the measure, and its value depends on where the node falls between two
integer shells. The derived `b` contains the same lattice sum and reproduces the
modulation, which is why `derived/fit` is flat across it while `b/sqrt(n)` is not.

Two consequences, and the first is the one that bit the task as posed:

- **the recorded `n = 16, 20, 24, 32, 40, 48, 64` grid is `frac = 0` at every
  point when `q = 2`** (period 4) and pseudo-random at `q >= 3`. So the `q = 2`
  fit sampled one phase and read its offset into the constant, and the `q = 3`
  fit's residual `5.9e-3` was mostly modulation, not model error. A
  `sqrt(n)(c + d/n)` fit at `q >= 3` on that grid has no valid residual.
- the `a + bT` fit's own residual jumps from `1e-11` to `1e-3` in the band
  `frac in [0.75, 0.92]`, where a shell crosses the node inside the fitted
  window. That, not noise, is what the `q = 5` outliers at `n = 20, 44, 48, 68,
  72` were.

### Two things I checked because they looked wrong, and the answers matter

**1. Is the fitted `b` rounding noise?** `b = delta x (1/sqrt(pi_sh))` with
`delta ~ 1e-18` at `q=2,n=64` and `~1e-41` at `q=5,n=64` — both unrepresentable —
so the obvious objection is that everything on this row is noise.
**It is not** (`additive.stage_mixed_conditioning`): perturb the lumped kernel's
off-diagonals by a relative `1e-13` and `b` moves by `4e-12` while `eigh`'s
splitting on the *same* matrix comes back `0.0 / 1.2e-8 / 2.2e-8` on three seeds.
`b`'s sensitivity is linear in the perturbation with a condition number `~40`.
The reason is that `mixed_curve` propagates **class masses**, where nothing is
exponential — the factorisation into a tiny splitting and a huge amplitude is a
statement about the eigenbasis, not about the route. **So `b` is the accessible
probe of the splitting and not the reverse**, and `stage_basis_wall`'s `1e-16`
rows are not splittings.

**2. The fit window was too shallow.** `stage_mixed` fitted on `eps_a in
(1e-13, 1e-5)`. The neglected term in the two-mode expansion is `O((T delta)^2)`,
and the residual tracked `delta` exactly: `1.9e-2` at `n=16` where `delta =
7.2e-4`, `2.5e-3` at `n=20` where it is `6.6e-5`. Deepening to `1e-9` (and
weighting the least squares by `1/B`, so the fit and the reported residual
minimise the same thing) drops the residual to `1e-11` at `n >= 32` at every `q`
and moves `b` by under `1e-6` there. It moves `b` by `5%` at `n = 16` and `0.6%`
at `n = 20` — which is exactly why those two rows were being dropped by hand.
**Both windows are now recorded per row** (`b` / `b_shallow_window`).

### A route wall found and guarded, not worked around

`dirichlet_bulk`'s eigenvector cannot supply `u_bulk(n-2)`. In the symmetrised
gauge that component is `sqrt(Pi(n-2)) ~ q^{-n}` below the vector's norm, so
`eigh` returns plain `0.0` there from `n ~ 64 / 44 / 32 / 24` at `q = 2,3,4,5` —
the correctness audit's class 2, and `u_bulk(n-2)` is the ONE number the whole
derivation reads. `shoot` (the recurrence) has no such wall and is what
`bulk_moments(closed=False)` uses. Separately, `bulk_moments` now **raises** if
`log Pi` reaches the float64 underflow floor, rather than silently dropping live
shells from the `l1` lattice sum: the wall is `n ~ 678 / 358 / 275 / 234` at
`q = 2,3,4,5`, and `stage_b_derived`'s `q = 5` row stops at `n = 192` for it.

### Answering the term-count I was handed

The inversion is algebraically right as written — I re-derived it. Two riders:

- **the `n log n` is split across terms 2 and 3, not confined to term 3.**
  `g = ln(1/lambda_1) = theta_1/n + O(n^-2)`, so term 2's `-ln g / g` is
  `n(ln n - ln theta_1)/theta_1` — an `n log n` in the "free and structural"
  term. Term 3 is `n(ln c_q + (1/2) ln n)/theta_1`, another one. Together
  `(n/theta_1)[ln L + (3/2) ln n + ln(c_q/theta_1)]`, which is the `Theta(n log n)`
  README item 6 records. Nothing is wrong; the ledger just does not line up with
  the `n`-scaling the way "term 2 is free, term 3 is the wall" suggests.
- term 4 is `O(T_0/L)` and `T_0` does not enter at this order: confirmed.

### Reported to the Planner, not worked around

**`PATTERN.md` 2.5b's `r > 1` branch does not contain the step that closed this
cell.** It says to find a canonical basis and check each member, and §0.3 says
"carry the projector for the amplitude and the members' eigenvalues for the
curve" — but nowhere does it say **where the members' eigenvalues come from at
`r = 2`**, and the answer is that the canonical basis already determines them:
the splitting is twice `<t, K u_bulk>_pi`, one matrix element in the basis you
just built. On an `l1` readout that splitting IS the leading term, so this is not
a refinement. A sentence in 2.5b's `r > 1` branch — *once you have the canonical
members, the pair's splitting is the off-diagonal of `K` between them, and on a
localized/smooth pair it is a single term* — would have turned this from a
week-shaped question into a line.

**Second candidate, smaller:** nothing in `PATTERN.md` warns that an `l1`
functional of a profile with a node at the peak of `pi` picks up a modulation
**periodic in `n`** rather than a smooth `1/n` correction, and that a fit grid
can be phase-locked to it. §0.6 is about dynamic range and coordinates; this is
lattice discreteness and is a third way for a smooth-looking fit to be reading
its own grid.

### Same date, addendum — `c_q` checked at `q = 6, 7` too, and `shoot`'s wall explains the only outliers

`q = 6, 7` cost nothing and were added *after* the form was written, so they are
free confirmation rather than construction: `b_derived/b_fit` is
`0.9989`–`1.0172` (`q=6`) and `0.9956`–`1.0146` (`q=7`) over `n = 24..192`, and
`b/(c_q sqrt n)` reaches `0.991` (`q=6, n=192`) and `0.990` (`q=7, n=128`). So
the closed form is confirmed at **six** values of `q`, not the three that decide.

The only rows where the level-0 (exact-`u_bulk`) prediction misbehaves are
`q=6, n=192` (`1.029`) and `q=7, n=128` (`1.276`), and they are `shoot`'s wall
rather than the mechanism's: the recurrence's own mismatch, now recorded per row
as `shoot_mismatch`, reads `1.3e-1` and `6.7e-1` there against `1.6e-2` at
`q=6, n=128` where the ratio is `1.004`. Level 1 (the closed form) reads `0.999`
and `1.002` on the same two rows. **The correlation is exact and it is the
reason the stage's assertion is on level 1** — level 0 is the ablation that
removes the profile approximation, and past `q ~ 6` it introduces a worse one.

`bulk_moments` also now **raises** rather than returning a silently-truncated
`l1` lattice sum when `log Pi` reaches the float64 underflow floor: the wall is
`n ~ 678 / 358 / 275 / 234 / 209 / 182` at `q = 2..7`, and it fired first at
`q = 7, n = 192` while this was being written.

---

## 2026-09-02 — Iggy Implementer — the rank ablation for `additive_strong`, mixed sector: where is the 22-36% lost?

Task: compare exact against a numerical rank-1 and rank-2 truncation of the
SAME moment operator, everything else kept numerically exact, to find where
the derived asymptote's 22-36% overshoot at `n = 64` comes from. No closed
forms anywhere in this ablation — `u_bulk`, `u_trap`, `c_q sqrt(n)`, the
Gaussian/`erf` closure and any fitted `b`/`T_0` are all excluded by
construction. New file: `rank_ablation.py`. Numbers:
`results/rank_ablation.json`. Plot: `figures/complete_rank_ablation.py` ->
`figures/complete_rank_ablation.png` (gitignored per `CONVENTIONS.md` §8;
regenerate from the script).

**Reproduced `phase1.json` exactly first**, before building anything new:
`additive.mixed_curve(n, 2)` through `phase1.depth_to_reach` matches
`reference/phase1.json`'s `depth_to_{0.1,0.01,0.001}_additive` for
`sector='mixed'` to **0 relative difference** (not "small" — literally `0.0`
in every one of 18 cells checked) at `n = 4, 8, 16, 32, 48, 64`. So the exact
curve used below is not a new route to gate; it is the one already on record.

**The operator used for the rank truncation is NOT `chains.orbit_transition_
sparse`** (the `(k,l)`-orbit chain the exact route propagates on, `O(n)`
states relative to a fixed query label). It is
`mixed_eigenvector.chain_matrix` — the `n`-state chain on `|a|` alone, valid
because `README.md` item 4b already established the dominant mixed
eigenvectors are class functions of Hamming weight. `chain_matrix` is an
`O(n^2)`-built, exact combinatorial rate matrix (`mixed_eigenvector.rates`,
`gammaln`-based); its eigenpairs come from `scipy.linalg.eigh` on the
symmetrised gauge `S_ij = sqrt(W_ij W_ji)` (`spectral.symmetrised`, the same
gauge `spectral.py`/`mixed_eigenvector.py` use everywhere else in this
family). `rank_r_curve` builds `W_r = D^-1/2 (sum_{i<=r} lambda_i v_i v_i^T)
D^1/2` from the top `r` NON-TRIVIAL eigenpairs (the stationary mode,
`lambda_0=1`, is excluded by the index slice, never absorbed into a fit), and
propagates the initial deviation `w_0 = delta_{n-1} - Pi` through `W_r` by
explicit repeated matrix application — `w_{t+1} = w_t @ W_r` — reading
`eps_a_r(T) = sum_h |w_r(h,T)|`, the same functional `additive.mixed_curve`
reads (`v = abs(w).sum()`), on the class-mass vector. `W_r` has no stationary
component by construction (every `v_i`, `i>=1`, is orthogonal to
`v_0=sqrt(Pi)`), so its own row sums are exactly zero and no reprojection
step is needed — the zero-sum invariant is structural, not enforced.

**Gate before anything else: does the weight-only chain, kept at FULL rank
(`r=n-1`, i.e. every non-trivial eigenpair), reproduce the orbit-chain exact
route?** First attempt gated on the WHOLE curve and FAILED — up to 12.5% off
at `n=4, T=1`, falling to 0.1% by `n=48` (`stage_reproduction`, first
version). This is real and is not a bug: `delta_b` (a single label of weight
`n-1`) is only `Stab(b)`-symmetric, not `S_n`-symmetric, so it has real
transient content in isotypic sectors the weight-only chain cannot represent
at all — that is exactly why `chains.py` needs the finer `(k,l)` orbit space
for the exact route in the first place. **Re-gated at the depths the
ablation is actually read at** — the crossing depths for `eps in
{0.1,0.01,0.001}`, not the curve's worst point — and it PASSES at
machine precision for `n<=32` (worst `4.5e-9` relative) and `5.0e-5` at
`n=48`: the non-trivial-isotypic transient has decayed below every eps target
long before the crossing depth, at every `n` tested. **This is the correct
gate and the first version was refusing a reduction that is exact where it
is used** — recorded so nobody re-derives that surprise.

**The result, `q=2`, `n = 4..48`, `eps in {0.1, 0.01, 0.001}`:**

  rank-2 tracks exact to **0.002%-0.06%** relative in DEPTH at every `(n,eps)`
  on the grid (worst case `n=48, eps=0.1`: exact 374.92 layers, rank-2 374.70,
  0.06% low). rank-1 is catastrophically wrong and gets WORSE with `n`: at
  `n=48, eps=0.1` it predicts 1289.35 layers against 374.92 exact — **244%
  high**, i.e. rank-1 says you need 3.4x the depth actually required. This
  matches `README.md` item 3 exactly ("mixed sector ... `r=2` required
  there") and is now a number, not a remembered claim, and it is measured on
  the DEPTH (the operationally meaningful quantity), not on the amplitude at
  fixed `T`.

**So the loss is NOT in the rank truncation.** The numerically exact rank-2
projector — no closed form, no fitted constant, nothing but the top two
eigenpairs of the actual operator — reproduces the exact curve to a fraction
of a percent, at every `n` tested. The 22-36% overshoot the derived asymptote
(`eps_a^mixed(T) = lambda_1(n)^T b(n) (T-T_0(n))`, `README.md` item 6) carries
at `n=64` has to be downstream of the rank-2 truncation: in the CLOSED-FORM
eigenvector (`u_bulk`/`u_trap`, `c_q sqrt(n)`) that stands in for the
numerical `u_1,u_2` here, or in `T_0(n)`, which `README.md`/`theory.tex` both
already flag as `[F]` — fitted, not derived, and the one piece of that formula
this ablation does not touch. This ablation does not itself derive or test
`T_0`; it only localises where to look, and the answer is: not at the rank
step.

**Where this stops, and why.** `lambda_1-lambda_2 = Theta(q^-n)` for the
mixed cluster, and rank-1/rank-2 AS BUILT HERE both read the individual
eigenvectors apart (rank-2 as two separately-weighted `|u_i><u_i|` terms with
DIFFERENT `lambda_i^T`, not one shared eigenvalue times the projector — that
distinction is the whole content of `additive_strong`'s `T`-linear growth, so
collapsing it to a single shared eigenvalue would erase the exact mechanism
under test). `stage_gap` measures `lambda_1-lambda_2` against the float64
noise floor of the constructed matrix (`eps_mach * max|S_ij|`) at every `n`
on the grid: the ratio falls from `1.6e15` at `n=4` to `3.6e3` at `n=48`,
still resolved but visibly heading for the wall `mixed_eigenvector.
stage_basis_wall` already located at `n=56` (`q=2`). Per the task's explicit
instruction, the grid stops at `n=48` rather than crossing that wall with a
caveat attached after the fact.

**Reach, exact route only (no rank restriction, `additive.mixed_curve`
alone).** This route's cost is `O(n)` states per depth step (the query row
sits at the chain's own boundary, `h=n-1`, which is always a 2-wide orbit
class regardless of `n` — NOT the `O(n^2)`-state worst case `states_max`
reports for the argmax sweep over every `h`), so it is fast far past `n=64`:
`n=4096` in 12.8s (`depth_to_1e-3 ~ 73962`), `n=8192` in 46.4s
(`depth_to_1e-3 ~ 155031`, `eps_a` floor `~1e-13`, no dynamic-range trouble).
`n=16384` took 177s in one uninterrupted call, over the 120s cap. **The wall
here is TIME, not dynamic range or memory** — unlike the same-sign all-zeros
row's `n=2471` wall (`README.md`, `weight_chain_curve`'s dynamic-range floor),
which is a different resource on a different row. `n=64` in `phase1.json` is
confirmed, again, to be "a choice someone made, not a wall" (`README.md`'s own
words about the same fact elsewhere) — the exact route alone reaches at least
two more orders of magnitude in `n` inside the cap.

---

## 2026-09-02 — Manager — additive_strong's leading gates/site coefficient, confirmed against exact data to n=4096

**Not yet in this family's code.** Derived in conversation and checked against the
existing exact route; recorded here so it is not lost, and deliberately NOT
promoted on the board until a module in this family produces it.

The row is `eps_a = lambda_1^T b(n) (T - T_0(n))`. Solving self-consistently,
`ln A` picks up `ln b = (1/2) ln n` (from `b -> c_q sqrt(n)`, `[D]`) plus
`ln(T - T_0) = ln n + ln ln n + O(1)`. The coefficient of `ln n` is therefore
**1.5 regardless of `T_0`'s value** — only `T_0 = Theta(n log n)` is needed, not
its constant. With `r = n ln(1/lambda_1) -> 1.2`:

    gates/site  ->  (1.5/r) ln n  =  1.25 ln n

**Checked against the exact mixed route** (`additive.mixed_curve`, which
reproduces `reference/phase1.json`'s `depth_to_*_additive` to 0.0), out to
`n = 4096` at 12.7 s.  `C` = implied coefficient of `ln n` after removing the
`eps` piece:

    n         64     128     256     512    1024    2048    4096
    C(1e-2) 1.6262  1.5797  1.5418  1.5109  1.4857  1.4647  1.4471

At `n=64` that is 30% above 1.25, which reads as a failure.  It is not — the
residual has exactly the predicted shape:

    (C - 1.25) ln n :  1.565 1.600 1.618 1.628 1.634 1.637 1.639   FLAT

so `C = 1.25 + 1.64/ln n`, converging logarithmically.  Reading the asymptote
off the data without assuming it: `C ln n` against `ln n` is a straight line
whose slope is the limit, and successive doublings give

    1.300  1.277  1.262  1.259  1.255  1.254      vs derived 1.25

**1.254 against 1.25, 0.3%.**  So:

    gates/site  =  1.25 ln n  +  1.64  +  0.833 ln(1/eps)

leading term derived, `O(1)` measured.  The `O(1)` is `T_0`'s territory and is
where keeping more terms would buy something.

**The diagnostic is the finding as much as the number is.**  Closeness of `C`
to 1.25 at reachable `n` says nothing; flatness of `(C - 1.25) ln n` settles it.
Same discriminator that refuted a `sqrt(pi/2)` constant on this family
yesterday.

**Rank ablation (`rank_ablation.py`, same day) says where the 22-36% overshoot
of the closed-form route is NOT**: a numerically exact rank-2 object tracks the
exact curve to 0.002%-0.06% in depth over `n = 4..48`, while rank-1 is 244%
high at `n=48` and diverging.  So the loss is downstream of the rank
truncation — in the closed-form eigenvector standing in for the numerical top
pair, or in `T_0`.

---

## 2026-09-02 — Iggy Implementer — `additive_strong`'s depth law landed as code, general `q`, closing the family's last two yellow form cells

Task: land the Manager's 2026-09-02 entry above (the `q=2`-only closed form
and its exact-data check to `n=4096`) as a module in this family, and check
whether the `1.5` coefficient — and hence `K(q) = 1.5/theta_1(q)` — is really
`q`-independent, not just `q=2`. New file: `additive_strong.py`. Writes
`reference/additive_strong.json`. `README.md` item 6 and the "What is not
done" list carry the promoted conclusions; this entry is the working detail.

**Read `PATTERN.md` first, per the brief, and did not have to leave it for
this task.** The 25 bullets covered every step actually needed — rule 4
(solve self-consistencies, never at leading order), rule 23 (ablate before
fitting — here, "measure `O1`, don't fit it into the closed form"), and the
120s-cap / flatness-not-closeness gates in §11. No defect to report against
`PATTERN.md` on this cell.

**The closed form, reproduced as code with no re-derivation of the theory.**
`gates/site(n,q,eps) -> K(q) ln(n) + O1(q,eps) + ln(1/eps)/theta_1(q)`,
`K(q) = 1.5/theta_1(q) = 0.75(q^2+1)/(q^2-1)`, `theta_1(q) = 2(q^2-1)/(q^2+1)`
(README item 4b, exact, not re-derived). `lambda_1` is EXACT at every `n`
(`spectral.weight_chain_gap`, a tridiagonal solve); only the AMPLITUDE is
expanded, per the task's explicit instruction — `b(n,q) = c_q sqrt(n)`
(`mixed_eigenvector.c_additive`), not the numerically exact `b_tunnelling`
route, which underflows float64 (`log Pi` on the trap shell) at `n ~ 644`
(`q=2`) and earlier at larger `q` — far short of the `n=4096` this module
reaches. This is the same substitution the closed form was DERIVED with, not
a new approximation introduced here (rule: never two approximations in one
step — there is exactly one, the amplitude's, already priced into `K(q)`).

**General `q`, verified at `q = 2,3,4,5`, `n = 64..4096`, `eps in
{0.1,0.01,0.001}`, mixed sector — `1.5` is `q`-INDEPENDENT.** Read `C(n,q,eps)`
backwards off the exact curve (`additive.mixed_curve`, reproducing
`reference/phase1.json` bit-for-bit per the rank-ablation entry above — not
re-gated here, inherited): `C := [gates/site_exact - ln(1/eps)/r(n,q)] /
ln(n)`, `r(n,q) = n ln(1/lambda_1(n,q))` EXACT. The successive-doubling slope
of `C(n) ln(n)` — reading the asymptote off the data without assuming it,
same diagnostic the Manager used at `q=2` — converges to `K(q)` at every `q`:

    q    K(q)    slopes (n: 64->128, 128->256, ..., 2048->4096)              last-slope/K
    2   1.2500   1.3326 1.2920 1.2711 1.2617 1.2571 1.2537                    +0.30%
    3   0.9375   1.0015 0.9837 0.9587 0.9486 0.9450 0.9414                    +0.41%
    4   0.8500   0.9186 0.8861 0.8719 0.8635 0.8569 0.8540                    +0.47%
    5   0.8125   0.8957 0.8455 0.8382 0.8243 0.8198 0.8168                    +0.53%

(`eps=1e-2`, the primary/middle value on the grid.) Every `q` closes to within
`0.3%-0.5%` of `K(q)` by `n=4096`, monotone approach, same shape as `q=2`'s
own convergence. `stage_depth_law` asserts this at `2%` and it passes at all
four `q` — **so the `1.5` (0.5 from `ln b`, 1 from `ln(T-T0)`) does NOT move
with `q`; the whole `q`-dependence of the leading coefficient is exactly
`theta_1(q)`, as claimed.** This is the finding the task asked for explicitly
("if the 1.5 moves with q, that is the finding") — it does not move.

**New finding, not in the `q=2`-only note: `O1` is not a clean
`eps`-independent constant at reachable `n`.** `(C-K) ln(n)` differs by
`5%-10%` relative across the three `eps` at fixed `(n,q)`, shrinking only
slowly (roughly `1/ln n`, not exponentially) out to `n=4096`, at every `q`.
Mechanism: the same finite-`T_0/T` effect already flagged as "still creeping"
in the `q=2` note — `T_0/T -> f` for some `f` that is `eps`-independent as
`n -> infinity` (the `ln(1/eps)` term is subdominant to `1.5 ln n` there), but
the RATE of approach to that limit is not, so at finite `n` the `ln(1-T0/T)`
piece carries a residual `eps`-dependence that the extraction — correctly —
does not remove. Consequence: `O1` is reported PER `eps`, not as one number.
At `eps=1e-2` specifically (matching the Manager's own choice): `1.64 / 1.64 /
1.70 / 1.76` at `q = 2,3,4,5` — a mild upward creep with `q` that `K(q)`
itself does not show. This is measured, per the task's instruction #3, not
derived, and it is `T_0(n)`'s territory (`README.md`, still `[F]`).

**Cost, and the one mistake made and caught before landing.** The first
version of `additive_strong.py` recomputed `additive.mixed_curve` inside
`stage_forward_check` after already computing it in `stage_depth_law` —
same `(n,q)` pairs, same curves, thrown away and rebuilt. Measured: 119.3s,
against the 120s cap this module was told to measure against (not
`shared.budget.CAP_SECONDS`, which currently reads 600). Fixed by threading
the already-computed `(Ts, ea, lambda_1)` dict through both stages; re-run:
59.9s. Full suite re-run after landing: 634 passed, 14 skipped (unchanged from
baseline) — nothing else in the family was touched.

**Status tags.** `K(q) = 0.75(q^2+1)/(q^2-1)`: `[D]`, no fitted constant,
verified `q=2,3,4,5` by the flatness diagnostic above. `O1(q,eps)`: `[F]`,
measured per `(q,eps)`, not converged (still creeping, worse than the `q=2`
note already said once `eps` is varied). `T_0(n)`: `[F]`, unchanged — this
task did not touch it, only worked around not knowing its constant. `lambda_1`
used throughout: exact (not a status tag — it is a numerical solve, not an
approximation).

**Verified range, stated once so it does not have to be reconstructed from
the code:** `q = 2,3,4,5`; `n = 64,128,256,512,1024,2048,4096`; `eps =
0.1,0.01,0.001`; mixed sector, `additive_strong` (hence `measurable_strong` by
`prop:meas`, not separately re-checked here — `additive.py`'s header names the
reduction).

---

## What a defensible `identified_to` entry for this family would need (2026-09-02, Sammy)

*Not written into `status/status.json` — the board is the user's, and a data
cell cannot go green while `plots` is not done anyway. This is the note so
whoever picks it up is not starting cold. The model is
`status.json:identified_to.perfect_matching`, whose value is a per-notion
`[n, T, prose]` triple that names **two steps with different ranges** and
states the gap between them as a limit rather than smoothing it over.*

`graphs/complete` has **no `identified_to` entry at all**. The chain of steps
that would have to be in one, in order, with what each is established by:

1. **The lumping is exact.** `chains.py`'s orbit chain vs the dense `2^n`
   route: `reference/reduced_gate.json`, `n = 6, 8`, both sectors, every `h`,
   depths 1..6, worst disagreement `2.1e-15`, plus detailed balance
   `<= 1.7e-16` and the multiplicity-dropping corruption with its margin. A
   THEOREM (strong lumpability under `S_n`) with a small-`n` gate.
2. **`n+1` weights is `2^n` labels.** The layer commutes with `S_n`
   (`<= 1.1e-16`), so rows at equal weight give equal curves. Same gate.
3. **Half A: the global pair max is on a diagonal.** A theorem for
   `edge_averaged` (Gram collapse), unconditional in `n, q, T`; re-measured at
   `n = 4, 6, 8` with a negative control. **This is why `relative_*` costs
   `n+1` chains and not `4^n` pairs.** Unbounded range.
4. **A1: two sectors are all the sectors.** `lem:palindrome(3)`, i.i.d. layers
   of independent Haar gates, every depth, no parity restriction.
   **Undeclared anywhere in this family** — see `auditor_suggestions.md`
   F-C1.9(1). Unbounded range once written down.
5. **The all-`h` search: WHICH weight attains the max.** The only step with a
   real `n` limit, and the one the entry is actually about.
   - additive, exhaustive, both sectors: `n <= 64` (`additive.stage_argmax`),
     `q = 3` to `n = 32`;
   - relative, exhaustive, both sectors, ONE depth per `n`: `n <= 48`
     (`relative_strong.stage_which_diagonal`), `q = 2`;
   - **certified** (`reach.py`, `reference/reach.json`): relative, both
     sectors, **every** depth in `[Tp, 1.3 n^2]`, `n <= 192` in one script and
     `n = 256` in two, `q = 2..5` to `n = 96`. Additive is a 2–4x pruning
     there, not an identification.
6. **The cross-sector max.** `relative_strong`: genuine, `n <= 48`.
   `additive_strong`: **not a supremum** (F-C1.5/F-C1.9), and correcting it
   makes `mixed_wins_from_T` depth-dependent — `8` at `n = 64`, `6` at
   `n = 80`, not `1`.

So the entry, if written today, would be roughly

    relative_strong  [48, one depth]  or [192, all depths in [Tp,1.3n^2]] with reach.py
    additive_strong  [64, T>=1]  -- and the cross-sector step is NOT a max; see F-C1.5
    relative_weak    [256]  -- same-sign h=0 dominance, certified; the VALUE
                              computes to n=2470 on weight_chain_curve, so the
                              honest cell is [2470 computed, 256 identified]
    additive_weak    [64]   -- exhaustive; the certificate only prunes here

with the **standing limit** that step 5's same-sign margin is `O(1/n)`
(`0.199 -> 0.023` nats over `n = 32..192`), so unlike `perfect_matching`'s
`h = 1` this family's `h = 0` dominance is a thin fact and the upstream
repository's attempt to prove it (`ideas/complete_max_over_labels_proofs.md`,
dual Hahn and stochastic ordering, both incomplete) failed for that reason.
**Record it as a measured range with the proof gap named. Do not let it firm
up into a claim of proof.**

The single change that would move step 5 furthest is the **block route** —
`spec(K|W_b) = U_{j <= min(h,n-h)} spec(B_j)` is already stated in
`spectral.py`, and with the symmetry-adapted coefficients every `(h, T)` comes
out of one eigendecomposition with no propagation and no floor. That is
`perfect_matching/block_chain.py`, which took its family's all-`h` search from
a 17 GiB memo to 0.15 GiB and `n = 128` in 0.4 s. Carry its warning: the same
expansion is catastrophic for the `l1`/additive readout (`4865` where the truth
is `2.0`, at `n = 64`), so build it for the diagonal readout only and gate it
at `n = 64` against a recorded row, never at `n = 12`.

## 2026-09-02 — Iggy Implementer (complete) — F-C1.5/F-C1.9 closed: the cross-sector max, genuinely, and A1 declared

Two auditor findings, both in `auditor_suggestions.md`.

**F-C1.5/F-C1.9(3): `additive.stage_strong_max` compared the mixed max
against the same-sign sector at `h = 0` ONLY, hard-coded, from `T = 1`.**
`h = 0` is the same-sign additive argmax only from `T = settles_at_T` on
(`stage_argmax`'s own field: `25/44/64/109` at `n = 16/24/32/48`); before
that the true same-sign max sits at a different weight and the old code was
comparing mixed against a LOWER BOUND on the same-sign sector, not its value.
Fixed by making the same-sign side a genuine max over all `n + 1` weights
(`tvd_rows`, already in the file, no new route), and the recorded grid was
extended to `n = 64, 80` per the task instruction. Corrected table, `q = 2`,
verified `n = 16..80` (this run, `families/graphs/complete/reference/
additive.json:strong_max`):

| `n` | 16 | 24 | 32 | 48 | 64 | 80 |
|---|---|---|---|---|---|---|
| `mixed_wins_from_T`, corrected | 1 | 1 | 1 | **2** | **8** | **6** |
| `mixed_wins_from_T`, old (wrong from n=48 on) | 1 | 1 | 1 | 1 | — | — |
| same-sign `max_h / h=0` peak | 1.4347 | 1.3895 | 1.2924 | 1.2092 | 1.2104 | 1.1959 |
| `ratio_at_1e_3` (mixed/same at `eps_a = 1e-3`) | 105.5 | 223.7 | 337.5 | 562.6 | 787.8 | 1011.4 |

This exactly reproduces the auditor's own numbers, which were computed
standalone as a check before the fix landed in code. **Blast radius: the
`mixed_wins_from_T` field only.** `ratio_at_1e_3` (hence every depth an
`eps_a` number is actually quoted at, in this file or downstream) is
unchanged by construction — the old code's `es` was wrong only at small `T`,
before the true same-sign argmax settles at `h = 0`, and by `T` where
`eps_a <= 1e-3` mixed already dominates by two to three orders of magnitude.
**No form, no figure, no other recorded field moves.** Full `additive.py` run
(all eight stages): 54.3 s (machine-load-dependent; a clean run measured
35.8 s), against the 120 s cap this file measures itself against.

**A1 declared, once, in `ensemble.py` (not `additive.py`), as `A1_LICENSED
= True`, with the citation** (`lem:palindrome(3)`, i.i.d. layers each one
independent Haar gate on one uniformly random edge, so `(P_L)` holds at every
depth with no parity restriction — unlike brickwork). `additive.py` imports
it rather than redeclaring it, so there is one source of truth for the whole
family. Before this, `grep -rn "additive_error\|relative_error"
families/graphs/complete/` returned nothing — A1 had never been answered
here (F-C1.9(1)).

**Routed through the shared accessor, not just declared.**
`stage_strong_max` now calls `shared.notions.additive_error` twice per depth
— once `strong=False` for the same-sign row-max (so the exhaustive-over-`h`
max is the SAME functional the rest of the project uses, not a local
`.max()`), once `strong=True, sector_collapse_licensed=A1_LICENSED` for the
cross-sector max — with an assertion that the shared call agrees with a bare
`max(es, em)` at every depth, at every `n`. If `A1_LICENSED` were `False` or
unset, `stage_strong_max` would now raise rather than silently compare two
sectors that had never been shown collapsible: that is what makes the
declaration load-bearing rather than decorative (the Manager's phrase).

**Two smaller mirrors, both cheap, both F-C1.9(4).** `additive_strong.py`
and `rank_ablation.py` both write a strong-notion name (`additive_strong`)
on a mixed-sector-only series with no citation of where the cross-sector
step was taken. Both now carry a `cross_sector` field citing the corrected
table above and noting that both files' own depths are far past the
handover `T` (so the value written is not wrong, only unlabelled before).
Did NOT touch `relative_strong.py`'s cross-sector step (F-C1.9(2), already
genuine) beyond noting it in this entry: its `stage_which_diagonal` works in
LOG space (`max_log_ratio`), and forcing it through `shared.notions
.relative_error`'s linear-scale interface would mean exponentiating a
log-ratio that exists in log space specifically to avoid overflow/underflow
at the depths this family reaches — that is a second approximation, not a
declaration, and out of scope for this task. `ensemble.py`'s `A1_LICENSED`
is available for that file to import when someone does that work properly.

**Full suite:** `pytest -q -k complete` — 47 passed, 1 skipped (unchanged
shape). Full-repo suite re-run after landing, see this entry's tail or the
next one for the number if it is not here yet.

**What sent me toward `theory/` and did not need to** — none. Every fact
needed (`lem:palindrome(3)`'s statement, the (P_L) condition, which layers
are i.i.d.) was already quoted verbatim in `auditor_suggestions.md`
F-C1.9(1) and in the task brief; `PATTERN.md` itself was not consulted for
this cell beyond the standing method (rules 5-8, 22-25) since both defects
were audit findings with a stated fix, not a fresh derivation. No defect to
report against `PATTERN.md` here.

**Status tags.** `mixed_wins_from_T` (corrected table above): `[V]`,
verified `n = 16..80`, `q = 2`. `A1_LICENSED = True`: `[D]`, theorem
(`lem:palindrome(3)`), not a measurement, unbounded range in `n`/`T`/`q`.
`same_max_over_h0_peak` and `same_argmax_h_at_T1` (new diagnostic fields):
`[V]`, same range.
## 2026-08-31 — the half-A tie count was in the wrong unit (F49's shape, here)

`relative_strong.py` assigned the key `tie_count_labels` from **two different
quantities in one file**, separated by a class multiplicity:

- `stage_collapse` (half A) set it from `pair_functional`'s per-row reduction,
  i.e. the count of **columns `a` tied within the winning row `b`** — `1` at
  every one of the 30 recorded cells;
- `stage_which_diagonal` (half B) set it from `C(n, h)`, a genuine **label**
  count — `1, 12, 16, 24, 32, 48`, and printed as *"ties N weights = M
  labels"*.

That is `perfect_matching`'s **F49** exactly (*"the recorded tie count on the
relative-strong argmax is the COLUMN count, and it is quoted as if it were the
label-pair count"*), on a different file, and `PATTERN.md` rule 11 and §C 2.1
now require the unit on the field. Fixed by naming the two apart and recording
the number the half-A claim is actually about.

**The claim is about a class, so the pair count is the one that carries it.**
Measured exhaustively over all `2^n x 2^n` entries at the global max:

| sector | n=4 | n=6 | n=8 |
|---|---|---|---|
| mixed, every `T` | **4** | **6** | **8** |
| same-sign, `T=1` | 1 | 1 | 1 |
| same-sign, `T>=2` | 4 then 6, 6 | 6, 6 then 15 | 8, 8 |

The mixed count is `n` at every cell — the weight-1 Pauli class, which is the
multiplicity that licenses the `S_n` lumping, and the `1` on record said the
opposite. Same-sign moves with depth (`1`, then `n`, then `C(n,2)`); it is not
a fixed function of `n`, which is the reason a single unlabelled integer here
cannot be read. Every tied entry is on the diagonal at every cell, consistent
with half A.

**Nothing recorded was numerically wrong** — the `1` is a correct column count
— and no downstream gate, test or figure reads this JSON, so nothing was
computed from the wrong reading. The defect was the name.

What changed: `_pair_and_diagonal` returns both counts; `collapse` rows carry
`tie_count_cols`, `tie_count_pairs` and a `tie_unit` string; `which_diagonal`
carries `tie_unit` in `additive.json`'s wording (*"query weights h (n+1 of
them); the same argmax is C(n,h) labels"*) and keeps `tie_count_weights` /
`tie_count_labels`, which were already distinct and already right. Both prints
now name the unit — half B's mixed branch said `ties 1 =` where its same-sign
branch said `ties 1 weights =`. `reference/relative_strong.json` regenerated,
**2.7 s**; only the tie keys and `cost_seconds` moved. Suite 421 passed / 10
skipped.

F49 itself stays OPEN: its named locations are `perfect_matching`'s
`theory.tex` `sec:f-relstrong` and `shared/notions.py` `notions_at_depth`, and
neither is touched here.


---

# Earlier README text (archived)

# Complete graph

**Status:** Phases 0, 0b, 1 done and gated; section A (spectral gap) complete;
Phase 2.1–2.9 complete for `relative_weak`/`anticoncentration` in the same-sign
sector, **2.5b landed in BOTH sectors** (same-sign `eigenvector.py`, mixed
`mixed_eigenvector.py`), **section C
(`additive_weak` / `additive_strong`, hence `measurable_*` by `prop:meas`) is
done** — the additive amplitude is *derived* from the same eigenvector with no
`erf` closure in it — and **section D (`relative_strong`) is done**, because
half A of its reduction is a theorem for this layer rule. **All nine notions
now have a form, and `additive_strong`'s depth law is now general-`q` code**
(`additive_strong.py`, item 6, 2026-09-02): `gates/site -> K(q) ln(n)`,
`K(q) = 0.75(q^2+1)/(q^2-1)` `[formal]`, verified `q = 2,3,4,5`. Open: the `O(1)`
term of the same-sign amplitude, and one proof (below). `additive_strong`'s
`O(1)` term and `T_0(n)` are `[formal]`, no fitted constant (item 6).
**Aliases elsewhere:** upstream calls it `complete` too. **Do not read
`figure_common.FIGURE_MAX_N['complete'] = 20` as a reach** — it is where an old
cluster run stopped, and it is wrong by more than an order of magnitude.

## Definition

Interaction graph is `K_n`. **One layer draws a single edge uniformly from the
`C(n,2)` edges and applies one Haar two-site gate to it**, i.i.d. across depth,
so the depth-`T` kernel is the `T`-th power of the one-layer kernel. Layer rule
`edge_averaged`.

**The family this is not: `perfect_matching`.** Same graph, same edges; it draws
a whole matching per layer and applies `n/2` gates together. Substituting that
rule moves the kernel by `0.18`–`0.58` (`reference/phase0.json`).

**One layer is one gate**, so `s = T` here and a `perfect_matching` layer is
`n/2` of ours. That single fact drives most of what follows.

## This family is polynomial, not `2^n`

The layer commutes with `S_n` (measured `<= 1.1e-16`), so:

| object | cost | reach demonstrated | what stops it |
|---|---|---|---|
| all `n+1` rows, label-resolved, per depth | `O(n^3)` | `n = 200`, 68 s | time: `n = 250` is 136 s |
| one row (the dominant label) per depth | `O(n)` states | `n = 256`, 30 s | **dynamic range** at `n = 2471` |
| every **distinct** eigenvalue of the `2^n` kernel | one `O(n^2)`-state solve | `n = 80`, 1.5 s | memory |
| `lambda_1` alone (tridiagonal weight chain) | `O(n^2)` | `n = 12000`, 0.9 s | memory: 2.4 GiB there, `n^2` |

The dense `2^n` route exists to **gate** the reduced one, not to produce numbers.

**The last two rows are different routes off the same chain and they do not
share a wall.** The depth-propagated curve is stopped by the representability of
its own answer — `eps_r ~ 10^(0.125 n)` leaves float64 at `n = 2471` — while the
eigensolve builds its gauge from the kernel (`sqrt(W_ij W_ji)`) and never forms
a reference measure at all, so no support test and no reference dynamic range
enters it. They were one entry in `routes()` under one name until 2026-08-30,
and that ambiguity is what made it a question rather than a lookup whether the
`n = 8192` result below sat past a wall found in the curve. It does not.

## The results

1. **`n(1 - lambda_1) = 6/5 - (4/5)/n + O(n^-2)`**, verified `n = 32..8192`. With
   the measured amplitude `A(n) = (3/4)(n+2)`, this makes upstream's conjectured
   gates-per-site slope **`s_inf = 5/6` exactly `1/lim n(1-lambda_1)`** rather
   than an extrapolated fit.

   **Certified, not just computed** (2026-08-30). For a real symmetric `S` the
   nearest true eigenvalue to the Rayleigh quotient of any unit `u` is within
   `||Su - rho u||`, so that residual is a certificate rather than an estimate:
   measured `5.7e-16 / 3.8e-16 / 4.3e-16` at `n = 256 / 4096 / 8192`, which pins
   `n(1-lambda_1)` at `n = 8192` to `3.6e-12`. A second solve in the **other
   gauge and a different solver** — ARPACK on the unsymmetrised stochastic block
   — agrees to `1.6e-12` there. And the third term is resolved: writing
   `n(1-lambda_1) = 6/5 - (4/5)/n + c/n^2`, the fitted `c` runs
   `-3.461, -3.168, -3.045, -2.988, -2.960, -2.947, -2.940, -2.937, -2.936` over
   `n = 32..8192`, converging to `~-2.935`. **Quote the two-term form knowing
   there is a real `-2.94/n^2` under it**, not as a residual of unknown origin.
2. **The `graphs/path` continuum is about connectivity, not the layer rule.**
   Complete's raw `g_out(1)` decays like `0.42/n`, but so does its gap, and the
   scale-free diagnostic `(lam_1-lam_2)/(1-lam_1)` is a **constant** ~0.35 where
   the path's is `~29.6/n^2 -> 0`. In PM's gate units complete's `g_out` is
   `0.19` against PM's `0.20`–`0.24`.
3. **The mixed sector has an exponentially tight top pair**, `g_out(1) =
   Theta(q^-n)` (verified `n <= 48`). `r = 2` required there; `r = 1`
   same-sign. This is `perfect_matching`'s mechanism (ii) confirmed in a second
   family.

   **Two separate facts sit under it and they must not be run together.**
   *(a)* The **mechanism** of the degeneracy is item 4b: a quasi-trap at the
   weight-1 Pauli shell whose escape rate equals the bulk relaxation rate
   identically. *(b)* The recorded **coincidence** `lambda_1(mixed) =
   lambda_1(same,even)`, `lambda_2(mixed) = lambda_1(same,odd)` is the top of a
   whole-spectrum identity — `spec(mixed) u {1} = spec(same,even) u
   spec(same,odd)`, `n` values against `n+1`, measured to `5.6e-16` at
   `q = 2,3`, `n = 8..20` (`mixed_eigenvector.stage_spectral_coincidence`).
   **(b) is unexplained and (a) does not explain it**; (a) accounts for the
   mixed spectrum being *doubly degenerate*, not for the doubled values being
   the two same-sign ladders. **Neither licenses transporting an eigenvector
   between the sectors** — equal eigenvalues, different measures, and the two
   sectors' nodes `ybar` coincide at `q = 2` and nowhere else.

4. **The dominant eigenvector, in closed form** (`PATTERN.md` 2.5b,
   `theory.tex`, "Dominant eigenspace"). With `y = |a|/n`, `s = (q-1)/(q+1)`,
   `ybar = (q-1)/2q`:

       u_1(a) = sqrt(n) G(y),   G(y) = [(y-ybar)/sqrt(ybar(1-ybar))] * Psi(y),
       Psi(y) = (q^2-1)/(q(2y+q-1))          [a degree-1 Krawtchouk mode x a Moebius tilt]

   One approximation, **no fitted constant**. Out of it fall
   `n(1-lambda_j) -> j 2(q^2-1)/(q^2+1)` (= `6/5 j` at `q=2`) and
   `A/n -> 1 - q^-2` (= `3/4`), so **both halves of the deliverable's leading
   order are derived and `s_inf = 5/6` needs no fit**; and the subleading modes
   are `He_j(sqrt(n) G)/sqrt(j!)`. Verified pointwise at `q = 2,3,4,5`,
   `n = 32..1024`, at every label including both extremal ones.
   **Two things it does not do**: the `O(1)` amplitude term (the `+2` in
   `(3/4)(n+2)` is a `q=2` artefact — `(1-q^-2)(n+2)` is refuted at `q=3`), and
   which of the two extremal labels wins — the form makes them degenerate at
   leading order and the margin is `O(1/n)`, measured `1 - 2.68/n` at `q=2`.

4b. **The MIXED sector's dominant eigenspace, in closed form** (`PATTERN.md`
   2.5b, `mixed_eigenvector.py`). It is an `r = 2` cluster and **both members
   are class functions of the Hamming weight** (trivial `S_n`-isotypic, gated
   against the dense `2^n` kernel at `n = 6,8`, `q = 2,3`) — but it is **not one
   profile**. The cluster projector splits canonically as
   `P = |u_bulk><u_bulk| + |u_trap><u_trap|` with, in `y = |a|/n`,

       u_trap(a) = 1{|a| = n-1}/sqrt(pi(shell)),  pi(shell) = n(q^2-1)/(q^{2n}-1)
       u_bulk(a) = sqrt(n) c_q (q^2 y - 1) n/(n-|a|-1),   c_q = sqrt(q^2-1)/q^2

   `u_trap` is the normalised indicator of the **weight-1 Pauli shell** — an
   exact closed form, and an exact basis vector of the plane only to
   `O(n^-1/2)`; it is **not an exact eigenvector** of the chain, killed or
   unkilled, and the bare indicator's angle to the plane is `sqrt(kappa_q/n)`.
   "Exact, no approximation" stood here and was too strong: the distinction
   matters precisely because this is the member read AT the extremal label. `u_bulk` is a degree-1 Krawtchouk mode times a
   Moebius tilt (`ybar = q^-2`) whose pole sits **on** the label range at
   `y = 1`, where the same-sign tilt's pole is at `y = -(q-1)/2`, off it. One
   approximation, no fitted constant.

   **Why the two are degenerate is an identity, not a fit.** The shell
   `m = n-|a| = 1` escapes at rate `2 w0/n` with `w0 = (q^2-1)/(q^2+1)`, and
   `theta_1 = lim n(1-lambda_1) = 2(q^2-1)/(q^2+1) = 2 w0` **exactly at every
   `q`** — the trap's escape rate *is* the bulk rate. It repeats at every level
   (`m = j` escapes at `j theta_1/n`), so the whole mixed top is doubly
   degenerate, measured `j = 1..8`. The `n-|a|-1` is derived from the boundary
   recursion, whose two solutions at level `j = 1` are `1/(m-1)` (the bulk) and
   `delta_{m,1}` (the trap): both members out of one equation.

   Verified `q = 2,3,4,5`, `n = 32..256`, pointwise **down to the extremal live
   shell** `|a| = n-2`, with `n x` deviation flat (`5.5 / 3.4 / 2.8 / 2.5`) and
   the componentwise eigenvalue equation flat too. Two ablations refuted, both
   with `n x` deviation *growing*: the continuum tilt `1/(1-y)` is wrong by a
   factor `m/(m-1)` — **2 at the last live shell, flat in `n`** — and the
   untilted Krawtchouk by `n x = 254` at `n = 256`.
   **What it does not do**: the individual eigenvectors `u_1, u_2` are
   `(u_bulk +- u_trap)/sqrt2` and become basis-dependent once the pair's
   splitting reaches the float64 floor — **measured per `q`, at
   `n = 56 / 40 / 32 / 32` for `q = 2,3,4,5`**
   (`mixed_eigenvector.stage_basis_wall`; a first version of this line said
   `n ~ 32` at `q = 2`, where the splitting is in fact `3.1e-8`, and `n ~ 16`
   at `q >= 4`, where it is `1.3e-7` — both wrong by eight decades, corrected
   2026-09-01, and no published number depended on either). Nothing here is
   read off an individual mode at any `n`. Out of it falls `kappa_q` (item 7),
   twice over: as the cluster's trap-weight deficit `1 - ||P e||^2 = kappa_q/n`
   and, independently, as `sqrt(kappa_q/n)` = the angle between `e_{n-1}` and
   the cluster plane, the latter from a residual norm with no eigensolve in it
   (`0.818/0.501/0.366/0.289` against `sqrt(2/(q^2-1))` at `q = 2,3,4,5`).

5. **The additive amplitude, derived from the same eigenvector**
   (`PATTERN.md` §C, `additive.py`). §C's rank-1 estimate is a scalar times a
   fixed vector, and `<pi, u_1> = 0` collapses its `l1` positive part, so

       eps_a(T) = lambda_1^T * max_b|u_1(b)| * E_pi|u_1|
                -> sqrt( 2 (1-q^-2) n / pi ) * lambda_1(n)^T

   Same-sign, all-zeros label, `eps_a = 2 max_b TVD_b`. The first line
   reproduces the measured plateau to **`1.000000` at `n = 16..128`, `q = 2,3`**
   against two independent routes; the second is the first plus the eigenvector
   form and a Gaussian limit. **The `erf` closure is not on this path** — it is
   provably the same substitution as the Gaussian step, it is ablated rather
   than assumed, and it costs `+0.57` layers flat in `n`.

6. **`additive_strong`'s shape is not `amplitude x lambda^T`, and its slope
   is derived.** The mixed sector attains the max from `T = 1`, and its `r = 2`
   cluster carries nearly opposite coefficients at the argmax, so

       eps_a^mixed(T) = lambda_1(n)^T b(n) (T - T_0(n))       [T << Theta(q^n)]

   fitting to `1e-11` relative at `n >= 32`, every `q`, and confirming the
   independent local-rate identity `rho = lambda(1 + 1/(T-T_0))` to nine
   digits. **No constant amplitude exists** — `eps_a/lambda_1^T` covers a
   factor `1.40` over the fitted window. The depth is `Theta(n log n)`: the
   `1.16 n^2` on record is the *relative* strong error, not this one.

   **That form is the small-`g` tail of one curve** (`theory/gap_lower_bound.tex`
   `prop:glwalker`, `[formal]`, all `q`, no fitted constant). From the weight-1
   label, `|S_T|` grows as a Yule process, so `|S_T| e^{rT} -> W ~ Exp(1)`, with
   `r = ln(1/lambda_1)`; then the weight follows a logistic ramp at the same
   rate `r`, which is why `T` appears as a prefactor. So

       eps_a(T) = W(g_0 lambda_1^T),  g_0 = sqrt((q^2-1)/n) S,  S ~ (1-q^-2) n^2
       W(g) = sqrt(2/pi) g [ln(1/g) + C] + o(g),  C = 1 - (3/2)gamma + (1/2)ln 2 = 0.4808

   and the top pair splits as `prop:glknpair` (`[formal]` in the remainder at
   `q = 2`; the first form `[V]` at `q = 3,4,5,7`):

       delta = 4(q^2-1)^3/(q^2(q^2+1)) n q^-n (1 + O(1/n))
       delta 2^n = (27/5)(n - 22/3) + O(1/n)    (q = 2)

   Exact chain, `delta 2^n` over the second form: `1.00425 / 1.00106 / 1.00026 /
   1.00002 / 1.0000003` at `n = 32, 64, 128, 512, 4096`. **The limit exponent of
   `delta 2^n` is `1`.** The local exponents `1.50 / 1.20 / 1.09 / 1.04 / 1.02 /
   1.01 / 1.005 / 1.003` over the doublings `n = 16..4096` are the shift `22/3`,
   not a `3/2` law. `S/n^2 = 0.6258 / 0.7344 / 0.7461` at `n = 32, 256, 1024`
   `[V]`, limit `3/4` at `q = 2`.

   **`b(n)` is `[D]` as of 2026-09-01**, by two-level tunnelling on the item-4b
   cluster (`mixed_eigenvector.b_tunnelling`). The two members have equal
   diagonals in the effective `2x2` — that is item 4b's degeneracy identity —
   so the splitting is twice the off-diagonal, and `u_bulk` vanishing at the
   trap shell leaves that off-diagonal a single term:

       lambda_1 - lambda_2 = 2 sqrt(pi_sh) dn[n-1] |u_bulk(n-2)|,  dn[n-1] = 2w0/n
       b(n) = dn[n-1] |u_bulk(n-2)| E_pi|u_bulk| / lambda_1
            -> c_q sqrt(n),   c_q = 2 (q^2-1)^{5/2} sqrt(2/pi) / (q^2 (q^2+1))

   `c_q = 1.24378 / 3.20961 / 5.11245 / 6.92763` at `q = 2,3,4,5`, **no fitted
   constant**. `sqrt(pi_sh)` cancels between the two lines, so `b` has nothing
   exponential in it. Verified: the splitting against `eigh` where `eigh` can
   still see it (`q = 2, n <= 48` down to `q = 5, n <= 22`), ratio `1 + 1.4/n`;
   and `b_derived/b_fit = 1 + O(1/n)` at `q = 2,3,4,5`, `n = 24..256`
   (`1.0023` at `q=2, n=256`).

   **Three riders, each of which changes how a number here is read.**

   *(a)* `b(n)/sqrt(n)` is **not monotone**: it carries a modulation exactly
   periodic in `n` with period `q^2`, `5%` peak-to-trough at `q = 4`, locked to
   `frac(n/q^2)`. `pi` peaks at `|a| = n/q^2`, which is where `u_bulk`'s node
   sits, so the `l1` integrand has a kink at the peak of the measure and the
   lattice sum depends where the node falls between shells. `n = 16, 20, ...`
   is one fixed phase at `q = 2` and a pseudo-random one at `q >= 3`, so a
   smooth `sqrt(n)(c + d/n)` fit on that grid has no valid residual at `q >= 3`.

   *(b)* **`c_2` is not `sqrt(pi/2) = 1.25331`**, which sits `0.8%` above it and
   inside such a fit's own residual. The discriminator is flatness of the
   subleading term, not the decimals: `n(1 - b/(c sqrt n))` is flat at
   `7.40 -> 7.17` over `n = 24..256` with `c_2`, and drifts `7.52 -> 9.07` with
   `sqrt(pi/2)`.

   *(c)* **`b` is well conditioned where the splitting inside it is not.** A
   `1e-13` relative kernel perturbation moves `b` by `4e-12` while `eigh`'s
   splitting on the same matrix is free noise (`0.0` to `1.7e-7`, three seeds).
   `b` is measured off a propagation in class-mass coordinates, where nothing
   is exponential; the factorisation into splitting times amplitude is a
   statement about the eigenbasis, not about the route. So **`b` is the
   accessible probe of the splitting, not the other way round** — and do not
   read the `1e-16` rows of `stage_basis_wall` as splittings.

   `T_0(n) = (ln g_0 - C)/r`, `[formal]`, and this form gives `b = sqrt(2/pi) r
   g_0`, the same `c_q` as above. It is the `eps -> 0` limit of the local tangent
   and is reached slowly: at `eps = 1e-6`, `n = 2048`, local `19048`, form `19146`.

   **The depth law is general-`q` code** (`additive_strong.py`). The depth is
   `T = ln(g_0/g_eps)/r` with `W(g_eps) = eps`, so

       gates/site(n,q,eps)  ->  K(q) ln(n)  +  O1(q,eps)  +  ln(1/eps)/theta_1(q)
       K(q) = 1.5/theta_1(q) = 0.75 (q^2+1)/(q^2-1)                        [formal]
       O1(q,eps) = [ln((q^2-1)^{3/2}/q^2) + ln(eps/g_eps)]/theta_1(q)      [formal]

   `1.25 / 0.9375 / 0.85 / 0.8125` at `q = 2,3,4,5`. **`K(q)` keeps its value and
   is `[formal]`, not `[D]`:** its first derivation took `T_0/T -> f < 1`, which
   is false, and `prop:glwalker` is the derivation that remains. **Its
   `q`-dependence sits entirely in `theta_1(q)`** — the `1.5` (`0.5` from `b`, `1`
   from `T-T_0`) is a property of powers of `n`, not of `q`. Checked: the
   successive-doubling slope of `C(n) ln(n)` (`C` the `ln n`-coefficient read
   backwards off the exact mixed-sector curve, after removing the `ln(1/eps)`
   piece with the EXACT finite-`n` `lambda_1`) converges to `K(q)` to `0.3%–0.5%`
   by `n = 4096`, at every `q = 2,3,4,5` (`n = 64..4096`,
   `eps in {0.1,0.01,0.001}`).

   **`T_0/T -> 1`, and the depth has no `ln ln n` term.** `T - T_0 = Theta(n)` at
   fixed `eps` while `T = Theta(n ln n)`, so `1 - T_0/T = Theta(1/ln n)`. That
   limit is too slow to see directly: `T_0/T = 0.42–0.74` at `n = 4096`. What the
   exact curve shows is that `(T-T_0)/n` is flat: `7.96 / 8.00 / 8.00 / 7.98` at
   `n = 256, 2048, 4096, 8192`, `eps = 1e-3`, `q = 2`. A bounded `f` would make
   it grow like `ln n` and would put `ln ln(n)/theta_1 = 0.83 ln ln n` into
   gates/site. Measured `O1` at that `eps` moves `1.8971 -> 1.9057` over
   `n = 1024 -> 32768`, where that term would add `0.34`.

   **`O1` depends on `eps` in the limit**, through `ln(eps/g_eps)`, so the
   `5%–10%` spread of `(C-K) ln(n)` across `eps` is real and does not close with
   `n`. **`W` read at `x = 0` leaves a constant behind.** Given `W`, the weight is
   a unit Gaussian shifted by `-g/W`. `prop:glwalker` evaluates the
   distribution-function gap at `x = 0`; the `L1` distance is its maximum over
   `x`, at `x_c -> -sqrt(pi/2)/ln(1/g)`:

       W_max(g) = 2 max_x E_W[Phi(x + g/W) - Phi(x)] = W(g)[1 + (pi/4)/ln^2(1/g) + ...]   [formal]

   `C` and the limit of `T_0` do not move. `O1` does, and the exact curve
   approaches `W_max`, with the gap shrinking by about `1/sqrt 2` per doubling;
   `W` stays low by a fixed amount per site. `q = 2`:

   | `eps` | `O1` from `W` | from `W_max` | exact `n = 4096` | `8192` | `16384` | `32768` |
   |---|---|---|---|---|---|---|
   | `1e-1` | `1.1748` | `1.2333` | `1.2261` | `1.2286` | `1.2301` | `1.2312` |
   | `1e-2` | `1.6242` | `1.6429` | `1.6384` | `1.6401` | `1.6411` | `1.6417` |
   | `1e-3` | `1.8975` | `1.9066` | `1.9033` | `1.9045` | `1.9053` | `1.9057` |
   | `1e-6` | `2.3858` | `2.3884` | `2.3862` | `2.3871` | `2.3876` | `2.3879` |

   At `eps = 1e-2`, `q = 2,3,4,5`: `W` gives `1.62 / 1.63 / 1.69 / 1.75`, `W_max`
   gives `1.643 / 1.645 / 1.700 / 1.765`, exact at `n = 4096` is
   `1.638 / 1.641 / 1.695 / 1.760`. Every `(q, eps)` on the grid is within `0.01`
   of `W_max` at `n = 4096` (`stage_walker`). `W_max` also gives `(T-T_0)/n`:
   `3.76 / 5.90 / 8.01 / 14.17` against exact `3.75 / 5.89 / 7.98 / 14.16` at
   `n = 8192`, `eps = 1e-1, 1e-2, 1e-3, 1e-6`.

   `predict_T`/`predict_gates_per_site` (`additive_strong.py`) take `O1` as an
   explicit argument (default `0`, the bare asymptote); `o1_walker(q, eps)` is
   the no-fit value. `stage_forward_check` instead calibrates it at the largest
   `n` reached and checks back down the grid: `+1.0%` to `+1.5%` relative at
   `n = 64` closing to `0.00%` at `n = 4096` (by construction, all four `q`),
   i.e. under half a layer of residual at the smallest `n` tested.

   **The rank ablation locates the derived asymptote's overshoot** (2026-09-02,
   `rank_ablation.py`, `results/rank_ablation.json`,
   `figures/complete_rank_ablation.png`). Replacing the moment operator with a
   *numerically exact* rank-2 object — top two eigenpairs of
   `mixed_eigenvector.chain_matrix` off `eigh`, no closed form, propagated by
   direct matrix application and read through the same `eps_a = sum|w|`
   functional `additive.mixed_curve` uses — reproduces the exact DEPTH curve
   to **0.002%-0.06%** at `q=2`, `n=4..48`, every `eps in {0.1,0.01,0.001}`.
   Rank-1 fails badly and worsens with `n` (**244% high at `n=48, eps=0.1`**),
   confirming `r=2` is required (item 3) as a number rather than a remembered
   claim. **So the closed-form asymptote's overshoot is not the rank
   truncation** — it sits in the closed-form eigenvector standing in for the
   numerical `u_1,u_2` here, or in `T_0(n)`. Stopped at
   `n<=48`: rank-1 and rank-2 as built here read `u_1`, `u_2` apart, and
   `lambda_1-lambda_2=Theta(q^-n)` reaches the float64 floor at `n=56`
   (`q=2`, `stage_basis_wall`) — the ratio to noise is already down to `3.6e3`
   at `n=48`. The exact route alone (no rank restriction) has no such wall
   and reaches `n=8192` in 46s; `n=64` here, as elsewhere in this family, is
   where an old run stopped, not where the route stops.

7. **`relative_strong` is a phase list here, because half A is a theorem.**
   `edge_averaged` makes `Phi^T` PSD at every `T`, so the global pair max sits
   on a diagonal unconditionally (Gram-collapse lemma + gate-rule corollary) and
   §D's `4^n` pair max collapses to `n+1` lumped chains. The mixed sector
   attains the max by `10.7 -> 59.2` nats over `n = 12..48`, its argmax is the
   weight-1 Pauli (tie 1 weight = `n` labels), and

       eps_r^strong(T) = A_mix(n) lambda_1(n)^T,
       A_mix(n) = [1/(n pi_b(b))] (1 - kappa_q/n),  pi_b(b) = (q^2-1)/(q^{2n}-1)

   The leading amplitude has **no fitted constant** — it says the top-2 cluster
   puts one of its two units of `L2(pi)` mass on the `n` weight-1 Paulis —
   verified at `q = 2,3,4,5`, `n = 12..256`. **Both constants now have a
   mechanism** (item 4b): one of the cluster's two directions *is* the weight-1
   Pauli shell's normalised indicator, so it carries one unit of mass exactly,
   and `kappa_q = 2/(q^2-1)` is that direction's second-order leak out of the
   cluster, `2 w1/(w0 n)` — **`[D]` as of 2026-09-01**, `[F]` and recognised at
   four `q` before that. The depth law
   `T = [ln A + ln(1/eps)]/ln(1/lambda_1)` reproduces the exact curve to
   **`0.000%`** at `n = 32, 48, 64`; the leading `1.155245 n^2` alone is `2`–`14%`
   low, and the `4776` previously recorded as its prediction reproduces from
   neither constant. **The wall is dynamic range at `n = 518` (`q = 2`), not
   memory** — half A removes §D's `2^n x 2^n` array.

## Files

- `ensemble.py` — `LAYER_RULE`, `layers(n)`, `routes()`. The registry entry point.
- `chains.py` — **the production route.** The `Stab(b)`-orbit lumped chains,
  carrying class masses, dense and sparse.
- `gate.py` — reduced vs dense `2^n`, plus the multiplicity-dropping corruption.
  **Nothing in `chains.py` may be quoted before this passes.**
- `phase0.py` — Phase 0 / 0b: production vs the independent oracle, and two
  deliberate corruptions with their margins.
- `spectral.py` — section A: gaps within each ergodic class, `g_out(1)`, the
  parity split, and `n(1-lambda_1)` to `n = 8192`.
- `phase1.py` — exact depth curves, the argmax table with tie counts, the
  reprojection and all-ones guards, floor-and-plateau and the amplitude.
- `readouts.py` — `PATTERN.md` §0.7's three-part self-check (all three run; the
  third had never been run anywhere), §C's `chi^2` bridge, and a gate proving
  this family's `eps_r`/`eps_a` are `shared.notions`' definitions.
- `mixed_eigenvector.py` — **`PATTERN.md` 2.5b, MIXED sector**: the cluster
  projector as trap shell plus bulk profile, the degeneracy identity, the
  doubly-degenerate ladder, two refuted ablations, and `kappa_q` out of the
  projector. Nothing in it is transported from the same-sign file; the two
  forms are set side by side once, as a report.
- `eigenvector.py` — **`PATTERN.md` 2.5b**: the closed-form dominant
  eigenvector, its three checks run together, the untilted ablation, and the
  recurrence route that the `eigh` one needs past `n ~ 300` (below).
- `relative_strong.py` — **`PATTERN.md` §D**: half A (the diagonal collapse,
  re-measured and given teeth against `tests/witness.py`), half B (which
  diagonal, unpadded, both sectors at one depth), the cluster-projector
  amplitude, the depth law, and the reach.
- `additive.py` — **`PATTERN.md` §C**: the additive argmax as its own claim
  with tie counts in named units, floor-and-plateau on `eps_a`, the amplitude
  derived from `u_1` in four ablated levels, and the mixed sector's two-mode
  shape. Also carries the `h = n/4+1` retraction as a measurement.
- `amplitude.py` — Phase 2.5–2.9: the amplitude from the dominant eigenvector,
  the amplitude-vs-curve argmax check, and the composed semi-empirical formula
  with its residual in layers.
- `theory.tex` — the asymptotic formulas: the `q=2` large-`n` summary table and
  the same rows written out at arbitrary `q`.
- `theory_working_notes.tex` — the previous `theory.tex`, kept in full: the
  derivations, structural facts, assumptions, open questions and refuted list
  that the two sections above are drawn from.
- `rank_ablation.py` — the numerical rank-1/rank-2 ablation of
  `additive_strong`, mixed sector: replace the moment operator with the top
  `r` eigenpairs of `mixed_eigenvector.chain_matrix` off `eigh`, everything
  else numerically exact, no closed form. `stage_reproduction` gates the
  weight-only reduction against the orbit-chain exact route at the depths the
  ablation reads; `stage_gap` reports `lambda_1-lambda_2` against the float64
  floor. Writes `results/rank_ablation.json`; plotted by
  `figures/complete_rank_ablation.py`.
- `additive_strong.py` — **the depth law, general `q`** (item 6):
  `gates/site -> K(q) ln(n) + O1(q,eps) + ln(1/eps)/theta_1(q)`, `K(q)` and
  `O1` `[formal]`, the latter also measured per `(q,eps)`.
  `stage_depth_law` reads the coefficient backwards off `additive.mixed_curve`
  (EXACT `lambda_1` via `spectral.weight_chain_gap`, ASYMPTOTIC amplitude
  `mixed_eigenvector.c_additive` — `b_tunnelling`'s exact route underflows
  float64 well below the `n` reached here) and asserts the successive-doubling
  slope converges to `K(q)` within `2%`; `stage_forward_check` calibrates
  `predict_T`'s `O1` at the largest `n` and checks it back down the grid;
  `stage_walker` checks `prop:glwalker`, `W_max`, `T_0/T` and the absence of a
  `ln ln n` term on the same curves, no fitted constant. Writes
  `reference/additive_strong.json` and `results/additive_strong_walker.json`.
- `optimizations.md`, `working_notes.md`, `auditor_suggestions.md`,
  `reference/*.json`, `results/*.json`.

`mixed_eigenvector.py` also carries `additive_strong`'s slope: the tunnelling
splitting (`stage_tunnelling`), `b(n)` derived in two ablation levels with the
`sqrt(pi/2)` refutation (`stage_b_derived`), and the period-`q^2` modulation
(`stage_b_oscillation`). `additive.stage_mixed_conditioning` is the check that
the fitted `b` is not rounding noise.

Scope rule: family-specific only. Anything that generalises goes up to `theory/`
or the shared `OPTIMIZATIONS.md`, with a pointer left behind rather than a copy.

## Reproducing

    python families/graphs/complete/phase0.py
    python families/graphs/complete/gate.py
    python families/graphs/complete/spectral.py
    python families/graphs/complete/phase1.py 4 6 8 12 16 20 24 32 40 48 64
    python families/graphs/complete/amplitude.py
    python families/graphs/complete/eigenvector.py
    python families/graphs/complete/mixed_eigenvector.py
    python families/graphs/complete/readouts.py
    python families/graphs/complete/additive.py
    python families/graphs/complete/rank_ablation.py
    python figures/complete_rank_ablation.py
    python families/graphs/complete/relative_strong.py
    python families/graphs/complete/additive_strong.py

Longest is `additive_strong.py` at 60 s (measured; a first version that
recomputed the exact curve inside `stage_forward_check` instead of reusing it
took 119 s, against the 120 s cap); `phase1.py` is next at 37 s; the rest are
seconds. Every one prints a cost prediction covering every stage before it
runs anything.

## The deliverable

    eps_r(T) = A(n) lambda_1(n)^T,   A = (3/4)(n+2),   lambda_1 = 1 - 6/(5n) + 4/(5n^2)

same-sign sector, all-zeros label. Residual against exact, **in layers**:
`-0.264` at `eps = 1e-3` and `-0.241` at `1e-8`, at `n = 256`, shrinking in `n`
from `-3.9` at `n = 16`. **The sign is negative at every `n`** — the truncation
is a lower bound, so the formula under-reports the depth required, which is the
direction that certifies a design which has not been certified.

Box: `q = 2`; `n = 32..256` (amplitude) and `n = 32..8192` (eigenvalue);
`eps` in `[1e-8, 1e-3]`. Nothing was fitted on `n <= 20`, which is inside the
pre-asymptotic plateau.

## Two defects found in `PATTERN.md` §0.7, reported not worked around

1. **`Err` (§0.7) and `eps_a` (§C) differ by exactly 2.** Measured here:
   `eps_r/eps_a` is flat in `T` to `7.2e-9` and equals `sqrt(2 pi A)/2`, not
   `sqrt(2 pi A)`. Residual against the halved form is `O(1/n)`.
2. **§0.7 reading 3 (the slope ratio of exactly 2) has no valid instance on any
   one-gate-per-layer family**, because it needs `lambda_*` to have stopped
   moving with `n` and `graphs/*` gaps decay like `1/n` forever. Measured ratio
   1.31, drifting up. A replacement that survives an `n`-dependent `lambda_*` is
   in `working_notes.md` and is `eps`-independent across three decades.

## A third wall, and it is not either of the two above

`amplitude.dominant_mode` reads `v = phi/sqrt(Pi)` off a dense `eigh`, i.e. an
eigenvector entry `O(n)` nats below the vector's own norm — the correctness
audit's class 2. Its refusal bound at the all-zeros component (`q=2`) reads
`3.2e-09` at `n=128`, `2.2e-01` at `n=256` and `inf` at `n=384`, while the true
error against a second route is `2.5e-11 / 1.8e-11 / 1.0`. **The published
`n=256` amplitude is right; `n=384` would have been silently wrong.** The
all-ones component goes first, at `n=64`. `eigenvector.shoot` — the three-term
recurrence run from each end toward the peak of `pi` — has no such wall and
reaches `n=1024`. Neither this nor `weight_chain_curve`'s `n=2470` implies the
other; they are different resources.

## What is not done

- ~~`b(n)` and `T_0(n)` in `additive_strong`'s form are `[F]`~~ — **`b(n)` is
  `[D]`** and **`T_0(n)` is `[formal]`** (item 6). What follows is the state as
  of the two-thirds point, kept for the off-shell ratio
  (`mixed_eigenvector.stage_additive_shape`).
  The blocker named here — "this family does not have the mixed eigenvector" —
  is gone (item 4b). Measured, `q = 2`, `n = 12..24`:
  1. **the `r = 2` truncation IS the curve** — `sum_{i<=2} lambda_i^T u_i(a)
     u_i(b)` in `l1` reproduces `additive.mixed_curve` to `1.0000`, so nothing
     below the cluster is involved and the shape is entirely the two members;
  2. **the on-shell half is closed** — `b` is in the trap shell, so that
     shell contributes `lambda_1^T beta_1^2 + lambda_2^T beta_2^2` with
     `beta_i -> 1/sqrt2`, reproduced to `1.0000`; that is the
     `(lambda_1^T + lambda_2^T)/2` half;
  3. **the off-shell half is not closed.** The naive cross term
     `|a_1 beta_1| (lambda_1^T - lambda_2^T) E_pi|u_bulk|/sqrt(pi(shell))` —
     an exponentially small splitting times an exponentially large trap
     amplitude, which is where the linear `T` comes from — over-predicts by
     `0.81`–`0.90` **and the ratio moves with `T`**, so it is not a constant
     to absorb. What is missing is the trap direction's tail: `t = Pe/||Pe||`
     is `e_{n-1}` only to `O(sqrt(kappa_q/n))`, and its spill into the bulk
     shells adds a `(lambda_1^T + lambda_2^T)` piece off-shell that partly
     cancels the cross term inside the `l1`. **Nothing was fitted to close
     it.** `E_pi|u_bulk| -> sqrt(2/pi)` is settled separately (`q = 2,3,5`,
     `n = 16..256`, ratio `0.9972`–`0.9999` at `n = 256`).
- **`additive_strong`'s depth law is general-`q` code** (`additive_strong.py`)
  — closing the board's last two yellow form cells (`additive_strong`,
  `measurable_strong` with it by `prop:meas`). Its `K(q)`, `O1(q,eps)` and
  `T_0(n)` are `[formal]`, item 6: what is missing is a proof of
  `prop:glwalker`, in particular the upper side.
- The `O(1)` term of the amplitude. Its leading term is derived
  (`A/n -> 1-q^-2`) and `(3/4)(n+2)`'s `+2` is fitted, `q=2`-only.
- ~~The mixed sector's rank-2 scheme: no projector-based amplitude has been
  built.~~ **Built** — `relative_strong.cluster_amplitude`, and the same
  projector is what `additive.py` reads through an `l1` functional. What is left
  there is the *derivation* of the two constants that functional needs, which is
  the mixed-sector eigenvector this family does not have.
- ~~Why the mixed cluster puts **exactly half** its `L2(pi)` mass on the
  weight-1 Pauli shell.~~ **Answered** by item 4b: that shell's indicator *is*
  one of the cluster's two directions, because its escape rate equals the bulk
  relaxation rate identically. Still a mechanism plus a measurement rather than
  a proof — the perturbative step that gives `kappa_q` is not made rigorous.
- **A retraction lives here**: the recorded mixed additive argmax `h = n/4+1`
  was a padding artefact, wrong by up to `2.5e4`; registry `WC8`. The true
  additive argmax agrees with the relative one in **both** sectors.
- `C/A` for the additive notions is not computed — `PATTERN.md` §C 2.3b says the
  theory does not yet license a route to `C`.
