> Working record, kept for transparency and not maintained. It may contain superseded
> statements and refer to files that are not in this repository. Current results:
> `summary_table/` and this family's `theory.tex`.

# Working notes: brickwork, periodic boundary

Working record of what was built and measured, including dead ends. The current
results are in `theory.tex` and `README.md`; where these notes differ, those are
current.

---

## Phase 0/0b green, and the shift automorphism measured

`families/brickwork/periodic_boundary/phase0.py` — **PASSED, 52.6 s**, record at
`reference/phase0.json`. Predicted 31.6 s, actual 52.6 s (1.67x). Shared
machinery is described in `families/brickwork/open_boundary/working_notes.md`
(same date) and in `families/brickwork/cycle_driver.py`; only the ring-specific
findings are here.

### `layers(n)` refuses odd `n`, and this is a deliberate choice

A periodic brickwork layer pair is a proper 2-edge-colouring of `C_n`, which
exists **iff `n` is even**. An earlier implementation's `brickwork_layers(n, periodic=True)`
guards the wraparound edge with `if periodic and n > 2 and n % 2 == 0`, so at
**odd `n` it silently returns the OPEN-boundary layers under the periodic
name** — it hands back a different cell of the grid. `ensemble._check_n` raises
instead. `n = 2` is refused too: the "wraparound" `(0,1)` *is* the even bond, so
the odd layer would repeat a gate rather than being a second matching. Both
guards fed their input in `stage_teeth`; both FIRED.

The cost of that guard is a real hole in this cell's Phase 0 ladder: the
oracle's cheap `n = 3` and `n = 5` rungs do not exist here, and the next rung
after `n = 4` is `n = 6`, where oracle state jumps from `0.5 MB` to `134 MB` per
label. Recorded in `routes()`.

### Phase 0: the gate

| n, q | rows | depths | worst `|dK|_max` | tol |
|---|---|---|---|---|
| 4, 2 | all 16 | 1–4 | 4.4e-16 | 2.3e-13 |
| 4, 3 | 1 (label 9) | 1–2 | 5.6e-15 | 2.3e-13 |

The `q = 3` rung runs one row through a **memory-lean row-at-a-time oracle**
(`_oracle_cycle_curve(..., lean=True)`): sixteen `q = 3` projectors at `n = 4`
is `5.5 GB`, lean holds two operators at `688 MB` and rebuilds each readout
projector (`0.38 s` each, measured, as is the `0.21 s` twirl and `0.20 s`
`trace_product`). One row is a real `q = 3` gate and it is honest about being
one row. Note the family module itself contains no `q` at all — only edge
lists — so a `q = 3` point here tests `shared/kernels.py`, which the open cell
already covers at `n = 3, q = 3` with all rows.

### THE SHIFT AUTOMORPHISM — measured, and it is exact

Rotating the ring one site carries the even bond set **exactly** onto the odd
bond set. `stage_shift`, q=2, `P` = the one-site rotation label permutation:

| n | T | `\|K_{t0=1} - P K_{t0=0} P^T\|` | rows move by | worst notion moves by |
|---|---|---|---|---|
| 4 | 1 | **0.00e+00** | 8.10e-1 | 0.0 |
| 4 | 2 | **0.00e+00** | 2.59e-1 | 0.0 |
| 4 | 3 | 1.39e-17 | 8.29e-2 | 0.0 |
| 4 | 4 | **0.00e+00** | 2.65e-2 | 0.0 |
| 6 | 1 | 3.47e-18 | 7.29e-1 | 0.0 |
| 6 | 2 | 3.47e-18 | 3.50e-1 | 0.0 |
| 6 | 3 | 2.78e-17 | 1.68e-1 | 2.2e-16 |
| 6 | 4 | 2.78e-17 | 8.06e-2 | 0.0 |
| 8 | 1 | 6.94e-18 | 6.56e-1 | 0.0 |
| 8 | 2 | 3.47e-18 | 4.01e-1 | 0.0 |
| 8 | 3 | 2.78e-17 | 2.22e-1 | 2.2e-16 |
| 8 | 4 | 5.55e-17 | 1.22e-1 | 2.2e-16 |

**At even depth the reversed layer word IS the `t0 = 1` word** — `(K_o
K_e)^{T/2}` against `(K_e K_o)^{T/2}` — so rows 2, 4, 6, 8, 10, 12 of that table
are exactly the statement *"this cell is rescued from A1's even-depth failure"*,
measured rather than cited. Individual rows move by up to **4.0e-1** (the movement decays with depth and grows with `n`, and 4.0e-1 is the
largest over `n = 4, 6, 8` and `T = 1..4`), while **every notion moves by 0**.

**Verified range: `n = 4, 6, 8`; `q = 2`; `T = 1..4`; both sectors; all nine
notions (strong ones withheld at even `T`, so at even `T` the invariance is
verified on the five weak ones plus the diagnostics).**

Read the direction carefully: it is a property of the **functional**, not of the
ensemble. A readout that is not a max over all labels does not inherit it. That
is why `ensemble.strong_notions_rescued_by_shift` is a separate predicate from
`ensemble.a1_holds` and is not folded into it.

### A6 per depth parity — same signature as the open cell

Detailed balance of `K^(T)`, `max |pi_b K(b,a) - pi_a K(a,b)|`:

| n, q | sector | T=3 (odd) | T=4 (even) | `shared.kernels.reversibility_residual` |
|---|---|---|---|---|
| 4, 2 | same | 6.9e-18 | **1.8e-3** | 2.8e-17 |
| 4, 2 | mixed | 1.4e-17 | **4.2e-4** | 0.0 |
| 4, 3 | same | 0.0 | **3.6e-4** | 0.0 |
| 4, 3 | mixed | 0.0 | **3.6e-5** | 0.0 |

The same conclusion as on the open chain. **Note the residuals are one to two orders
smaller here than on the open chain** (1.8e-3 vs 1.30e-2 at n=4 q=2 same-sign),
which is the shift automorphism showing up quantitatively: the ring's forward and
reversed words are closer together than the chain's, though not equal.

### Phase 0b teeth

`full / diagonal`, q=2, over both sectors and T=1..4; `n=4` against the
independent oracle, `n=6,8` against the gated production route.

| corruption | full | diagonal |
|---|---|---|
| `averaged_layers_power` | 7.4e-2 .. 4.1e-1 | 5.5e-2 .. 2.8e-1, CAUGHT |
| `transposed_applier` | 1.0e-1 .. 8.0e-1 | **0.0 .. 4.4e-16, MISSED always** |
| `edge_averaged_same_edges` (= `graphs/cycle`) | 2.8e-1 .. 8.1e-1 | 1.4e-1 .. 7.1e-1, CAUGHT |
| `wrong_cycle_phase` — **a relabelling, not a corruption** | 2.7e-2 .. 8.1e-1 | 0.0 at even T; 1.6e-2 .. 5.6e-1 at odd T |
| `stationary_measure_as_haar_reference` | 3.0e-1 same / 1.0 mixed | rank 1, want 2 |

`wrong_cycle_phase` is kept and **relabelled**. On the open chain it is a
genuinely different ensemble; here it is a relabelling, so it is caught
entrywise and moves no notion. Dropping it would have lost the one measurement
that separates this cell from the open one. Its diagonal is again bit-exactly
zero at even depth, for the same conjugacy reason recorded in the open cell's
notes.

### The alternating property, and a constant nobody asked for

`|K_e K_o - avg^2|`, q=2: same-sign 2.03e-1 (n=4), 1.79e-1 (n=6), 2.50e-1 (n=8);
**mixed sector exactly 1.62e-1 at all three `n`**, with diagonal 1.48e-1 and
`|[K_e, K_o]|` 1.15e-1 at n=4 then 2.16e-1 at n=6 and n=8. The open cell shows
the same shape — its mixed-sector triple is exactly (2.70e-1, 2.40e-1, 4.80e-1)
at n=4, 6, 8. **The mixed-sector alternation margin is `n`-independent in both
cells and the same-sign one is not.** Recorded, not chased.

Asserted and green in both cells: `spec(K_e K_o) = spec(K_o K_e)` to 2.0e-15.
That is what licenses reporting one period gap for the family even though the
period kernel depends on phase.

### Numbers for later

- Period (two-layer) subdominant eigenvalue, `n = 4`: **0.102400** at q=2 and
  **0.032400** at q=3, **identical in both sectors to 1e-16** — G2's sector
  similarity confirmed again. Compare the open cell at n=4: 0.32.
- `eps_r(weak)` at n=4, q=2: 2.777778 (T=1), 0.888889 (T=2), 0.284444 (T=3),
  0.091022 (T=4). Ratio settles at 0.3200 per layer, i.e. `sqrt(0.1024)`.
- Diagonal collapse **exact at every depth**, both parities, with **16 argmax
  ties at every depth** — unlike the open cell, where the tie count drops from
  16 to 8 at even depth. Another shift-automorphism consequence.
- `arg_relative_same = 5` with 4 ties at every depth, same as the open cell.

## Phase 1

`families/brickwork/periodic_boundary/phase1.py`, `n = 4, 6, 8, 10, 12` (even
only), q=2, same-sign, **44 s**. Record at `reference/phase1.json`. The shared
machinery and the general findings — the parity sawtooth, the effects on diagnostics, the closed-form band, the free-fermion structure — are written up once in
`families/brickwork/open_boundary/working_notes.md` and are not repeated. **Only what is different about the ring is here.**

### Closed form for the gap — exponent 4, not 2

    lambda_1(one period = 2 layers)  =  [ (p - r) cos(pi/n) ]^4
                                     =  lambda_1(open, same n)^2   exactly

`[V]`, agreement with the dense in-class eigensolve `<= 1.4e-15`:

| n | 4 | 6 | 8 | 10 | 12 |
|---|---|---|---|---|---|
| `lambda_1` | .102400000 | .230400000 | .298415469 | .335108351 | .356562003 |
| `\|closed form − measured\|` | 1.8e-16 | 0.0 | 1.7e-16 | 4.4e-16 | 1.4e-15 |

and at **q = 3**, `n = 4, 6, 8`: `<= 2.2e-16`. Conjectured mechanism: a ring's minimal domain-wall configuration has **two** walls because
a wall cannot terminate, against **one** on the open chain, and each wall crosses
one gate in each of the two layers — `2x2 = 4` against `1x2 = 2`. The same
sentence predicts that this cell's leader is not a boundary label, which is
separately measured below.

### The parity blocks are NOT isospectral here — unlike every neighbour

The open cell's two parity blocks of `|b|` agree to `5.7e-15`; `graphs/path`'s
are exactly isospectral too. **Here they differ by `1.0e-1, 1.3e-1, 9.4e-2,
6.7e-2, 4.9e-2` at n = 4, 6, 8, 10, 12** — an `O(1)` difference, decaying, not
roundoff. The max over closed classes is the **even**-parity block at every `n`.

And the **odd**-parity block's top eigenvalue is **exactly two-fold degenerate**:
`g_out(1) = 0.00e+00` at n = 6, 8, 10 (and its `lambda_1` is `0` at n = 4). That
is the ring's translation symmetry pairing momenta `+k` and `-k`. Exact degeneracy is the **easy** case for
truncation and the **impossible** case for reading an eigenvector, so only
`P_r`-measurable quantities are well posed in that block. It does not bite the
weak notion because the even block dominates, but it will bite anything that
reads a mode.

`g_out(1)` in the dominant (even) block: `1.000, 1.000, 0.828, 0.618, 0.464` at
n = 4, 6, 8, 10, 12; `n^2 g_out` = 16, 36, 53, 62, 67, still climbing. Decaying
like `n^-2` as in the open cell but with roughly twice the coefficient — expected
from the exponent-4 form. **Same verdict: no legal truncation rank.**

### The dominant label differs from the open chain's, and the margin grows

Measured exhaustively over all
`2^n` labels, q=2:

| n | argmax tie set | ties | `anticoncentration / relative_weak` | `eps_r(entangled boundaries) / eps_r(max)` |
|---|---|---|---|---|
| 4 | `(anti, anti)` — same as the open cell | 4 | 0.1296 | **1.000** |
| 6 | `(sym, sym, sym)` | 8 | **1.000000000** | 0.926 |
| 8 | `(sym, sym, sym, sym)` | 16 | **1.000000000** | 0.260 |
| 10 | `(sym, ..., sym)` | 32 | **1.000000000** | 0.064 |
| 12 | `(sym, ..., sym)` | 64 | **1.000000000** | 0.254 |

- **The leader is the all-symmetric even-bond wall class**, of which the
  **all-zeros collision label** is a member, and the tie count is again exactly
  `2^(n/2)` — one wall class.
- **`anticoncentration = relative_weak` EXACTLY** — ratio `1.000000000` at every
  depth of the `[1e-3, 1e-1]` window, n = 6, 8, 10, 12. The gap between those two notions is the dominant-label question; on the ring there is no gap, so **the label step is trivial here and
  the two notions are one computation.** On the open cell the same ratio runs
  `0.09` to `0.65` and climbing, so this is a per-cell fact and not a brickwork
  fact. **Verified range: n = 6..12, q = 2, eps in [1e-3, 1e-1]. `n = 4` is the
  exception and the ratio there is `0.1296`.**
- **The entangled-boundaries label, which is optimal on the open chain, is below the maximum on the ring, by a factor that grows to `16x` by n=10.** Using it on the ring gives a number that is exact at n=4, 8% low at n=6 and 94% low at
  n=10. The `n=12` value (0.254) is **not** monotone against n=10's (0.064);
  recorded as measured, not explained.

### Everything else, briefly

- **The sawtooth is absent.** Per-layer local-rate spread over the window:
  `2.2e-14, 1.2e-13, 3.6e-7, 2.6e-5, 1.5e-4` at n = 4..12, essentially equal to
  the per-period spread. Both layers are perfect matchings with `n/2` gates and
  are related by the one-site shift, so there is no asymmetry to oscillate.
  Consequently **`sawtooth_bias` in depth-to-reach is exactly `0.0` at every `n`
  and every `eps`**, against up to `0.71` layers on the open chain, and the `eps_r/Err` flatness check passes (relative spread `2.2e-14` to
  `4.2e-4`). So these effects come from the open boundary, not from brickwork. The slope effect is the exception, see below.
- **The three slopes disagree here too, and the structural prediction is
  nearly exact.** Slopes `6.316, 7.941, 9.569` over n = 8, 10, 12 (41% spread);
  increments **1.6251 and 1.6281** against **1.6283** predicted from
  `ln(10) d/dln n [1/|ln lambda_layer|]` alone — **0.2%**. That settles it: the
  disagreement is `lambda_1` still moving with `n`, not a normalization error
  and not simply "not asymptotic".
- **Diagonal collapse exact at every depth of both parities**, n = 4..12, same
  as the open cell, including where it is unlicensed.
- **Floor** at n=6: below `1.4e-14` from depth **45** (the open cell reaches it
  at depth 92, because it decays more slowly); per-period ratio spread `4.5e-7`
  above the floor and **0.73** below it — ragged, so a genuine roundoff floor.
- Depth-to-reach `1e-3`, layers: `7.96, 10.52, 13.65, 15.88, 17.52` at
  n = 4..12. Against the open cell's `14.95 .. 32.99` over n = 4..12 — the ring
  converges roughly twice as fast per layer, which is the exponent-4 form.

## The ring's spectrum is NOT the chain's product form

Recorded as a negative result because it is more interesting than a
confirmation, and because leaving it unstated would let someone assume the open
cell's Claim 2 transfers.

The open cell's nonzero block spectrum is exactly
`{ prod_{j in S} mu_j^2 : S subset {1..floor(n/2)} }`, multiplicity one,
verified q=2 and q=3, n=4..12, both parity blocks. **That form FAILS here**, and
so do the two natural ring variants:

| candidate | n=6 | n=8 | n=10 |
|---|---|---|---|
| `mu_j = 2c cos(j pi/n)`, products of `mu_j^2` (the open form) | no | no | no |
| `mu_j = 2c cos(j pi/n)`, products of `mu_j^4` | no | no | no |
| `mu_j = 2c cos(2j pi/n)`, products of `mu_j^2` | no | no | no |

The cardinalities are wrong as well as the values: measured nonzero-distinct
counts are far below `2^floor(n/2)`, and **the multiplicities are not all 1**.
Measured, q=2, per parity block, as `value x multiplicity`:

- n=6 even: `1.000000000 x1, 0.230400000 x1`
- n=6 odd: `1.000000000 x1, 0.102400000 x2, 0.025600000 x1`
- n=8 even: `1.000000000 x1, 0.298415469 x1, 0.051200000 x4, 0.008784531 x1, 0.002621440 x1`
- n=8 odd: `1.000000000 x1, 0.204800000 x2, 0.102400000 x1`
- n=10 even: `1.000000000 x1, 0.335108351 x1, 0.128000000 x4, 0.048891649 x1, 0.016384000 x1`
- n=10 odd: `1.000000000 x1, 0.268086680 x2, 0.175465010 x1, 0.039113320 x2, 0.025600000 x4, 0.006863019 x2, 0.003734990 x1`

Two observations:

- `0.335108351 = mu_1^4` at n=10, so **`lambda_1` is still exactly the closed
  form in `ensemble.predicted_period_lam1`** — that claim is unaffected and is
  verified at q=2 (n=4..12) and q=3 (n=4..8).
- In the n=10 **odd** block, `0.175465010 = mu_2^4` exactly
  (`mu_2 = 2c cos(2 pi/10)`), and `0.268086680 = mu_1^4 x 2c` exactly. So
  fourth powers of the same `mu_j` appear, sometimes multiplied by an extra
  factor of `2c`. That last factor has no wall-crossing explanation so far.

**Multiplicities of 2 and 4 are what a ring should show** — the `+k`/`-k`
degeneracy already recorded for the odd block's top mode — so the ring's
structure is probably the same free-fermion picture with a different momentum
quantisation and a degeneracy pattern, not a different physics. It has not been worked out; `theory.tex` claims only `lambda_1`.

---

## The matrix-product route (see the open cell's notes for the build)

The engine, the four early mistakes, the reprojection table and the gauge
comparison are in `families/brickwork/open_boundary/working_notes.md` and are
not repeated. Three things are specific to this cell.

### 1. The wrap bond is cheap; the ring is not

The odd layer's `(0, n-1)` is applied by a SWAP network. The obvious worry — a
transient bond blow-up while site `n-1` walks across the chain — **does not
happen**: measured at `n = 12, 16, 20, 24, 28, 32`, the transient maximum equals
the bond at the END of the layer, every time. The alternative (the end-to-end
gate as a long-range MPO) is worse: that gate has MPO rank **4** (singular
values `1.140, 1.140, 0.140, 0.140` at `q=2`), multiplying every bond by 4.

What IS expensive is the ring itself. An MPS cut of a ring is two cuts of the
physical system. Peak bond: 16 (n=12), 32 (16), 63 (20), 109 (24), 187 (32),
239 (40) — against the chain's **flat 37 at every n >= 32, including 256**.

### 2. The shift automorphism, from a third direction

Starting the alternating word on the odd half-layer instead of the even one:

| cell | deviation vector | diagonal readout |
|---|---|---|
| open | 5.85e-01 | 1.50e+01 |
| periodic | 8.10e-02 | **8.88e-16** |

`phase0.stage_shift` measures the same fact from the permutation side and
`ensemble.strong_notions_rescued_by_shift` states it. The `8.88e-16` is that
statement. **The `8.10e-02` beside it is the half that is easy to forget** — the
ring's rows do move, and a future readout that is not label-blind inherits the
left column, not the right one. This forced a test rewrite: the shared
"every corruption moves the vector by > 0.1" assertion is false here, and
turning it into a per-cell assertion is what surfaced the fact.

### 3. The range of the label claim

At `n = 4` the maximum is attained by `0101`/`1010` and the all-zeros label is at
ratio **0.1296** at every depth; at `n = 6, 8, 10` the ratio is `1.000000`.
`LABEL_CLAIM['verified_n']` is `(6, 10)`. `tn_leader.py` keeps `n = 4` in its
default sweep to measure the exception.

### No published closed form for the ring

There is no published `f(n,q,eps)` for the ring — the paper writes that the
periodic case follows "by a similar strategy" and does not carry it out — so
stage 2 is **skipped rather than run against the open cell's form**. That
`beta` is derived from the chain's one-wall eigenspace and the ring's minimal
domain-wall configuration has two walls; that is the same fact as the exponent
4 against 2 in `predicted_period_lam1`. Substituting it would be the
same-connectivity-wrong-object error one level up from the layer rule.

---

## Weak and strong rows: `forms.py`, measured not derived

Code: `forms.py`, artifact
`reference/forms.json`, **28.0 s** . Route: dense exact `apply_cycle`
(`families/brickwork/cycle_driver.py`), full `2^n x 2^n` for the same-sign
sector (`n <= 12`) and a small batched candidate set (`O(2^n)` per layer, not
`O(4^n)`) for the mixed sector (`n` up to 16). No matrix-product route used here: the exact route reaches far enough at these `n`.

**Status: `[V]` throughout. Nothing here is a derived closed form.** Unlike
`graphs/cycle` (closed-form eigenvector) or the open chain (a published `f` to check ratios against), this family had neither when this was measured, so there is a risk of fitting before the asymptotic regime.

### Same-sign sector (`additive_weak`, `measurable_weak`)

Full dense route, `n = 4, 6, 8, 10, 12`, `q = 2, 3`. `T_last` is chosen
per-`(n,q)` to keep the raw (pre-rescale) signal near `1e-7`, well above the
roundoff floor `~2^n * eps_mach` — a **fixed** `T_last` formula (`12 + 4n`)
walked into the floor at `n = 10` (`ties_add = 1024`, i.e. every label tied:
pure noise, caught by a floor guard added after the fact, not before).

- **The additive argmax reproduces the wall class, checked ON the additive
  readout, not assumed from `relative_weak`'s.** `arg_add`
  ties exactly match `arg_rel`'s tie count `2^(n/2)` at `n = 6, 8, 10, 12`
  (`8, 16, 32, 64`), and the `n = 4` exception (`0101`/`1010`, ties `4`)
  reproduces on the additive readout too. This was not previously checked on
  this readout.
- **`R(n,q) = eps_add/eps_rel`** (same-sign):

  | n | 4 | 6 | 8 | 10 | 12 |
  |---|---|---|---|---|---|
  | `R`, q=2 | 0.529 | 0.962 | 0.608 | 0.425 | 0.369 |
  | `R`, q=3 | 0.780 | 0.685 | 0.381 | 0.318 | 0.257 |

  Falling with `n` past `n = 6` at both `q`; `n = 4, 6` are inside the elbow
  (the `n=4` tie set is the off-diagonal exception, and `n=6`'s wall class has
  only `2^3 = 8` ties — too few for the class-average behind `R` to have
  settled). **No power law is fitted** — `R sqrt(n)` is not flat over
  `n = 8..12` (`1.72, 1.34, 1.28` at q=2), so this is not a rerun of the open
  cell's `R sqrt(n) = k(q)` finding; it is a different, still-open shape.
  Verified range: `n = 4..12`, `q = 2, 3`, convergence `< 1e-4` (`< 5e-3` at
  `n = 4`, the documented exception).

### Mixed sector (`additive_strong`, `measurable_strong`, `relative_strong`)

Candidate set is ring-symmetric (module docstring in `forms.py`): a ring has
no distinguished position, so only the ARRANGEMENT of the few non-identity
sites can matter, never where they sit. Gated against the exact max over
**every** valid mixed row at `n = 6, 8, 10`, `q = 2, 3`: value agrees to
`< 8e-4` (the loosest point, `n=8, q=3, T=64`; most points `< 3e-7`).
**`candidate_hit` (exact label match) is `False` at several points and that is
not a gate failure** — the ring's translation symmetry ties every rotation of
the winning pattern, so a different rotation can report first; only the VALUE
is asserted, per the module's note.

**THE MIXED SECTOR WINS, AT EVERY `(n,q)` MEASURED, BY A MARGIN THAT GROWS
WITHOUT BOUND:**

| n | 6 | 8 | 10 | 12 |
|---|---|---|---|---|
| `A_add(mixed)/A_add(same)`, q=2 | 4.17 | 7.29 | 14.3 | 26.5 |
| `A_add(mixed)/A_add(same)`, q=3 | 7.41 | 32.1 | 119 | 546 |

so `additive_strong = additive_strong(mixed sector)` at every size measured,
same qualitative structure as `graphs/cycle`'s mixed sector dominating and as
the sibling open cell's `forms.py` docstring records for its own mixed sector
(**the two boundary conditions agree qualitatively** — this check passes).

**Argmax:** `1^(n-2) 0 0`-type labels (two adjacent non-identity sites, one
tied orbit of size `n` by rotation) at every `n` measured, both readouts
agreeing (`argmax_agrees = True`).

**The amplitude is exponential in `n`:** `ln(A_add mixed)/(n ln q)` runs
`0.529 -> 0.563` (q=2, n=6..16) and `0.544 -> 0.667` (q=3, n=6..16) — **rising
with `n` at both `q`, not yet flat.** The asymptotic regime has not been reached: the exact same shape `graphs/cycle`'s own mixed
amplitude showed (`A_mix n^3/q^n` non-monotone, elbow reaching `n = 512`) is
visible here in miniature over a ten-fold smaller range, and this cell's route
does not reach far enough to say whether it turns over.

### Why this settles log-vs-linear (the highest-value question), even though the amplitude exponent has not settled

The rate does **not** need the elbow to close. `lam_layer(n,q) =
[(p-r)cos(pi/n)]^2 -> (p-r)^2` — a **positive constant**, not `1 - O(1/n)`
the way `graphs/cycle`'s and `graphs/path`'s rates are. So even holding the
amplitude's exponent fixed at ANY value in the measured range `0.51..0.67`,
`T(n,eps) = [ln A(n) - ln eps]/ln(1/lambda_layer)` has `ln(1/lambda_layer)`
converged to `<4%` of its `n=infinity` value already by `n = 16`
(`cos^2(pi/16) = 0.962`), while `ln A(n)` is manifestly linear in `n` (an
exponential amplitude) at every point measured. **Geometrically local AND
parallel still gives LINEAR, not log** — the geometric-locality hypothesis is supported on this cell, by the mechanism "rate does not decay with `n`" that
distinguishes brickwork from `cycle`/`path`, not by "gates per layer."

**Gates per site** (`s = (n/2) T`, so `gates/site = T/2`), at `eps = 1e-2`:

| n | 6 | 8 | 10 | 12 | 14 | 16 |
|---|---|---|---|---|---|---|
| `additive_strong`, q=2 | 4.64 | 6.15 | 7.49 | 8.74 | 9.97 | 11.19 |
| `(gates/site)/n`, q=2 | 0.773 | 0.769 | 0.749 | 0.728 | 0.712 | 0.699 |
| `additive_strong`, q=3 | 3.13 | 4.07 | 4.98 | 5.88 | 6.79 | 7.70 |
| `(gates/site)/n`, q=3 | 0.521 | 0.509 | 0.498 | 0.490 | 0.485 | 0.481 |
| `relative_strong`, q=2 | 6.49 | 9.47 | 12.34 | 15.17 | 18.70 | 21.51 |
| `(gates/site)/n`, q=2 | 1.081 | 1.183 | 1.234 | 1.264 | 1.336 | 1.344 |

**`additive_strong` in gates per site: LINEAR, coefficient `~0.70 n` at q=2
and `~0.48 n` at q=3, drifting DOWN and not converged (verified `n=6..16`,
`q=2,3`, `eps=1e-2`).** Compare `graphs/cycle`'s `1.73 n` (q=2) and
`graphs/path`'s `3.47 n` — same order of magnitude, same shape, smaller
coefficient, consistent with brickwork's two-gates-per-layer parallelism
buying a roughly `2x` reduction relative to the one-gate-per-layer graph
cells. **`relative_strong`'s coefficient is LARGER and drifts UP** (`1.08 ->
1.34` at q=2) — expected, since `ln(A_rel/A_add)` grows linearly in `n`
(`slope ~0.65` at q=2, close to but not verified equal to `ln q = 0.693`; not
pinned down here) — so the two strong rows do **not** share one asymptotic
coefficient even though they share `lambda_1`, the same structure the open
cell's `forms.py` records (`A_rel/A_add = q^(n+4)/(2(q^4-1))` there, exactly).
No closed form is claimed for that ratio here — flagged as the open lead for
whoever takes the derivation further, not chased under the 120s cap.

`measurable_strong = additive_strong` exactly at `k=2` (`prop:meas`,
`shared.notions._measurable_from_additive`); not reapplied as a separate
computation.

### A note on the candidate set

The ring's mixed-sector candidate set is built from arrangements, not positions.
Translation symmetry ties every rotation of the winning pattern, so gates compare
values, not labels.

### Sizes reached

The dense full-`2^n x 2^n` route is fine to `n = 12` (`~6-20s` per `(n,q)`
depending on depth) and unusable at `n = 14` (still running past 120s on a
single `(n, T=20)` point, killed rather than timed precisely) — a much sharper
wall than `ensemble.routes()`'s own note suggested (`~2.9s at n=12`, no `n=14`
full-kernel number recorded at all, only `all_labels_cycle`'s `101s at n=14,
T=8` for a **different, cheaper** shape). The batched candidate-set route
(same `apply_cycle`, `O(2^n)` not `O(4^n)`) is what actually reaches `n = 16`
here and could reach `n = 20` (`~23s` for `T=60`, four columns, measured) with
a smaller candidate set or fewer points — not attempted, `n <= 16` was enough
to see the elbow without closing it.


---

# Earlier README text (archived)

Superseded: the current results are in `theory.tex` and `README.md`. The numbers
below may be out of date.

# Brickwork — periodic boundary

**Status:** Phase 0 + 0b green; Phase 1 complete to `n = 12` exactly (even `n`
only). A closed form for the spectral gap is `[V]` over a stated range, and so is
a dominant-label claim that **differs from the one for the open chain**. No Phase 2 approximation has been introduced.
**A matrix-product route now reaches `n = 40` in the default sweep** (`n = 48` in
~40 s) **and `eps = 1e-8`** — and there is still no published formula to check
it against, because there has never been one for this cell.
**All eight forms now have a measured (`[V]`, not derived) asymptotic shape** —
`forms.py`: the mixed sector wins `additive_strong`/`measurable_strong`/
`relative_strong` at every `(n,q)` measured, by a margin growing without bound
(`4x` to `546x` over `n = 6..12`), and its amplitude is exponential in `n`
while the per-layer rate does **not** decay with `n` (unlike `graphs/cycle` and
`graphs/path`), so `additive_strong` is **linear in `n`, not `log n`** —
`~0.70 n` gates/site at `q=2` and `~0.48 n` at `q=3` (`n = 6..16`, still
drifting down, not fully converged). `additive_weak`/`measurable_weak` inherit
the closed-form `anticoncentration`/`relative_weak` rate with a measured ratio
`R(n,q) = eps_add/eps_rel` (`0.26`–`0.96` over `n = 4..12`). See `working_notes.md`
(2026-09-02) for the full record and `reference/forms.json` for the data.
**Aliases elsewhere:** in an earlier implementation **bare `brickwork` is THIS cell** —
`periodic=True` is its default and `architectures()` calls it bare — while the
paper's 50-qubit figure is `brickwork/open_boundary`.
`registry.translate('brickwork')` refuses the bare name, and that refusal is
doing real work.

## Definition

Sites `0..n-1` on a ring, **`n` even**. Layers alternate with period two:

    even bonds   (0,1) (2,3) ... (n-2,n-1)
    odd  bonds   (1,2) (3,4) ... (n-3,n-2)  and  (0,n-1)

**Both layers are perfect matchings** — every site is busy at every depth, which
is the one structural difference from the open cell. Depth `T` is the ordered
alternating product, not a power. Layer rule: `alternating_disjoint`.

**Odd `n` is refused, deliberately.** A periodic brickwork layer pair is a proper
2-edge-colouring of `C_n`, which exists iff `n` is even. An earlier implementation's generator
silently returns the **open**-boundary layers at odd `n` — a different cell of
the grid under this cell's name. `layers()` raises. `n = 2` is refused too.

**Gates per layer:** exactly `n/2`, every layer, so `s = (n/2) T` — against
`(n-1)/2` on the open chain. Depths in this folder are in **layers**.

**Not `graphs/cycle`.** Same connectivity, different rule. From that cell's
Phase 0b, this family's layer word is its live wrong-rule corruption, caught at
`1.7e-1` to `6.1e-1`.

## What is known

- **Spectral gap, closed form, `[V]`:**
  `lambda_1(one period) = [(p - r) cos(pi/n)]^4` with `p - r = 2q/(q^2+1)`;
  equivalently `lambda_1(periodic, n) = lambda_1(open, n)^2` exactly. Agreement
  `<= 1.4e-15` at `q=2, n=4..12` and `<= 2.2e-16` at `q=3, n=4..8`.
  **Note the exponent: 4 here, 2 on the open chain, same `n` and `q`.**
- **The dominant label differs from the open chain's.** The argmax is an exactly tied set of
  `2^(n/2)` labels forming the **all-symmetric** even-bond wall class, of which
  the **all-zeros collision label** is a member. The entangled-boundaries label
  `[1 0 ... 0 1]` is beaten by a factor that grows to **16x** by `n=10`.
- **`anticoncentration = relative_weak` exactly** — ratio `1.000000000` at every
  depth of the `[1e-3, 1e-1]` window, `n=6,8,10,12`, `q=2`. The playbook records
  that the gap between those two notions *is* the dominant-label question; here
  there is none. `n = 4` is the exception (`0.1296`).
- **The shift automorphism, measured.** Rotating one site carries the even layer
  exactly onto the odd one: `|K_{t0=1} - P K_{t0=0} P^T| <= 5.6e-17`. At even
  depth the reversed word *is* the `t0=1` word, so any max-over-labels functional
  is unchanged under reversal — rows move by up to `4.0e-1`, notions by `0`.
  **That is a property of the functional, not of the ensemble:** `A1` is false at
  even depth here too.
- **The two parity blocks are NOT isospectral** (`1.0e-1 .. 4.9e-2` at
  `n=4..12`), unlike the open cell and unlike `graphs/path`; the even block
  dominates. The **odd** block's top mode is **exactly two-fold degenerate**.
- **No legal truncation rank**, same as the open cell: `g_out(1)` decays like
  `n^-2`, with roughly twice the coefficient.
- **The `lambda_1` closed form is confirmed from a curve, not an eigensolve.**
  The measured per-PERIOD local rate `eps(T+2)/eps(T)` over the window
  `[1e-6, 1e-2]` matches `[(p-r)cos(pi/n)]^4` to six digits at `n = 4..12` and
  to `1e-3` at `n = 40` — the residual being the subdominant band, which closes
  like `n^-2`, not yet resolved at the depths that window covers. The open cell
  shows the same pattern against its own exponent-2 form.
- **And at `q = 3`, where the closed form was `[V]` only for `n = 4, 6, 8`.**
  The same comparison at `q = 3`, `n = 14..40`, agrees to `8e-5 .. 8e-4` — a
  five-fold extension of the verified range, by a route that shares no code with
  the eigensolve that established it. `[(p-r)cos(pi/n)]^4` is not a `q = 2`
  coincidence.
- **The shift automorphism, from a third direction.** Starting the alternating
  word on the odd half-layer instead of the even one moves the deviation VECTOR
  by `8.1e-2` and the label-blind diagonal readout by `8.9e-16` — on the open
  chain the same corruption moves the diagonal by `15.0`. That is
  `strong_notions_rescued_by_shift` and `phase0.stage_shift` measured a third
  way, and the left-hand number is the half that is easy to forget: **the ring's
  rows do move.**
- **The all-zeros leader reconfirmed exhaustively at `n = 6, 8, 10` — and NOT at
  `n = 4`.** At `n = 4` the max is attained by `0101`/`1010` and the all-zeros
  label sits at ratio `0.1296`, at every depth including `T >= 4`. The claim's
  exceptions list already says the two cells agree at `n = 4` and the contrast
  starts at `n = 6`; `LABEL_CLAIM['verified_n']` now reads `(6, 10)` to match its own
  exceptions list (it read `(4, 10)` until 2026-11-07).
- **The open cell's free-fermion product spectrum does NOT transfer.** That cell's
  whole nonzero block spectrum is exactly `{ prod_{j in S} mu_j^2 }` over subsets
  of `{1..floor(n/2)}`, multiplicity one. Here that form fails, and so do the two
  natural ring variants (`mu_j^4` products; momenta `2j pi/n`): the distinct
  counts are too small and **the multiplicities are not all 1** (2s and 4s, as a
  `+k`/`-k` degeneracy should give). `lambda_1 = mu_1^4` is unaffected and stands.
  The measured multisets are in `working_notes.md` for whoever takes it up; only
  `lambda_1` is claimed in `theory.tex`, deliberately.
- **The mixed sector wins the strong max at every `(n,q)` measured, by a
  margin growing without bound** (`A_add(mixed)/A_add(same)`: `4.2x, 7.3x,
  14x, 27x` at `q=2, n=6..12`; `7.4x, 32x, 119x, 546x` at `q=3`). Argmax is a
  two-adjacent-non-identity-site orbit (size `n`, by rotation), both readouts
  agreeing. `[V]`, gated against the exact max over every valid mixed row at
  `n = 6, 8, 10` (value agreement `<8e-4`, worst point).
- **`additive_strong`/`measurable_strong` is LINEAR in `n`, not `log n` — the
  brief's geometric-locality hypothesis holds here too, and for a mechanism
  specific to this cell.** The rate `lambda_layer -> (p-r)^2`, a **positive
  constant**, unlike `graphs/cycle`/`graphs/path` where the rate itself decays
  like `1/n`; the mixed amplitude is exponential in `n` at every point
  measured (its exponent is still drifting, `0.53 -> 0.63` at `q=2`,
  `n=6..16`, not yet flat — `PATTERN 11`'s regime check does not close here).
  Because the rate's convergence and the amplitude's are independent, the
  shape question (linear vs log) is settled without the exponent settling.
  **Gates/site `[V]`, `n=6..16`, `eps=1e-2`, not fully converged:**
  `~0.70 n` at `q=2` (drifting down from `0.77` to `0.70`), `~0.48 n` at
  `q=3`. `relative_strong`'s coefficient is larger and drifts the OTHER way
  (`1.08 -> 1.34` at `q=2`) because `ln(A_rel/A_add)` grows roughly linearly
  in `n` (slope `~0.65` at `q=2`, near but not confirmed equal to `ln 2`) —
  the two strong rows do not share one asymptotic coefficient despite sharing
  `lambda_1`, matching the structure the open cell's `forms.py` derives in
  closed form for its own mixed sector.
- **`additive_weak`/`measurable_weak`: the additive argmax reproduces the
  wall class, checked on the additive readout itself** (tie counts match
  `relative_weak`'s `2^(n/2)` at `n=6,8,10,12`, and the `n=4` exception too).
  `R(n,q) = eps_add/eps_rel` (same-sign) is `0.37, 0.43, 0.61, 0.96` (q=2) and
  `0.26, 0.32, 0.38, 0.68` (q=3) at `n=12,10,8,6` — falling with `n` past
  `n=6`, no power law fitted (`R sqrt(n)` is not flat, unlike the open cell's
  own same-sign ratio).

Details, ranges and exceptions are in `theory.tex`; the raw record — including
the full `forms.py` writeup, 2026-09-02 — is in `working_notes.md`.

## Files

- `ensemble.py` — the layer cycle, the even-`n` guard, the depth-parity
  predicates, the shift-rescue predicate kept separate from `a1_holds`, the
  closed form and the dominant-label claim.
- `phase0.py` — the Phase 0 gate (including a memory-lean one-row `q=3` rung),
  `stage_shift`, and Phase 0b. Writes `reference/phase0.json`.
- `phase1.py` — a thin driver on `families/brickwork/{curves,_phase1_driver}.py`.
  Writes `reference/phase1.json`.
- `tn_phase.py` — the matrix-product route: the gate, the corruptions, the
  `eps_diag` curves to `n = 40`, the `q = 3` rate check and a
  truncation-tolerance convergence check. **The `f` stage is skipped** — there
  is no published `f` for this cell and the open cell's is not reused, because
  its `beta` comes from the chain's one-wall eigenspace and the ring's minimal
  configuration has two walls. Writes `results/tn.json`. 46 s.
- `tn_leader.py` — the exhaustive max over all `2^n` labels. Writes
  `results/tn_leader.json`. 56 s.
- `forms.py` — the five open cells: same-sign amplitude/ratio (exact dense
  route, `n<=12`) and mixed-sector amplitude (batched dense route gated
  against the exact max, `n<=16`) for `additive_weak`, `measurable_weak`,
  `additive_strong`, `measurable_strong`, `relative_strong`. `[V]` throughout,
  nothing derived. Writes `reference/forms.json`. 28 s.
- `theory.tex` — the asymptotic formulas: the `q=2` large-`n` summary table and
  the same rows written out at arbitrary `q`.
- `theory_working_notes.tex` — the previous `theory.tex`, kept in full: the
  derivations, structural facts, assumptions, open questions and refuted list
  that the two sections above are drawn from.
- `optimizations.md`, `working_notes.md`, `auditor_suggestions.md`.

## How to run

    python families/brickwork/periodic_boundary/phase0.py   # ~53 s
    python families/brickwork/periodic_boundary/phase1.py   # ~44 s, n=4,6,8,10,12
    python families/brickwork/periodic_boundary/tn_phase.py  # 46 s, n=4..40
    python families/brickwork/periodic_boundary/tn_leader.py # 56 s, n=4,6,8,10
    python families/brickwork/periodic_boundary/forms.py     # 28 s

## Notes

**The ring is the EXPENSIVE cell for a tensor network, and for a structural
reason.** An MPS cut of a ring is TWO cuts of the physical system, so the ring
pays for both arcs. Its bond keeps growing where the chain's saturates — 32 at
`n=16`, 109 at `n=24`, 239 at `n=40`, against a flat 37 for the chain at any
`n` — and cost is roughly cubic in it. That is why this sweep stops near `n=40`
and the open one reaches `n=128`. It is the same wrap bond behind the
`2^(n/2)` reduction applying after every layer here, the parity blocks not being
isospectral, the exponent 4 rather than 2, and the leader label: **four
open/periodic differences, one cause.**

**This cell is the control for the open cell.** Three of the four `PATTERN.md`
defects the open chain exposes — the per-layer local-rate sawtooth, the
`eps_r/Err` flatness failure, and the depth-to-reach interpolation bias — are
**absent here**, exactly `0` in the third case. They are open-boundary effects
caused by the two half-layers having different gate counts, not brickwork
effects. The fourth (§1.2's three-slope test) is present in both and is *sharper*
here: the structural prediction lands within 0.2%.

**The even-`n` restriction costs a real thing:** there is no cheap `n=3` or
`n=5` rung for the definitions oracle, so the `q=3` Phase 0 gate runs on one row
at `n=4` rather than on all rows at `n=3`. Recorded in `routes()`.
