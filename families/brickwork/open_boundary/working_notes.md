# Working notes — Brickwork — open boundary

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

## 2026-08-30 — Iggy Implementer (brickwork) — the driver, and Phase 0/0b green

### What was built

- `families/brickwork/cycle_driver.py` — `apply_cycle(S, layer_cycle, q, sector,
  depth, t0=0, ...)`, plus `averaged_layer` (the corruption) and
  `period_layer_cycle`. **STAGING LOCATION.** It is proposed for
  `shared/kernels.py` beside `apply_layer`; it sits under `families/brickwork/`
  because both my cells need it and `CONVENTIONS.md` §9 forbids duplicated
  infrastructure. Header carries the promotion checklist.
- `families/brickwork/open_boundary/ensemble.py`,
  `families/brickwork/periodic_boundary/ensemble.py`.
- Both cells added to `shared.registry.ACTIVE` (my registry entry).
  `LAYER_RULE_APPLIERS['alternating_disjoint']` left at `None` deliberately:
  that key means *a shared applier is wired*, and none is yet.
- `families/brickwork/open_boundary/phase0.py` — **PASSED, 36.6 s**, record at
  `reference/phase0.json`. Predicted 19.3 s, actual 36.6 s (1.90x; the cost
  model is calibrated off `graphs/path`, whose oracle layer is 1 gate against
  brickwork's `~n/2`, so the miss is in the expected direction).

### Phase 0: the gate

Production (`apply_cycle` on `shared.kernels.apply_layer`) against the
independent construction (`tests/test_independent_kernel.py`'s invariant-theory
twirl on the full `q^(4n)` two-copy operator), driven around the same cycle.
Worst `|dK|_max` over all depths and both sectors:

| n, q | worst | tol |
|---|---|---|
| 3, 2 | 2.8e-16 | 1.1e-13 |
| 4, 2 | 5.6e-16 | 2.3e-13 |
| 3, 3 | 7.3e-15 | 1.1e-13 |
| 5, 2 | 3.3e-16 | 4.5e-13 |

Depths 1–3 (both parities). `[V]`.

### The defining property, measured rather than asserted

Upstream pins `assert not np.allclose(K_even @ K_odd, avg @ avg)`. A `not
allclose` passes on any difference at all, so I recorded the margin instead
(`stage_alternation`), q=2:

| n | sector | `\|K_e K_o - avg^2\|` | on the DIAGONAL | `\|[K_e, K_o]\|` |
|---|---|---|---|---|
| 4 | same | 3.24e-1 | 1.75e-1 | 6.48e-1 |
| 4 | mixed | 2.70e-1 | 2.40e-1 | 4.80e-1 |
| 6 | same | 3.35e-1 | 1.68e-1 | 5.83e-1 |
| 6 | mixed | 2.70e-1 | 2.40e-1 | 4.80e-1 |
| 8 | same | 3.00e-1 | 1.59e-1 | 4.78e-1 |
| 8 | mixed | 2.70e-1 | 2.40e-1 | 4.80e-1 |

The mixed-sector numbers are **exactly constant in n** (2.70e-1 / 2.40e-1 /
4.80e-1 at n=4,6,8) while the same-sign ones move. Not chased; recorded.

Also asserted and green: `spec(K_e K_o) = spec(K_o K_e)` to 1.8e-15 (they are
conjugate). That is what licenses reporting **one** period gap for the family
even though the period *kernel* depends on the starting phase.

### A6 IS FALSE AT EVEN DEPTH — measured here on 4 (n, q) points and both sectors

Detailed balance of `K^(T)` itself, within each closed class's stationary
measure, `max |pi_b K(b,a) - pi_a K(a,b)|`:

| n, q | sector | T=3 (odd) | T=4 (even) | `shared.kernels.reversibility_residual` |
|---|---|---|---|---|
| 3, 2 | same | 1e-17 | **1.03e-2** | 3e-17 |
| 3, 2 | mixed | 1e-17 | **3.66e-3** | 0.0 |
| 4, 2 | same | 1e-17 | **1.30e-2** | 3e-17 |
| 4, 2 | mixed | 1e-17 | **3.25e-3** | 0.0 |
| 3, 3 | same | 0.0 | **4.15e-3** | 0.0 |
| 3, 3 | mixed | 0.0 | **7.12e-4** | 0.0 |
| 5, 2 | same | 1e-17 | **9.41e-3** | 3e-17 |
| 5, 2 | mixed | 0.0 | **1.74e-3** | 0.0 |

**Independent confirmation of audit F21, and a stronger one than the recorded
instance.** `shared.kernels.reversibility_residual` takes `(q, sector, parity)`
— no `n`, no layer word, no depth — so it returns `3e-17` and passes at every
row of that table, including the eight where the property it is named for is
false by 1e-2. The recorded instance was one point (n=4 q=2 open, depth 2,
3.3e-2); this is eight points spanning two `q` and three `n`, and the residual
is `O(1e-2)` to `O(1e-4)` throughout while the shared check is flat at machine
epsilon. Nothing that consumes `assert_reversible` can distinguish this family's
odd depths from its even ones.

### The diagonal collapse IS numerically exact at even depth, where it is unlicensed

`PATTERN.md` §0.2's rider, confirmed at n=4, q=2, same-sign, T=1..8:
`max_{b,a} |K^T(b,a)/pi_b(a) - 1|` equals its diagonal restriction **exactly**
(agreement to 1e-12 relative) at every depth of both parities — including
T=2,4,6,8 where `A1''` and `A6` both fail.

The new number is the **argmax tie count**, which does depend on parity:
**16 ties at odd depth, 8 at even depth** (out of 256 pairs), at every depth
checked. So the max is attained by a diagonal/off-diagonal tie at odd depth and
by a strictly smaller tie set at even depth. A collapse argmax quoted without
its tie count would report index order here.

### The A1 failure reproduced from the other side

`additive_weak` at n=4, q=2, T=2 comes out **0.8235294117647058**. That is
exactly the `eps_a = 0.8235` recorded in `PATTERN.md` §C as *one of the two
orientation-word values* for `brickwork/open_boundary` at n=4 depth 2 (the other
is 1.2706). So the sector-reduced route returns the **smaller** of the two —
independent confirmation, from a route that knows nothing about orientation
words, that the under-report is real and is in the certificate-manufacturing
direction. `ensemble.a1_holds(T)` is `False` at even T and
`notions_at_depth(..., sector_collapse_licensed=False)` **withholds**
`additive_strong`, `measurable_strong`, `relative_strong` and
`spectral_gap_strong` at T=2,4,6,8 rather than returning them wrong.

### Phase 0b teeth — four corruptions, and the playbook's named one is LIVE here

Margins as `full / diagonal`, q=2, over sectors and T=1..4. `n=4` is against the
independent oracle; `n=6,8` against the already-gated production route.

| corruption | full | diagonal |
|---|---|---|
| `averaged_layers_power` (upstream's pinned error) | 1.8e-1 .. 4.8e-1 | **1.2e-1 .. 4.8e-1 — CAUGHT** |
| `transposed_applier` | 1.8e-1 .. 8.0e-1 | **0.0 .. 5.6e-16 — MISSED, always** |
| `wrong_cycle_phase` (`t0=1`) | 1.5e-1 .. 9.6e-1 | 4.3e-2 .. 9.6e-1 at ODD T; **0.0 at EVEN T** |
| `edge_averaged_same_edges` (= `graphs/path`) | 2.7e-1 .. 7.3e-1 | 2.7e-1 .. 7.3e-1 |
| `stationary_measure_as_haar_reference` | 3.0e-1 same / 1.0 mixed | rank 1, want 2 |

Three findings in that table.

1. **PLAN-D7, from the other side of the boundary.** `PATTERN.md` Phase 0b's
   *named* corruption — an edge-averaged mixture over the same edges — was found
   inert on four of seven cells because it is those families' own rule. **On
   brickwork it is live**, caught at 2.7e-1..7.3e-1 on both the full kernel and
   the diagonal, because edge-averaging these edges is `graphs/path`: a
   different cell of the grid on the same connectivity. So the general form
   ("the layer rule from a different cell on the same connectivity") is
   confirmed a fifth time, and brickwork is the cell where the specific
   instance happens to be the right one.
2. **The transposed applier is invisible to the diagonal here too** — 0.0 to
   5.6e-16 at every n, both sectors, every depth. Fifth family, same conclusion.
3. **NEW, and brickwork-only: a diagonal readout cannot see the CYCLE PHASE at
   even depth.** `wrong_cycle_phase` moves the full kernel by 1.5e-1..6.5e-1 at
   even T and the diagonal by **exactly 0.0 to 5.6e-17**. At odd T the diagonal
   does see it (4.3e-2..9.6e-1). No other family can express this corruption —
   a length-1 cycle has one phase — and it is a second, independent instance of
   §0.6 item 1's mechanism: at even depth the two phase-shifted words are
   `(K_e K_o)^{T/2}` and `(K_o K_e)^{T/2}`, which are conjugate, and their
   diagonals coincide to machine epsilon. **Verified range: n = 4, 6, 8; q = 2;
   T = 2, 4; both sectors.**

Guards fed the input they exist to refuse, all FIRED: `apply_cycle` on a bare
gate set; `apply_cycle` on `[even, odd]` gate sets read as a cycle;
`layers(1)`.

### Spectral gap of the PERIOD operator (recorded, not yet Phase 2 work)

`subdominant_modulus` of the two-layer period, q=2: **0.16 at n=3, 0.32 at n=4,
0.4189 at n=5**; q=3: 0.09 at n=3. Same and mixed sectors agree to 1.7e-16 at
every point — **G2's sector similarity confirmed on a fifth family**, and note
the gap is read off the PERIOD, not off `K^T`, which would have returned
`lambda_1^T`.

### Dominant label at n=4 — measured, with its tie count

`arg_relative_same = 5` with **4 ties** at every depth T=1..8. Label 5 = `0101`;
the tie set is the four weight-2 labels `{0101, 0110, 1001, 1010}`, and **`1001`
is the paper's entangled-boundaries label `[1 0 ... 0 1]`**. So at n=4 the
published leader is tied-optimal, not uniquely optimal, and `best_row` returns
the lowest index among the ties. A bare argmax here would have reported `0101`
as the finding, which is index order. Not yet a claim — n=4 only.

## 2026-08-30 — Iggy Implementer (brickwork) — Phase 1, and a closed form for the gap

`families/brickwork/open_boundary/phase1.py` (a thin driver on
`families/brickwork/curves.py` + `_phase1_driver.py`, both shared with the
periodic cell and both STAGING locations for the same reason `cycle_driver.py`
is). Ran `n = 4..12`, q=2, same-sign, in **81 s**. Record at
`reference/phase1.json`, which carries the full per-depth curves.

Depths are in **LAYERS** everywhere. Gates per layer: `floor(n/2)` even,
`floor((n-1)/2)` odd, mean `(n-1)/2`. Multiply by that for the paper's `s`.

### THE HEADLINE: a closed form for the same-sign spectral gap

    lambda_1(one period = 2 layers)  =  [ (p - r) cos(pi/n) ]^2
                                     =  [ (2q/(q^2+1)) cos(pi/n) ]^2

with `(p, r) = shared.kernels.gate_weights(q)`, i.e. `p - r = 2c` with
`c = q/(q^2+1)` — `0.8` at q=2, `0.6` at q=3.

**Status `[V]`, verified numerically, NOT derived.** Absolute agreement with the
dense in-class eigensolve:

| n | 4 | 5 | 6 | 7 | 8 | 9 | 10 | 11 | 12 |
|---|---|---|---|---|---|---|---|---|---|
| `lambda_1` | .320000000000 | .418885438200 | .480000000000 | .519516736595 | .546274169980 | .565134221798 | .578885438200 | .589201130506 | .597128129211 |
| `\|closed form − measured\|` | 1.1e-16 | 5.6e-16 | 4.4e-16 | 1.2e-15 | 1.1e-15 | 7.8e-16 | 1.0e-15 | 1.1e-15 | 1.2e-15 |

and at **q = 3**, `n = 3, 4, 5, 6, 7`: agreement `<= 4.6e-16`. Within each parity
block of `|b|` separately, and **the two blocks are isospectral to 5.7e-15**
over the whole range, so the max over closed classes is the same number.

**The whole top band appears to be `mu_j^2 = [(p-r) cos(j pi/n)]^2`.** `j = 2`
matches `lambda_2` to `<= 2.9e-15` at n = 5..12. `j = 3` matches `lambda_3` at
n = 11, 12 only; below that a **two-wall state intrudes**, and it is a product:
at n = 12, `lambda_4 = 0.286621502` against `lambda_1 * lambda_2 =
0.597128129 * 0.480000000 = 0.286621502` (agreement 1e-15). So the spectrum
looks free-fermionic — products over distinct band members.

**Conjectured mechanism** (offered to the Theorist, used nowhere): `p - r` is
the single-gate wall-survival factor, `cos(pi/n)` is a free-particle band
factor, and the exponent counts wall–gate crossings per period. On the open
chain **one** wall terminates on the boundary and crosses one gate in each of
the two layers: exponent 2. On the ring the minimal configuration has **two**
walls: exponent 4. That single sentence predicts the measured relation
`lambda_1(periodic, n) = lambda_1(open, n)^2` and predicts that the open cell's
leader is a boundary label while the periodic cell's is not — both of which are
separately measured true.

### §2.4: mechanism (i) IS present, but not in the form PATTERN predicts

PATTERN §2.4 predicts a continuous top-of-spectrum for `graphs/path`,
`graphs/cycle` and both brickwork cells, from the connectivity. Half right here,
and the half that is wrong is the half a reader would carry:

- **`1 - lambda_1` does NOT decay.** It converges to a positive constant:
  `1 - lambda_1 -> 1 - (p-r)^2 = 0.36` at q=2. So the relaxation rate is `O(1)`
  and depth-to-reach is not diffusive. On `graphs/path` `1 - lambda_1` is
  `O(1/n)`. **Same connectivity, different layer rule, qualitatively different
  answer.**
- **`g_out(1) = 1 - lambda_2/lambda_1` DOES decay, like `n^-2`:**

  | n | 4 | 5 | 6 | 7 | 8 | 9 | 10 | 11 | 12 |
  |---|---|---|---|---|---|---|---|---|---|
  | `g_out(1)` | 1.000 | 0.854 | 0.667 | 0.521 | 0.414 | 0.335 | 0.276 | 0.231 | 0.196 |
  | `n^2 g_out` | 16.0 | 21.3 | 24.0 | 25.5 | 26.5 | 27.2 | 27.6 | 28.0 | 28.3 |

  From the closed form, `g_out(1) = 1 - cos^2(2 pi/n)/cos^2(pi/n) -> 3 pi^2/n^2
  = 29.608/n^2`, and `n^2 g_out` is climbing to it monotonically.

**PATTERN quotes `graphs/path`'s `g_out(1) ~ 3 pi^2 c/(n^2 (n-1))`. Ours is
`3 pi^2 / n^2` — the SAME numerator, one fewer power of `n`.** The missing
`1/(n-1)` is exactly the path's gates-per-layer factor: it applies one gate per
layer out of `n-1` edges, we apply the whole half-layer. So the two cells on
this connectivity have **the same dispersion relation, differing only by the
layer rule's gate count** — which is §0.7's normalisation factor showing up as
the whole of the difference. Worth someone checking from the path side.

**Verdict for §2.4: no legal truncation rank.** `g_out(1)` decays, the handover
depth `ln(R/eta)/ln(lambda_1/lambda_2)` grows like `n^2`, and the depth-to-reach
grows like `ln n`. That is §0.3's third case (polynomially tight continuum) in
polynomial rather than exponential form — but reached with an `O(1)` gap, which
PATTERN's third-case row does not describe. **§2.5–§2.7's "amplitude x
lambda^T" shape is not licensed here and I did not fit one.**

### PATTERN gaps this family exposes, with numbers

**(a) The local-rate diagnostic (§2.4) is unusable per layer.** Measured spread
of `rho(T) = eps(T+1)/eps(T)` over the `[1e-3, 1e-1]` window against the
per-period `eps(T+2)/eps(T)`:

| n | 4 | 6 | 8 | 10 | 12 | (odd n: 5, 7, 9, 11) |
|---|---|---|---|---|---|---|
| per LAYER spread | 4.9e-1 | 2.8e-1 | 1.8e-1 | 1.2e-1 | 9.4e-2 | 3.1e-5 .. 4.1e-3 |
| per PERIOD spread | 2.0e-13 | 2.4e-5 | 4.4e-4 | 1.2e-3 | 3.2e-3 | 1.2e-5 .. 3.0e-3 |

The per-layer rate oscillates with period 2 while the mode is perfectly
isolated — **neither of §2.4's two branches**, and the available misreading is
"elevated and descending", i.e. an unresolved cluster. The fix is one word:
take the local rate per **period**. Note the sawtooth is present at **even `n`
only** — at odd `n` both half-layers have `(n-1)/2` gates and the curve is a
clean geometric.

**(b) §0.7's self-check 2 (`eps_r/Err` flat in `T`) fails here, and its stated
failure branch is the wrong one.** §0.7 calls it "the sharpest of the three"
because "a mis-set depth unit tilts it and nothing else does". Measured relative
spread over the window: `4.3e-1` (n=4), `2.1e-1` (n=6), `1.4e-1` (n=8),
`8.2e-2` (n=10), `8.9e-2` (n=12) — and **restricted to a single depth parity:
`1.2e-16`, `4.5e-5`, `9.4e-4`, `2.8e-3`, `1.1e-2`**. So something other than
the depth unit tilts it, the depth unit is correct, and a reader following the
stated branch would go and "fix" a convention that is right — which is the exact
hazard §0.7's own closing paragraph warns about, arriving through §0.7 itself.

**(c) §1.2's three-slope test fails, and neither of its two diagnoses is the
reason.** Slopes `dT/d ln n` over n=8..12: **6.360, 9.489, 12.168** for
eps = 1e-1, 1e-2, 1e-3 — a 62% spread. Not "a normalization error" (the §0.7
self-check passes once de-sawtoothed) and not simply "not asymptotic yet". It is
**structural**: `lambda_1` is still climbing towards its limit, and
`T_reach = C(n) + ln(1/eps)/|ln lambda_layer(n)|`, so consecutive slopes must
differ by `ln(10) d/dln n [1/|ln lambda_layer|]`, the SAME increment for both
gaps. Measured increments **3.129 and 2.679** against a prediction of **2.783**
computed from the spectra alone. The periodic cell, whose `n` grid is cleaner,
nails it: **1.6251 and 1.6281 against 1.6283**. So the three slopes will agree
only once `lambda_1` has settled, which the closed form says is at `n = infinity`
like `n^-2`. §1.2 has no branch for "lambda_1 is still moving with n" and it is
the branch this family needs.

**(d) Depth-to-reach carries a sawtooth bias, and it is not negligible against
the residuals PATTERN calibrates on.** Straight `ln eps` interpolation across a
parity boundary versus the same-parity subsequence, in layers:
**0.67–0.71 (n=4), 0.31–0.50 (n=6), 0.04–0.26 (n=8), 0.07–0.26 (n=10),
0.05–0.23 (n=12)**; `~0` at odd `n`. PATTERN's calibration family quotes
residuals of `-0.004` and `+1.2` layers, so a `0.7`-layer interpolation bias is
in the same currency and would be read as a modelling residual.

### The dominant label — the paper's claim CONFIRMED, and sharpened

`PATTERN.md` §2.1/§2.2. Measured exhaustively over all `2^n` labels, per depth,
n = 4..12, T = 4..20, q = 2:

- The argmax is attained by an **exactly tied set of `2^floor(n/2)` labels**, at
  every `n` and every depth checked, without exception.
- The tie set is **exactly one class of the even-bond wall statistic**
  (`curves.wall_class`): first and last even bonds **antisymmetric**, every
  interior even bond **symmetric**. One class, every time.
- **The paper's entangled-boundaries label `[1 0 ... 0 1]` attains the max
  exactly — ratio `1.000000` at every `n = 4..12` across the entire
  `[1e-3, 1e-1]` window.** Its "antisymmetric at the endpoints, symmetric in the
  bulk" description is precisely the wall class above, so the paper's words are
  right and its representative is one member of a `2^floor(n/2)`-fold tie.
- The tie set is **one wall class**, which is the same `2^(n/2)` object the
  Archivist's square-root state-space reduction is built on. The degeneracy and
  the reduction are the same fact.
- **The all-zeros collision label does NOT attain it** — ratio
  `anticoncentration / relative_weak` over the window: `0.093–0.130` (n=4),
  `0.235–0.280` (n=6), `0.387–0.432` (n=8), `0.516–0.557` (n=10),
  `0.614–0.652` (n=12). Climbing towards 1 but not there. **So on this cell
  §B's gap between `anticoncentration` and `relative_weak` is real and is
  roughly a factor `1.5` at `n = 12`.** (On the periodic cell it is exactly
  zero from n=6 — see that cell's notes. Same family, opposite answer.)
- **Kind of claim: CURVE claim, not amplitude claim.** No amplitude claim is
  recorded and none should be quoted. Recorded as `ensemble.LABEL_CLAIM` with
  its exceptions list populated.

### Diagonal collapse and the floor

`max_{b,a} |K^T(b,a)/pi_b(a) - 1|` equals its diagonal restriction **exactly at
every depth of both parities and every n = 4..12** — including the even depths
where `A1''` and `A6` both fail and it is unlicensed. Confirms §0.2's rider on a
much wider range than the rider was stated on. Note this is the GLOBAL statement
(max over `b`); it does **not** hold row by row — row 0's `pair` exceeds its
`|diag|`, which is why the anticoncentration ratios above are not the
`zeros_over_max` column in the JSON. Checked rather than inferred.

Floor probe at n=6: `eps_r` drops below `2^n eps_mach = 1.4e-14` at **depth 92**;
per-period ratio spread is `1.5e-6` above the floor and **0.48 below it**. So
the floor is ragged, i.e. genuine roundoff and not a surviving stationary
component (§0.6 item 6's "a too-clean plateau is a symptom"). The whole
`[1e-3, 1e-1]` window sits 11 orders above it.

## 2026-08-30 (later) — Iggy Implementer — closing the Theorist's two gaps

Two things were asked for and both are done. `families/brickwork/open_boundary/
spectrum.py`, **36 s**, record at `reference/spectrum.json`, assertions in the
file rather than prints.

### 1. THE q=3 GAP IS CLOSED, and the result got much stronger in the process

The earlier entry recorded `lambda_4 = lambda_1 * lambda_2` at **n=12, q=2
only** — one data point, at the one `q` where `p - r = 4/5` collides with other
expressions in the gate weights. That is exactly the coincidence that cost this
project a published exponent, and the Theorist was right to refuse the result
until `q=3` sat beside it.

**The corrected and verified statement.** With
`mu_j = (p - r) cos(j pi / n) = 2c cos(j pi / n)`, the **nonzero** spectrum of
one parity block of the period operator is exactly

    { prod_{j in S} mu_j^2  :  S subset {1, ..., floor(n/2)} },   each mult ONE,

and every remaining eigenvalue of the block is `0`. **Whole-multiset match, both
parity blocks, q = 2 AND q = 3, n = 4..12**, max difference:

| q | n=4 | 5 | 6 | 7 | 8 | 9 | 10 | 11 | 12 |
|---|---|---|---|---|---|---|---|---|---|
| 2 | 1.1e-15 | 1.7e-14 | 7.8e-16 | 2.7e-13 | 5.0e-13 | 4.9e-13 | 4.0e-13 | 4.9e-13 | 4.9e-13 |
| 3 | 1.3e-15 | 4.9e-13 | 8.9e-16 | 4.4e-13 | 4.4e-13 | 4.7e-13 | 5.0e-13 | 4.9e-13 | 4.4e-13 |

Every measured multiplicity confirmed to be 1. Block dimension 2048 at n=12.
Claim `cl:gap` is the `S = {1}` case.

**THE MOMENTA RUN TO `floor(n/2)`, NOT TO `n-1`, and my first try got that
wrong in the most dangerous possible way.** Running `j` to `n-1` — copying
`graphs/path`'s range — gives `2^(n-1)` subsets against a `2^(n-1)`-dimensional
block, so the **cardinality matches exactly** and the top eigenvalue matches
exactly, and the multiset disagrees by `0.3`. A top-few comparison would have
passed it. The right range is the halved Brillouin zone of a two-site unit cell.
**This is why the check in `spectrum.py` is a whole-multiset comparison**, and
it is a concrete instance of the standing rule that a check which can only be
satisfied one way is worth more than one that is satisfied by a family of
objects.

### 2. THE DISCRIMINATING TEST, and what it does and does not settle

`stage_exponent` puts every competing reading of the layer word against the
measured `lambda_1` at q=2,3 and n=8,10,12, with residuals:

| reading | E | residual on `lambda_1` | |
|---|---|---|---|
| **twice the wall number** | 2 | `<= 1.2e-15` | **survives** |
| **layers per period** | 2 | `<= 1.2e-15` | **survives** |
| the wall number | 1 | 1.8e-1 .. 2.5e-1 | rejected |
| covering layers per period | 1 | 1.8e-1 .. 2.5e-1 | rejected |
| gates per layer | `floor(n/2)` | 2.1e-1 .. 3.8e-1 | rejected |
| gates per period | `n-1` | 2.9e-1 .. 5.4e-1 | rejected |

**Two readings survive, and this cell's `lambda_1` alone cannot separate them.**
That is the honest state and it is recorded as such. What separates them:

- **The product structure.** "Layers per period" predicts every eigenvalue is a
  single `mu_j^2` and **no products at all**. The multiset match tests the rule
  `E = 2|S|` at `|S| = 0, 1, ..., floor(n/2)` **simultaneously** — six wall
  numbers at n=12, two values of `q`, both parity blocks — and rejects it
  directly. That is the answer to "a rule fitted to two points predicting those
  two points is not a mechanism": it is now a rule tested at six wall numbers
  per instance, and a *product* structure is hard to get by accident in a way a
  cosine is not.
- **Secondarily**, the periodic cell's `E = 4` on the same `lambda_1`.

**What is NOT established, so it is not over-read later:** the exponent *rule*
`E = 2|S|` is `[V]` on this cell and the *value* `E = 4` is `[V]` on the
periodic cell. The *mechanism* — a wall crosses one gate per layer because
hopping off an even bond lands it on an odd one, so one wall costs `2` per
period and a ring's minimal two walls cost `4` — is a story consistent with
both and is `[C]`. It is not derived and nothing in `theory.tex` uses it.

### 3. A correction to an earlier entry in this file

The 2026-08-30 Phase 1 entry says *"`j = 3` matches `lambda_3` at n=11,12 only:
below that a two-wall state is larger and intrudes"*. The word "intrudes" is
wrong and so is the framing. Nothing intrudes: the band members and the products
are all in the spectrum at every `n`, and the **ordering is simply not by `j`**.
At n=8 the third largest eigenvalue is `mu_1^2 mu_2^2`, which is a genuine
two-wall state and not an interloper. Corrected in `theory.tex`.

---

## 2026-08-30 — the matrix-product route

### What was built

- `families/brickwork/tn.py` — a self-contained MPS/TEBD engine on the `2^n`
  label space, in the Hadamard basis. **STAGING LOCATION**, same argument as
  `cycle_driver.py`: both cells need it, both cells are one owner's.
- `families/brickwork/tn_curves.py` — curves, the paper's `f(n,q,eps)`, the
  max over labels, and the truncation-convergence control.
- `families/brickwork/_tn_driver.py` — the five-stage runner and `leader_test`.
- `families/brickwork/*/tn_phase.py`, `.../tn_leader.py` — the two entry points.
- `tests/test_brickwork_tn.py` — 41 tests, 2 marked slow.
- `figures/tn_brickwork.py`.

### What was ported from `random_circuit_concentration`, and what deliberately was not

The user's repo reaches `n ~ 40..52` via `building_brickworks
.permutation_basis_double_brickwork` + `multiplicative_errors_t2.IrrepData`:
slice every two-site gate in half through its **rank-2** bond, which puts the
state on the `n/2` gate bonds and gives an exact `2^(n/2)` object. Two things
were taken and two were not.

**Taken:** the shape of the experiment (one fixed label evolved, not a max), the
ragged-max combination rule (`exact_timeseries_max` — though see below), and the
closed form `f(n,q,eps)` with its `alpha`/`beta`.

**Not taken — the basis.** That code is in the PERMUTATION basis;
`shared/kernels.py`'s header says why this repo is not, and the sizes here are
past where it says precision goes (`n ~ 35`). Everything here is the Hadamard
label basis, where the layer is entrywise non-negative.

**Not taken — the `2^(n/2)` reduction itself.** It is exact and it is a good
route (it is the Archivist's R5, and both `theory.tex` files list it as an open
item). But `2^(n/2)` still doubles every two sites, and an MPS with a bounded
bond is linear in `n`. Measured: `n = 256` in 13.6 s at bond 37, against R5's
`2^128`. **R5 is not superseded as a CHECK** — it is exact where this is
truncated — and it is still worth building for that reason.

**A subtlety worth recording about the old code, since it looks like the same
quantity and may not be.** Its `IrrepData` label has length `N//2` and lives on
the gate bonds, i.e. it indexes the PAIR-level commutant (the pair's `I`/`S`,
whose label is the site-pair XOR). This repo's labels are SITE-level. The
pair-level projector is a SUM of site-level ones over a wall class, so the
pair-level multiplicative error is an aggregate of the site-level ratios and is
`<=` the site-level max. Whether the two coincide was not settled here. What
was settled is that the site-level number computed here agrees with the paper's
`f` to under a layer, which is the comparison that matters.

### Four things that were got wrong first, in the order they were found

1. **`reproject` returned a new object while the gates mutated in place**, so
   `apply_cycle(state, ..., modes=modes)` with the return value dropped did NO
   reprojection. Invisible except that the with/without corruption margins came
   back **bit-identical**. Fixed by `LabelMPS.adopt`, making the whole API
   in-place. *A mixed mutation convention is not a style question when one of
   the two paths is the accuracy of the route.*
2. **The reprojection demo was written at `n = 6`,** where the exact bond is 8
   and `rtol = 1e-7` discards nothing — so it compared two bit-identical runs
   and would have "passed" for ever. Moved to `n = 14`. *A demonstration at a
   size where the mechanism is off is not a weak demonstration, it is none.*
3. **`wall_class_representatives` was written as a shortcut for the max over
   labels** on the reasoning that `K^T(b,.)` depends on `b` only through its
   wall class (true) and the argmax tie set is one wall class (true). Neither
   implies the value is constant on a class, because `eps_diag` also reads the
   COLUMN `b`. Measured within-class relative spread at `T=12`, `q=2`: **2.00
   (n=6), 1.99 (n=8), 1.98 (n=9), 1.96 (n=10)** — of order the value itself,
   with sign changes inside a class. The shortcut is now a **refuted claim
   pinned in the refuted direction** in the test suite.
4. **The ragged-max rule was ported and then dropped.** Running each label to
   its own `eps_stop` retires a curve at a transient ZERO CROSSING (`eps_diag`
   is signed and does cross) and pads it with that zero for ever. Replaced by a
   common depth taken from the cell's own leader, which needs no truncation
   test at all. Also: the max must be over `|eps|`, not signed `eps`.

### The stationary reprojection is the whole route

`sum_a d(a) = 0` is conserved; a truncation injects mass on the stationary
mode; that mode is the only one that does not decay. Measured at `n = 28`
periodic, `T = 34`, against `rtol = 1e-13`:

| rtol | no reprojection | with |
|---|---|---|
| 1e-10 | 4.0e-05 | 1.0e-09 |
| 1e-08 | 1.3e-02 | 4.5e-08 |
| 1e-06 | 1.5e+00 | 6.7e-06 |

and at `n = 14`, depth 40, one tolerance: **447x** better open, **1.06e7x** ring.
Promoted to `OPTIMIZATIONS.md` because it is a property of every truncating
route on a row-stochastic kernel, not of tensor networks.

### The gauge, measured rather than argued

`||d||_2/|d(b)|` at `eps ~ 1e-4`, exact route, open cell:

| n | `d` | `d/sqrt(pi)` | `d/pi` |
|---|---|---|---|
| 8 | 5.88 | 3.31 | 5.39 |
| 12 | 8.54 | 6.10 | 19.5 |
| 16 | 9.86 | 9.57 | 66.8 |
| 18 | 11.0 | 12.6 | 130. |
| growth | 1.062^n | 1.141^n | 1.373^n |

`d/pi` is the tempting gauge — it makes the readout `eps` itself and the fixed
point constant — and it is the worst by an exponential factor. This ratio is
what multiplies `rtol` into the reported error, so it is computed at run time
and recorded as `err_bar`.

### What the route does NOT do, so nobody reads more into it

- No `max_a` and no `sum_a |.|`, so **the additive/TVD notions are unavailable**
  and `relative_weak` is available only through the diagonal collapse.
- Same sector only in practice; `A1` is false at even depth anyway, so the four
  strong notions are unavailable at half the depths by licence, not by route.
- The exhaustive max stops at `n = 10` (`2^n` curves). Above it the reported max
  is a lower bound over a named competitor set.

---

## 2026-08-30 (later) — a CORRECTION to the entry above, and it changes a reach

The entry above, item 3 under "Four things that were got wrong first", says
`wall_class_representatives` "was written as a shortcut for the max over labels"
and that the shortcut is refuted, with the measured within-class spread of
`eps_diag` (1.96–2.00) as the refutation. **The measurement is right and the
conclusion drawn from it was too broad.** The user asked whether there should
not be only `2^(n/2)` distinct labels. There should, and there are.

### What is actually true, measured at `0.0e+00`

For every `T >= 1`, the whole ROW `K^T(b, .)` depends on `b` only through

    label_class(n, b) = (even-bond wall pattern, bits of any site the even
                         layer does not cover)

Measured `|K^T(b,.) - K^T(b',.)|_max = **0.0e+00**` for every pair within a
class, and the relative spread of the ROW FUNCTIONAL `max_a |K/H - 1|` is also
**`0.0e+00`**, at `n = 6, 7, 8, 9, 10, 11`, `T = 1..12`, both cells.

Why: a same-sign two-site gate's output distribution depends on its pair only
through `b_i XOR b_j` — `edge_kernel`'s rows `00` and `11` are identical, and so
are `01` and `10`. The even layer therefore forgets everything about `b` except
the wall pattern on the bonds it covers.

    open, n even    2^(n/2)        classes
    open, n odd     2^((n+1)/2)    -- site n-1 is idle in the even layer
    periodic        2^(n/2)        -- every layer covers

**So `relative_weak` is a class function and `max over 2^ceil(n/2) classes` IS
the max over all `2^n` labels.**

### Why the two statements are not in conflict

`eps_diag(b) = K^T(b,b)/pi(b) - 1` ties the COLUMN to the row. Every member of a
class shares the row; each member reads a **different column** out of it. So the
row is class-constant and the diagonal is not, and the spread of 1.96–2.00 is
real. The error was reading "the diagonal proxy is not class-constant" as "the
class reduction does not apply", when the class reduction applies to the notion
and not to the proxy.

### Two consequences, and the second is a reach

1. **A bug, fixed.** `wall_class_representatives` set the trailing site to `0` at
   odd `n`, so it emitted `2^floor(n/2)` labels where there are
   `2^ceil(n/2)` classes — **half the classes**, and any max over it would have
   silently understated. Taking the wall pattern alone at odd `n` gives a row
   spread of `1.2e-1 .. 7.3e-1`, i.e. it is not a near-miss. Now complete and
   duplicate-free at both parities, asserted in the test suite.
2. **The exhaustive max is much cheaper than the entry above says.** That entry,
   and `README.md`, quote the exhaustive reach as `n ~ 10..12` on the grounds of
   `2^n` curves. The propagation count is `2^ceil(n/2)`, not `2^n`:
   * for `relative_weak` one representative per class suffices outright, so
     `2^ceil(n/2)` propagations, each needing `max_a` — available by densing the
     state, which `LabelMPS.to_dense` caps at `n = 24`;
   * even for the diagonal proxy only `2^ceil(n/2)` PROPAGATIONS are needed —
     the remaining `2^n` is amplitude reads off states already computed, and the
     amplitudes within one class are themselves an MPS over the `n/2` per-bond
     choices.

   **Estimated, NOT run:** `2^ceil(n/2)` curves plus one dense-and-max each puts
   an exhaustive `relative_weak` at roughly `n = 20` in minutes and `n = 24` in
   a couple of hours, against `n = 10..12` today. The exact `all_labels_cycle`
   route inherits the same reduction and would go from `4^n` to `~2^(3n/2)`,
   i.e. `n = 13 -> n ~ 17`, bounded by memory rather than time.

   **This is a design note, not a result.** No class-reduced route is built, and
   the reach figures above are arithmetic on measured per-curve costs, not
   measurements. Nothing in `results/` uses it.

### 2026-08-30 (later still) — the class route is built, gated and measured

The design note above is no longer a design note. `tn_curves.max_over_classes`
exists, `tn_leader.py` runs it, and the user settled the scope at **even `n`**,
so it refuses odd `n` by name rather than carrying an unexercised branch.

**Gate:** `relative_weak` from `2^(n/2)` propagations against the dense route's
max over all `2^n` query rows — agrees to `1.4e-14` (n=6), `1.3e-14` (8),
`2.8e-14` (10) open; `3.6e-13`, `4.7e-14`, `1.9e-11` periodic. Pinned.

**The free half is the better half.** Because taking `max_a` needs the state
densely anyway, every member of the class is then a lookup — so the same run
gives `max_b |diag(b)|` over all `2^n` labels and therefore **checks the
diagonal collapse instead of assuming it**. Measured relative gap between
`relative_weak` and `max_b |diag(b)|`: `1e-15` at n=6..10, `3.0e-11` at n=12,
`1.3e-10` at n=14, `2.6e-10` at n=16. The collapse was `[V]` only to `n = 12`;
it is now checked to 16, and it is one of the two unproved claims the
single-label route to `n = 256` rests on.

**Cost, measured, open cell, curve to `eps = 1e-8`:**

| n | classes | depth | time |
|---|---|---|---|
| 10 | 32 | 73 | 2.5 s |
| 12 | 64 | 78 | 6.8 s |
| 14 | 128 | 81 | 18.5 s |
| 16 | 256 | 84 | **57.9 s** — inside the 120 s cap |

`2.7x` per step of two: the class count doubles and the per-class cost grows
about `1.35x`. Extrapolated (arithmetic, not measured): `n = 18` ~2.5 min,
`n = 20` ~7 min, `n = 24` ~50 min, where `LabelMPS.to_dense`'s cap stops it.

`driver.leader_test` — `2^n` curves, maxing the diagonal proxy — is kept rather
than deleted: it is the direct test of the quantity the single-label route
actually computes, and it is the only one of the two that works at odd `n`. The
test suite exercises both.

---

## 2026-09-02 — Iggy Implementer — reviewing the rescued `forms.py`, and the
## `additive_strong` gates/site verdict

`forms.py` and `reference/forms.json` (committed at `9d146cd`, rescue of a
killed spawn) were UNREVIEWED coming into this session. Read cover to cover
against `PATTERN.md`. Overall shape: sound. It correctly does eigenspace step
first (the amplitude/rate split, `PATTERN 13`), reads the dominant label off a
closed-form-adjacent structure rather than assuming it (`stage_mixed_gate`
validates the candidate set against the exact all-rows max, `<1e-9`), carries
the deviation not the state where legal (`PATTERN 12`, `gauge='deviation'`,
gated against the state gauge to `<1e-6` on the overlap), and has a working
ablation (`stage_ablate`) that separates the imported amplitude's own error
(4.5%, 2.0%, 1.4%, 1.2% at `q=2`, `n=6,8,10,12`, shrinking) from the `R(n,q)`
ratio it's multiplied by. The `strong_ratio` closed form
(`A_rel/A_add = q^(n+4)/(2(q^4-1))`, even `n` only) is asserted against
measured amplitudes at `<1e-3` and passes — a genuinely checked `[V]` closed
relation, not a fitted-and-hoped one.

**Re-ran it clean**: `108-111s` wall (was `74.08s` recorded in the rescued
json; the difference is session load from the other agents sharing this
machine tonight, not a code change on the timed stages — I only added
arithmetic to `stage_slope`). **This is closer to the 120s cap than is
comfortable.** No stage was individually near the cap (`stage_ablate` finishes
the run at 108s cumulative, `stage_ratio` alone is 8s), so a split into two
scripts if the cap ever gets hit for real is straightforward — flagging rather
than doing it, since nothing failed.

### Two defects found and fixed, both in `stage_slope`

**1. The additive slope differenced across `n`-parity and got a sawtooth
instead of a rate.** `stage_mixed_amp_add`'s `ns=range(6,12)` (unlike
`stage_mixed_amp`'s `range(6,17,2)`, even-only) mixes even and odd `n`, and
`strong_ratio`'s own docstring already says the two parities have different
argmax structure (`0^2 1^(n-2)` even, `1^(n-1) 0` odd) and different `A_rel/A_add`
ratios. Differencing `n=6->7->8->9->10->11` regardless of parity gave
`4.30, 2.05, 3.88, 1.76, 3.69` layers/site — no visible trend, and a naive
reader could mistake the noise for "not converging" or worse "oscillating,
real physics." Split by parity, it's clean and monotone:

    even: 3.179 (n=6->8), 2.821 (n=8->10)
    odd:  2.966 (n=7->9), 2.724 (n=9->11)

Fixed in `stage_slope`: additive rows now loop `parity in (0,1)` before
differencing. The relative row needed no fix — its own `ns` was already
even-only, which is exactly why the bug was invisible there and visible here.

**2. `slope_asymptote_2lnq_over_lnmu_inf` was an unverified field, matching
the PM's flagged last thought exactly.** It appeared in the rescued file with
no assert against it, no entry in this log, and no derivation in
`theory.tex`/`theory_working_notes.tex` (grepped both, zero hits on
`asymptote`, `2\ln`, `labelsum` in that context). The measured layers/site
sequence for `relative_strong` (`6.50, 6.22, 6.05, 5.95, 5.91` over
`n=6..16`, `q=2`) is still falling at `n=16` with no sign of leveling near the
quoted `6.2126`; a naive linear-in-`1/n` extrapolation of those same five
points lands near `5.4`, well below it. **Removed rather than carried
looking-checked** — this is not a claim that the number is wrong, only that it
was never checked and the visible trend does not obviously support it. If
someone wants this asymptote, it needs either a derivation (the label-sum
route, `sec:labelsum`, is the candidate — untried here) or data past `n=16`,
which the current `stage_mixed_amp` route cannot reach cheaply (state size
`2^n`, mixed sector, every valid row for the additive read).

### The headline: `additive_strong` in gates per site

`forms.py` only ever reported LAYERS/site. The task brief wants GATES/site,
and for this family the two are **not proportional by a fixed constant** —
worth a `PATTERN` note (below) because nothing in the 25 bullets says so.
Brickwork's `LAYER_RULE = alternating_disjoint` puts `Theta(n)` gates in every
layer (`README.md`: mean `(n-1)/2`), so if depth-in-layers is itself
`Theta(n)` (which both strong rows are — mixed-sector amplitude exponential in
`n`, `README.md`'s "Both STRONG rows are `Theta(n)`, NOT `Theta(ln n)`"),
total circuit size is `Theta(n^2)` and **gates/site itself grows like
`Theta(n)`**, not a constant. Added `depth_to_reach_gates` (exact:
`depth_to_reach(...) * (n-1)/(2n)`, matching the task brief's
`r = (n/g) ln(1/lambda_1(period))`, `g = n-1`, bit-for-bit at `n=16`:
`41.63` by both routes) and wired it into `stage_slope`.

**Measured, `q = 2`, `eps = 1e-2`:**

| notion | range | gates/site at largest `n` | gates/site `/n` (i.e. is the constant converging?) |
|---|---|---|---|
| `relative_strong` | `n=6..16`, even | `41.61` (n=16) | `1.91 -> 2.60`, still rising, differences halving each step |
| `additive_strong` | `n=6..11`, both parities | `13.45` (n=10, even) / `15.26` (n=11, odd) | `1.24 -> 1.35` (even), `1.36 -> 1.39` (odd), flattening |

Both rows: `gates/site` is **growing with `n`**, and the growth is
decelerating toward what looks like a constant multiple of `n` rather than
`ln n` — i.e. total circuit size is quadratic in `n`, not `n ln n`. Checked at
`q=3` too (same table, smaller constants: additive `gates/site/n` runs
`0.80 -> 0.86` even, `0.89 -> 0.90` odd, same flattening shape) — not a
`q=2` coincidence.

**Verdict: `additive_strong` (and `measurable_strong`, identical at `k=2`,
`prop:meas`) is LINEAR in gates/site, not logarithmic, over the verified range
`n = 6..11`, `q = 2, 3`.** This is the same bucket as `graphs/cycle` and
`graphs/path`, confirming the **geometric-locality** hypothesis over the
layer-rule hypothesis stated in the task brief: brickwork is parallel
(`alternating_disjoint`) exactly like the log-scaling families
(`complete`/`star` are `edge_averaged`, one gate/layer, and still log — so the
layer rule alone predicted nothing here either way) but geometrically local
like `cycle`/`path`, and it lands with them. **This is approximate, not a
closed form**: the range is short (`n<=11` for additive, `n<=16` for
relative, both because the mixed-sector route is `2^n` in state size), no
closed-form `A(n,q)` was fit to either amplitude table (only the *ratio*
between them, `strong_ratio`, is closed and even-`n`-only), and neither
`gates/site` column shows a clearly settled asymptotic constant yet — only an
unambiguous, decelerating-but-still-rising trend that rules out `Theta(ln n)`
by inspection (it would need to be turning over, and it isn't) but does not
yet pin the linear coefficient. Good enough for the task's own bar
("approximately... before polishing the others").

### A `PATTERN.md` gap this family exposed (twice)

1. **No bullet says a family's own gates-per-layer can itself scale with `n`,
   so a "layers/site" slope and a "gates/site" slope are not the same claim up
   to a fixed constant.** `PATTERN 9` says "fix gates-per-layer from
   `LAYER_RULE` before comparing a slope across families" but reads as a
   normalization step, not as a warning that for `alternating_disjoint` the
   normalization itself carries an `n`, so a `Theta(n)`-in-layers row is
   `Theta(n)`-in-gates/site (quadratic total size), not `Theta(1)`. I found
   this by hand-deriving the two formulas and having them disagree with my
   first (wrong) read of the numbers before I noticed they were consistent —
   a bullet naming this explicitly would have saved that detour.
2. **No bullet says to control for a secondary parity/structural split before
   differencing a sequence for a slope.** `PATTERN 7` covers *depth* parity
   explicitly (`combine as max(eps_even, eps_odd)`), but the analogous
   `n`-parity hazard for a finite-difference slope (defect 1 above) isn't
   named anywhere, and it is exactly the shape of mistake `PATTERN` exists to
   prevent for depth. Suggest generalizing `PATTERN 7`'s language from "depth
   parity" to "any labelled split (depth parity, `n` parity, ...) — never
   difference or average across one silently."

### Status tags, this file's five cells (three objects, `prop:meas`)

- `additive_weak` / `measurable_weak` — **[D]**. `R(n,q) = eps_add/eps_rel`
  measured on the MPS route and cross-gated against the exact dense route to
  `<1e-5` relative, `n=6..12`, `q=2,3` (`stage_ratio_gate`); extended on MPS
  alone to `n=24` (`stage_ratio`). The imported relative-weak amplitude it
  multiplies is `[I]` with a measured, shrinking error (9%->1% at `q=3`,
  `n=6->12`). No closed form is given for `k(q) = lim R sqrt(n)`; the measured
  sequence (`1.25 -> 1.60` at `q=2`, `n=6..24`) has not visibly plateaued in
  range.
- `relative_strong` — **[D]/[V] mixed**. Rate (`lambda_1`, shared with the
  same-sign sector, `prop:mixedparity` + audit F79) is `[V]` in closed form.
  Amplitude `A_rel_mixed(n,q)` is `[V]` as a measured table,
  `n=6..16` even, `q=2,3`, gated against the exact all-rows max to `<1e-9`
  relative (`stage_mixed_gate`) — but no closed form for the amplitude itself
  is delivered; the candidate-set argmax label's bit pattern is not obviously
  a simple function of `n`.
- `additive_strong` / `measurable_strong` — **[D]/[V] mixed**, same shape as
  `relative_strong` plus one more piece: `strong_ratio`
  (`A_rel/A_add = q^(n+4)/(2(q^4-1))`, even `n` only) is `[V]` to `<1.5e-4`
  relative, `n=6,8,10`, `q=2,3` (`strong_ratio_residual`, asserted `<1e-3`).
  Direct `A_add_mixed` measurement (not via the ratio) reaches `n=6..11`, both
  parities, `q=2,3` (`stage_mixed_amp_add`), smaller range than the relative
  row because it must run every valid row rather than the candidate set
  (`stage_mixed_amp`'s own docstring: the candidate set is a relative-readout
  claim and is measured FALSE for the additive argmax at `q=3, n=10`). The
  gates/site verdict above (linear, not log) is **[D]** — a trend read off
  this table, not a fit or a closed form.

### Files touched

`forms.py` — `stage_slope` split additive by `n`-parity before differencing;
added `depth_to_reach_gates`; removed the unverified
`slope_asymptote_2lnq_over_lnmu_inf` field; `main()`'s print section updated
to match. `reference/forms.json` regenerated (`cost_seconds: 111.28`,
q=2/q=3, same assert set, all passing). No other file in this folder touched.
`auditor_suggestions.md` F79 (mixed sector exactly two-fold, even ranks only)
was read; `forms.py` never truncates a rank-`r` eigenspace inside the mixed
sector (it reads `argmax`/`max_a`, never a projector), so F79 does not bind
here — noted, not re-litigated.
