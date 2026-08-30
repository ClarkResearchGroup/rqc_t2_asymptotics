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
