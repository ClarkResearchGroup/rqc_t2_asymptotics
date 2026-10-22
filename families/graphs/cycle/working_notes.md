# Working notes — Cycle graph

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

## 2026-08-30 — Iggy Implementer (cycle) — Phase 0 + 0b RUN AND PASSED

Context on inheritance: `ensemble.py` and `phase0.py` were written by the
previous cycle instance and committed by the shift lead in `3542da9` ("Recover
two reports that survived only as messages"), but **had never been run to
completion** — there was no `reference/phase0.json` on disk. This entry is the
first execution.

`/opt/miniconda3/envs/rqc-t2/bin/python families/graphs/cycle/phase0.py`
-> **PASSED in 36.3 s** (budget predicted 49.4 s, ratio 0.73x, verdict ok).
Artifact: `families/graphs/cycle/reference/phase0.json`.

### Phase 0 — production vs the independent construction

20 gate rows, all passed. Coverage `(n, q, sector)`:
`(3,2), (4,2), (5,2)` x {same, mixed} and `(3,3)` x {same, mixed}, depths
`T = 1..3`. Worst full-kernel disagreement over all 20 rows: **7.1e-15**
(at `n=3, q=3, mixed, T=1`), against a scaled tolerance
`64 * 2^n * eps_mach` = `1.1e-13` at `n=3` to `4.5e-13` at `n=5`.
The oracle is `tests/test_independent_kernel.py`, which propagates the full
`q^{4n}` two-copy operator and shares no closed form, no factorisation and no
Haar reference with production.

### Phase 0b — the teeth. Three corruptions, and the margin for each

The cycle carries a **third** corruption the playbook does not name, because
`PATTERN.md` Phase 0b's "edge-averaged mixture over the same edges" is this
family's *correct* rule and would be an inert no-op here.

| corruption | rows | full-kernel margin | diagonal margin | caught on diagonal |
|---|---|---|---|---|
| `wrong_layer_rule` (= `brickwork/periodic_boundary`, alternating disjoint) | 18 | 1.67e-1 .. 6.05e-1 | 7.94e-2 .. 6.05e-1 | 18/18 |
| `dropped_wraparound_edge` (= `graphs/path` on `n` sites) | 24 | 1.43e-1 .. 3.41e-1 | 1.30e-1 .. 2.18e-1 | 24/24 |
| `transposed_applier` | 24 | 9.82e-2 .. 4.53e-1 | **0.00e+00 .. 2.22e-16** | **0/24** |

`wrong_layer_rule` runs at `n = 4, 6, 8` only: a periodic brickwork is a proper
2-colouring of the ring's edges, which exists only at even `n`. That is a fact
about the ring, not about the code — a genuine structural difference from
`graphs/path`, where the alternating decomposition exists at every `n`.

**§0.6 item 1's blindness, measured for this family and it is worse than PM's.**
`perfect_matching` records `7.8e-16` on the diagonal; here the transposed
applier moves the diagonal by **exactly 0.00e+00** on 22 of 24 rows and
`2.22e-16` on the other two, against `9.8e-2`–`4.5e-1` on the full kernel. So
for `graphs/cycle` the statement is not "no tolerance will catch it" but the
stronger "the diagonal is bit-identical". Verified range: `n = 4..8`, `q = 2`,
both sectors, `T = 2, 4, 6`.

### The A7 / Class-3 positive gate, and it fires

- `rank K_Haar == 2` with `K_Haar^2 = K_Haar` (1.4e-17) and
  `K K_Haar = K_Haar` (1.1e-16), both sectors, `n = 3, 4, 5`, `q = 2, 3`.
- Deliberate Class-3 corruption — the **stationary (trace) measure** used as the
  Haar reference — caught at `|K^256 - ref| = 2.98e-01` (same-sign) and
  `1.00e+00` (mixed), and by `rank 1 (want 2)` in both. Both the decay check and
  the rank check discriminate; neither is inert.
- Layer-rule structural guards fire: a non-disjoint gate set (the whole ring as
  one simultaneous layer) and the degenerate 2-cycle (a multigraph, not a ring)
  are both refused.
- `detailed_balance` at `T=5` holds to `1.4e-17`; `decays_to_haar` to `2.7e-14`.

### The nine notions, both routes, `n = 4`, `q = 2`

Worst `|production - oracle|` over all nine notions and `T = 1,2,3,4,6,8`:
**1.4e-14**, floor `2^n eps_mach = 3.6e-15`. `spectral_gap_weak ==
spectral_gap_strong == 0.7828427124746198` at every depth (as §A G2 requires —
and note that a check comparing those two entries is now comparing a number with
itself and is not evidence).

That `0.782843` is the same number as upstream's ring `N=4` spectrum
`{0, .217157, .5 x4, .782843, 1}` — so that upstream list is a **parity block**
(8 of the 16 labels), not the whole same-sign kernel, and `0.782843` is
`lambda_1` **within the class**, i.e. already the `A7`-restricted quantity.
Recording that because the list is quoted upstream without saying which object
it is on, and the unrestricted kernel's subdominant is `1`.

Argmax and tie counts at `n=4, q=2`, same-sign, above the floor:
`relative_weak` argmax `15` (all-ones, ties 1) at `T=1`, `7` (ties 4) at `T=2`,
then **label `5` = `0101` (ties 2) for every `T = 3, 4, 6, 8`**;
`additive_weak` argmax `15` at `T=1` then `5` (ties 2) from `T=2` on. So the
two argmaxes differ only at `T = 1, 2` at this size — recorded as data, not yet
a claim (§2.2 wants a range, and `n=4` alone is not one).

### Exemption recorded (rule 17)

Phase 0 is exempt from §0.6 item 6 (carry the deviation, reproject every step):
it compares whole kernels entrywise, so there is no reference row to deviate
from and no tail being read. One clause, so it is a real exemption.

## 2026-08-30 — Iggy Implementer (cycle) — THE CYCLE IS TWO FREE-FERMION RINGS. Closed form for the whole same-sign spectrum.

The Theorist's prediction — "the cycle's two parity blocks may be the periodic
and antiperiodic free-fermion problems" — **lands, with one correction that the
naive form gets wrong at odd `n`.** Code: `spectrum.py`. Artifact:
`reference/spectrum.json`. Runs in 7.7 s.

### The statement

Every one of the `2^n` eigenvalues of the same-sign layer kernel is

    lambda(W) = 1 - sum_{k in W} eps_k,        |W| EVEN
    eps_k     = [1 + 2c cos(theta_k)] / n,     c = q/(q^2+1)

with the `n` momenta from one of two sets, one per parity block of `|a|`:

    periodic      theta_k = 2 pi k / n          k = 0..n-1
    antiperiodic  theta_k = (2k+1) pi / n       k = 0..n-1

**Assignment: parity `p` gets antiperiodic iff `p == n (mod 2)`.** So the
boundary conditions swap between the blocks as `n` alternates parity. `W` is the
set of excited modes (walls); `sum_k eps_k = 1` for both boundary conditions, so
`W = {}` gives the unit eigenvalue, one per block — unit multiplicity 2 for the
same-sign kernel, exactly as §A G2 requires.

**`[V]` — verified eigenvalue-by-eigenvalue against the dense `2^n` route.**
Range `n = 4..12`, `q = 2` and `q = 3`, both parity blocks, all `2^(n-1)`
eigenvalues per block. Worst absolute deviation over all 36 (n, q, parity)
cells: **7.1e-15** at `n = 12`, against a scaled tolerance of `5.8e-11`. Parity
leakage (the positive gate that the block is closed at all): **0.0e+00**
everywhere.

### The correction, and it is the interesting part

Written over the **occupied** set `S` — `lambda = sum_{k in S} eps_k` — the
condition is `|S| == n (mod 2)`, i.e. "even-cardinality subset sums" is right at
even `n` and **wrong at every odd `n`**. That is what I tried first, and it
failed by `2.0e-2` to `7.1e-2` at `n = 5, 7, 9, 11` while passing to `3e-16` at
`n = 4, 6, 8, 10` — a wrong answer with a clean even-`n` verification in front
of it, which is this project's signature failure mode caught in the act.
Written over `W = S^c` the condition is `|W|` even at every `n`, and that is
also the form in which it is a statement about walls. `spectrum.py`'s
`occupied_parity` corruption is that error preserved as a tooth: it is **inert
at even `n` by construction** (MISSED, 1e-15) and CAUGHT at `4.0e-2`–`7.1e-2` at
odd `n`. A gate for this rule run only at even `n` would certify a rule that is
wrong half the time.

### Closed forms that fall out

Dominant block is **parity 0 at every `n`** — the modes nearest `theta = pi` are
`pi +- pi/n`, which are odd multiples of `pi/n` at even `n` (so antiperiodic,
and `0 == n mod 2`) and even multiples at odd `n` (so periodic, and
`0 != n mod 2`). Either way they land in block 0.

    lambda_1(n,q) = 1 - 2 [1 - 2c cos(pi/n)] / n                  mult 1
    lambda_2(n,q) = 1 - [1 - 2c cos(pi/n)]/n
                      - [1 - 2c cos(3 pi/n)]/n                    mult 4
    g_out(1)      = 4c sin(2pi/n) sin(pi/n) / (n - 2 + 4c cos(pi/n))
                  ~ 8 pi^2 c / n^3

By §A G2 the mixed sector's spectrum is identical with identical
multiplicities, so all of this is `spectral_gap_strong` as well as
`spectral_gap_weak`. **The eigensolver is retired on the cycle**, as it was on
the path.

### It confirms the path Implementer's numbers and explains the 1.8x

`g_out(1)` at `q = 2`, `[V]` for `n <= 12`, `[D]` above:

| n | 4 | 5 | 6 | 7 | 8 | 9 | 10 | 11 | 12 |
|---|---|---|---|---|---|---|---|---|---|
| `g_out(1)` | 3.6130e-1 | 2.0828e-1 | 1.2864e-1 | 8.4259e-2 | 5.7896e-2 | 4.1366e-2 | 3.0522e-2 | 2.3133e-2 | 1.7934e-2 |

The even-`n` entries reproduce the path Implementer's measured cycle values
(`3.61e-1, 1.29e-1, 5.79e-2, 3.05e-2, 1.79e-2` at `n = 4,6,8,10,12`) to every
digit he quoted. **I do not disagree with his numbers; I now have the odd `n`
too, and a closed form for all of them.** His local exponent `2.47 -> 2.93`
heading to 3 is exactly `g_out(1) ~ 8 pi^2 c / n^3` approached from below: the
ratio to the leading term runs `0.732, 0.824, 0.880, ..., 0.981` over
`n = 4..12` and crosses 1 near `n = 20`.

**The 1.8x gap ratio against the path is exact, not empirical.** The path
removes ONE wall mode and the ring removes TWO, because a wall on a ring has no
end to fall off:

    1 - lambda_1(cycle, n) = 2 [1 - 2c cos(pi/n)] / n
    1 - lambda_1(path,  N) =   [1 - 2c cos(pi/N)] / (N-1)
    ratio = 2(N-1)/N       = 1.8 at N=10, 1.833 at N=12, -> 2

So the mechanism offered in the brief as "explanation not result" is now a
result.

### The three "path refutations" are explained, not refuted

All three earlier measurements were correct and all three are consequences of
this one structure:

- **parity blocks not isospectral** — they are *different boundary conditions*
  on the same ring;
- **"the free-fermion subset-sum spectrum fails"** — the full same-sign
  spectrum is the **union of two** subset-sum families over two different level
  sets, so it is not one. I re-ran the single-level-set reconstruction at
  `n = 4..10` and it fails at every `n`, which is the same finding from the
  other side;
- **multiplicities not all even** — the periodic set contains the
  non-degenerate momenta `theta = 0` and (at even `n`) `theta = pi`, whose
  excitations are unpaired.

`graphs/path` machinery still does not import. What was refuted was the path's
*parameters*, not the free-fermion picture.

### Teeth on the new gate (rule 15), margins recorded

`q = 2`, `n = 4..8`, both blocks, baseline `4e-16`–`1e-15`:

| corruption | margin | caught |
|---|---|---|
| `wrong_bc` (swap the two blocks' boundary conditions) | 4.01e-2 .. 2.00e-1 | 10/10 |
| `occupied_parity` (`|S|` even instead of `|W|` even) | 3e-16 (even n) / 2.9e-2..7.1e-2 (odd n) | 4/10, **and the 6 misses are the point** |
| `dropped_wraparound` (dense side built on `graphs/path`) | 5.07e-2 .. 1.67e-1 | 10/10 |

### One cost-model miss, recorded because `cap.check` is what caught it

My first `cap.predict` for this script was `200 s` against an actual `7.7 s`
(0.04x, verdict COST MODEL MISS). Corrected to `25 s` in place, with the model
written down. Over-prediction is the safe direction but it is still a miss, and
a prediction nobody re-checks is how a cost model goes stale.

## 2026-08-30 — Iggy Implementer (cycle) — Phase 1.1/1.2/2.1: exact curve, argmax table, and two PATTERN gaps

Code `curve.py`, artifact `reference/curve_same_n4_10.json`, 24.5 s for
`n = 4..10`, same-sign, `q = 2`, all `2^n` labels kept, additive deviation
gauge with reprojection every step.

Guards, per depth, every `n`: parity leakage **0.0e+00** exactly (the blocks are
closed, asserted not assumed); reprojection residual `1.7e-16` at `n=4` to
`1.3e-14` at `n=10`, i.e. tracking `2^n eps_mach` as it should.

### The numbers

| n | `lambda_1` | T(1e-1) | T(1e-2) | T(1e-3) | T(1e-3)/n | plateau spread | pair/diag |
|---|---|---|---|---|---|---|---|
| 4 | 0.782843 | 13.6 | 23.0 | 32.4 | 8.10 | 1.0051 | 1.000000 |
| 5 | 0.858885 | 19.1 | 33.9 | 49.0 | 9.81 | 1.0425 | 1.000000 |
| 6 | 0.897607 | 27.0 | 47.6 | 68.9 | 11.48 | 1.0820 | 1.000000 |
| 7 | 0.920221 | 36.8 | 64.5 | 92.2 | 13.17 | 1.0001 | 1.000000 |
| 8 | 0.934776 | 49.5 | 83.6 | 117.7 | 14.72 | 1.0002 | 1.000000 |
| 9 | 0.944834 | 63.0 | 103.6 | 144.2 | 16.02 | 1.0004 | 1.000000 |
| 10 | 0.952169 | 77.4 | 124.3 | 171.3 | 17.13 | 1.0008 | 1.000000 |

### THE DIAGONAL COLLAPSE IS EXACT HERE — measured, not assumed

`pair/diag = 1.000000` at **every** `n = 4..10` and **every** depth in the scan,
where `pair` is the max over all ordered pairs `(b,a)` inside a parity block and
`diag` the max over `a = b`. §0.2 calls the collapse a licence (`A1'' + A6 +
A7`) and warns that "same-sign, therefore collapsed" is not one. For
`graphs/cycle` it is measured to hold, verified range `n = 4..10`, `q = 2`,
same-sign, `T = 1` to `T(1e-4)`, both parity blocks.

### 2.1/2.2 — THE DOMINANT LABEL IS ALL-ZEROS FROM n = 7, UNIQUELY

Curve argmax in the dominant (parity-0) block, with tie counts, above the floor:

| n | argmax | ties | stable from |
|---|---|---|---|
| 4 | `0101` | 2 | T=17 |
| 5 | `01001` | 5 | T=48 |
| 6 | `001001` | 3 | T=42 |
| 7 | `0000000` | **1** | T=24 |
| 8 | `00000000` | **1** | T=26 |
| 9 | `000000000` | **1** | T=27 |
| 10 | `0000000000` | **1** | T=30 |

**Claim (curve claim, §2.2's second kind), `[V]`:** for `graphs/cycle`, same-sign,
`q = 2`, the weak-relative-error argmax is the **all-zeros label, uniquely (tie
count 1)**, verified for `n = 7..10` and `T >= 3n`. **Exceptions, and the list is
not empty:** `n = 4, 5, 6`, where the argmax is a weight-2 or weight-2-orbit
label with a tie count of 2, 5 and 3 respectively — the small-`n` anarchy §2.1
tells you to expect. Not verified for `n > 10` or for `q != 2`. The additive
(TVD) argmax agrees at every `n >= 7`, and settles **earlier** (`T = 9, 9, 10,
11`) — which is the opposite of §C's warning that the two argmaxes differ, so
that warning does not bite here and I am recording the disagreement with it.

**Consequence: `relative_weak == anticoncentration` for this family at
`n >= 7`.** §B says the gap between the two "is the dominant-label question";
here the answer is that the gap is exactly zero above the handover depth, so §B's
cheap single-row route computes the max-over-labels quantity and not just a
lower bound on it — inside the recorded range.

### §B's UNRECONCILED REGIME, SETTLED FOR THIS FAMILY — and the two currencies are NOT the same condition

§B records the all-zeros regime in two currencies it says nobody has reconciled:
a **depth** condition `T >= 3` and a **size-and-gate-count** condition `n >= 7`
with at least 2 gates per site. For `graphs/*` one layer is one gate, so
"2 gates per site" is `T >= 2n`.

Measured here: the size condition is **`n >= 7`, reproduced exactly and
independently** — `n = 6` is an exception and `n = 7` is not. The depth
condition is **`T >= 3n`**, i.e. ~3 gates per site (`24/7, 26/8, 27/9, 30/10`),
**not** `T >= 3` layers, which is off by a factor of `n` and is satisfied at
depths where the argmax is still churning. So:

> **The two currencies are not the same condition.** The gates-per-site one is
> the right one; the layer one is an artifact of a family whose layer is `n/2`
> gates. And the gates-per-site value for `graphs/cycle` is **3, not 2**.

This is a stating problem §B asked to be settled by measurement, and it is now
settled on one family. Verified range `n = 7..10`, `q = 2`, same-sign.

### PATTERN GAP 1 — §1.2's "the three slopes agree" is UNREACHABLE for this family, and it is not a normalisation error

`dT/d ln n` over the largest half-decade: **69.0, 110.3, 151.4** for
`eps = 1e-1, 1e-2, 1e-3`. Wildly disagreeing, and §1.2 offers exactly two
diagnoses — not asymptotic yet, or a normalisation error. **It is neither, and
the closed form says why.** Depth-to-reach is

    T_eps(n) = [ln A(n) + ln(1/eps)] / ln(1/lambda_1(n))

and `ln(1/lambda_1) ~ 2(1 - 2c)/n`, so `T_eps` is `Theta(n log n)` and
`dT/d ln n` grows **linearly in `n`, with a coefficient that depends on `eps`**.
The three slopes can never agree in these units, at any `n`, for any
`graphs/*` family. Running §1.3's symmetry work on this signal — which is what
§1.2's first diagnosis tells you to do — would be chasing a convergence that
does not exist.

**The variable that does work is gates per site, `tau = T/n`:**

    tau_eps(n) = [ln A(n) + ln(1/eps)] / (n ln(1/lambda_1(n))),
    n ln(1/lambda_1) -> 2(1 - 2c) = (q-1)^2/(q^2+1) * 2 ... = 0.4 at q = 2

so with `A(n) ~ alpha n^2` (below), `d tau/d ln n -> 2/(2(1-2c)) = 1/(1-2c) =
(q^2+1)/(q-1)^2`, **the same limit for all three `eps`**. That is `5` at `q = 2`
and `2.5` at `q = 3`. Measured at `n = 7..10`: `6.95, 8.74, 10.53` for the three
`eps` — still spread, and the closed form says exactly why (`n ln(1/lambda_1)`
is `0.490` at `n = 10` against its limit `0.400`, the correction being
`2 c pi^2/n^2`). So at `n <= 10` the family is genuinely not asymptotic, but
**the diagnostic §1.2 hands you cannot see that**, because it is stated in units
in which nothing converges.

**Reportable as a `PATTERN.md` defect:** §1.2 owes the `graphs/*` row a
normalised depth variable, the same way §0.7 owes it the one-gate layer rule.
§0.7 already says "get the factor from the family's `LAYER_RULE`" — §1.2 does
not, and the two sections need to agree.

### PATTERN GAP 2 — the continuum is in the SPECTRUM and NOT in the READOUT

§2.4 mechanism (i) predicts a continuous top of spectrum for `graphs/cycle`, and
§0.3's third case says that where that happens "the answer is not a sum of a few
exponentials, and fitting one is the error — not a loose fit, the wrong
functional form", with no legal rank at any `r`.

**Half of that is confirmed and half of it is refuted, on this family, for the
weak relative error.**

*Confirmed:* `g_out(1) = 4c sin(2pi/n) sin(pi/n)/(n - 2 + 4c cos(pi/n))
~ 8 pi^2 c/n^3`, decaying, derived in closed form (`spectrum.py`) rather than
measured. There is no cluster boundary and **no legal rank `r`** in the sense of
§0.3.

*Refuted for this readout:* the exact curve **is** a single exponential to
`0.08%`. `eps_r(T)/lambda_1^T` has spread `1.0001`–`1.0008` over the whole
window `1e-3 <= eps_r <= 1e-1` at `n = 7..10` (that window is 55–95 depths
wide), and §2.4's own local-rate diagnostic is unambiguous:
`rho(T) = eps(T+1)/eps(T)` approaches `lambda_1` **from below, geometrically**
— at `n = 10`, `rho/lambda_1 - 1` runs `-1.02e-1, -8.95e-4, -1.75e-4, -4.20e-5,
-1.12e-5, -3.11e-6` at `T = 20..120`. §2.4 says an unresolved cluster gives a
rate **elevated above** `lambda_1` and descending like `1/T`. This is the
isolated signature, not the cluster signature.

**The mechanism, and it is the thing §0.3 does not allow for:** the continuum
is real but the dominant label does not couple to it. The contamination decays
at about `0.932` per layer at `n = 10` where `lambda_2/lambda_1 = 0.9695`, so
`c_2(a*)` is zero or nearly zero at the all-zeros label and the first mode that
actually contributes is further down. **A vanishing `g_out(1)` is a statement
about the spectrum; whether a rank-1 truncation is legal is a statement about
the amplitudes at one label, and §0.3 conflates them.** The two coincide only
when every mode near the top has an amplitude at the dominant label.

So the honest rank record for this family is: **no legal rank by §0.3's
spectral test; rank 1 empirically sufficient to `8e-4` relative for
`relative_weak` and `anticoncentration` over `n = 7..10`, `q = 2`, in the window
`eps in [1e-3, 1e-1]`, with the mechanism (`c_2(a*) ~ 0`) identified but not yet
proved.** Both halves have to travel together; either alone is misleading.

### The amplitude, first look

`A(n) = lim eps_r(T)/lambda_1^T` read off the plateau: `2.778, 1.733, 1.700,
2.133, 2.808, 3.574, 4.429` at `n = 4..10`. Non-monotone through the small-`n`
anarchy, then clean: `ln A` against `ln n` has slope `2.061, 2.046, 2.036` over
`n = 7..10` and `A/n^2` runs `0.0435, 0.0439, 0.0441, 0.0443`. **`A(n) ~ alpha
n^2` with `alpha` around `0.045` and still rising** — `[F]`, four points, not
yet a claim. Extending this is the next job and it is cheap, because the
dominant label being all-zeros means the single-row route computes it.

### Two cost-model misses, both over-predictions

`curve.py` predicted `120 s` against `24.5 s` (0.20x, COST MODEL MISS).
Recorded rather than silently retuned: the honest model is that the cost is
`n 4^n` per layer times a depth count that itself grows like `n log n`, so it
quadruples-and-a-bit per site. `n = 10` is 21.6 s of the 24.5 s.

## 2026-08-30 — Iggy Implementer (cycle) — 2.5/2.7: a MOMENTUM SELECTION RULE, and why rank 1 is both fine and eventually vacuous

Code `amplitude.py`, artifact `reference/amplitude.json`, 25.5 s, PASSED.

### The selection rule — `[V]`, and it is exact

The all-zeros label is invariant under the ring's rotations, so it has **zero
overlap with every eigenvector carrying non-zero total momentum**. In
`spectrum.py`'s coordinates, where an eigenvector is labelled by its excitation
set `W` with `|W|` even,

> `c_i(all-zeros) != 0` **only if `W` is invariant under `k -> -k`.**

Measured as a mass balance, not eyeballed: the total coefficient mass on
momentum-carrying eigenvalues comes back at

| n | mass on momentum-carrying modes | `c_2(0)` | `c_1(0)` |
|---|---|---|---|
| 6 | 2.22e-30 | 3.81e-31 | 1.547578137 |
| 8 | 3.86e-29 | 3.35e-30 | 2.808238041 |
| 10 | 1.07e-25 | 1.13e-28 | 4.429273132 |
| 12 | 6.18e-26 | 9.04e-27 | 6.410608949 |

i.e. exact zeros at the size of the eigensolve's own residual, against `O(1)`
for the allowed ones. Verified range `n = 6, 8, 10, 12`, `q = 2`, same-sign,
parity-0 block.

**`lambda_2` has multiplicity 4 and `c_2(a*) = 0` exactly**, because
`W = {pi +- pi/n} x {pi +- 3pi/n}` mixed pairs carry momentum `+- 2pi/n`. The
first mode the dominant label can see is `W = {pi +- 3pi/n}`, at
`lambda = 1 - 2[1 - 2c cos(3 pi/n)]/n`.

### So the gap that governs the truncation is NOT `g_out(1)`

    g_eff(n) = 1 - lambda_visible/lambda_1  =  2 g_out(1) + O(g_out^2)

and the factor is **exactly 2.0000** at every `n = 6..18`, `q = 2, 3` (measured,
column `g_eff/g_out(1)` in the artifact). §A G3 says `g_out(1)` "is the single
number that decides whether every step below may be taken at rank one". For this
family that number is `2 g_out(1)`, and the difference is a factor of 2 in every
handover depth the deliverable quotes.

### The honest rank record — BOTH halves, and they point opposite ways

- **Rank 1 is empirically sufficient at accessible `n`.** The curve is a single
  exponential to `8e-4` at `n = 10`; `c_2 = 0` exactly; the plateau spread over
  `eps in [1e-4, 1e-1]` is `1.000032` at `n = 6`.
- **And it is asymptotically vacuous.** The plateau spread **grows monotonically
  with `n`**: `1.000032, 1.000197, 1.000753, 1.002091, 1.004297, 1.007460,
  1.011320` at `n = 6, 8, 10, 12, 14, 16, 18` (`q = 2`), and faster at `q = 3`
  (`1.025` at `n = 16`). The handover depth is `ln(R_1/eta)/g_eff` with
  `R_1 ~ (4/3)^n/(2 a n^2)` — **exponential in `n`**, because the deviation's
  total mass is `1/pi(0) - 1` and `pi(0) ~ 2(3/4)^n` at `q = 2` (checked:
  `total` column equals `1/pi(0) - 1` to 4 decimals at every `n`). So handover
  is `Theta(n^4)` against a depth-to-reach of `Theta(n log n)`. Measured
  crossover near `n = 12`–`13`: at `n = 10` handover `69` against
  `T(1e-1) = 77`; at `n = 14` handover `175` against `132`.

**Neither half is reportable alone.** §0.3 as written gives the second half and
denies the first; my earlier entry risked giving the first and burying the
second. The statement that is true is: *rank 1, verified `n = 7..12`, `q = 2`,
`eps in [1e-3, 1e-1]`; not licensed above `n ~ 13` and the mechanism for its
failure is known and quantified.*

### The extrapolation, and its tooth

`A = c_1(a*)` is read off the single-row curve by least squares against
`A + sum_j B_j rho_j^T` where **the rates `rho_j` are closed form** (the visible
modes above) and only the amplitudes are fitted. Validated against the dense
eigendecomposition on the overlap: relative agreement `2.2e-8, 8.1e-11,
3.6e-8, 1.3e-7` at `n = 6, 8, 10, 12`.

**Tooth (rule 15):** refit using `lambda_2/lambda_1` as the contamination rate —
the number §0.3 and §A G3 tell you to use, and the one the selection rule says
is absent. Relative error `9.0e-7, 8.5e-6, 5.1e-5, 2.2e-4` at `n = 6, 8, 10,
12`, against `~1e-7` for the closed-form rates, and **the margin grows with `n`**
(1700x at `n = 12`). The first version of this gate demanded a >100x margin at
every `n` and failed at `n = 6` — correctly, for the wrong reason: at `n = 6`
the contamination the wrong rate mismodels is itself tiny. Criterion changed to
"worse at every `n`, and worse by >100x somewhere", with the reason recorded in
the code.

### `A(n)`, and one refuted closed form

`q = 2`, `A(n)` and `A/n^2`:

| n | 8 | 10 | 12 | 14 | 16 | 18 |
|---|---|---|---|---|---|---|
| `A` | 2.80823800 | 4.42927266 | 6.41060645 | 8.75221434 | 11.45409443 | 14.51627294 |
| `A/n^2` | 0.04387872 | 0.04429273 | 0.04451810 | 0.04465415 | 0.04474256 | 0.04480331 |

`A(n) = a n^2 + O(1)` with **`a = 0.04503 +- 0.00005` at `q = 2`** `[F]`, fitted
`n = 8..18`, extrapolated by Richardson on `A/n^2 = a - C/n^2` (increments
`+2.78e-5` at `n = 18`, tail `2.3e-4`). At `q = 3`, `A/n^2` reaches `0.100668`
at `n = 16` and extrapolates to `a ~ 0.1013`.

> **REFUTED, and recorded so nobody adopts it:** `a = 10c/(9 pi^2)` with
> `c = q/(q^2+1)` gives `0.04503164` at `q = 2` — agreeing with the measurement
> to `3e-5` relative, i.e. **five significant figures**. At `q = 3` it gives
> `0.033774` against a measured `0.1013`, **wrong by a factor of 3.** A one-`q`
> coincidence at five figures is exactly what gets adopted without the second
> `q`. The `q`-dependence of `a` is open: `a(3)/a(2) = 2.249`, which is not
> `c(3)/c(2) = 0.75` nor any of `(q^2+1)/q`, `(q^2-1)`, `1/(1-2c)`,
> `1/c^2` that I checked.

A first `q = 4, 5, 7` sweep (`n = 12..16` only) gave a NON-MONOTONE `a`, peaking
near `q = 5` — almost certainly the Richardson window being far from converged
at larger `q`, not a real feature. **Not recorded as data**; recorded as a
warning that the `q`-sweep needs its own `n` range per `q` before anyone reads a
trend off it.

## 2026-08-30 — Iggy Implementer (cycle) — PLAN-D17's §1.2 replacement, confirmed on a fourth family with a closed-form `lambda_1`

The star's proposed replacement for §1.2 — *"the three eps curves must be
parallel with the spacing the eigenvalue predicts,
`dT per decade = ln(10)/ln(1/lambda_1)`"* — tested here with `lambda_1` taken
from the **closed form** (`spectrum.py`), which is a stronger independent source
than an eigensolve because it is verified against the dense route and shares no
code with the curve.

`q = 2`, same-sign, relative readout:

| n | predicted | measured `1e-1 -> 1e-2` | measured `1e-2 -> 1e-3` | rel (shallow) | rel (deep) |
|---|---|---|---|---|---|
| 4 | 9.405 | 9.380 | 9.405 | -0.27% | **-0.00%** |
| 5 | 15.137 | 14.809 | 15.126 | -2.17% | -0.07% |
| 6 | 21.316 | 20.623 | 21.274 | -3.25% | -0.20% |
| 7 | 27.695 | 27.694 | 27.695 | -0.00% | **-0.00%** |
| 8 | 34.138 | 34.135 | 34.138 | -0.01% | **-0.00%** |
| 9 | 40.577 | 40.570 | 40.577 | -0.02% | **-0.00%** |
| 10 | 46.979 | 46.964 | 46.979 | -0.03% | **-0.00%** |

**Nothing fitted, agreement to 0.03% on the deep decade at every `n`.** The only
deviations of any size are on the *shallow* decade at `n = 5, 6`, which is the
elbow — so the criterion is not merely satisfied, it **locates the elbow**, which
§1.2's slope test cannot do. That is a second argument for the replacement
beyond "it is satisfiable".

**And it holds identically on the additive readout** (`max_b TVD`): predicted
spacing the same, measured within `0.03%` at every `n` on the deep decade. That
is §0.7's "both readouts decay at the same rate and the whole separation is in
the amplitude", measured directly rather than inferred, on a family where the
rate is a closed form.

Recommendation to whoever edits `PATTERN.md`: quote the criterion **per decade
and per readout**, and say that a deviation confined to the shallow decade is the
elbow rather than a failure. Both facts fall out of this table and neither is in
PLAN-D17 as written.

## 2026-08-30 — Iggy Implementer (cycle) — one shared-layer breakage, reported not fixed

`tests/test_registry.py::test_declared_but_unimplemented_raises_its_own_error`
**fails** on the current tree:

    AssertionError: every declared cell is now ACTIVE, so there is nothing left
    for this test to pin and it would pass vacuously.

All seven declared cells are now in `ACTIVE` (brickwork's activation was the
last one). The test's own docstring anticipates this and says the choice is
between deleting it deliberately and keeping a cell inactive on purpose — i.e.
**it is a decision, not a bug**, and it is in `tests/`, which is not mine.
Reported rather than touched (`PATTERN.md` rule 14 / §0.8 rule 3). Nothing in
`families/graphs/cycle/` depends on it, and my cell has been active since before
this shift.

## 2026-08-30 — Iggy Implementer (cycle) — 2.5b: THE DOMINANT EIGENVECTOR IN CLOSED FORM. `a` is `4 s^2/pi^2`, derived, and the STUCK amplitude is unstuck.

Code `eigenvector.py`, artifact `reference/eigenvector.json`, 7.4 s, PASSED.
`PATTERN.md` 2.5b asks for a *semi-empirical* form. What came back is exact.

### The mechanism, which is the free fermions read in position space

In the character basis `chi_S(a) = prod_{i in S} (-1)^{a_i}` the same-sign edge
kernel does one of two things: it fixes `chi_S` when `S` is constant on the
edge, and otherwise sends `chi_S -> c(chi_{S-i} + chi_{S+j})` with
`c = q/(q^2+1)`. Read that on the **domain walls of `S`** and it says: each
wall hops one step left or right with amplitude `c/n`, and **the wall number
never increases** (two adjacent walls can annihilate; none is ever created).
So the layer kernel is block-**triangular** in the wall number and the walls
are free. That is `spectrum.py`'s free-fermion eigenvalue list, in position
space rather than in momentum space, and it is where the eigenVECTORS were
hiding.

A 2-wall character is an **arc** `A(x,l)` on the ring. Translation invariance
plus zero total momentum makes the coefficient a function of the arc **length**
alone, and the two ways a state leaves the sector — an `l=1` arc shrinking to
`0`, an `l=n-1` arc growing to `n` — are exactly a **Dirichlet condition at
`l = 0` and `l = n`**. So the profile is a sine and nothing else is possible:

    psi_j(l) = sin(pi j l/n),   lambda_j = (n-2)/n + (4c/n) cos(pi j/n).

`j = 1` is the recorded `lambda_1 = 1 - 2[1 - 2c cos(pi/n)]/n`. **The
eigenvalue is not an input here; it is the quantisation condition** — 2.5b's
collapse-two-objects-into-one, cashed.

### The form

    u_1(a) = sum_{x != y} sin(pi d(x,y)/n) Z_x(a) Z_y(a)  +  beta   (|a| even)
    u_1(a) = 0                                                      (|a| odd)

    Z_x(a) = (-1)^{a_0 + ... + a_{x-1}},  d = cyclic distance on Z_n,
    beta   = -2 n c sin(pi/n)/(1 - 2c cos(pi/n))  ->  -2 pi q/(q-1)^2.

**No fitted constant.** `beta` is the amplitude that escaped into the 0-wall
sector coming back; it is determined twice independently — by the eigenvalue
equation (`beta = (gamma+gamma')/(lambda_1 - 1)` with the escape amplitudes
`gamma = gamma' = 2c sin(pi/n)`) and by `pi_0`-orthogonality of `u_1` to the
constant (`beta = -E_{pi_0}[v]`). The two agree to `1e-15` at every `n` and `q`
in the table below. Values: `-4pi` at `q=2`, `-3pi/2` at `q=3` in the limit.

**This is the cycle's analogue of the star's hub back-reaction**, with the same
signature 2.5b describes: `O(1)` against a `u_1(0^n)` of `O(n^2)`, hence
`O(1/n^2)` in the amplitude and invisible there — but `O(1)` in the *equation*,
because the rate the equation measures is itself `O(1/n)`. Ablating it
(tooth (a)) is CAUGHT at `0.23/0.16/0.12` (`n=8,10,12`, `q=2`) by the
componentwise check and MISSED at the dominant label, where `A` is off by only
`35%/22%/15%` and falling like `1/n^2`. **Cheapest-first would have kept the
`beta`-free form**, exactly as 2.5b warns.

### Checked, in the order 2.5b asks for

1. **Componentwise eigenvalue equation**, `dev = max_a |(Ku)(a) - lam u(a)| /
   [(1-lam) max|u|]`. `n x dev` runs `2.8e-15` to `2.2e-13` over
   **`n = 5,6,7,8,9,10,12,14,16`** and **`q = 2,3,4,5`** — at the floor, and
   growing only like `2^n eps_mach`. Neither of 2.5b's failure shapes applies
   because there is no error to shape. The ablated form's `n x dev` runs
   `2.17 -> 1.14` over `n=5..16` at `q=2`: **flat-ish, not falling like
   `1/n`** — 2.5b's "look for a fast coordinate" signature, and here the
   coordinate is the wall number.
2. **Pointwise against the exact eigenvector** (dense `eigh`, symmetrised
   gauge, `n <= 12` where `cond = 3^(n/2) <= 3^6`): max relative deviation over
   **all** labels `5.1e-15` to `1.2e-11`, at `0^n` `0.0` to `7.2e-15`.
   `n = 6,8,10,12`, `q = 2,3,4`. Never an `L2` distance.
3. **Three `q`, and then a fourth**: `q = 2,3,4,5` on the equation, `2,3,4` on
   the pointwise check, `2,3,4,5` on the amplitude.

The function-direction applier `(Ku)(b) = sum_a K[b,a] u(a)` is gated against
the dense kernel as a whole object (`1.7e-16`–`4.4e-16`, `n=5,6,8`, `q=2,3`),
with the transposed applier carried as a tooth: `2.4e-1`–`6.3e-1` on the full
object and **exactly `0.00e+00` on the diagonal**, which is this family's
recorded blindness (§0.6 item 1) reproduced in a third place.

### THE AMPLITUDE, AND THE CONSTANT `a` IS NOW DERIVED

`c_1(b) = u_1(b)^2`, so the amplitude is an **evaluation**, at every label:

    A(n) = c_1(0^n) = (V + beta)^2/(E[v^2] - E[v]^2),   V = n cot(pi/2n),

with every piece a finite sum over arcs (`E_pi[chi_S] = q^{-|S|}` since
`pi(a) ~ s^{|a|}`, `s = (q-1)/(q+1)`). **`O(n^3)`, no `2^n` anywhere.** Gated
against the `2^n` route at `n <= 14` (`0.0`–`4.0e-15`, all four `q`) and
against `reference/amplitude.json`'s depth-curve `A(n)` — which shares no code
with either — at `1.4e-9`–`3.1e-5`, the upper end being that reference's own
extrapolation error at `q=3, n=16` where its plateau spread is `1.025`.

    A(n)/n^2  ->  a(q) = 4 s^2/pi^2 = 4 (q-1)^2/(pi^2 (q+1)^2)

| `q` | 2 | 3 | 4 | 5 |
|---|---|---|---|---|
| `a(q)` derived | 0.04503164 | 0.10132118 | 0.14590250 | 0.18012655 |
| `A/n^2` at `n=256` | 0.04503051 | 0.10131864 | 0.14589884 | 0.18012203 |
| ratio | 0.999975 | 0.999975 | 0.999975 | 0.999975 |

The approach is `1 - 1.638/n^2` — **the same ratio at every `q`**, which is
itself evidence the `q`-dependence is entirely in the constant. Against the
fitted record: `a = 0.04503 +- 0.00005` at `q=2` and `~0.1013` at `q=3`, and
`a(3)/a(2) = 2.249` measured against `9/4 = 2.25` exactly.

**Why `10c/(9 pi^2)` looked right at `q=2` and only there.** `10c = 10q/(q^2+1)`
reads `4` at `q=2` and `((q+1)/(q-1))^2` reads `9`, so the refuted form and the
derived one are the same number at `q=2` and at no other `q`. That is the
`q=2` collision 2.5b lists, met a fifth time on this project.

### THE MOMENTUM SELECTION RULE LEAD: it went all the way, and it is now derived

The lead in this file — `c_i(0^n) != 0` only for `k -> -k` invariant `W`, and
`c_2(0^n) = 0` exactly — is a corollary, and there is a **second** rule beside
it that the mass-balance measurement could not see:

- `psi_j(n-l) = (-1)^{j+1} psi_j(l)`, so **odd `j` sits in the even-`|a|` block
  and even `j` in the odd one**. Verified: `n x dev` at the floor for
  `j = 1..5` in the block the parity rule assigns, `n = 7,8,9,10,12`,
  `q = 2,3`.
- `sum_{l=1}^{n-1} sin(pi j l/n) = 0` for even `j`, so `u_j(0^n) = 0` for even
  `j` **identically**. Measured `c_j(0^n) = 2.4e-32`–`1.9e-31` at `j = 2, 4`.
- Non-zero total momentum kills the sum over the arc's position — the recorded
  rule.

So inside the dominant block the ladder visible at `0^n` is `j = 1, 3, 5, ...`
and the first contaminant is `j = 3`. **That is why `g_eff = 2 g_out(1)`
exactly**, the factor `2.0000` `amplitude.py` measured at every `n = 6..18` and
both `q`: it is `j: 1 -> 3` against `j: 1 -> 2`. And the whole visible
amplitude ladder follows, `c_j(0^n) -> a n^2/j^2` (measured `4.429` vs `4.503`
and `0.428` vs `0.500` at `n=10`, `q=2`, `j=1,3` — approaching from below like
the `j=1` case).

### Teeth (rule 15), all five caught

`q=2,3`, `n=8,10,12`, baseline `1.3e-15`–`9.4e-15`:

| corruption | `dev` | verdict |
|---|---|---|
| (a) `beta = 0` | 0.05–0.23 | CAUGHT by the equation, **MISSED at the label** |
| (b) `psi(l) = 1` (no Dirichlet condition) | 0.26–0.84 | CAUGHT |
| (c) `psi(l) = cos(pi l/n)` (periodic, not Dirichlet) | 2.66–7.61 | CAUGHT |
| (d) `j = 2` (the next mode, wrong parity block) | 2.19–7.17 | CAUGHT |
| (e) full `pi` instead of the block's `pi_0` (`A7`) | — | `A` off by exactly `2/(1+q^-n)`, i.e. a silent factor of 2 |

(c) is the one worth keeping: "the momenta on a ring are periodic" is the
natural guess and it is wrong, because the wall-pair problem has an absorbing
boundary at coincidence rather than a periodic one.

### What these checks could NOT have seen

- **The mixed sector.** Untouched. The spectrum transports by G2; the
  eigenvector does not (`cond m^{(x)n} = 2.618^n`).
- **The 4-wall and higher sectors.** `R_1` — the elbow's size, and the thing
  that makes rank 1 asymptotically vacuous here — lives there and is not
  computed. Nothing above changes the `Theta(n^4)` handover verdict.
- **`n > 16` on the eigenvalue equation and `n > 12` on the pointwise check.**
  The `A(n)` route runs to `n = 256` but is only *gated* to `n = 14`. It is an
  algebraic identity, so the risk is a coding error at large `n`, not a
  breakdown of the form — but it is ungated there and should be said so.
- **`q > 5`, and non-integer `q`.** The form's `q` enters only through
  `c = q/(q^2+1)` and `s = (q-1)/(q+1)` and there is no reason for a threshold,
  but no reason is not a check.
- **The dominant-label claim.** This gives `c_1` at every label, so `0^n` being
  the argmax is now checkable in closed form at any `n` — but I did not run it,
  and the recorded claim's range (`n = 7..10`, `q = 2`) is unchanged by
  anything here.
- **Odd `n` on the pointwise check** (I ran `n = 6,8,10,12` there); the
  equation check covers `n = 5,7,9`.

### One cost-model note

Predicted 15 s, actual 7.4 s (0.49x, ok). The first prediction was 100 s
against 11 s and `cap.check` called it a COST MODEL MISS; corrected in place.

---

## 2026-08-31 — Section C and section D: the four red form cells, worked

Iggy. `families/graphs/cycle/additive.py` (90 s), `relative_strong.py` (39 s),
`tests/test_cycle_forms.py` (36 tests, 3 s). Artifacts
`reference/additive.json`, `reference/relative_strong.json`. Interpreter
`/opt/miniconda3/envs/rqc-t2/bin/python`.

Route inherited from `graphs/complete`'s pass this afternoon; **every constant
re-derived, and two of them came out different in kind, not in value.**

### `additive_weak` / `measurable_weak` — DERIVED, no fitted constant

Section C's rank-`r` estimate at `r = 1`. `<pi, u_1> = 0` forces
`||u_1^+||_{L1(pi)} = ||u_1^-||_{L1(pi)}`, so the `l1` positive part collapses:

    eps_a(T)  =  lambda_1^T * max_b|u_1(b)| * E_pi|u_1|        [D]

`eps_a = 2 max_b TVD_b`, same-sign, even parity block, label `0^n`.

Checked against the exact single-row curve, level by level (rule 1, one
approximation at a time):

| level | what it adds | ratio to exact | layers |
|---|---|---|---|
| (i) rank 1, numerical `u_1` | the truncation | `1.000000` | `0.00` |
| (ii) rank 1, closed-form `u_1` | the eigenvector form | `1.000000` | `0.00` |
| (iv) **`erf` closure** (ablation) | `E_pi|u_1| -> sqrt(2/pi)` | `0.891 -> 1.025` | `-1.39 -> +0.76` |
| (iii) both limits | `(2s/pi) n * kappa` | `0.766 -> 0.870` | `-3.2 -> -4.4` |

`n = 7..14`, `q = 2, 3`; the erf and limit columns are `q = 2` (the `q = 3`
columns are `-0.20 -> +1.36` and `-1.28 -> -1.33`).

**The finding, and it is the reason not to transplant.** `graphs/complete`'s
`E_pi|u_1| -> sqrt(2/pi)` comes from `u_1` being asymptotically Gaussian under
`pi` there. **On the cycle it is not Gaussian.** Its limit law is derivable:
with `W(L) = sin(pi L/n)` the circulant symbol is exactly
`What(k) = sin(pi/n)/(cos 2pi k/n - cos pi/n) = -(2n/pi)/(4k^2 - 1) + O(1/n)`,
so `v = (1/n) sum_k What(k)|Zhat(k)|^2` and, for fixed `k`, `Zhat(k)` is
asymptotically Gaussian with variance `n S(0)`, `S(0) = (1+t)/(1-t) = 1/s`,
`t = 1/q`. Hence

    (v - E v)/(2 n S(0)/pi)  ->  X = (g^2 - 1) - 2 sum_{k>=1}(E_k - 1)/(4k^2 - 1)

`g ~ N(0,1)`, `E_k` i.i.d. `Exp(1)`, independent. Two consequences, both
checked:

- `Var X = 2 + 4 sum_k (4k^2-1)^{-2} = pi^2/4` **exactly** (residual `1.3e-12`
  at `kmax = 4000`), which reproduces `sd(v) = n S(0) = n/s` — the same
  normalisation `eigenvector.amplitude_closed_form` computes by an independent
  `O(n^3)` character sum. That agreement is what ties the law down.
- `kappa := lim E_pi|u_1| = (2/pi) E|X| = 0.6743340`, by quadrature of the
  characteristic function; direct MC of `X` gives `0.67410` (4e6 samples).
  **`X` carries no `q`** — the whole `q`-dependence cancelled into the
  normalisation — so `kappa` is universal, and that is a prediction: measured
  `0.6753/0.6811/0.6835` at `n = 128`, `q = 2/3/5`, and `0.6756 +- 0.0028` at
  `n = 256, q = 2`. Convergence is `kappa + O(1/n)` with `n(E - kappa)`
  measured `0.3` to `1.3`.

**So the `erf` closure over-reports here by `sqrt(2/pi)/kappa = 1.1832`, flat
in `n`, which is `+0.42 n` LAYERS at `q = 2`.** By section 0.3's own test —
a cost that grows with `n` cannot be absorbed into a constant — the closure is
a **structural** defect on this family, where on `graphs/complete` it was a
`+0.57`-layer calibration one. Same closure, same substitution, opposite
verdict, and the difference is a fact about the eigenvector's law under `pi`.

Deliverable:

    eps_a(T)  =  (2 s/pi) kappa * n * lambda_1(n,q)^T,   kappa = 0.6743340
              =  0.143107 n * lambda_1^T   at q = 2

with `lambda_1 = 1 - 2[1 - 2c cos(pi/n)]/n` unchanged. Verified range: exact
curve `n = 6..14`, `q = 2, 3`; the level-(i)/(ii) identity `n = 7..14`; the two
limits are asymptotic and the residual at `n = 14` is `-4.4` layers at `q = 2`
and `-1.33` at `q = 3` — **quoted, not absorbed.**

Consistency with section 0.7: `eps_r/eps_a = 2 s n/(pi kappa) = 0.9432 s n`,
against the closure's `sqrt(2 pi A)/2 = 0.7979 s n`. The `18%` is the same
`18%`.

### The additive argmax — its own claim, its own floor

Measured on the additive readout, all `2^n` labels, both parity blocks,
`n = 6..10`, `q = 2`, sampled at `eps` targets and not at grid fractions.

| block | argmax orbit | ties (labels / orbits) | exceptions |
|---|---|---|---|
| even | `0^n` | `1 / 1` | **`n = 6`: a weight-2 orbit (`{0,3}` antipodal), ties `3 / 1`** |
| odd | the weight-1 orbit | `n / 1` (`n/2 / 1` at `n = 6`) | none seen |

The even block has the larger `lambda_1`, so it is the deliverable's block.
Additive and relative argmaxes agree **as `Z_n` orbits** on `93–98%` of live
depths and permanently from `T = 8..30`; the disagreements are early and are
mostly within one orbit, which is why the tie unit is named on every row.

**Two hazards checked, one of them found live in this folder.**

- *Padded curves (registry WC8).* Nothing here pads; `same_rows` propagates
  every row to a common depth. But `curve.block_curve` gates its **TVD**
  argmax on `rel_diag > 64*floor` — the *relative* readout's floor. The
  additive curve is smaller by `~0.27 n`, so it reaches its own floor first and
  that gate is on the wrong side. `additive.py` carries `valid_to_T_additive`
  and `valid_to_T_relative` separately; measured they differ by `4` to `19`
  layers over `n = 6..10`.
- *Tie tolerance.* My first `_ties` copied `shared.notions.best_row`'s
  `top - tol*max(|top|,1)` with `tol = 1e-9`, which is an **absolute** `1e-9`
  once the readout drops below `1` — and every additive curve here ends below
  `1e-9`. It reported **128 of 128 labels tied** at `n = 8`, `T = 395`, i.e.
  the whole parity block, at exactly the depths where the claim is settled.
  Fixed here to `v >= top*(1 - tol)`. `shared.best_row` carries
  `TIE_TOL = 1e-12`, which moves the size at which the same shape bites rather
  than removing it; **reported up, not patched — `shared/` is not mine.**

### `additive_strong` / `measurable_strong` — PARTIAL, and NOT for complete's reason

The mixed sector attains the max at every depth, `n = 6..10`, by `0.24` to
`2.55` nats. Its argmax is the **single-zero orbit** (`n-1` ones), ties
`n` labels / **1** orbit, at every sampled depth.

The shape is `eps_a^mixed(T) = A_mix(n) lambda_1(n)^T` — a **plain
exponential**, and section C's rank-1 identity reproduces `A_mix` from the
mixed sector's own dense eigenvector to `1.000000, 1.000001, 1.000039,
1.000574` at `n = 6, 8, 10, 12`. So the route works; only the closed form for
`u_1^mix` is missing, and `PATTERN.md` 2.5 forbids transporting the same-sign
one (`cond(m^{(x)n}) = 2.618^n`). No number here does that.

**The Theorist's discriminating test, run.** If the shape came from
cluster-splitting cancellation it would be `lambda^T b(n)(T - T_0)`, whose
local rate satisfies `rho = lambda(1 + 1/(T - T_0))` — a **power** decay of
`rho/lambda - 1`. Measured here it is **geometric, at `lambda_2/lambda_1`**:

| `n` | `lambda_2/lambda_1` | measured per-layer decay of `rho/lambda - 1` |
|---|---|---|
| 10 | `0.969478` | `0.976130` |
| 14 | `0.988608` | `0.988387` |
| 16 | `0.992328` | `0.993842` |

against successive ratios of `0.855, 0.874, 0.888` — rising toward `1`, which
is what a `1/(T - T_0)` shape would need and this is not. **There is no
cancelling cluster on the cycle and no `b(n)`, `T_0(n)` to chase.** Complete's
`additive_strong` shape does not transfer, and `kappa_C = sum|c_i|/|sum c_i|`
is not what limits this cell.

What does limit it: the mixed top is a **continuum** (`D(1) ~ 1.8/n`,
measured `0.39/0.325/0.269/0.225` at `n = 5..8`) and the argmax label's
stabiliser in `D_n` is a single reflection, so nothing filters the
contaminating modes the way `0^n` filters them in the same-sign sector. The
plateau spread — which **is** the accuracy of `A_mix` — runs `6.4e-9` at
`n = 6, q = 2` to `2.4e-1` at `n = 16, q = 3`, and past `0.15` there is no
plateau inside float64's reach at all. That row is recorded `NOT DETERMINED`
rather than given a number.

Measured `A_mix n^3/q^n` is `16.6, 19.6, 21.8, 23.1, 23.6, 23.5` over
`n = 6..16` at `q = 2` and `4.8, 5.3, 5.5, 5.3, 4.9` over `n = 6..14` at
`q = 3`. **Not promoted to a form** — three or four usable points against a
prefactor that has not settled, and the `q = 3` column is not even monotone.

### `relative_strong` — PARTIAL: rate and leading depth law derived, amplitude not

**Half A is a theorem here.** `LAYER_RULE = edge_averaged`, which is the
gate-rule corollary's hypothesis, so `Phi^T` is PSD at every `T` and the global
pair max sits on a diagonal. Asserted rather than assumed, **both sectors**,
`n = 4,6,8,10`, `q = 2,3`, `T` odd and even: `pair/diagonal = 1` with residual
`<= 8 eps_mach`. The mixed all-ones row contributes `0` to within the row
functional floor, included and asserted rather than excluded (0.6 item 5).
**With teeth**: `tests/witness.py`'s COE ensemble at `n = 3` fires at
`1.134665` (`T = 5`) and `1.054965` (`T = 7`) same-sign, and by `3e3` to
`2.7e6` mixed. So the `4^n` pair max is a `2^n` diagonal max and section D's
memory wall is gone.

**Half B.** The mixed sector wins at every depth by `4.15 -> 12.81` nats over
`n = 6..12` (min over depths rising with `n`). Argmax: the **single-zero
orbit**, ties `n` labels / 1 orbit, `pi(argmax)/pi_max = 4.1e-3` down to
`5.1e-5` over `n = 6..10` — comfortably above any support mask.

**The rate is free** (sector similarity, G2): `lambda_1` is `spectrum.py`'s
closed form in the mixed sector too, confirmed against the dense solve to
`8e-16` at `n = 6..12`.

**The leading depth law is derived.** `T = [ln A + ln(1/eps)]/ln(1/lambda_1)`,
and `A ~ rho(n)/pi_b(b)` with `pi_b(b) = (q^2-1)/(q^{2n}-1)` fixes
`ln A = 2n ln q + O(ln n)` **whatever `rho` is** — so the undetermined
amplitude cannot reach this coefficient. With
`ln(1/lambda_1) -> 2(q-1)^2/((q^2+1) n)`:

    T(n,q,eps)  =  ln(q) (q^2+1)/(q-1)^2 * n^2 * (1 + o(1))      [D]
                =  3.46574 n^2   (q=2),    2.74653 n^2   (q=3)

Compare `graphs/complete`'s `1.155245 n^2` and `graphs/star`'s `(4/3) ln 4`:
**one derivation, three constants, none of which transfers.** Measured
`T_exact/n^2` at `eps = 1e-3`: `3.137, 3.196, 3.216, 3.223, 3.226` over
`n = 8..16` at `q = 2` — rising toward `3.466` slowly, residual `+21` to `+61`
layers, which is the `O(ln n)` amplitude term and is **quoted, not fitted**.
The two-term form with the *measured* amplitude reproduces the exact depth to
`-3.3` to `+0.8` layers at `eps = 1e-3` over `n = 8..16`, `q = 2,3`.

**Where the amplitude stops, and this is the negative result.** Theo's
orbit-mass bound `A_C <= r/(|O| pi_b(b))` is **not saturated on cycle** — he
measured `cycle -> 0`, and this file confirms it independently from a
different route (a depth curve and an eigensolve, not his projector):

| `n` | 6 | 8 | 10 | 12 |
|---|---|---|---|---|
| `c_1(b*) |O| pi_b(b)` | `0.4305` | `0.2592` | `0.1604` | `0.1038` |

Below the bound `r = 1` at every `n` and **decaying**, so there is no constant
to recognise. `sigma(b*) = c_1(b*) pi(b*)` is `7.2e-2` down to `8.7e-3`, so the
amplitude is well conditioned (0.3's `2 eta/sqrt(sigma)`); the problem is not
precision. The object that would supply it is the mixed sector's dominant
eigenvector, which this family does not have.

Two independent amplitude routes are run and cross-checked: the depth curve
over-reports the eigensolve's `c_1(b*)` by `0.03%, 0.5%, 2.7%, 8.2%` at
`n = 6, 8, 10, 12`, which is exactly the plateau spread and in the direction
positive contamination predicts. **Quote the projector value where it exists.**

**Reach, and which resource.** Half A removed section D's `2^n x 2^n` array,
so what is left is the dense propagation's own wall. The readout
`|w(b)|/pi_b(b)` sits `2n ln q` nats below the vector norm — `9.6` decades at
`n = 16` against float64's `15.95` — but the **headroom is flat in depth**
(`4.6e10` at `n = 16` from `T = 60` to `T = 1233`), because `|w(b)|` and
`||w||_1` decay at the same rate. So the depth wall is `||w||_1` hitting the
row-functional floor, not the ratio degrading, and the `n` wall is the dense
`2^n` route: this family has **no per-row symmetry reduction**, so `n = 18` is
`0.01 GiB` but `n = 24` is not, and there is no lumped chain to fall back on.
That is the difference from `graphs/complete`, which reached `n = 518`.

### Two things I did not do, deliberately

- **I did not transport `u_1^same` through the sector similarity**, although I
  checked that the similarity itself is exact in the direction that would be
  used (`M K_same M^{-1} = K_mixed` to `5.9e-16`, `n = 4, 6`, `q = 2, 3`, with
  `M = m^{(x)n}`, `m = [[1,-1],[q+1,q-1]]`). 2.5 forbids the numerical
  transport and the reason is conditioning, not principle — so a **symbolic**
  transport is a live derivation route for the mixed eigenvector and is
  proposed to the Theorist rather than attempted here. In the character basis
  `m` acts as `[[q, 2], [-q, 0]]`, which is what makes it worth someone's time.
- **I did not fit `A_mix(n)` or `A_mix^rel(n)`.** Both have a measured `n`
  trend that a three-parameter form would sit on comfortably, and neither has
  enough converged points to earn one.

### `C/A` (section C 2.3b)

Still not computable by a route this project licenses. Reported instead: `A`,
`r = 1`, `g_out(1)` and `D(1)` at `n = 8, 10, 12` — `D(1) = 0.884, 0.632,
0.469` with `n^2 D(1) = 56.6, 63.2, 67.5`, i.e. `D(1) -> 0` and there is **no
legal rank** by the spectral test, while the same-sign curve is a single
exponential anyway because the stabiliser of `0^n` kills the live contaminants.
Both halves quoted, per `README.md`'s standing instruction.

### Cost model

`additive.py` predicted 110 s, actual 90.0 s (0.82x). `relative_strong.py`
predicted 100 s, actual 38.5 s (0.39x) — the second is a miss in the safe
direction and is left as recorded rather than tuned, since the `n = 16` curves
dominate and their cost is machine-dependent.

### F42 applied (same pass)

`theory_working_notes.tex`'s Dominant-label subsection no longer says
`T >= 3n`. It carries the measured `T*(n,q)` table, the `n = 7` counterexample
(`T = 21,22,23` do not merge; ratios `0.890, 0.928, 0.965`; argmax the weight-2
orbit label `17`, tie 7), the `q = 3` row, and the rider that `T >= 3n + 3` is
fitted to four points.

**Reproduced before transcribing**, on my own scan: `q = 2`, `n = 7..10` gives
`T* = 24, 26, 27, 30`; `q = 3`, `n = 5..8` gives `9, 11, 12, 14`. Exact match.

**One thing the finding did not carry, added.** The `never` entries at
`n = 4, 5` are only `never` if the scan is gated to live depths. Ungated, my
first scan reported `T* = 116` and `180` at `q = 2` — the two curves meeting at
`eps_r ~ 1e-13`, i.e. inside roundoff, which is not a merge. A merge threshold
without a live-depth gate is the same shape of error the finding is about.

**Not done, and not mine:** part (3), the `theory/all_families.tex` §D entry
("merge, **stated**" should read "measured `[V]`, `T >= T*(n)` tabulated").
Reported up. The PDFs (`theory_working_notes.pdf`, `theory.pdf`) are stale —
no LaTeX on this machine.
## 2026-09-02 argmax_check.py

Verify/refute: is the fixed probe b=(1<<n)-2 the argmax over all 2^n labels for additive_strong, per sector? (4 row(s), `families/graphs/cycle/results/argmax_check.json`)

- n=8 same: single-zero is NOT the argmax: true max T_reach=109 (label: all-zero) vs probe T_reach=62 (ratio 1.758x)
- n=8 mixed: single-zero (this site) IS the argmax (T_reach=137, tied with the global max)
- n=12 same: single-zero is NOT the argmax: true max T_reach=198 (label: all-zero) vs probe T_reach=125 (ratio 1.584x)
- n=12 mixed: single-zero (this site) IS the argmax (T_reach=282, tied with the global max)

## 2026-09-03 rank-8 sweep to n=22

`families/graphs/lps/rank_r_sweep_local.py 22 cycle --k 8` for the cross-family figures (`rank_r_addstrong_cayley.py`, `lightcone_vs_measured.py`), extending the rank-8 route past the n=16/20 already on disk. Rank 8 is legal in both sectors at n=18, 20, 22 (`8 in legal_ranks`), so all three land as filled points.

`T_reach_by_r['8']` (query row the fixed cross-family probe `b=(1<<n)-2`, not this family's own argmax label -- see `rank_r_sweep_local.py`'s docstring):

| n | same | mixed |
|---|---|---|
| 18 | 217.8 | 569.6 |
| 20 | 247.3 | 683.8 |
| 22 | 275.7 | 807.3 |

n=18 and n=20 ran as one `--sector both` invocation (34s, 130s respectively -- comfortably under the 600s cap). n=22 did NOT: three separate `--sector both` attempts each ran past 600s wall-clock without finishing even the `same` sector's solve (killed each time), despite the standalone-sector runs converging in 190-215s (same) and 390-515s (mixed) individually -- ARPACK restart-count variance under shared-machine load (`os.getloadavg()` 2.7-4.9 across attempts), not a fixed cost. Worked around by running `--sector same` and `--sector mixed` as two separate invocations and merging the two single-row result files by hand into one `rank_r_sweep_n22__graphs_cycle.json` (script unchanged; the merge and the reason for it are recorded in that file's own `note` field). Both sector runs individually stayed inside the 600s cap.

`figures/lightcone_vs_measured.py`'s `cycle` series previously only read `load_cycle_dense_exact()` (exact/dense, n <= 16). Added a rank-8 fallback (`dedupe_prefer`, same pattern as `prism`/`tree`) so n=18, 20, 22 now show up there too, provenance `rank 8`. Re-ran both figures; `rank_r_addstrong_cayley.py` now reports "rank 8: cycle 6" (was 3) and the lightcone figure's cycle last-point moved from n=16 to n=22 (measured/MC ratio 3.47 at n=22, close to the n=16 value -- no sign the ratio is drifting at the new n).

## 2026-10-20 exact dense push (campus cluster)

`exact_dense.py` runs via `cluster/cc_chain.sbatch` (self-resubmits on exit 3), tasks in `cluster/tasks_graphs/dense.txt`, results `families/graphs/cycle/results/exact_dense/`. [VERIFIED] laptop path n=14 end-row T_reach(1e-3)=711.196 matches exact_addstrong_check. All numbers exact (dense 2^n float64, no truncation); additive_strong from the single-zero mixed row (argmax verified n<=12 only), zero row = same sector b=0. Finished by handback: n=22-26 (see report); n=26-32 still running.
Finished (exact dense, T_reach(L1=1e-3), T/n): single-zero mixed row [argmax verified n<=12] n=22 808.0 (36.7), 24 940.4 (39.2), 26 1081.6 (41.6); b=0 same row n=22 426.1 (19.4), 24 472.8 (19.7), 26 519.8 (20.0). Wall 36/200/842 s (16 threads). n=28-32 running as chain jobs dn_c*; n=34 dropped by user decision.
Addendum: cycle b=0 same row n=28 finished: T_reach 567.1 (T/n 20.3), wall 1237 s, exact dense.
Addendum: cycle single-zero mixed row n=28: T_reach 1231.5 (T/n 44.0), wall 1834 s, exact dense [single-zero row].
Addendum (2026-10-21): cycle b=0 same row n=30: T_reach 614.6 (T/n 20.5), wall 5730 s; n=32: 662.4 (T/n 20.7), wall 16292 s, 131 GB. Exact dense.
Addendum (2026-10-21): cycle single-zero mixed row n=30: T_reach 1390.0 (T/n 46.3), wall 10165 s; n=32: 1557.1 (T/n 48.7), wall 42960 s, 98 GB. Exact dense [single-zero row; argmax verified only n<=12].
