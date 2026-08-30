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
