# Auditor suggestions — Brickwork — periodic boundary

*Written by the auditors, worked by the Implementer. Per
`Planning/agent-team-layout.md`.*

Every finding is tagged `[correctness]` or `[speed]` and is meant to be
actionable — a finding the Implementer cannot act on without asking a follow-up
question isn't finished.

Entry format:

> ### [correctness] <short title> — OPEN | APPLIED | REJECTED
> **Where:** file and line.
> **Finding:** what is wrong, and the concrete case that shows it.
> **Suggested fix:** or "unclear — needs discussion".
> *(if REJECTED: why, so it isn't re-raised next review)*

Resolved entries stay, marked APPLIED or REJECTED. A rejected finding without a
recorded reason gets found again by the next audit and costs the same time twice.

Filing a finding here does not notify anyone: the auditor also creates a
follow-up task in `_agents/TASKS.md`.

No findings yet.

---

# Review C20 — 2026-08-30, Adam Auditor

*Interpreter `/opt/miniconda3/envs/rqc-t2/bin/python` (3.14.7, numpy 2.5.2).
Dense `2^n` route through `families.brickwork.cycle_driver.apply_cycle`,
same-sign, closed-form reference; readout gated bitwise (`0.000e+00`) against
`shared.notions`.*

### [correctness] F46 — `Claim cl:anti` reproduces and is stated **narrower** than it holds; the `n=4` exception is real and is the thing that gets dropped when the claim travels — OPEN (widen the range; nothing here is wrong)

**Where:** `families/brickwork/periodic_boundary/theory_working_notes.tex`, the
`\begin{claim}[anticoncentration = relative_weak, exactly]` (`cl:anti`).

**Finding, part 1 — reproduced, and over a wider range than claimed.** The
claim is stated for *"every depth of the window `eps_r in [1e-3, 1e-1]`, for
even `6 <= n <= 12`, `q=2`"*. Measured here at `n = 6, 8, 10`, `q=2`, at
**every** live depth `T = 1..150` (live = `relative_weak > 1e3 *
row_functional_floor(n)`), not only inside the window: ratio
`anticoncentration/relative_weak = 1.000000000` at every one, argmax pair
`(0,0)`, tie count 1, `pi(argmax)/pi_max = 1.000`. The merge on this cell is not
a window phenomenon — it holds from `T=1`. `n=12` not checked here (dense cost).

That is a stronger fact than the file claims and worth claiming, because it is
what distinguishes this cell from `graphs/complete` and `graphs/cycle`, where
the same merge holds only above a measured `T*(n)` that grows with `n`
(`18, 21` and `26, 30` at `n=8, 10`, `q=2`). **On this cell there is no `T*`;
on those two there is.** The file's "the label step is trivial and the two
notions are one computation" is therefore true here in a stronger sense than on
the graph cells, and saying so protects the reader from carrying the graph
cells' depth caveat here or this cell's depth-freedom there.

**Finding, part 2 — the `n=4` exception reproduces exactly and is the part that
does not travel.** Measured `n=4`, `q=2`: ratio `0.129600000` at `T=10` and
`0.129600165` at `T=20`, argmax pair `(5,3)` — **off-diagonal**, tie count 16.
That is this file's own `0.1296` to five digits. The exception is correctly
recorded here.

It is **not** recorded in `theory/all_families.tex` §D, which reads
"`brickwork/periodic` — merge, *exactly*, ratio `1.000000000`" with no size
range and no exception. That is the assembled table dropping a caveat the cell
states; filed to the Manager, whose file that is, not as a defect in this one.

**Suggested fix.**

1. Widen `cl:anti`'s stated range from the `eps_r` window to *"every live depth
   `T=1..150`"* at `n=6,8,10`, keeping the window statement for `n=12` where
   only that was measured. State it as `[V]` with the live-depth definition
   (`> 1e3 x row_functional_floor(n)`) written out, since "every depth" without
   a floor is not checkable.
2. Add `q` to the range — everything here is `q=2`. On `graphs/complete` and
   `graphs/cycle` the analogous thresholds move by a factor `~2` between `q=2`
   and `q=3`, so `q`-independence is a prediction on this cell, not a
   measurement.
3. Keep the `n=4` line adjacent to the claim, not two paragraphs below it: it
   is the one datum that stops the claim being read as a brickwork fact, and
   the auditor's standing note is that a caveat below its step scores as present
   to a grep and absent to a reader.

---

# Review C23 — 2026-09-01, Adam Auditor (the multiplet-cut audit)

*Interpreter `/opt/miniconda3/envs/rqc-t2/bin/python` (3.14.7, numpy 2.5.2).
The spectral object is the **period** operator (even layer then odd layer,
`ensemble.layers(n)`'s cycle applied through `shared.kernels.apply_layer`), not
a single layer. It is not reversible, so `np.linalg.eigvals` on the stochastic
block is used throughout — the `sign(K) sqrt(K K^T)` gauge that every `graphs/*`
file uses is not a similarity here and returns wrong eigenvalues. I changed no
code.*

### [correctness] F80 — this cell has `graphs/cycle`'s momentum `+-k` doublet, so an `r = 2` cut in its mixed sector is illegal, and its same-sign odd-parity block has a degenerate `lambda_1` so `r = 1` is illegal there — OPEN (hazard, no live consumer)

**Where:** no live code — this is a fact about the cell's spectrum that nothing
here records, and it is the same defect that was found and fixed on
`graphs/cycle` in `226d7b1`.

**Finding.** Measured, period operator, `q = 2`, top levels with multiplicity:

| block | `n = 6` | `n = 8` | `n = 10` |
|---|---|---|---|
| mixed | `0.2304000` x1, `0.1024000` **x2** | `0.29841547` x1, `0.20480000` **x2** | `0.33510835` x1, `0.26808668` **x2** |
| same, parity 0 | `0.2304000` x1, `0.0` x12 | `0.29841547` x1, `0.05120000` **x4** | `0.33510835` x1, `0.12800000` **x4** |
| same, parity 1 | `0.1024000` **x2** | `0.20480000` **x2** | `0.26808668` **x2** |

(each cell lists the two largest levels *below* the unit eigenvalue, which is
`x1` in every block; `x` is the multiplicity.) So:

- **mixed:** `lambda_1` is simple and `lambda_2` is a doublet. `r = 1` is legal,
  **`r = 2` lands strictly inside the doublet**, `r = 3` closes it. That is
  `graphs/cycle`'s situation, rank for rank.
- **same-sign, odd parity:** `lambda_1` **is itself a doublet**, at every size
  measured, so **`r = 1` is illegal in that block** — the case the brief asks to
  check rather than assume. It is legal in the even-parity block, where
  `lambda_1` is simple.
- **same-sign, even parity:** `lambda_2` has multiplicity **4** from `n = 8`
  (`0.0512` x4, `0.128` x4), so `r = 2, 3, 4` are all illegal there and the
  closing cut is `r = 5`.

The mixed rows are the union of the two parity rows, entry for entry
(`lambda_1(mixed) = lambda_1(same, even)`, `lambda_2(mixed) = lambda_1(same,
odd)`), which is `prop:mixedparity` holding on this cell — worth recording on
its own, since the proposition is stated for the grid and measured on three
other families.

The mechanism is the ring's rotation symmetry — momentum `+k` and `-k` are
degenerate — and it is the *same* mechanism as `graphs/cycle`'s, arriving
through a different layer rule (alternating disjoint half-layers rather than one
i.i.d. edge). **The numbers are completely different and must not be carried
across**; what carries is the structure.

**No live consumer, and I checked rather than assumed.** `phase0.py`,
`phase1.py`, `tn_leader.py`, `tn_phase.py` and this cell's `ensemble.py` contain
no rank-`r` eigenvector truncation; `phase1.py` reads a decay rate and the TN
route truncates on a *threshold* of singular values, which cannot split an
exactly degenerate Schmidt pair. **No recorded number in this cell is wrong.**

**Suggested fix.** Record the structure before a module needs it — a short
paragraph in `theory.tex`'s spectral section, or a `stage_multiplicity` in a new
`spectrum.py` here, saying:

> The period operator's mixed `lambda_2` is a momentum `+-k` doublet and the
> same-sign odd-parity block's `lambda_1` is one (measured, `n = 6, 8, 10`,
> `q = 2`). Legal cuts: mixed `r = 1` and `r = 3`, not `r = 2`; same-sign
> even-parity `r = 1`, not `r = 2`; same-sign odd-parity **no rank below 2**.
> A cut inside a doublet breaks `lem:orbitamp` silently
> (`theory/convergence_reductions.tex` `rem:orbitcutinside`), so any future
> amplitude or projector read here must call the shared gap check first.

The second half of the value is the negative: this is the *third* cell in the
grid with a top-of-spectrum degeneracy that a rank cut can split, after
`graphs/cycle` (doublet) and `graphs/star` (`(n-2)`-fold), and the first where
it hits `r = 1`. **"`r = 1` cannot split anything" is false in this repo**, and
this cell is the counterexample.

### What I could not check on this cell, and why

- **`n > 10` and `q > 3`.** Two `apply_layer` passes per period over a
  `2^n x 2^n` right-hand side; `n = 12` did not fit the 120 s cap with both
  sectors and both `q`.
- **Whether the doublets are exact or `O(q^-n)`-split.** They come back at
  `<= 4e-15` at every size measured, which is the solver's floor, so "exact" is
  consistent with the data and is not established by it. The ring's rotation
  symmetry is the reason to expect exact, and I did not prove it.
- **Odd `n`.** Only even `n` was run; the odd-`n` ring has a different bond
  structure and its degeneracies may differ.

---

# Review C27 — 2026-09-02, Adam Auditor (the conditionality registry)

### [correctness] F116 — `relative_weak [40, trusted]` rests on a dominant-label claim verified to `n = 12`, and the shortcut that makes it cheap IS the unproved thing — OPEN

**Where:** `status/status.json` `brick/peri.data.relative_weak = [40, true]`;
`README.md` "What is known", the `anticoncentration = relative_weak` bullet.

**Finding.** Two claims sit under the `n = 16..40` matrix-product values and
neither is on the board:

1. **the dominant label** is the all-symmetric even-bond wall class (**not** the
   paper's entangled-boundaries label, which is beaten by a factor growing to
   `16x` by `n = 10` — a *favourable* direction, and the only recorded margin
   trend on this family). Verified `[V]` at `n = 6, 8, 10, 12`, `q = 2`.
2. **`anticoncentration = relative_weak` exactly**, ratio `1.000000000` at every
   depth of the `[1e-3, 1e-1]` window, `n = 6, 8, 10, 12`, `q = 2`, **with
   `n = 4` a recorded exception (`0.1296`)**.

The second is what makes the cheap route legitimate — the max over labels
collapses onto a single entry — and it is *itself* the measurement, to `n = 12`,
carried to `n = 40`. **A conditional hiding inside a shortcut rather than inside
a claim** is harder to see than one hiding inside a claim, because a shortcut
looks like an optimisation. `README.md` states both facts correctly; nothing
above the folder does.

Neither `anticoncentration [40, true]` nor `spectral_gap [40, true]` is affected
— the first is a single kernel entry by definition and the second an eigenvalue.
Note that the *identity* between them is the conditional, not either endpoint.

**Suggested fix.** One data edit, no renderer change (`render.py` already caps
the displayed `n` at `identified_to[0]`):

```json
"identified_to": {"brick/peri": {"relative_weak":
  [12, null, "q=2, even n. TWO claims: the all-symmetric even-bond wall class is
   the argmax ([V] n=6..12), and anticoncentration = relative_weak exactly ([V]
   n=6..12, n=4 an exception at 0.1296) -- the identity is what licenses reading
   the max off one entry. Above n=12 the value is a single-label lower bound on
   the notion. Adam F116."]}}
```

And, as on the open cell (F114): record the **runner-up ratio to the best
out-of-class label** per `n` alongside the `16x` beat over the paper's label. The
`16x` is a margin over a *specific rival*, which is a different and weaker
statement than a margin over the *nearest* rival, and only the second one
licenses an extrapolation to `n = 40`.

**What I did not check:** nothing was run on this family this pass; every number
quoted is this folder's own.
