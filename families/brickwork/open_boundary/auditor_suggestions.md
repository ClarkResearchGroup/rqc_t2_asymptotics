# Auditor suggestions — Brickwork — open boundary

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

# Review C23 — 2026-09-01, Adam Auditor (the multiplet-cut audit)

*Interpreter `/opt/miniconda3/envs/rqc-t2/bin/python` (3.14.7, numpy 2.5.2).
The spectral object here is the **period** operator — one even layer followed by
one odd layer, applied through `shared.kernels.apply_layer` twice over
`ensemble.layers(n)`'s cycle — not a single layer, because this family's
depth-`T` kernel is not a power. It is **not** reversible, so the symmetrised
`sign(K) sqrt(K K^T)` gauge every `graphs/*` file uses is not a similarity here
and returns wrong eigenvalues; everything below uses `np.linalg.eigvals` on the
stochastic block, which is why the numbers differ from what a graph-family
recipe would print. I changed no code.*

### [correctness] F79 — this cell's mixed sector is exactly two-fold at EVERY level, so only even ranks are legal cuts there; and `spectrum.py`'s "multiplicity ONE for every value" is a one-parity-block statement — OPEN (hazard, no live consumer)

**Where:** `families/brickwork/open_boundary/spectrum.py`, the module docstring
(*"... each with multiplicity one"*) and `distinct(ev, tol=1e-9)`;
`stage_multiset`, which checks the whole nonzero spectrum of **one parity
block**.

**Finding, part 1 — the multiplicity-one claim is true and is scoped to one
parity block.** Measured, period operator, `q = 2`, top levels with
multiplicity, same-sign parity blocks and mixed:

```
n=8  same p0:  1.0 x1  0.546274170 x1  0.320000000 x1  0.174807734 x1  0.093725830 x1
n=8  same p1:  1.0 x1  0.546274170 x1  0.320000000 x1  0.174807734 x1  0.093725830 x1
n=8  mixed  :  1.0 x1  0.546274170 x2  0.320000000 x2  0.174807734 x2  0.093725830 x2
n=10 mixed  :  1.0 x1  0.578885438 x2  0.418885438 x2  0.242486680 x2  0.221114562 x2
```

The two parity blocks are **exactly isospectral** — entry for entry, `n = 6, 8,
10`, `q = 2, 3` — and the mixed spectrum is their union, so **every** mixed
level is two-fold. `spectrum.py`'s prediction is correct on the object it
checks; carried to the mixed sector it is exactly wrong.

**Consequence, and it is the actionable one: in this cell's mixed sector the
legal ranks are the even ones.** `r = 1`, `r = 3`, `r = 5` each land strictly
inside a doublet, which is `lem:orbitamp`'s failure hypothesis
(`theory/convergence_reductions.tex` `rem:orbitcutinside`) and breaks silently.
This is the same structure `graphs/path` has, for the same reason
(`prop:mixedparity` plus isospectral parity blocks) — **and it is a different
ensemble, so it is a second instance and not the same one**: `graphs/path`
draws one edge i.i.d. per layer, this cell applies `~n/2` gates in alternating
disjoint layers, and the two spectra are not the same numbers.

**No live consumer.** `phase0.py`, `phase1.py`, `tn_leader.py`, `tn_phase.py`
and `spectrum.py` contain no rank-`r` eigenvector truncation: `phase1.py` reads
a decay rate, `tn.py`'s MPS truncation is a *threshold* cut
(`k = count_nonzero(s > rtol*s[0])`) which cannot split an exactly degenerate
Schmidt pair — equal singular values are kept or dropped together — and its
`chi_max` branch raises rather than truncating (`raise_on_cap=True` at every
call site; I grepped, there is no `raise_on_cap=False` anywhere). **So no
recorded number in this cell is wrong.** The finding is a hazard for the next
spectral module written here.

**Finding, part 2 — `distinct(ev, tol=1e-9)` is a fourth uncalibrated
degeneracy tolerance in the repo.** `graphs/cycle` has `DEGEN_TOL = 1e-10` in
two files with two different calibrations; `graphs/cycle/additive.py` has a bare
`1e-10`; this is `1e-9`, with no statement of what it is measured against. It is
used to *decide the multiplicity claim the whole `stage_multiset` argument
rests on*, and the same constant is used as the "above `tol`" filter for
non-zero — two different jobs on one number.

**Suggested fix.**

1. One sentence in `spectrum.py`'s docstring: *"multiplicity one holds **within
   one parity block**. The two blocks are exactly isospectral (measured,
   `n = 6, 8, 10`, `q = 2, 3`), so `prop:mixedparity` makes every mixed level
   two-fold and the legal ranks in the mixed sector are the even ones."*
2. Split `distinct`'s `tol` into two named arguments — `zero_tol` (what counts
   as a nonzero eigenvalue) and `degen_tol` (what counts as one level) — and
   calibrate the second from both sides on this cell's own spectrum, as
   `graphs/cycle/spectrum.py` does. The measurement to record: the largest split
   this route puts inside a genuine multiplet is `3.8e-15` (`n = 10`, `q = 3`,
   mixed, `np.linalg.eigvals` on the stochastic block); the smallest genuine gap
   in the top 12 is `1.3e-3` (`n = 10`, `q = 2`, same-sign parity 1), measured
   over `n = 6, 8, 10` and `q = 2, 3`, both sectors and both parity blocks.
3. Note in the docstring that a **non-symmetric** solve is being used, so its
   noise floor is not the `eigh` one: measured on `graphs/path`'s comparable
   mixed block, `eigvals` splits an exactly degenerate pair by up to `3.9e-14`
   at `n = 12` against `5.1e-15` for `eigh` on the symmetrised gauge — a factor
   `~8` and growing in `n`. Any tolerance carried here from a `graphs/*` file
   was calibrated on the wrong solver.

### What I could not check on this cell, and why

- **`n > 10`.** The period operator needs two full `apply_layer` passes over a
  `2^n x 2^n` right-hand side; `n = 12` was outside the 120 s script cap once
  both sectors and both `q` were included.
- **`q > 3`.** Not run.
- **The TN route's accuracy.** `tn.py` was read only for its truncation policy.

---

# Review C27 — 2026-09-02, Adam Auditor (the conditionality registry)

*Assignment: a per-family, per-notion registry of what each published number
rests on — `CONDITIONALITY.md` at the repo root. One finding here, in two parts;
both are about what is **not recorded** rather than about a wrong number, and I
measured nothing on this family this pass (said plainly, because an unchecked
item reported as fine is a liability).*

### [correctness] F114 — `relative_weak [256, trusted]` on the board rests on two unproved claims verified to `n = 16`, and neither claim has a recorded MARGIN — OPEN

**Where:** `status/status.json` `brick/open.data.relative_weak = [256, true]` and
`anticoncentration = [256, true]`; `README.md` "Notes", the paragraph ending
*"both `[V]` and neither proved. The route did not make those claims safer; it
made everything except them cheaper."*

**Finding, part 1 — the board.** That README sentence is exactly right and it is
the only place it is said. The board shows `relative_weak` green at `256` in the
same colour as `spectral_gap`, which is an eigenvalue and rests on nothing. The
two claims underneath are:

- **the dominant label** — exhaustive over all `2^n` labels at `n = 4, 6, 8, 10`
  (to depth 57), exhaustive over the `2^ceil(n/2)` row classes to `n = 16`
  (`57.9 s`; `n = 20` is `~7 min` and out of cap), with the exception below
  `T = 4` recorded *with a number* (`n = 10, T = 1`: the leader is `0101010101`
  and the claimed label sits at `0.2046`);
- **the diagonal collapse (`A1''`)** — and for this layer rule `A1''` is proved
  at **odd depth only** (`theory/convergence_reductions.tex` §3, the brickwork
  row; the parity is *opposite* to the i.i.d. families'). The depths
  `relative_weak` is read at include both parities. So at even depth the collapse
  here is neither proved nor inherited; it is measured, to `n <= 16`.

`anticoncentration [256, true]` is **not** affected — it is a single kernel
entry, not a max over labels — and neither is `spectral_gap`. The finding is
narrow and it is exactly the `relative_weak` cell.

**Suggested fix (data only, no renderer change).** Give this family an
`identified_to` entry, the mechanism `perfect_matching` already uses and
`render.py` already honours by capping the displayed `n`:

```json
"identified_to": {"brick/open": {"relative_weak":
  [16, null, "q=2, even n. TWO claims: the dominant-label claim (exhaustive over
   2^ceil(n/2) row classes to n=16, over all 2^n labels to n=10, exception at
   T<4) AND the diagonal collapse, which A1'' proves at ODD depth only for this
   layer rule and which is measured to n<=16 at even depth. Above n=16 the value
   is eps_diag at ONE label: a lower bound on the notion. Adam F114."]}}
```

The `n = 24..256` values are not withdrawn and should not be — they are the
paper's own experiment five times past the paper's sizes, and they are the best
available lower bound.

**Finding, part 2 — the missing margin, and this is the actionable half.** Both
claims are recorded **categorically** ("the argmax is the class", "the collapse
holds"), and neither has a margin with a direction in `n`. That is the one field
that converts "measured to `n = 16`, used at `n = 256`" into an argument rather
than a hope. Two numbers, both computable inside the cap on machinery this folder
already has:

1. **the dominant-label margin.** The argmax is an exactly tied class of
   `2^floor(n/2)` labels, so the informative quantity is the ratio of the class
   value to the best label **outside** the class. `tn_curves.max_over_classes`
   already enumerates every class at `n <= 16`; recording
   `runner_up_class_ratio` per `n` and per depth costs nothing extra and gives
   the trend. If it rises toward 1 the extrapolation to `n = 256` is thin; if it
   falls, the claim is as safe as `graphs/star`'s (whose ratio falls
   `0.51 -> 0.42` over nine sizes and is why that claim extrapolates).
2. **the even-depth collapse margin.** The dense states in the same routine
   already check the collapse. Record `pair_max / diag_max` per depth and per
   parity, not the boolean. If it is `1.000000` at even depth to `n = 16`, that
   is a far stronger statement than "checked" and is worth saying; if it drifts,
   the drift is the extrapolation risk and is currently unmeasured.

**Precedent from inside this folder, which is why I am confident these are the
right two numbers.** The `f(n,q,eps)` residual is recorded with its trend, its
deceleration, and *two* extrapolating ansätze that disagree by a factor of two,
with the conclusion **"so no limit is quoted"**. That is the standard the rest of
the repo is being asked to meet in `CONDITIONALITY.md`; the two label claims in
this same file do not yet meet it.

**What I did not check:** I ran nothing on this family this pass. Both parts
above are from reading `README.md`, `ensemble.py`, `tn_curves.py`'s call sites
and `status.json`. The measured numbers I quote are this folder's own.
