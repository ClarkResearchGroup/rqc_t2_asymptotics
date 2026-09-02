# Auditor suggestions — Path graph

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
Dense `2^n` route, same-sign, closed-form reference; readout gated bitwise
(`0.000e+00` relative disagreement) against `shared.notions.anticoncentration`
and `shared.notions.relative_error(..., strong=False)`.*

### [correctness] F44 — `anticoncentration` is NOT `relative_weak` on the path; the cell was unaddressed and the answer is the negative one — APPLIED (numerics and `README.md`); the `theory.tex` wording is routed to that file's owner

**Where:** nothing in `families/graphs/path/` states this either way, which is
the point. `theory/all_families.tex` §D lists this cell as **"not addressed
anywhere"** and its table header formerly read "`=` relative weak" across all
seven rows. Measured here so it stops being an assumption.

**Finding.** The merge is **false on the path at every size and depth
reachable**, and unlike `complete` and `cycle` there is no depth threshold: it
never merges.

`q=2`, dense, live depths `T = 1..200` (live = `relative_weak > 1e3 *
row_functional_floor(n)`): `0` merging depths out of `196, 200, 200, 200, 200,
200, 200` at `n = 4..10`. Ratio `anticoncentration/relative_weak` at fixed
depth:

| `T` | `n=4` | `n=6` | `n=8` | `n=10` |
|---|---|---|---|---|
| 40 | `0.0895` | `0.2316` | `0.3458` | `0.3858` |
| 80 | `0.0895` | `0.2330` | `0.3831` | `0.4824` |
| 120 | — | `0.2330` | `0.3861` | `0.5086` |

Climbing with both `n` and `T`, and not converged. `q=3`, `T=1..150`: still
`0/150` at `n=4..8`, ratio `0.270, 0.404, 0.509, 0.594, 0.663` at
`n=4,5,6,7,8` — so raising `q` moves it towards `1` without reaching it, and
the negative result is not a `q=2` artefact.

**The argmax, named, with its attainment.** The argmax pair is on the diagonal,
`(b,b)` with `b` the label that is **antisymmetric on the two endpoints and
symmetric in the bulk** — `b = 2^{n-1} + 1` in `shared/kernels`' site-0-is-MSB
convention (`9, 33, 129, 513` at `n = 4,6,8,10`), `|b| = 2`, **tie count 1** for
`n >= 5` (tie count 1 at `n=4` too, at depths above the floor).
`pi(argmax)/pi_max = s^2 = 0.111` at `q=2` and `0.250` at `q=3`, where
`s = (q-1)/(q+1)` — i.e. it is **not** at the extreme of the reference, and it
is not the collision label.

**This is the same label `brickwork/open_boundary` reports** (its
`theory_working_notes.tex`, on the dominant label: *"preparing an antisymmetric state on the two endpoints of
the line and a symmetric state in the bulk"*, and
`belkin_2designs.tex:432` for the source). It is worth saying explicitly that
the two cells agree on the label while differing in the layer rule, because
`_agents/correctness-auditor/notes.md` item 4 warns against the converse move —
`brickwork/open` and `graphs/path` are **not** the same ensemble
(`alternating_disjoint` against `edge_averaged`), and here they happen to share
a dominant label. Shared label, different object; the agreement is measured on
each separately, not inherited.

**Consistency with `theory/all_families.tex` §B.** §B reports
`relative_weak/anticoncentration` at depth 30 as `4.393, 3.175, 2.957` at
`n=6,8,10`; the reciprocals `0.228, 0.315, 0.338` are consistent with the
`T=40` row above once the depth difference is allowed for. So §B and this
measurement are the same fact; **§D's table, in the same document, records this
cell as unaddressed.** That is a document contradicting itself across sections —
reported to the Manager, whose file it is.

**Suggested fix (for this family's owner).**

1. Add a "Dominant label" subsection to `families/graphs/path/theory.tex`
   stating: same-sign argmax pair is `(b*,b*)` with `b*` the two-endpoints
   antisymmetric label, tie count 1, `pi(b*)/pi_max = s^2`, verified `[V]`
   `q=2` `n=4..10` `T=1..200` and `q=3` `n=4..8` `T=1..150`; hence
   `anticoncentration < relative_weak` strictly, with the ratio table above.
2. State the consequence in the direction that is safe:
   **anticoncentration is a strict lower bound on this cell**, so any depth read
   off it under-reports — the certificate-manufacturing direction
   (`approximations.tex` H1).
3. Do **not** state the ratio as converging to 1. It is climbing at every `n`
   and `T` measured and there is no evidence either way; the open cell's file
   makes the same careful non-claim (`0.61-0.65` at `n=12`, *"climbing towards 1
   but not there"*) and that wording is the right precedent.

---

# Review C23 — 2026-09-01, Adam Auditor (the multiplet-cut audit)

*Interpreter `/opt/miniconda3/envs/rqc-t2/bin/python` (3.14.7, numpy 2.5.2).
Kernel from `shared.kernels.apply_layer` over the `n-1` single-edge gate sets;
mixed block is the `2^n - 1` live labels; symmetrised as `sign(K) sqrt(K K^T)`.
I changed no code.*

### [correctness] F76 — this cell's mixed sector is exactly two-fold at EVERY level, not only at the top, so every odd-rank cut in it is illegal — APPLIED (`spectrum.close_multiplet`, `eigenvector.eigensystem`'s mixed refusal, and `mixed_form.py`, which is the first module to need a mixed eigenVECTOR)

**Where:** `PATTERN.md` §2.4, *"`graphs/path`'s mixed **top** mode is exactly
two-fold, `g_out(1) <= 1.8e-14` at every `n = 4..10`"*; and
`families/graphs/path/theory.tex`'s dominant-eigenspace section, which inherits
it.

**Finding.** The statement is true and it is narrower than the fact. The two
same-sign parity blocks of this family are exactly isospectral — measured, the
two lists agree entry for entry to `<= 8.7e-15` at `n = 6, 8, 10, 12`,
`q = 2, 3, 5` — and `prop:mixedparity` makes the mixed spectrum their union.
So **every** mixed level is two-fold, not just `lambda_1`:

```
path n=8  q=2 mixed:  1.0 x1  0.9627290894 x2  0.9379550607 x2  0.9008781066 x2  0.9006841501 x2 ...
path n=10 q=2 mixed:  1.0 x1  0.9734272459 x2  0.9608015106 x2  0.9411364669 x2  0.9342287565 x2 ...
```

Consequence, and it is the actionable part: **in this cell's mixed sector the
legal cuts are exactly the even ranks.** `r = 1`, `r = 3`, `r = 5` all land
strictly inside a doublet and break `lem:orbitamp` silently. A reader who takes
`PATTERN.md`'s sentence as "the top mode is degenerate, so take `r = 2`" gets
the right answer for `r = 2` and the wrong one for every deeper cut.

**No live consumer.** This folder has `ensemble.py`, `phase0.py`, `phase1.py`
and nothing else — no amplitude, eigenvector or relative-strong module — and
`phase1.py`'s subdominant eigenvalue is a closed form with no eigenvector read.
So nothing in the repo currently takes an odd-rank cut here and **no recorded
path number is wrong**. This is a hazard for the next module written in this
folder, which is exactly when it will not be re-derived.

**Suggested fix.** In `theory.tex`'s dominant-eigenspace section and in the
`PATTERN.md` sentence, replace "top mode" with the general statement and its
mechanism: *"every mixed level of this family is exactly two-fold, because the
two same-sign parity blocks are exactly isospectral (`<= 8.7e-15`, `n = 6..12`,
`q = 2, 3, 5`) and the mixed spectrum is their union (`prop:mixedparity`). The
legal ranks in the mixed sector are the even ones."* One sentence, and it is
the difference between a fact about `lambda_1` and a rule about cuts.

*Cross-reference: `brickwork/open_boundary` has the identical structure for the
identical reason — see that cell's file, F79. Same mechanism, two layer rules;
do not merge the numbers.*

### What I could not check on this family, and why

- **`n > 12`.** Dense `2^n` memory. The isospectrality is measured at
  `n = 6, 8, 10, 12` and is a pattern above that; the closed form in
  `theory_working_notes.tex` `prop:ff` presumably settles it, and I did not
  work through it.
- **The same-sign sector's own multiplicities.** Simple at every level in the
  top 12 at every `(n, q)` measured, so `r = 1` is legal *within a parity
  block*; I did not check deeper than 12 levels.


---

# Implementer responses — 2026-09-01, Iggy Implementer

*Status marks only; the findings above are the auditors' text and are not
edited. What follows is what was done and what is left, per finding.*

### F44 — APPLIED, and the part it declined to answer is now answered

1. **Suggestion 1 (state the dominant label in `theory.tex`).** The label,
   tie count and `pi(b*)/pi_max` are stated in this folder's `README.md` and
   are now **derived** rather than measured (`wall_form.argmax_label`: it is the
   sign pattern opposing the zero-wall constant `w`, uniquely if `w != 0`).
   **`theory.tex` is not mine to edit** — the statement is routed to its owner
   with the derivation attached.
2. **Suggestion 2 (state the safe direction).** Stated: anticoncentration is a
   strict lower bound on `relative_weak` at every finite `n`, so any depth read
   off it under-reports.
3. **Suggestion 3 ("do not state the ratio as converging to 1").** This was
   right on the evidence available and is superseded by a closed form:

   ```
     anticoncentration / relative_weak  ->  ((S + w)/(S + |w|))^2 ,
     S = cot(pi/2n),   w = -2c sin(pi/n)/(1 - 2c cos(pi/n))
   ```

   which matches the exact ratio to **six digits** at every `(n, q, T)` above
   the elbow (`0.089472 / 0.232973 / 0.386285` at `n = 4,6,8`, `q=2`;
   `0.283331 / 0.508805 / 0.662747` at `q=3`), and gives
   `1 - O(n^-2) -> 1`. So the ratio **does** converge to 1, from below.
   `results/wall_form.json` `weak_exact`; derivation in `working_notes.md`
   2026-09-01.

### F76 — APPLIED, with the consumer it was written for

`mixed_form.py` is the module F76 predicted ("a hazard for the next module
written in this folder"). It takes `r = 2` and nothing else, and it does not
read an individual mixed eigenvector off the solver at all: the two members
come from the **transport of the two same-sign parity blocks**, which is the
reflection-parity split, so they are fixed by the operator rather than by
LAPACK. The projector-diagonal comparison (`u_sym^2 + u_anti^2` against
`eigenvector.mixed_projector`'s diagonal, `<= 1.3e-13`) is the `P_r`-measurable
check `lem:cutbasis` demands, and it is the one that would catch a wrong pair
spanning the right plane.

The auditor's "what I could not check" item **`n > 12`** is now closed for the
isospectrality's consequence rather than for the isospectrality: the mixed
eigenvector is a closed form at every `n`, so no eigensolve is taken above 12
in production. The isospectrality itself remains checked to `n = 12`.

---

# Review C25 — 2026-09-01, Adam Auditor (the path column)

*Interpreter `/opt/miniconda3/envs/rqc-t2/bin/python`. **Every number below comes
from a chain I built myself**: my own edge list `[(i,i+1) for i in range(n-1)]`,
my own uniform mixture over the `n-1` single-edge gate sets, my own parity
blocks, my own stationary measures, my own `E_pi[raw^2]` transfer matrix.
The only thing imported from this repo is `shared.kernels.edge_kernel`
(cross-checked against `edge_kernel_from_moments` at `q=2,3`). Nothing under
`families/graphs/path/` is imported except as the object being compared to.
I changed no code.*

### [correctness] F81 — the exact-eigenvector claim is TRUE, and it is a theorem, not a measurement — NO DEFECT, please record the proof

**Where:** `wall_form.py` module head; `README.md` "What is settled" bullet 1.

**Verdict: confirmed, and stronger than claimed.** Independently reproduced:
componentwise eigenvalue-equation residual `<= 1.8e-15` at **every** one-wall
`k = 1..n-1`, `q = 2, 3, 5`, `n = 4..10`, both parities (252 cells, 0 failures),
and — by a row-free `O(n^2)` evaluation that needs no `2^n` array — relative
residual `<= 3.0e-15` at `n = 16, 32, 64, 128`, `q = 2, 3, 5`, `k = 1, 2, 3,
n/2, n-1`, both parities, including at the extreme labels `0...0`, `1...1`,
`10...01`, `0...01`. **This is a genuine exception to the `u_trap` pattern**
(C24), not a third instance of it.

**And it does not need to be a measurement.** Four lines, worth putting in
`theory.tex` because they close the `n <= 10`-gate question permanently:

1. In the wall coordinates `s_j = 1 - 2 sigma_j` the gate on edge `(i,i+1)`
   changes **only** `s_i`, holding `s_{i-1}` and `s_{i+1}` fixed — the two
   same-sign gate rows are exactly heat-bath on one wall spin.
2. Its conditional mean is **linear**: `E[s_i'] = c (s_{i-1} + s_{i+1})` in both
   gate cases (`p - r = 2c` when the neighbours agree, `0` when they disagree,
   and `c(s_{i-1}+s_{i+1})` reproduces both). So the space of **affine**
   functions of `(s_0..s_{n-2})` is exactly invariant, at every finite `n`.
3. Averaging over the `n-1` edges, the restriction of `K` to that space is
   `1 - (1/(n-1))(1 - c Delta)` with `Delta` the path Laplacian on `n-1` bonds
   and **Dirichlet ends**: `c_{-1} = sin 0 = 0` and `c_{n-1} = sin(k pi) = 0`
   fall out of the boundary terms, which is why the sine basis is exact rather
   than approximate.
4. The two boundary spins are **frozen**, not dynamical — `s_{-1} = +1` always
   (empty prefix) and `s_{n-1} = 1 - 2p` is the parity sector — so they act as a
   constant source `(1/(n-1))[c sin(theta) + c(-1)^{k+1}(1-2p) sin(theta)]`,
   which is `(2c sin theta)/(n-1)` when `k+p` is odd and `0` when it is even.
   Setting that equal to `-e_k w` gives **exactly** the `w` in the module head,
   including the vanishing case.

**Suggested action:** none to the code. Put steps 1–4 in `theory.tex`
§`sec:eigenspace` (currently empty) and drop "verified at `n = 4..10`" as the
*basis* of the claim — the verification is a check on the algebra, and the claim
holds at every `n` and every `q >= 2` (the only hypothesis is `2c cos theta < 1`,
i.e. `q >= 2`).

### [correctness] F82 — the MIXED sector's truncation residual is never computed, and it does not saturate: `0.79` at `n = 128` against the `0.16` the README quotes for the column — OPEN

**Where:** `deliverables.py:222`, `r['rank1_residual_at_T_reach'] = ... if
a['sector'] == 'same' else None`; `README.md` "Rank 1 is `16%` wrong in the
amplitude at `n = 128` and `1.4%` wrong in the depth ... carry the `1.4%` with
any `n >= 32` row."

**Finding.** `16%` and `1.4%` are **same-sign, weak-cell** numbers. The three
mixed rows (`relative_strong`, `additive_strong`, `measurable_strong`) get
`None`, so the residual of the object they actually truncate — the `r = 2`
mixed plane — is quantified nowhere, and the README's instruction attaches the
same-sign number to all seven cells.

Measured, at `b* = 01...1` (the published strong argmax), `q = 2`, from the
transported form summed over every one-wall `k >= 2` (a *lower* bound; the
multi-wall levels are not in it either):

| `n` | 8 | 16 | 32 | 64 | **128** | 192 | 256 | 384 |
|---|---|---|---|---|---|---|---|---|
| residual at `T_reach(1e-3)` | `4.5e-5` | `7.3e-3` | `9.1e-2` | `0.338` | **`0.785`** | `1.162` | `1.491` | `2.057` |
| ceiling (all decay factors `1`) | `3.57` | `10.4` | `24.4` | `106` | `106` | `160` | `214` | `322` |
| depth cost | `0.00%` | `0.03%` | `0.20%` | `0.34%` | `0.33%` | `0.30%` | `0.26%` | `0.21%` |

**Two things this changes.** (i) At `n = 128` the published strong amplitude is
low by a factor `1.79`, not by `16%`. (ii) It **does not saturate**: the ceiling
grows like `~0.83 n`, and because `T_reach` is `Theta(n^2)` for the strong cells
the suppression `exp(-(e_2-e_1) T_reach) ~ exp(-Theta(1/n))` tends to `1`, so
the amplitude residual grows like `Theta(n)` without bound. The same-sign
saturation argument in `working_notes.md` (`(e_3-e_1)T_reach -> 0` because
`T_reach` is `Theta(n ln n)`) **does not transfer**, precisely because the
strong cells have a different `T_reach` exponent — the family's own headline
result is what breaks the transfer.

The depth conclusion survives and is the good news: `0.2–0.34%` and falling.

**Suggested fix.**
1. Add `mixed_form.rank2_residual(n, q, T)` = `sum_{k>=2} P_k(b*) / P_1(b*) *
   (lam_k/lam_1)^T` with `P_k(b) = u^mix_{k,0}(b)^2 + u^mix_{k,1}(b)^2` (the
   plane diagonal you already build in `projector_diag`), and set
   `r['rank2_residual_at_T_reach']` on the three mixed rows instead of `None`.
2. Change the README bullet to two numbered rows — same-sign weak
   (`16%` amplitude / `1.4%` depth at `n = 128`, saturating) and mixed strong
   (`79%` amplitude / `0.33%` depth at `n = 128`, **amplitude not saturating,
   `Theta(n)`**) — and delete "carry the `1.4%` with any `n >= 32` row".

### [correctness] F83 — the three mixed rows carry the SAME-SIGN handover depth; their own sector's is `5.0x` larger at `n = 128` — OPEN

**Where:** `deliverables.py:196–200`. `handover_depth(n, q)` calls
`WF.argmax_label` / `WF.u_at` — `wall_form` is the **same-sign** module — and
`rows()` then writes `r['handover_depth_1pct'] = h` and
`r['argmax_valid_from_T'] = h` on **every** row, mixed included. The sibling
field `rank1_residual_at_T_reach` is correctly gated on `a['sector'] == 'same'`;
this one is not, so the code already knows the distinction and applies it in
only one of the two places.

**Finding.** Two things differ in the mixed sector. The argmax is `01...1`
(`L=0, R=n-1`), which is **not** reflection-symmetric, so `u_2` does **not**
vanish there and the live competitor is `k = 2`, not `k = 3`; and
`e_2 - e_1 ~ 3 c pi^2 / (n^2(n-1))` against `e_3 - e_1 ~ 8 c pi^2/(n^2(n-1))`,
a gap `8/3` smaller. Measured, `q = 2`:

| `n` | `R_mixed = P_2(b*)/P_1(b*)` | handover, mixed | handover **stamped** (same-sign) | `T_reach(1e-3)` |
|---|---|---|---|---|
| 8 | `1.092` | `180` | `57` | `387` |
| 32 | `1.095` | `12 552` | `2 788` | `6 687` |
| 128 | `1.008` | `809 302` | `160 294` | `109 678` |

So a `relative_strong` row at `n = 128` says `argmax_valid_from_T = 160294`
where the honest figure for its own sector is `809302`, and delivers at
`109678`. The direction is the dangerous one: the row **understates** the depth
from which its own argmax claim is valid.

**Suggested fix.** Give `mixed_form.py` its own `handover_depth`, using the
mixed argmax and `lam_2` as the competitor, and have `deliverables.rows()`
select by `a['sector']` exactly as it already does for the residual field. If
that is more than a one-line change, the interim fix is to set
`handover_depth_1pct = None` on mixed rows — a missing column is a missing
column, which is the rule this file already follows for `additive_strong` above
`n = 64`.

### [correctness] F84 — one residual computed for the relative readout is stamped on the additive and anticoncentration rows, where its SIGN is wrong at 6 of 8 measured points — OPEN

**Where:** `deliverables.py:220–224`. `WF.rank1_residual_one_wall` is
`sum_{k>=2} u_k(b*)^2 lam_k^T / (u_1(b*)^2 lam_1^T)` — the residual of the
**diagonal / relative** readout at `b*` — and is written onto
`relative_weak`, `additive_weak`, `measurable_weak` **and** `anticoncentration`
rows alike.

**Finding.** Measured `exact/rank1 - 1` per readout at `T = T_reach(1e-3)`,
exact side from my own kernel:

| `q` | `n` | `T` | relative | additive | anticoncentration | **stamped value** |
|---|---|---|---|---|---|---|
| 2 | 6 | 133 | `+2.16e-08` | `-1.16e-06` | `+6.10e-09` | `2.47e-10` |
| 2 | 8 | 220 | `+1.07e-06` | `+1.04e-05` | `+3.13e-07` | `2.05e-07` |
| 2 | 10 | 311 | `+1.77e-05` | `-6.87e-06` | `+3.81e-06` | `1.16e-05` |
| 2 | 12 | 404 | `+1.63e-04` | `-2.60e-05` | `+3.06e-05` | `1.44e-04` |
| 3 | 6 | 82 | `+1.43e-05` | `-4.59e-06` | `+2.32e-06` | `1.26e-05` |
| 3 | 8 | 127 | `+4.53e-04` | `-8.75e-05` | `+9.05e-05` | `4.36e-04` |
| 3 | 10 | 174 | `+2.81e-03` | `-1.32e-04` | `+7.57e-04` | `2.76e-03` |
| 3 | 12 | 221 | `+8.27e-03` | `-8.83e-04` | `+2.88e-03` | `8.18e-03` |

For `relative_weak` the stamped number is the right object (agrees to `~12%`).
For `additive`/`measurable` the true residual is **negative at 6 of 8 points**
(rank 1 *over*-states the additive amplitude — the `l1` norm allows cancellation
the diagonal readout cannot) and its magnitude is `1.6x`–`9.4x` smaller; the
sign is not even stable across `n`. For `anticoncentration` the sign is right
and the magnitude is up to `4.7x` too large.

Neither is a wrong *conclusion* — the depth cost is small either way — but a
field named `rank1_residual_at_T_reach` on a row whose notion is `additive_weak`
reads as that row's residual and is not.

**Suggested fix.** Either (a) rename the field to
`rank1_residual_relative_at_T_reach` and say in the row's `route` that it is the
diagonal-readout residual quoted as a proxy, with the measured proxy factors
above; or (b) compute the `l1` residual properly —
`sum_{k>=2} |u_k(b*)| E_pi|u_k| / (|u_1(b*)| E_pi|u_1|)` with the decay factors
— which `wall_form.c_over_a_one_wall` already assembles both halves of.

### [correctness] F85 — the saturation constant is wrong twice: the formula gives `1/9`, the number quoted is a different object's value at one `n`, and the limit is `pi^2/8 - 1` — OPEN

**Where:** `working_notes.md` 2026-09-01 handover entry, and `README.md`:
*"it tends to `R = (u_3(b*)/u_1(b*))^2 ~ 0.34` in the amplitude and `~3.4%` in
the depth"* / *"the depth error tends to `3.4%` and stops"*.

**Finding.** The conclusion (the same-sign residual is bounded, and the depth
cost is small) is right. The reasoning names one mode and the number is the sum
over all of them, evaluated at one `n` and still moving. Measured, `q = 2`,
`b* = 10...01`:

| `n` | 32 | 64 | 128 | 256 | 512 | 1024 | 2048 | limit |
|---|---|---|---|---|---|---|---|---|
| `(u_3(b*)/u_1(b*))^2` — **the quoted formula** | `0.1598` | `0.1235` | `0.1142` | `0.1119` | `0.1113` | `0.1112` | `0.1111` | **`1/9`** |
| `sum_{k>=2}` ceiling — **the quoted number** | `0.642` | `0.464` | **`0.354`** | `0.295` | `0.265` | `0.249` | `0.2415` | **`pi^2/8 - 1 = 0.2337`** |
| residual at `T_reach` | `0.042` | `0.107` | `0.159` | `0.192` | `0.211` | `0.222` | `0.2276` | same `0.2337` |
| depth cost of the ceiling | `5.44%` | `3.90%` | **`2.90%`** | `2.32%` | `1.98%` | `1.78%` | `1.64%` | `-> 0` like `1/ln n` |

The limit is exact and derivable: even `k` vanish at `b*` (`sum_m sin(k pi m/n) =
0` and `w = 0` there), `u_k(b*) -> cot(k pi/2n)/Z_k ~ 2n/(k pi Z)` with `Z_k`
`k`-independent to leading order, so the ceiling is `sum_{k odd >= 3} 1/k^2 =
pi^2/8 - 1`.

**Suggested fix.** Replace both sentences with: *"the residual is bounded above
by `sum_{k>=2}(u_k(b*)/u_1(b*))^2`, which is `0.354` at `n = 128` and decreases
to `pi^2/8 - 1 = 0.2337`; the depth cost of that ceiling is `2.9%` at `n = 128`
and falls like `1/ln n`. The `k = 3` term alone is `1/9`."* And drop "and
stops" — nothing here stops, the ceiling falls.

### [correctness] F86 — `additive_weak`'s amplitude does not saturate, it grows like `sqrt(n)` — and if it saturated the stated conclusion would be false — OPEN

**Where:** `deliverables.py` module docstring: *"the three WEAK cells have `A`
growing like `n` (`relative`, `anticoncentration`) or **saturating**
(`additive`), so `T_reach = O(n ln n)`."*

**Finding.** Local log-log slope of `A(n)` over `(32,48), (48,64), (64,96),
(96,128)`, read straight out of `results/deliverables.json`:

| notion | `q` | `A(32)` | `A(128)` | slopes |
|---|---|---|---|---|
| `relative_weak` | 2 | `9.134` | `34.706` | `0.926 0.963 0.981 0.991` |
| `anticoncentration` | 2 | `8.469` | `34.539` | `1.028 1.014 1.007 1.004` |
| **`additive_weak`** | 2 | `2.456` | `4.721` | **`0.447 0.471 0.483 0.490`** |
| **`additive_weak`** | 3 | `2.935` | `5.766` | **`0.477 0.487 0.492 0.495`** |

`A_additive ~ n^{1/2}` (`max_b|u_1| ~ n` times `E_pi|u_1| ~ n^{-1/2}`). The
`n <= 12` values dip (`2.02, 1.84, 1.75, 1.76, 1.80`) which is presumably where
"saturating" came from; from `n = 16` it climbs monotonically.

**Why this matters even though `Theta(n ln n)` is still right.** If `A` really
saturated then `T_reach = ln(A/eps)/(-ln lam_1)` would be `Theta(n)`, not
`Theta(n ln n)` — the premise as written contradicts the conclusion it is
offered as support for. And the `n ln n` coefficients differ by a factor 2
between `additive_weak` (`alpha = 1/2`) and `relative_weak` (`alpha = 1`),
which the single label "the three weak cells are `n ln n`" hides.

**Suggested fix.** `"A growing like n (relative, anticoncentration) or like
sqrt(n) (additive/measurable), so T_reach = (n-1)/(1-2c) * (ln(1/eps) + alpha
ln n + O(1)) = Theta(n ln n) with alpha = 1 and 1/2 respectively"`. Worth adding
the honest caveat that at the published `eps = 1e-3` the `ln(1/eps) = 6.9` term
still dominates `alpha ln n = 2.4` at `n = 128`, which is why the local exponent
is `1.07` rather than the `1.21` a pure `n ln n` would give on that window.

### [correctness] F87 — the README's strong-exponent claim is wrong in its range and in its lower endpoint — OPEN

**Where:** `README.md`: *"Local log-log exponent of `T_reach(1e-3)` over
`n = 48..128`, `q = 2` and `3`: `1.07`–`1.14` for the three weak cells and
`1.91`–`2.03` for the four strong ones."*

**Finding, from `results/deliverables.json` itself.**

1. **Two of the four strong cells have no window above `48 -> 64`.**
   `additive_strong` and `measurable_strong` stop at `n = 64` by design
   (`ADDITIVE_STRONG_N_MAX`, correctly recorded `[open]` / `None` in the rows),
   so `stage_scaling` emits no `64->96` or `96->128` row for them. The stated
   range `n = 48..128` is true only of `relative_strong`.
2. **`1.91` is outside the stated window.** Over `n_lo >= 48` the strong
   exponents span `1.9916 .. 2.0306`. `1.91` is the `24 -> 32` value of
   `additive_strong` at `q = 2`. (The weak endpoints check out: `1.0699 ..
   1.1389` over `n_lo >= 48`, quoted as `1.07`–`1.14`.)
3. **`1.99` is a value on an upward crossing, not a converged `2`.**
   `additive_strong`, `q = 2`, the full sequence:
   `2.410, 2.056, 1.910, 1.853, 1.836, 1.864, 1.913, 1.959, 1.992` over
   `4->6 ... 48->64`. It is **non-monotone**, bottoms at `n = 12->16`, and is
   still rising at the last window; at `q = 3` it is already through `2` and
   rising (`1.990, 2.012, 2.024`). Nothing in the measured range says it settles
   at `2`. `relative_strong`, which does run to `128`, is flat at `2.015–2.020`
   (`q=2`) — that cell is the evidence for `Theta(n^2)`, and the other three
   inherit it rather than showing it.

**Suggested fix.** Split the sentence:
*"`relative_strong`: `2.015`–`2.031` over `n = 48..128`, `q = 2, 3` — flat, and
this is the evidence for `n^2`. `additive_strong`/`measurable_strong`: the
licensed route stops at `n = 64`; the local exponent there is `1.992` (`q=2`) /
`2.024` (`q=3`) on a non-monotone sequence that is still rising, so `n^2` for
these two is **inherited from `relative_strong`'s mechanism (`ln A ~ 2n ln q`,
same in both), not measured to convergence.**"* The weak half of the sentence
stands as written.

### [correctness] F88 — `graphs/path` has no test in `tests/` at all — OPEN

**Where:** `tests/`. `grep -rn 'graphs.path\|graphs/path' tests/*.py` returns
one hit, and it is a docstring in `test_brickwork_tn.py`. `git log --name-status
6dbbe96^..HEAD` shows the only test file touched across the seven commits is
`tests/test_complete_mixed_eigenvector.py`, which is `graphs/complete`'s.

**Finding.** The column's entire gate is the family's own `stage_*` functions
comparing `wall_form`/`mixed_form` against `eigenvector.py` — same folder, same
author, run only when someone runs the module. Nothing in the suite goes red if
`wall_form.coeffs` loses its `w`, or if the `(k+p) % 2` parity condition flips.
`cycle` has `test_cycle_forms.py`; `complete` has
`test_complete_mixed_eigenvector.py`; `perfect_matching` has four. Path is the
only closed column with none.

**Suggested fix.** Add `tests/test_path_forms.py` on `tests/orbit_cut.py`'s
discipline — build the kernel from `shared.kernels.edge_kernel` and a **locally
written** edge list, importing nothing from `families/graphs/path` except the
objects under test. Four assertions, all of which run in under a second at
`n <= 10` and which I have already run:

1. eigenvalue-equation residual `< 1e-13` for `wall_form`'s form at every
   `k = 1..n-1`, `q in {2,3,5}`, `n in {4,6,8}`, both parities;
2. the same for `mixed_form`'s transported form on the `2^n - 1` non-absorbing
   labels;
3. `exact/(A lam_1^T) -> 1` to `1e-5` at `n = 6, 8`, `T = 200`, for all five
   distinct amplitudes (this is what pins the `L2(pi)` normaliser and the Haar
   reference, and it is the assertion that would have caught a per-parity-block
   reference being replaced by a single one);
4. the argmax labels and tie counts: `10...01` / `0...01`+`10...0` same-sign,
   `01...1` + `1...10` mixed, tie count 2, verified on a deep power rather than
   from the closed form.

### [correctness] F89 — `README.md` sends the reader to `theory.tex` for the verified ranges, and `theory.tex` is empty — OPEN

**Where:** `README.md` *"What is settled — Details and verified ranges in
`theory.tex`"*, against `families/graphs/path/theory.tex`, in which the summary
table has seven blank rows and six of the seven `\subsection`s are empty. Only
`\eqref{eq:rate}` is filled.

This is **not** a `status/status.json` defect: path's `writeup` cells are `"no"`
for all seven non-`spectral_gap` notions, which is correct and consistent with
the file. It is the README's pointer that is wrong — every verified range this
column has lives in `README.md` and `working_notes.md`. Two smaller notes on
the board while I was there, both the Manager's file rather than mine:
`path.data` still reads `[10, false]` for every notion while `deliverables.py`
runs to `n = 128`, and `path.plots` is `"no"` while `path.form` is `"done"`.

**Suggested fix.** One clause: *"Details and verified ranges below and in
`working_notes.md`; `theory.tex` currently carries only the rate box
(`writeup: no` on the board)."*

### [correctness] F90 — the reflection-parity mechanism CHECKS OUT, with one missing caveat — OPEN (documentation only)

**Where:** `mixed_form.py` module head, "THE CANONICAL BASIS, AND IT IS A THIRD
MECHANISM".

**Verdict: confirmed, independently.** On my own mixed kernel, the reflection
permutation `b -> b^R` commutes with it to `<= 2.2e-16` (`q = 2, 3`,
`n = 6, 8, 10`), and projecting onto its `+-1` eigenspaces gives **exactly one**
copy of `lam_1` in each — so the split is fixed by the operator, both members
are simple inside their own symmetry sector, neither is localized, and no solver
and no Dirichlet condition enter. It is a real third branch for `PATTERN.md`
2.5b and it is cheaper than the projector-diagonal test. The transported form
itself reproduces the eigenvalue equation at `<= 1.6e-15` over `q = 2,3,5`,
`n = 4..10`, every `k`, both `p`.

**The caveat that is missing, and it is one clause.** The docstring says
*"`p = 0` gives `F(R) + F(L) + w`, symmetric under `L <-> R`; `p = 1` gives
`F(R) - F(L) - w`, antisymmetric."* That is the **`k` odd** statement. Because
the form carries `(-1)^{k+1} F(R)`, the assignment flips with `k`:

| | `k = 1` | `k = 2` | `k = 3` |
|---|---|---|---|
| `p = 0` | symmetric | **antisymmetric** | symmetric |
| `p = 1` | antisymmetric | **symmetric** | antisymmetric |

(measured, `n = 8`, `q = 2`). The structural fact — *at every `k` exactly one
member is reflection-even and one reflection-odd, and `w != 0` in the even one*
— is what generalises; `p = 0 <-> symmetric` does not. Since the deliverable
only uses `k = 1` nothing computed is affected, but the sentence is the one that
would be lifted into `PATTERN.md` as the playbook entry, and lifted as written
it is false at even `k`.

**Suggested fix.** *"Exactly one member of each plane is reflection-even and one
reflection-odd; which parity block supplies which alternates with `k` (`p = 0`
is even for odd `k`), and `w` sits in the reflection-even member always."*

### [correctness] F91 — two claims that are BETTER founded than the column says — OPEN (upgrade, not defect)

**(a) `A1` is not merely declared here — it is a corollary with its hypotheses
met.** `README.md` "Not settled" lists `A1` as *"declared, not verified"*, and
four strong cells inherit `[D]` from it. But `theory/convergence_reductions.tex`
`lem:palindrome` part (3) gives A1 from two hypotheses: (P_L) `L_i =_d
L_{T+1-i}`, and transposition invariance of a single layer. Path's layers are
i.i.d., so (P_L) is **trivially** true at every depth — the word is one letter
repeated — and a layer is a uniform mixture over edges of one Haar gate on
`U(q^2)`, for which `U^T ~ U`. So A1 holds at every depth, unconditionally, by
a lemma already in this repo. Corroborating measurement of the lemma's other
hypothesis, from my own kernel: detailed balance `max|pi K - (pi K)^T| <=
1.4e-16` in **both** sectors at `q = 2, 3, 5`, `n = 4, 6, 8`.
`phase0.stage_notions`' docstring makes exactly this argument in prose but cites
no label; `lem:palindrome`(3) is the label, and citing it is what turns the
declaration into a reduction with a licence — which is `convergence_reductions.tex`
§3's own rule. **What I could not do: measure it.** No orientation-word sweep
exists in this repo, so this is a derivation agreeing with a derivation, not an
independent measurement, and I say so rather than calling A1 `[V]`.

**(b) the multi-wall extrapolation now has nine points, not four, and a
mechanism.** `working_notes.md` reports `exact/one_wall` at `n = 6,8,10,12` and
concludes the multi-wall admixture dies. Independently reproduced and extended
by row propagation (no eigensolve, no `2^n x 2^n` matrix), `q = 2`, each at that
`n`'s own `T_reach(1e-3)`:

| `n` | 6 | 8 | 10 | 12 | 14 | 16 | 18 | 20 | 22 |
|---|---|---|---|---|---|---|---|---|---|
| `exact/one_wall` | `87.6` | `5.18` | `1.53` | `1.14` | `1.06` | `1.03` | `1.02` | `1.01` | `1.01` |

(`q = 3`: `1.14, 1.04, 1.02, 1.01, 1.01, 1.01, 1.01`.) And it is not only a
trend: **every** `|S| >= 2` level sits at `1 - sum_{k in S} e_k <= 1 - 2(1-2c)/(n-1)`
while `lam_1 = 1 - e_1` with `e_1 -> (1-2c)/(n-1)`, so the whole multi-wall
sector is separated from `lam_1` by `Theta(1/n)` — a mass gap — where the
one-wall competitor `k=3` is separated by only `Theta(n^-3)`. At
`T_reach = Theta(n ln n)` that is `exp(-Theta(ln n))` against `exp(-Theta(ln n /
n^2))`. Worth stating, because it converts an extrapolation over a factor `10`
in `n` into a structural argument with a numerical corroboration.

**Suggested fix.** Add the `n = 14..22` row to the table and the mass-gap
sentence next to it; change `README.md` "Not settled" to say A1 is
`lem:palindrome`(3) with (P_L) trivially satisfied by i.i.d. layers, and mark it
`[D, licensed]` rather than an open item, with "no orientation-word sweep exists
to measure it against" kept as the honest residual.

### [correctness] F92 — "every eigenvalue has even multiplicity, both sectors" needs the absorbing label counted — OPEN

**Where:** `README.md` last "What is settled" bullet.

Measured on my own kernel: true in the same-sign sector at every `(n, q)` tested
(`q = 2, 3`, `n = 4, 6, 8`), and true in the mixed sector **only when the
absorbing all-ones label is included**. On the `2^n - 1` live block — which is
what `mixed_form.py` and every mixed readout actually work on — the eigenvalue
`1` is simple and every other level is even. One clause: *"...both sectors, with
the mixed sector counted including its absorbing label; on the `2^n - 1` live
block the unit eigenvalue is simple."*

## What I could not check, and why

- **`A1` itself.** Derived, not measured; no orientation-word sweep exists in
  this repo. See F91(a).
- **The `q >= 5` question in "Not settled".** I gated the eigenvector form and
  the mixed transport at `q = 5` (F81, F90) but ran no deliverable there, so
  whether the `n ln n` / `n^2` split survives at `q >= 5` is still open, exactly
  as the README says.
- **`additive_strong` above `n = 64`.** The `O(classes^2)` `l1` sweep is the
  binding cost and I did not reimplement it. F87 is about how the missing
  window is described, not about supplying it.
- **The multi-wall levels in the MIXED sector.** F82's residual sums one-wall
  `k` only, so `0.785` at `n = 128` is a lower bound on the mixed truncation
  error, as `one_wall` is in the same-sign sector. The same-sign evidence
  (F91(b)) says multi-wall dies with `n`, but that argument uses
  `T_reach = Theta(n ln n)` and the strong cells have `Theta(n^2)`, so it does
  **not** transfer and I did not measure the mixed one.

---

# Review SP-K — 2026-09-02, Sammy Speedster (speed audit)

*Interpreter `/opt/miniconda3/envs/rqc-t2/bin/python` (3.14.7, numpy 2.5.2),
Apple M2, 24 GiB. **Every timing below was taken at 1-minute load average
4.1–5.9**, i.e. not under the load-200 contention this box has seen; each
`reach` record carries its own `load_at_start`. New code:
`shared/solvers.py` and `families/graphs/rank_k_reach.py`. No file owned by
another agent was touched.*

### [speed] F103 — the rank-`k` Krylov route removes the DEPTH from the cost, and that is what this family's cap problem actually is — OPEN

**Where:** new `shared/solvers.py`; driver `families/graphs/rank_k_reach.py`.
Compare `additive.curve` / `additive.stage_exact`, which propagate the
deviation row one layer at a time.

**Finding.** The exact route here is `O(T * n * 2^n)` and **linear in `T`**,
and the depths this family's notions are read at are `Theta(n log n)` weak and
`Theta(n^2)` strong. So `2^n` is *not* what binds first — `T` is. Measured,
`q = 2`, `k = 40`, `sym` gauge:

| n | sector | matvec | rank-`k` build | depth readout | `T_reach(1e-3)` | exact route would need |
|---|---|---|---|---|---|---|
| 18 | same | 25.9 ms | 2.95 s | 0.11 s | 359 | 9.3 s |
| 18 | mixed | 35.0 ms | 2.49 s | 0.14 s | 1113 | 39.0 s |
| 20 | same | 126.9 ms | 12.10 s | 0.57 s | 406 | 51.5 s |
| 20 | mixed | 154.4 ms | 11.72 s | 0.53 s | 1342 | **207 s — over the cap** |
| 22 | mixed | 794.6 ms | 54.94 s | 1.92 s | 1589 | **1263 s — 10x over the cap** |

**So the answer to "at least `n = 20`, right?" is: yes for `path`, and the
route is not needed until exactly there.** Below `n = 20` the exact
propagation route fits in the cap and should be preferred (it is exact). At
`n = 20` mixed and above, the exact route does not fit and this one does, by
`4x` at `n = 20` and `23x` at `n = 22`.

**What it gives up, stated because a speedup without a cost is
uncharacterised.** (1) It is an approximation at every `T >= k` — see F107 for
how large `k` has to be here. (2) It costs `k`x the memory — see F108. (3) The
readout is only the `l1` deviation curve; a per-label amplitude read out of the
same object is the object `shared.numerics.assert_amplitude_certified` refuses,
and nothing here changes that.

**Suggested fix:** none needed in existing code — this is a new route, gated
(`rank_k_reach.py gate path`: worst depth error vs the exact route over
`n = 8,10,12`, `q = 2,3`, both sectors, is `9.5e-15` at `k = 80` and
`2.1e-2` at `k = 20`). Decide whether it becomes standard; my recommendation is
in F107.

### [speed] F104 — `apply_layer` is 5.6x slower than an assembled CSR matvec and 1.4x slower than a rank-2 factorised one, and the reason is that the edge transfer is a rank-2 PROJECTOR — OPEN

**Where:** `shared/kernels.py::_spread`, the 8-term (same-sign) / 9-term (mixed)
loop over `terms`.

**Finding.** `edge_transfer(q, sector)` is idempotent with eigenvalues
`{1,1,0,0}` in **both** sectors and at every `q` I checked (2, 3): it is a rank-2
projector. `_spread` applies it as up to 9 general strided multiply-adds where
a rank-2 factorisation `T = A B` needs one `2x4` contraction and one `4x2`.
Nonzeros per row of the assembled layer kernel are exactly `#edges + 1`
(measured, `n = 8, 10, 12`, both families), so the operator is extremely sparse.

Measured (`q = 2`, mean of 3, load 4.5–7.1):

| n | family/sector | `apply_layer` | rank-2 tensordot | assembled CSR |
|---|---|---|---|---|
| 16 | path same | 5.86 ms | 3.28 ms (1.8x) | 0.79 ms (7.4x) |
| 20 | path same | 122.7 ms | 122.6 ms (1.0x) | 22.3 ms (5.5x) |
| 22 | path same | 985.6 ms | 771.1 ms (1.3x) | 257.9 ms (3.8x) |
| 22 | cycle mixed | 1467.4 ms | 770.6 ms (1.9x) | 308.0 ms (4.8x) |

Agreement with `apply_layer` is `1.1e-15` relative at every size.

**The CSR route is the fastest matvec and is NOT the recommendation**, because
its costs are elsewhere and they bite first: building the CSR took **41 s at
`n = 22`** (against a 55 s whole-Lanczos budget) and the CSR itself is
`12 * (#edges+1) * 2^n` bytes = 1.05 GiB at `n = 22`, 4.4 GiB at `n = 24`. The
rank-2 factorisation has neither cost.

**Suggested fix:** factor `edge_transfer` once at module scope
(`A, B = rank2(T)`) and contract twice in `_spread` instead of looping the 8/9
terms. Value-neutral, `1.3x`–`1.9x` at the sizes where anything is slow, `1.0x`
at `n = 20` where the loop is already bandwidth-bound — so price it as "up to
1.9x at `n >= 22`, nothing below `n = 20`", not as a flat speedup. **And assert
idempotence when factoring**, so a future sector whose transfer is not a
projector fails loudly rather than silently getting a rank-2 approximation of a
rank-3 operator.

### [speed] F107 — `k = 20` is NOT enough in this family's same-sign sector, and the reason is structural: the top of the spectrum is a continuum with gap `Theta(n^-3)` — OPEN

**Where:** the proposal was "take `k` substantially larger than the 1–2 used by
our asymptotic forms (maybe 20?)". Measured against the exact route,
`depth_rel_err` at `eps = 1e-3`, `q = 2`:

| n | sector | `k=10` | `k=20` | `k=40` | `k=80` |
|---|---|---|---|---|---|
| 8 | same | 1.9e-1 | 7.4e-4 | 2.1e-11 | 1.1e-14 |
| 10 | same | 2.9e-1 | 2.4e-2 | 1.1e-7 | 1.3e-14 |
| 12 | same | 5.0e-1 | 2.1e-2 | 9.7e-6 | 9.5e-15 |
| 12 | mixed | 1.8e-2 | 1.3e-14 | 1.5e-14 | 1.5e-14 |

and the leading Ritz value against the exact rate, same-sign, `q = 2`:

| n | `k=20` | `k=40` | `k=80` | exact |
|---|---|---|---|---|
| 12 | 0.971672690 | 0.979305324 | 0.979340060 | 0.979340060 |
| 14 | 0.976103514 | 0.981476081 | 0.983072487 | 0.983072487 |
| 16 | 0.977191721 | 0.982700073 | 0.985641881 | 0.985641882 |

**`k = 20` is 2% wrong in the DEPTH at `n = 10`–`12` and gets worse with `n`;
`k = 40` is `1e-5`–`1e-7`; `k = 80` is machine precision.** The mixed sector is
the opposite — `k = 20` is already at machine precision there, because the
mixed dominant eigenvector grows like `q^{leading ones}` and the strong-argmax
query row has `O(1)` overlap with it, so one Krylov step nearly finds it.

**The mechanism, and it is this family's own recorded structure.**
`README.md`: *"The top of the spectrum is a continuum, not an isolated mode,
`g_out(1) ~ 3 pi^2 c/(n^2(n-1))`"*. Lanczos needs `~1/sqrt(relative gap)` steps,
so `k ~ n^{1.5}`: `k = 30` at `n = 10`, `k ~ 85` at `n = 20`, `k ~ 110` at
`n = 24`. That is affordable — the cost is linear in `k` — but it must be
**stated as a function of `n`, not fixed at 20.**

**Suggested fix:** do not hard-code `k`. `shared/solvers.py` deliberately gives
`k` no default; use `assert_k_stable(build, k, rtol)`, which runs at `k` and
`2k` and refuses if the leading rate moved. It is a *necessary* condition and
says so. Recommended starting `k` for this family: `max(40, 3*n)` same-sign,
`20` mixed.

### [speed] F109 — the stationary-deflation guard, and it FIRES — APPLIED (in the commit that adds it)

**Where:** `shared/solvers.py::rank_k(..., deflate=True)`;
`rank_k_reach.py stage_deflation`.

**Finding.** `w_0 = delta_b - pi` is orthogonal to `pi` exactly (it sums to
zero), but roundoff reintroduces the component, Lanczos returns a Ritz value of
`1.0`, and `1.0**T = 1.0` — so the reconstructed `eps_a(T)` **flattens to a
clean constant** at large `T` and passes a plateau test. `PATTERN.md` 0.6 item 6
by a different door.

Measured, `k = 60`, `n = 10`, `q = 2`, `eps_a` at `T = 20000`:

| family/sector | `lam_max` off | `lam_max` on | `eps_a(20000)` off | on | fired |
|---|---|---|---|---|---|
| path mixed | 1.000000000000 | 0.973427245893 | **1.97e-13 (flat)** | 3.8e-233 | yes |
| cycle same | 1.000000000000 | 0.944721359550 | **4.44e-16 (flat)** | 0.0 | yes |
| cycle mixed | 1.000000000000 | 0.952169042607 | **1.90e-15 (flat)** | 0.0 | yes |
| path same | 0.973427245893 | 0.973427245893 | 4.46e-236 | 4.46e-236 | no |

Fires in three of the four `(family, sector)` cells at `k = 60`; the `path`
same-sign cell did not reach the spurious mode at this `k`, which is recorded
rather than presented as a pass.

---

# Review C27 — 2026-09-02, Adam Auditor (the conditionality registry)

*Assignment: a per-family, per-notion registry of what each published number
rests on — `CONDITIONALITY.md` at the repo root. One finding here, and it is an
UNDER-claim, which is the direction this project's rules make easy to miss:
F82/F83/F84 (still open) already cover the over-claims.*

### [correctness] F115 — "Not settled: `A1` is declared, not verified" UNDER-claims a theorem, and the Grand Table reads this family through a machine-readable path with no condition field — OPEN (documentation)

**Where:** `families/graphs/path/README.md`, "Not settled", first bullet:
*"`A1` is declared, not verified — no orientation-word sweep exists to measure it
against."*

**Finding, part 1.** `A1` on this family is **proved**, not owed a sweep.
`LAYER_RULE = edge_averaged` with i.i.d. layers, so the layer word is a
palindrome in distribution and `lem:palindrome(3)` gives `A1` at every depth,
unconditionally in `n`, `q` and `T` (`theory/convergence_reductions.tex` §3, A1
entry: *"A2 (i.i.d.) implies that, so A2 is sufficient"*). Listing it under "Not
settled" beside genuinely open items (the multi-wall eigenvectors) puts a
theorem and a gap under one heading, which is the compound-status defect my notes
record as the eleventh shape: *a compound assumption is not conservative — it is
wrong in both directions at once*. Here the cost is one-sided and cheap to fix,
but it is the same mechanism that had `perfect_matching` simultaneously
under-claiming a theorem and over-claiming a measurement.

`phase0.py:448` already passes `sector_collapse_licensed=True` at the call site
with the reasoning in the docstring above it, so the code is right and the README
is behind it.

**Suggested fix.** Move the bullet out of "Not settled" into "What is settled",
as: *"**`A1` is a theorem here**, not a measurement: i.i.d. `edge_averaged`
layers make the word a palindrome in distribution, `lem:palindrome(3)`. No
orientation-word sweep is owed. Declared at `phase0.py`'s call sites."* If the
family wants a module-level constant to match `graphs/complete`'s
`ensemble.A1_LICENSED` and `graphs/star`'s `notions_all.A1_LICENSED`, that is a
two-line addition and would make the fact greppable, which is the point of a
label.

**Finding, part 2, and it is the one with reach beyond this folder.** This is the
**only** family whose numbers enter `summary_table/generate_table.py` through a
machine-readable path — `reference/asymptotics.json`'s `summary_rows`, read
directly, with the script's own docstring calling it *"the one family with a
fully machine-readable summary"*. Everything else in the grid is transcribed from
a `theory.tex` by hand. That is a good property and it has one consequence: the
four strong rows carry the rank-1/rank-2 truncation (F82: `1.79x` low in the
amplitude at `n = 128`, `Theta(n)` and **not saturating**), and `summary_rows`
has no field in which to say so, so the condition cannot travel with the number
even in principle.

**Suggested fix.** When F82 is applied, add the condition to `summary_rows`
itself, not only to `deliverables.rows()`: one optional key per row,
`"condition": {"anchor": "CONDITIONALITY.md#graphspath--all-four-strong-rows",
"status": "measured", "range": "residual measured n=8..384, q=2",
"amplitude_deficit_at_n128": 0.785, "depth_cost_at_n128": 0.0033}`. The Grand
Table proposal in `CONDITIONALITY.md` §3.2 reads exactly that field; with it,
this family becomes the first cell in the grid whose conditionality is carried by
the pipeline rather than by a sentence someone has to remember to copy.

**What I did not check:** I re-measured nothing on this family this pass. F82's
numbers are quoted from that finding; the `A1` status is from
`theory/convergence_reductions.tex` and this folder's own call sites.

---

# Review SP-K2 — 2026-09-02, Sammy Speedster (rank-`r` ablation)

*Same environment. `families/graphs/path/rank_r_ablation.py`,
`figures/path_rank_r.py`, additions to `shared/solvers.py`. Daniel spotted the
conflation these entries correct; the numbers are mine.*

### [speed] F110 — SP-K's `k = 20` was never rank 20, and the "`k ~ n^{1.5}`" explanation in F107 is WITHDRAWN — APPLIED

**Where:** `shared/solvers.py::rank_k`, and F107 above.

**Finding.** `rank_k(k)` builds a `k`-step Krylov space and keeps ALL `k` Ritz
pairs. A `k`-step Lanczos converges roughly the outer `k/2`; the interior Ritz
values are still moving, and on an `l1` deviation readout they are exactly the
levels still contributing where the curve crosses `1e-3`. ARPACK's default
`ncv = 2k+1` exists for this distinction.

Measured, `n = 10`, same-sign, relative depth error at `eps = 1e-3`:

| route | error |
|---|---|
| `rank_k(k=20)` — Krylov dim 20, all pairs kept | `2.41e-02` |
| `eigsh(k=21, ncv=43)`, unit mode dropped, `r = 20` | `9.4e-13` |

**Eleven orders, from the same `k`.**

**What this withdraws.** F107 said the same-sign sector needs `k ~ n^{1.5}`
"because the top of the spectrum is a continuum with gap `Theta(n^-3)`". The
gap statement is this family's own and is true; the inference was not. That
was a claim about **Krylov convergence** reported as a claim about **how many
levels the readout needs**, and the two were the same number only because the
route conflated them. Measured properly, at the row each notion is actually
read at:

| sector, row | `r = 1` | `r = 2` | `r = 5` | `r = 10` | `r = 20` |
|---|---|---|---|---|---|
| same, `10...01`, `n = 8` | 5.5e-8 | 5.5e-8 | 3.4e-14 | 2.6e-14 | 2.6e-14 |
| same, `10...01`, `n = 16` | 5.6e-5 | 5.6e-5 | 6.9e-9 | 4.6e-11 | 3.7e-13 |
| mixed, `1...10`, `n = 8` | *8.2e-3 | 3.0e-4 | *1.1e-8 | 1.1e-13 | 7.6e-14 |
| mixed, `1...10`, `n = 16` | *1.2e-2 | 1.6e-2 | *1.9e-4 | 5.3e-10 | 1.6e-14 |

(`*` = the cut splits a multiplet; see F112 — those entries are not numbers.)

**The same-sign `additive_weak` row needs RANK 1**, and `r = 2` adds exactly
nothing (`r1 == r2` to every digit at every `n`) because `u_2` vanishes at that
reflection-symmetric argmax — this file's own `deliverables.handover_depth`
says so and this is an independent confirmation. The mixed row needs `r = 6`
(`n = 8`) to `r = 14` (`n = 16`) for machine precision.

**Suggested fix:** applied. `shared/solvers.py` gains `eigenpairs`
(ARPACK via `LinearOperator`, per-pair measured residual), `eigen_model`
(requests `k+1`, asserts exactly one unit mode, drops it, keeps `k` decaying
pairs), `RankK.truncate(r)` and `RankK.converged_rank(rtol)`. `rank_k`'s
docstring now names the conflation and points at `eigen_model`. All 20 pairs
converge at every `n = 8..16`, both sectors, max `||Sv - lam v||` between
`2.3e-15` and `7.5e-15`, in 0.1–7 s per solve.

### [correctness] F111 — the asymptotic form's depth error is 100% the amplitude expansion and 0% the rank-1 truncation — OPEN

**Where:** `asymptotics.depth_row`, `asymptotics.A_additive_weak`; the
prediction under test was "the form should land near the rank-1 point".

**Finding.** It does not, in the same-sign sector: at the `additive_weak`
argmax row the form is **three to six orders of magnitude WORSE than rank 1**.

| n | form's rel depth error | `r = 1` | ratio |
|---|---|---|---|
| 8 | 4.500e-2 | 5.52e-8 | 8.2e5 |
| 10 | 3.213e-2 | 1.21e-6 | 2.7e4 |
| 12 | 2.390e-2 | 9.15e-6 | 2.6e3 |
| 14 | 1.821e-2 | 2.77e-5 | 6.6e2 |
| 16 | 1.420e-2 | 5.62e-5 | 2.5e2 |

**Because the form is not a rank-1 truncation.** `T = ln(A/eps)/(-ln lam_1)`
with `lam_1` closed-form EXACT, so the rate carries no truncation at all, and
`A` is the **large-`n` expansion** of the amplitude rather than its exact
finite-`n` value. Substituting the exact rank-1 amplitude
(`deliverables.amplitudes(...)['additive_weak']['A']`) for
`asymptotics.A_additive_weak` and changing nothing else reproduces the form's
error to four digits at every `n`:

| n | 8 | 10 | 12 | 14 | 16 |
|---|---|---|---|---|---|
| predicted from the amplitude alone | 4.499e-2 | 3.213e-2 | 2.390e-2 | 1.824e-2 | 1.426e-2 |
| measured form error | 4.500e-2 | 3.213e-2 | 2.390e-2 | 1.821e-2 | 1.420e-2 |

`A_exact` vs `A_asymptotic` is `1.7528` vs `1.2525` at `n = 8` and `1.9101` vs
`1.7151` at `n = 16` — a 40% amplitude gap closing to 11%.

**Two things follow, and the second is the one to act on.**
1. The form is **"exact rate + expanded amplitude"**, not "rank 1". Describing
   it as a dominant-eigenvector approximation is right about its derivation and
   misleading about where its error comes from.
2. **`n = 8..16` is below the range the form was verified on** (`n = 32..512`,
   by flatness of `n^2(A/A_leading - 1)`; `asymptotics.stage_weak`). So these
   rows are the form evaluated *outside* its verified box, and the honest
   reading is "the expansion has not converged at `n <= 16`", not "the form is
   wrong". The rank-`r` sweep and the form's verified range **barely overlap**,
   because the exact route stops at `n ~ 19`.

**Suggested fix / open question:** the two error sources cross over. Fitting
local log-log slopes over `n = 12..16` gives rank-1 growing like `n^{6.3}` and
the expansion falling like `n^{-1.8}`, crossing at **`n ~ 32`** — the same
place `README.md`'s standing warning puts the rank-1 residual reaching 10%.
**That is an extrapolation from three points with a steep exponent and should
not be quoted as a number**; it is a reason to run the crossover properly, and
`graphs/path` cannot, because its exact route stops first. Two ways to settle
it, neither mine: extend `A_additive_weak` by one order, or price rank-1 at
`n = 32` from `wall_form`'s exact one-wall eigenvectors, which need no `2^n`.

**And the coincidence Daniel flagged is a coincidence.** At `n = 12` the old
`k = 20` error (`2.08e-2`) and the form's (`2.39e-2`) were within 15%. They are
now separately explained — the first was Krylov non-convergence and is gone
(`9.7e-6` at `r = 20`), the second is the amplitude expansion and is unchanged.
Nothing was limiting them in common.

### [correctness] F112 — every ODD `r` in the mixed sector splits a two-fold multiplet, and such a truncation is not an approximation — APPLIED (guard lands with its witness)

**Where:** any rank ablation on this family's mixed sector; `mixed_form.py`'s
`r = 2` plane is the object that gets this right already.

**Finding.** Every mixed-sector eigenvalue here is exactly two-fold (reflection
pairs): within-pair gaps `4e-16`–`1e-14`, between-pair gaps `7e-3`–`1e-2`. An
odd-`r` cut keeps one member and drops the other, and **which** member is a
property of the solver's basis.

Three independent measurements, all in relative depth at `eps = 1e-3`:

| experiment | legal (even) `r` | multiplet-splitting (odd) `r` |
|---|---|---|
| rotate INSIDE the degenerate eigenspace, `0..75` deg (`stage_basis`) | `2e-15`–`4e-13` | **`2.8e-2`–`1.8e-1`** |
| ARPACK rank-`r` vs dense `eigh` rank-`r`, same operator (`stage_dense`) | `1e-13` | **`1.5e-2`–`4.5e-2`** |
| run-to-run, same script, `n = 8` `r = 1` | `3.01e-4` every run | `1.6e-1`/`5.1e-4`/`5.3e-2`/`8.2e-3` |

**Negative control:** the same-sign sector within one parity block is simple,
and all three experiments give `0.00e+00` / `<4e-14` at every `r`.

The rotation is the decisive one: rotating inside a degenerate eigenspace
leaves the **operator** untouched, so anything that moves is not a property of
the operator. The run-to-run column is recorded as observed; I could not
isolate its trigger (not `eigsh`'s `v0`, not repeated solves in one process,
not preceding same-`n` solves — it tracks the `n` grid) and say so rather than
attributing it.

**Suggested fix:** applied. `RankK.splits_multiplet(r)` / `legal_ranks()`;
`rank_r_ablation.py` records the flag per `r` and `figures/path_rank_r.py`
draws those points OPEN. **Do not quote an odd-`r` mixed number as an error,
here or anywhere the spectrum is degenerate.** This is the correctness audit's
C23 shape with a size in the readout's own units.
