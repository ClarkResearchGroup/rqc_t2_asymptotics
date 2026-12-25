# What each number rests on

*The conditionality registry. Seeded 2026-09-02 by Adam Auditor (correctness),
on the project lead's requirement:*

> **It is important to me that we have clearly marked which datapoints are known
> for sure and which are conditional on an unproven assumption. However, the
> latter kind of data is still useful.**

**Both halves are load-bearing.** Nothing here demotes a conditional result. The
point is that a conditional number can be *used with its condition attached*,
which is impossible while the condition is unwritten.

## Why this file is at the top level and not in `_agents/`

`README.md`'s two-tier rule: `_agents/` is working record, append-only,
"explicitly not something anyone should have to read to understand the project."
This registry has to be readable *beside a number* — cited from a status cell, a
Grand Table footnote, a figure caption. A caveat that lives across a tier
boundary is the placement failure `PATTERN.md` §0.2 was repaired for: present to
a grep, absent to a reader. So it is a **living document**; it is seeded by the
auditor and its owner is the Manager.

**The rule that keeps it honest, borrowed from `theory/convergence_reductions.tex`
§3:** *an assumption live under a published number and absent from this file is a
bug in this file.* An entry with no verified **range** and no margin **direction**
is not an entry.

## How to read an entry

| field | meaning |
|---|---|
| **assumption** | named, by label where a label exists (`A1`, `A1''`, `A7`, `lem:*`) |
| **status** | `proved` / `measured to <range>` / `assumed` |
| **if false** | what the published number becomes — not "it would be wrong" |
| **margin** | the quantitative slack, **with its direction in `n`** |
| **published where** | the artefact a reader meets the number in |

**The margin's direction is the field most likely to be missing and most likely
to matter.** A dominant-label claim is categorical: at every size where it can be
checked it either held or it did not, and that says nothing about `n = 1024`. The
margin is continuous and extrapolates. `graphs/complete`'s `h = 0` case is the
worked example of a true-looking claim whose evidence is *weakening* with `n`.

---

# 0. The short answer

**Three cells on the status board are green, are conditional, and do not say so.**
All three are `relative_weak`, and each is published `3x`–`20x` in `n` past the
range over which the label max was actually taken:

| cell | board says | label max verified to | ratio |
|---|---|---|---|
| `graphs/star` · `relative_weak` | `448`, trusted | `n = 60` (full max over all `n` leaf weights; a **7-weight subset** above) | `7.5x` |
| `brickwork/open` · `relative_weak` | `256`, trusted | `n = 16` (exhaustive over classes), `n = 12` (dense) | `16x` |
| `brickwork/periodic` · `relative_weak` | `40`, trusted | `n = 12` | `3.3x` |

They render in the same green as `spectral_gap`, which is an eigenvalue and
conditional on nothing.

**The complement is the good news and is worth stating as loudly.** Conditionality
in this project is concentrated in exactly the notions that are a **maximum over
query labels**. The two notions that are *not* maxima —

- **`anticoncentration`** (a single kernel entry, `K^T(0,0)/K_Haar(0,0) - 1`), and
- **`spectral_gap`** (an eigenvalue)

— carry **no dominant-label claim at all**, and they are precisely the cells green
at the largest `n` on the board (`complete` `8192`, `star`/`brick-open` `256`–`448`,
`PM` `1024`). Those numbers are as unconditional as anything here gets: they rest
only on the grid-wide entries in §1 below.

---

# 1. Grid-wide: what *every* number in the project rests on

These are not per-family. They sit under every cell of the board and every row of
the Grand Table.

## G1 — `A7`, the rank-2 Haar reference — **`measured to n <= 5`; proved nowhere**

- **assumption.** Each sector's label kernel has exactly **two** closed classes,
  so `rank K_Haar = 2`, and `pi_b = K_Haar(b, .)` is *`b`'s own class's* row.
  (`theory/convergence_reductions.tex` §3 `sec:a7`.)
- **status.** `[VERIFIED]` to `2e-16` at `q = 2`, `n = 4, 5`, both sectors, for
  `perfect_matching`, `graphs/complete` and `brickwork/*`, by an **independent**
  construction. **`graphs/star`, `graphs/cycle` and `graphs/path` were never
  tested**; they inherit the row on the reasoning of the entry, not on evidence.
  Proved nowhere. The theory doc calls this "the weakest column in the table" in
  its own words.
- **if false.** Every quantity in this project is defined as a distance to Haar,
  so a wrong reference makes every one of them a distance to something else.
  This is the project's most-repeated error class (four recorded instances), and
  **what going wrong looks like is nothing**: rows still sum to 1, detailed
  balance still holds to `1e-15`, and the curve that should decay does not.
- **margin.** No margin — it is a rank, a binary.
- **why the range does not grow cheaply, stated so nobody re-proposes it.** The
  check is one line (`rank == 2`, idempotence, absorption) and would run to
  `n = 12` in seconds **on the closed-form Haar kernel** — but that kernel is
  *built from* A7, so the check would be an identity on the object under test
  (the fifth shape, `_agents/correctness-auditor/notes.md` C5). The only
  informative version is the independent construction, whose cost is `q^{4n}`:
  2.1 GB per operator at `n = 7`, 34 GB at `n = 8`. **`n = 6` is reachable and
  has not been run for the three untested families.** That is the cheapest
  available strengthening of the weakest thing in the project.
- **published where.** Everywhere.

## G2 — `A1`, the two-sector collapse (all **strong** notions) — **proved for five families, FALSE at even depth for two**

- **assumption.** Transposition invariance, which is what makes "max over the two
  sectors" the genuine supremum over `4^k` orientation words.
- **status.** **Proved** — not measured — for every i.i.d.-layer family
  (`perfect_matching`, `graphs/{complete,star,cycle,path}`) by
  `lem:palindrome(3)`: `A2` (i.i.d.) implies the layer word is a palindrome in
  distribution. Unbounded in `n`, `q`, `T`. **Measured FALSE at even depth** for
  both brickworks, where the strong notions are withheld rather than returned
  wrong (`ensemble.a1_holds`); periodic brickwork gets the *functional* rescued
  by its shift automorphism, which is a statement about the functional and not
  about the ensemble.
- **if false.** The four strong notions are a max over a subset, which is not a
  supremum and does not announce itself.
- **margin.** None (categorical). Direction: n/a.
- **note.** This entry is now *declared in code* in every active family
  (`A1_LICENSED` / call-site argument / depth predicate). It is in this registry
  because for months it was **undeclared and true**, and *undeclared-and-true is
  byte-for-byte the same artefact as undeclared-and-false*. That is the shape
  the project lead is asking to eliminate, and it is the reason a registry beats a
  per-file convention.
- **one wording defect to fix, not a numeric one.** `families/graphs/path/README.md`
  lists `A1` under **"Not settled — declared, not verified"**. That *under*-claims
  it: on this layer rule `A1` is a theorem, and no sweep is owed. See finding
  F113.

## G3 — `A1''` / the Gram collapse (all **relative** notions) — **a theorem for five families, ODD DEPTH ONLY for the two brickworks**

- **assumption.** The `4^n` max over label *pairs* equals the `2^n` max over the
  *diagonal*, as an **equality** at every `n`, `q`, `T` (`lem:gramcollapse`).
- **status.** **Proved** for every family whose layer is a mixture of Haar tensor
  products on disjoint supports, i.i.d. across depth — that is
  `perfect_matching` and all of `graphs/*`. For `brickwork/*` it is proved at
  **odd depth only** (`prop:iidparity`; the parities are *opposite* to the
  i.i.d. families' and this is the seeded item-4 trap in a new disguise).
- **if false at even brickwork depth.** `brickwork/open`'s `relative_weak` above
  `n = 16` is `eps_diag` at one label — a diagonal readout — and the depths it is
  read at include both parities. Without the collapse it is a **lower bound** on
  the notion, not the notion.
- **status of the even-depth half, measured.** The dense states in
  `tn_curves.max_over_classes` check the collapse directly, to `n = 16` (`n = 12`
  before 2026-08-30). Above that it is neither proved nor measured.
- **margin.** Not recorded. **Nobody has recorded by how much the pair max
  exceeds the diagonal max at even brickwork depth** — only whether it does.
  See finding F112.
- **published where.** `brickwork/open` `relative_weak` at `n = 24..256`;
  `brickwork/periodic` `relative_weak` at `n = 16..40`.

## G4 — units and `q`, which are convention and not physics

Not assumptions, but they belong here because a reader who mistakes one for a
result is wrong by a clean factor:

- **the depth unit.** One `perfect_matching` layer is `n/2` gates; one
  `graphs/*` layer is `1`; one open-brickwork period is `n-1`; one
  periodic-brickwork period is `n`. `summary_table/generate_table.py` converts
  everything to **gates per site** for exactly this reason and there is
  deliberately no second unit on the page. **A factor of `2`, `n/2` or `n` is
  the unit, never a constant.**
- **`q = 2` unless stated.** Every large-`n` series in `perfect_matching` is
  `q = 2` only (`status.json:_q_caveat`). `perfect_matching`'s `additive_strong`
  at `q = 3, 5` in `addstrong_deep.json` has an **empty** identified range — the
  dense route never ran there — so **every `q != 2` value in that file is a lower
  bound, not the notion.** That is the single largest fully-declared conditional
  in the repo, and it is declared only in a README bullet.

---

# 2. Per family × notion

Only cells where a published number rests on something unproven. A family/notion
absent from this section is either unconditional beyond §1, or has no published
number.

## `graphs/complete` · `relative_weak`, `additive_weak`, `measurable_weak` — the `h = 0` dominance

- **assumption.** The same-sign max over query labels is attained at weight
  `h = 0`.
- **status.** **Measured, not proved.** Exhaustive propagation of all `n+1` rows
  to `n = 64` (additive) and `n = 48` (relative, one depth); a `T`-independent
  exclusion certificate (`reach.py`) closes the relative side over **every**
  depth in `[T_p, 1.3n^2]` to **`n = 192`** in one script and `n = 256` in two,
  `q = 2..5` to `n = 96`. Upstream tried two proof routes (dual Hahn
  polynomials; stochastic ordering / total positivity) and **finished neither**.
- **if false.** `relative_weak` and the two weak additive rows are lower bounds
  on the notion, not the notion. Nothing about the *value* changes; what changes
  is whether it is the max.
- **margin — SHRINKING, and this is the entry the registry exists for.**
  The certificate's exclusion margin (nats of slack every excluded row has),
  `q = 2`:

  | `n` | 32 | 48 | 64 | 80 | 96 | 128 | 192 |
  |---|---|---|---|---|---|---|---|
  | same-sign | `0.199` | `0.123` | `0.089` | `0.069` | `0.056` | `0.040` | `0.023` |

  **The row that attains it is `h = n`** — the *other* extremal label — measured
  2026-09-02, and it is `h = n` at every size, with `h = n-1` a clear third. So
  the shrinkage is not noise: it is the near-degeneracy of the two extremal
  labels that `README.md` item 4 already derives from the closed-form
  eigenvector, where the leading order makes them **exactly degenerate** and the
  split is `O(1/n)` (`|v(n)/v(0)| = 1 - 2.68/n`; doubled, since the diagonal is
  the square, that is the `~5.4/n` this table is measuring).
  **Two forms fit and they disagree qualitatively:**
  - `(9.736 - 0.975 ln n)/n` — best fit, rms `7e-4` over seven sizes — is
    **negative** past `n ~ 2.2e4`;
  - `-0.0142 + 6.73/n` — rms `2.2e-3` — crosses zero at **`n ~ 474`**;
  - `12.28 n^{-1.186}` — rms `1.3e-2` in the log — never crosses.

  On the measured range the data cannot separate them. **So the honest statement
  is: certified to `n = 256`; the margin is decaying; and the size at which it
  would vanish is between `~500` and `never`, depending on which of three
  well-fitting forms you believe.** It is *not* "safe to `n = 2470` because the
  certificate closed at `256`".
- **published where.** `status.json` currently shows `relative_weak [64, false]`
  — **honest today**. The exposure is the proposal in
  `notes/audits/complete.md` F-C1.8 to publish the `h = 0` weight-chain value to
  `n = 2470`; that is a `10x` extrapolation of a decaying margin and should ship
  as `[2470 computed, 256 identified]`, never as one number.

## `graphs/complete` · `relative_strong`, `additive_strong`, `measurable_strong` — the mixed `h = n-1` dominance

- **assumption.** The mixed max is attained at Pauli support `h = n-1`.
- **status.** Measured; certified by the same `reach.py` route to `n = 192`
  (`n = 256` in two scripts), `q = 2`.
- **if false.** Same as above: the strong rows become lower bounds.
- **margin — ALSO SHRINKING, and by a sharper law than the record says.**
  `3.549 / 3.208 / 2.938 / 2.721 / 2.541 / 2.254 / 1.848` nats over
  `n = 32..192`. `notes/audits/complete.md` F-C1.4 calls this "`~1/log n`-ish" and
  "a far more robust fact". **The first is the wrong functional form and the
  second needs a range.** Measured 2026-09-02:

  ```
  exp(margin) * n  =  1114, 1188, 1208, 1215, 1218, 1220, 1219    (n = 32..192)
  ```

  i.e. the excluded row's ratio is **`1219.5 / n`**, flat to four digits from
  `n = 64` on. An `a + b ln n` fit has rms `0.018`; `a + b/n` has rms `0.162`,
  nine times worse. **The law predicts the certificate stops closing at
  `n ~ 1220`.** The runner-up is `h = n-2`, the adjacent shell.
- **the correction this forces.** The mixed margin is `~1200x` larger than the
  same-sign one but has **the same decay class** — the ratio falls like `1/n` in
  both sectors. "Only the mixed dominance is safe to extrapolate" is right about
  the *headroom* and wrong if read as a statement about the *trend*. Neither
  sector's certificate is safe to extrapolate without naming the `n` at which
  its own fitted law crosses.
- **published where.** `status.json` `[64, false]` for the three strong rows
  (honest); the Grand Table's `graphs/complete` `strong_relative` and
  `strong_additive` coefficients are asymptotic forms and inherit the claim.

## `graphs/star` · `relative_weak` (and the `anticoncentration`/2-design gap that reads off it)

- **assumption 1 — the restricted max.** Above `n = 60` the max over rows is
  taken over a **documented 7-element subset** of leaf weights
  (`{0,1,2,n/2,n-3,n-2,n-1}`, `phase1.NFULL`), not all `n` of them, because the
  middle `h` cost `O(n^2)` states each. Every record carries `h_set`.
- **status.** Full max to `n = 60`; subset from `n = 64` to `n = 448`.
  The restriction is **exemplary inside the family** — named constant, per-record
  field, a docstring that refuses to let a subset number read as a full max — and
  **invisible outside it**: `status.json` shows `relative_weak [448, true]`.
- **if false.** The `n > 60` `relative_weak` values are maxima over a subset,
  i.e. lower bounds.
- **margin.** *Not recorded for the excluded weights* — the subset rule is
  justified by "the leader has been at an extreme `h` at every `n` measured",
  which is a categorical statement, and the middle-`h` rows are not evaluated at
  all above `n = 60`, so there is no margin to have. See finding F111.
- **published where.** `status.json` `relative_weak [448, true]` (green);
  `results/phase1_large.json`, `phase1_xl.json`; the Grand Table's
  `graphs/star` `weak_relative` row.

## `graphs/star` · `additive_strong`, `measurable_strong` — the `b*` label claim

- **assumption.** Mixed sector, `b* = (hub 1, leaf weight n-2)`, tie count 1.
- **status.** Measured `q = 2, 3, 4`, `n = 6..40`, all three `eps`,
  **no exceptions**.
- **margin — STABLE, converging to a constant, and therefore SAFE.** This is the
  entry that shows the registry is not only bad news. Runner-up ratio at `q = 2`:

  | `n` | 6 | 8 | 10 | 12 | 16 | 20 | 24 | 32 | 40 |
  |---|---|---|---|---|---|---|---|---|---|
  | `eps = 1e-1` | `.505` | `.486` | `.471` | `.458` | `.447` | `.438` | `.434` | `.428` | `.425` |
  | `eps = 1e-2` | `.493` | `.445` | `.426` | `.405` | `.389` | `.380` | `.375` | `.369` | `.365` |

  Monotone **down** and flattening — the leader is pulling *away* and the ratio
  is converging to `~0.42` / `~0.36`, not to `1`. **The margin is not decaying**;
  this claim extrapolates, and it is the only dominant-label claim in the repo
  measured over nine sizes with the trend recorded.
  `README.md` quotes it as the interval "`0.34..0.51`", which is the min and max
  over the whole `(n, q, eps)` grid and **hides the direction** — the same
  endpoint-quoting defect as C22's `F58`. See finding F111.
- **also conditional, separately.** `h(q)` and `c(q)` are **fitted** constants
  (two of them, both inside a logarithm). Tagged `[F]` in the family. Not a label
  claim; a form claim.
- **the leader label is `q = 2` only** for the curve claim (`n = 12..60`), and
  the depth gap at `q = 3, 4` **assumes** it. Stated in `README.md`; not on the
  board.

## `brickwork/open_boundary` · `relative_weak` (and all five `partial` cells)

- **assumption 1 — the dominant label.** The argmax is the tied
  `2^floor(n/2)`-label even-bond wall class, of which the entangled-boundaries
  label `[1 0 ... 0 1]` is a member.
- **assumption 2 — the diagonal collapse (G3)** at **even** depth, outside the
  proved region for this layer rule.
- **status.** Both `[V]`, neither proved. Exhaustive over all `2^n` labels at
  `n = 4, 6, 8, 10` to depth 57; exhaustive over the `2^ceil(n/2)` row classes to
  `n = 16` (`57.9 s`, so `n = 20` is `~7 min` and out of cap). Published to
  `n = 256` at **one label**.
- **a recorded exception with a number, which is how it should be done.** The
  claim fails below `T = 4`: at `n = 10, T = 1` the leader is the *alternating*
  label `0101010101` and the claimed label sits at ratio `0.2046`.
- **if false.** The `n > 16` `relative_weak` is `eps_diag` at one label, i.e. a
  lower bound on the notion.
- **margin — direction NOT RECORDED, and the family's own record says why it is
  hard**: the argmax is an exactly *tied class*, so the interesting quantity is
  the ratio to the best **non-class** label, and it is measured only as
  "`1.000000` for the class" at `n = 4..12`. See finding F112.
- **and the residual against the paper's `f(n,q,eps)` GROWS in `n`**, which is
  independently recorded and honest: `+0.05` layers to `n = 32` then
  `+0.20/0.28/0.45/0.54/0.66/0.72` at `n = 50..256`, decelerating, with two
  ansätze extrapolating to `1.2` and `2.1` layers — **"so no limit is quoted"**.
  That sentence is the standard this registry is asking every other entry to
  meet.
- **published where.** `status.json` `relative_weak [256, true]`,
  `anticoncentration [256, true]` (the latter unconditional — single entry);
  Grand Table: five `partial` cells, already visually distinct (shaded `~`).

## `brickwork/periodic_boundary` · `relative_weak`, and its five `partial` cells

- **assumption.** The argmax is the all-symmetric even-bond wall class (**not**
  the paper's entangled-boundaries label, which is beaten by `16x` by `n = 10`),
  plus the measured identity `anticoncentration = relative_weak` exactly.
- **status.** `[V]` at `n = 6, 8, 10, 12`, `q = 2`, with `n = 4` a recorded
  exception (ratio `0.1296`). Published to `n = 40` by the matrix-product route.
- **if false.** Same shape: a single-label lower bound.
- **margin.** The `16x` beat over the paper's label is recorded and **growing**
  in `n` — a *favourable* direction, and the only one on this family. The margin
  over the *nearest* competitor is not recorded.
- **note.** The cheap route exists because `anticoncentration = relative_weak`
  here — and **that equality is itself the unproved thing**, measured to `n = 12`
  and false at `n = 4`. A conditional that hides inside a shortcut rather than
  inside a claim.
- **published where.** `status.json` `relative_weak [40, true]`;
  five `partial` Grand Table cells.

## `graphs/path` · all four strong rows — the rank-1 / rank-2 truncation

- **assumption.** The published amplitude is the rank-1 (same-sign) or rank-2
  (mixed) truncation of a spectral sum whose multi-wall eigenvectors are **not in
  closed form**.
- **status.** The one-wall eigenvectors are **exact at finite `n`** and that is a
  *theorem*, not a measurement (the conditional mean is linear in the wall spins,
  so the restriction is an explicit tridiagonal matrix and its sine basis is
  solved, not guessed). What is truncated is the multi-wall sector. Genuine dense
  data reaches `n = 4..10`, same-sign only; every larger number is the closed
  form evaluated.
- **if false — it is not false, it is incomplete, and the size of the deficit is
  the whole story.** Same-sign weak: `16%` low in the amplitude at `n = 128`,
  `1.4%` in the depth, and it **saturates**. Mixed strong: **`1.79x` low in the
  amplitude at `n = 128`** — `79%`, not `16%` — `0.2`–`0.34%` in the depth, and
  it **does not saturate**: the deficit grows like `Theta(n)` without bound,
  because `T_reach` is `Theta(n^2)` there and the suppression tends to `1`.
- **margin direction — GROWING (unfavourably) in the amplitude, SHRINKING
  (favourably) in the depth.** Both currencies, always, or the row is
  unreadable: `4.5e-5 / 7.3e-3 / 9.1e-2 / 0.338 / 0.785 / 1.162 / 1.491 / 2.057`
  in the amplitude at `n = 8..384`, against `0.00% / .03 / .20 / .34 / .33 /
  .30 / .26 / 0.21%` in the depth.
- **open findings.** `F82`, `F83`, `F84` in
  `notes/audits/path.md` are all this entry: the
  same-sign residual is stamped on mixed rows, the same-sign handover depth is
  stamped on mixed rows (`5.0x` too small at `n = 128`), and the README's
  "carry the `1.4%` with any `n >= 32` row" attaches a same-sign weak number to
  seven cells including three mixed strong ones.
- **published where.** Grand Table `graphs/path` `strong_relative`,
  `strong_additive`; `reference/asymptotics.json:summary_rows`, which
  `generate_table.py` reads **directly** — so this is the one family whose
  conditional enters the Grand Table through a machine-readable path, and the
  path carries no condition field.

## `perfect_matching` · the strong rows — the model entry

Recorded here as the **template**, not as a defect. `status.json:identified_to`
already does per-cell what this registry does per project, including its own
limits:

- `additive_strong` / `measurable_strong`: `[80, T<=40]`, `q = 2`. **Two steps
  with different ranges**: the all-`h` search (mixed, `stab_chain`, to `n = 100`)
  and the cross-sector step (a strong notion is a max over *both* sectors),
  checked to `n = 80` only. **`n = 88, 96, 100` have no cross-sector check at
  all** and say so.
- `relative_strong`: `[80, T<=320]`, the deep sweep; the cross-sector step binds.
- `additive_weak` / `measurable_weak`: `[80, T<=96]`, exhaustive over all `n+1`
  weights, with `n = 4` a recorded exception (argmax `h = 2`) and margins quoted
  as a **range with its tightest cell named** (`1.0048` at `n = 70, T = 1`).
- values are computed to `n = 4096`; the board shows `80`, because
  `render.py` caps the displayed `n` at `identified_to[0]`.

**Every other family should have an `identified_to` entry and none does.** That
is the whole of recommendation §3.1.

## `graphs/cycle` — conditional on almost nothing, and this is why

Recorded as the counter-example that shows the registry is discriminating rather
than uniformly gloomy. Cycle's argmax is **derived, not swept**: every
coefficient `q^m sin(pi m / n)` of the mixed eigenvector is strictly positive, so
the max is attained by maximising every `N_m` at once, which forces the
single-zero orbit at **every** `n` and `q`. Its cross-sector step is likewise
derived (`A_mix/A_same` grows like `q^n` over a power of `n`, `4.3` at `n = 6` and
`148` at `n = 16`) rather than measured. Half A of the relative reduction is the
`lem:gramcollapse` theorem. What remains conditional:

- the depth law's residual is **on the unsafe side** (under-states the depth by
  `1.1`–`10.0` layers at `eps = 1e-3`, `n = 8..14`) — recorded in those words,
  with the shrinkage in `eps` asserted as the discriminating test;
- `kappa = 0.6743340` is a quadrature of a derived limit law, checked by Monte
  Carlo at `q = 2, 3, 5` to `n = 256` — **a measured check of a derived
  constant**, which is a different status from a fit and should not be flattened
  to `[V]`.

---

# 3. How to surface it — the smallest change that makes conditionality visible

Two artefacts show numbers. Neither shows conditionality. **I did not implement
any of this** (`status/status.json` and `summary_table/` are out of my scope);
this is the proposal.

## 3.1 The board — extend a mechanism that already exists, and add one marker

`status/render.py` already caps a data cell's displayed `n` at
`identified_to[<family>][<notion>][0]`, with the reasoning written into the file:
*"running a chain to n=4096 and not knowing whether it returns the notion there
is not a computation banked."* **The mechanism is right and it has one user.**

- **(a) Data only, zero code.** Add `identified_to` entries for the other six
  families. Immediate effect: `star relative_weak 448 -> 60`,
  `brick/open relative_weak 256 -> 16`, `brick/peri relative_weak 40 -> 12`, and
  `complete` gets the `[2470 computed, 256 identified]` shape F-C1.8 already
  asks for. **This alone removes all three of the misleading green cells in §0.**
- **(b) One field, one renderer line.** Add an optional fourth element to each
  `identified_to` triple, or a sibling key: `"rests_on": "<registry anchor>"`,
  plus `"status": "proved" | "measured" | "assumed"`. Render `status != "proved"`
  as a **hatch** (or a small corner triangle) on the cell. One `if` in
  `render.py`, one legend entry: *"conditional — see `CONDITIONALITY.md`"*.
- **(c) The invariant that keeps it true.** A data cell may be green **only** if
  it has an `identified_to` entry *or* an explicit
  `"identified_to": "unconditional"` naming why (single entry / eigenvalue).
  No default — the same discipline `LAYER_RULE` and `sector_collapse_licensed`
  already have, and for the same reason: a default makes the answer depend on
  which family happens to be active.

**Do not add a second number to the cell.** The board's existing decision to show
the *identified* `n` and not the computed one is correct and should not be
reopened; the conditionality marker is about *why* that number is where it is.

## 3.2 The Grand Table — one optional field, one dagger

`summary_table/table_data.json` already carries `provenance` and `remark` per
cell, and `generate_table.py`'s docstring says **"that file is now the record"**.
So:

- add one optional field per cell, `"condition": {"anchor": "...", "status":
  "proved|measured|assumed", "range": "..."}`, defaulting to **nothing** —
  `run_checks()` should *print a mismatch* for any non-`open` cell with no
  `condition` key, exactly as it already prints a mismatch for a coefficient that
  does not reproduce from `p/r`;
- on the page, render a single **`\dagger`** superscript on the coefficient of
  any cell whose status is not `proved`, with **one** footnote line under the
  table: *"† conditional on an unproven assumption; see `CONDITIONALITY.md`"*.
  One character per cell keeps the page as bare as the project lead asked for, and the
  `partial` cells' shaded `~` already covers the other axis (measured but not
  closed).
- the two axes are **independent and both are needed**: `partial` says *no closed
  form yet*; `†` says *the closed form rests on something unproven*.
  `graphs/path`'s strong rows are the case that needs `†` and is **not**
  `partial`.

## 3.3 The one-line rule to add wherever a claim is written

> **A dominant-label claim is not finished without the runner-up ratio per `n`
> and its trend.** A stable argmax over four sizes is weak evidence at `n = 1024`;
> a monotone margin over six sizes is far stronger, because a trending quantity
> extrapolates and a categorical one does not.

This is already the practice in `graphs/star` (`runner_up_ratio` per `n`, per
`eps`), `perfect_matching` (tightest cell named) and `graphs/complete`
(`exclusion_margin_nats`). It is absent in both brickworks and it is what makes
§2's "margin: not recorded" lines possible.

---

# 4. What I could not check, and why

Stated plainly, because an unchecked item reported as unchecked is useful and one
reported as fine is a liability.

- **I could not extend `graphs/complete`'s exclusion certificate past `n = 192`.**
  `reach.py` is `37.9 s` at `n = 192` and scales `~n^4`; `n = 256` is at the
  120 s cap in one script (the family runs it in two) and `n = 384` is `~10 min`.
  So the choice between the three fitted margin laws — which decide whether the
  `h = 0` claim survives to `n = 474`, `2.2e4` or forever — **cannot be settled
  inside the cap by this route.** The block route in F-C1.8 is what would settle
  it.
- **I did not re-measure any brickwork margin.** The even-depth diagonal-collapse
  margin (G3) and both brickworks' runner-up ratios are recorded here as *not
  recorded*, on a read of the code and the JSONs, not on a measurement of my own.
- **I did not verify `A7` for `graphs/{star,cycle,path}`.** The informative check
  needs the independent `q^{4n}` construction; `n = 6` is affordable and was not
  run for lack of budget, not for lack of reach.
- **`q` coverage of the margins.** Every margin trend in §2 is `q = 2`, except
  `graphs/star`'s, which is `q = 2, 3, 4`. My own notes record that a crossover
  quoted at one `q` and read at another has been wrong by a factor of three in
  `n` in this repo before.
