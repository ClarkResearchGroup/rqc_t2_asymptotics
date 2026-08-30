# Inspection — how PCG's asymptotic results are spread across documents

Read-only survey, 2026-08-29. Scope: where each PCG asymptotic result is
stated, whether the statements agree, and what a standardisation would have to
reconcile. **No file other than this one was created or edited.**

Files read in full: `families/perfect_matching/{formulas.md, theory.tex,
working_notes.md, README.md}`, `theory/approximations.tex` and
`theory/convergence_reductions.tex` (PCG-bearing passages, located by grep and
read with surrounding context), `reference/{all_notions,ladder}.json`, plus
targeted greps across `PATTERN.md`, `ORDERING.md`, `SOURCE_INVENTORY.md`,
`theory/convergence_notions.tex`, `theory/sources/`.

**Two findings up front that change the shape of the question.**

1. **The map in the task is missing files.** PCG asymptotic *numbers* also live
   in `PATTERN.md`, `SOURCE_INVENTORY.md`, `theory/convergence_notions.tex`,
   `ORDERING.md`, `families/perfect_matching/auditor_suggestions.md` and
   `theory/sources/eight_notions_plan_2026-08-29-snapshot.md`. The footprint of
   a correction is **nine to eleven files, not six** (§6).
2. **The corpus moved while I was reading it.** `working_notes.md` went from
   987 to **1210 lines** and `README.md` from 65 to **82 lines** during this
   inspection (commit `2236137`, "SP1a: all nine notions at n=14"). That commit
   invalidated **four separate statements in `formulas.md`**, which was not
   touched. This is not a hypothetical about drift; it is drift that happened
   inside a single working session (§6.3).

---

## 1 · Presence matrix — where each result is stated

`•` = stated with its content. `(p)` = present only as a passing mention or a
single number. `—` = absent.

| result | `formulas.md` | `theory.tex` | `working_notes.md` | `README.md` | `approximations.tex` | `convergence_reductions.tex` |
|---|---|---|---|---|---|---|
| **F-I** λ\* form, `1/(N−1)` | • | • | • | — | (p) | (p) |
| F-I `a_2 = 1.5238(1)`, `a_3` | • | • | — | — | — | — |
| F-I closed-form candidates (`32/21`, `π/6+1`) | • | — | — | — | — | — |
| F-I λ₂ symbol/index clash | • | — | • (banner) | — | — | (p) |
| **F-II** `eps_r` form, `t(N,eps)` | • | • | (p) | — | — | — |
| F-II `gamma(2) = 2.159339733126026` | • | — | — | — | — | — |
| F-II `0.006` vs `0.018` pairing rule | • | • | (p) | — | — | — |
| F-II `c(n) = eps_r/√D` | • | • | — | — | — | — |
| F-II depth-slope non-convergence | • | • | • | — | • | — |
| **F-III** erf form, `A = γN` | • | • | (p) | — | — | — |
| F-III ablation ladder table | • | • | • | — | (p) | — |
| F-III √(2πA) amplitude test | • | — | — | — | — | — |
| F-III upstream cross-validation | • | (p) | • | — | — | — |
| **F-IV** mixed amplitude, `kappa` | • | • | • | — | • | — |
| F-IV `±0.5 layers` | • | • | (p) | — | • | — |
| F-IV rank-2 cluster, gap table | • | • | — | — | • | • |
| F-IV projector route to `kappa` | • | • | — | — | — | — |
| **F-V** slope `1.5130`, mechanism | • | **—** | (p) | — | (p) | — |
| **#1** anticoncentration status | • | • | • | — | (p) | • |
| **#2′/#7/#8** identities | • | • | • | — | • | • |
| Assumptions A0–A7 | • | partial | — | — | (p) | • |
| Dominant-label table + ranges | • | • | • | — | (p) | (p) |

**Three structural facts fall out of this table.**

- **`README.md` states no asymptotic result at all.** Its nominal role in the
  task's map is "settled / not settled". In fact it is a definition + files +
  code + reach document, and its `## Notes` section is **empty**. Nothing in
  §2's disagreements would be caught by reading it.
- **`theory.tex` has no F-V.** `grep -n "relative_strong\|strong relative\|#4"
  families/perfect_matching/theory.tex` returns **zero hits**. The notion in a
  different complexity class from the other eight — the family's most
  qualitatively distinctive result — exists in exactly one family document.
- **`formulas.md` is the only file with a complete row.** Every other document
  is a proper subset on some result and a proper superset on another (§3).

---

## 2 · Verbatim disagreements

Twelve. Quoted from both sides. Ordered by how much a standardisation would
have to decide.

### D1 · `kappa`'s `±0.5 layers` — accuracy vs model-class defect

The drift the task flagged. **Four renderings, and the two that matter
contradict each other outright.**

`families/perfect_matching/theory.tex:357` — presented as an accuracy, no
caveat anywhere in the file:

> "With $\kappa$, \eqref{eq:closedform} reproduces exact depths to $\pm0.5$
> layers over three decades of $\epsilon$."

`theory/approximations.tex:106–115` (`rem:kappaunc`) — the retirement of exactly
that reading:

> "**So the family's quoted ``$\pm0.5$ layers over three decades of
> $\varepsilon$'' is that spread, essentially exactly --- it is the model-class
> defect measured, not the accuracy of a converged fit**, and it cannot be
> improved by refitting."

`SOURCE_INVENTORY.md:888` — the worst form, because it pairs the number with
the same-sign figure as though the two were commensurable:

> "reproducing exact depths to 0.004 layers (same-sign, no free parameter) and
> 0.5 layers (mixed, one fitted constant)"

`families/perfect_matching/formulas.md:475, 493, 500` — carries the caveat in
prose (*"That is the honest reading of the `±0.5 layers` headline"*) but still
lists, under a heading literally called **Accuracy**:

> "*In layers of depth:* with `kappa`, reproduces exact depths to **±0.5
> layers** over three decades of `eps`."

**What no family file carries.** `approximations.tex` alone has the
quantitative decomposition — Lemma `lem:kappaeps`, the **span `0.879` layers**,
the **floor `±0.44` layers for any `kappa` at all**, and the **`±0.47` the
unweighted-mean fit actually leaves**. Those three numbers appear in no other
file in the repo. A standardisation that promotes `formulas.md`'s prose caveat
without them still loses the proof that the defect is un-absorbable.

### D2 · `kappa`'s value — four different renderings

| file | text |
|---|---|
| `theory/approximations.tex:106` | `$\kappa(2)=20.09$` |
| `families/perfect_matching/theory.tex:346` | `$\kappa$: $20.1$ at $q=2$, $15.9$ at $q=3$` |
| `working_notes.md:162` | `` `20.1` at `q=2`, `15.9` at `q=3` `` |
| `PATTERN.md:1380` | "a fitted constant of `20.1`" |
| `formulas.md:475` | `` `20.1` at `q=2` (full precision `20.08757449614136`) `` |

`20.09` and `20.1` are the same constant rounded differently, but only
`formulas.md` states the value anything downstream could be recalibrated
against, and only `approximations.tex` uses the two-decimal form. **Five files,
three numerals, one constant.**

### D3 · `prop:mixedparity` — proved, unproved, or measured?

**A live contradiction between the two shared files, of exactly the same shape
as the retraction exemplar.** Three files, three incompatible statuses for one
proposition.

`theory/convergence_reductions.tex:784–806` — a theorem, exact, taxonomy-wide:

> "**[DERIVED][VERIFIED]** The same-sign kernel preserves the parity of
> $|\vec b|$ (unconditional, §sec:gap(c)), so it is block-diagonal … Combining
> that with Prop.~sectorsim, $\operatorname{spec}(\cK^{\rm mixed}) =
> \operatorname{spec}(\cK^{\rm same}_{\rm even}) \uplus
> \operatorname{spec}(\cK^{\rm same}_{\rm odd})$ **as multisets, exactly**."

…verified there "on `perfect_matching` ($n=4,6$) **and on three different path
layer rules** --- i.i.d. single edge, a left-to-right sweep, and a two-layer
brickwork --- at $n=4,5,6$ and $q=2,3$."

`theory/approximations.tex:964–967` — the same statement, called unproved and
unchecked elsewhere:

> "**Not shared, and not proved:** that the mixed block's spectrum is the union
> of the two parity-block spectra. This is verified for `perfect_matching`
> ($5$e-$16$ at $n=16$, $2.5$e-$14$ at $n=32$) and **has been checked for no
> other family**."

`families/perfect_matching/theory.tex:539–548` — a third status again, a
family measurement:

> "**Mechanism, verified for this family.** The mixed block's spectrum is
> exactly the union of the same-sign chain's two parity-block spectra …
> to $5$e-$16$ at $n=16$ and $2.5$e-$14$ at $n=32$ **[VERIFIED]**."

Both halves of `approximations.tex`'s sentence are false against
`convergence_reductions.tex`: it *is* proved, and it *has* been checked on
three other layer rules. `formulas.md` does not mention the proposition at all,
so the compilation does not catch it. **This is a second instance of the
forward-only citation failure, not the one already known.**

### D4 · The sector-gap coincidence residual — `4.2e-15` vs `6.2e-15`

`working_notes.md:812` and `theory.tex:702` agree with each other:

> working_notes: "`spectral_gap_weak == spectral_gap_strong` to **4.2e-15** at
> n=4,6,8"
>
> theory.tex: "$\lambda_2(\text{same})=\lambda_2(\text{mixed})$ to
> $4.2\times10^{-15}$ at $n=4,6,8$"

`formulas.md:798` disagrees, and disaggregates:

> "sectors differing by `0.0 / 2.2e-16 / 6.2e-15`"

`6.2e-15` is the max of `formulas.md`'s own three, so the two figures cannot
both be the same statistic. **Neither file says which.**

### D5 · The same coincidence — measurement or theorem?

Compounding D4, the *status* disagrees too.

`theory.tex:683,702` files it under "Coincidences between notions" and tags it
**[VERIFIED here]**. `working_notes.md:812` calls it a coincidence that means
"One eigensolve serves both."

`formulas.md:780, 798` says the opposite, and says reading it the other way is
an error:

> "**A theorem** (`prop:sectorsim`; auditor F26), **not** a measurement, and
> **not PM-specific**. … Our numbers … are **round-off around a theorem**, and
> **must not be read as evidence for it**."

Two family documents present as evidence what the third says must never be read
as evidence.

### D6 · Anticoncentration — identity, or one-sided bound?

`theory.tex:706–712` and `working_notes.md:815–819` both assert an equality and
both draw the same conclusion from it:

> theory.tex: "**Anticoncentration $=$ weak relative error, exactly, for $T\ge3$
> at $n=6$ and $n=8$** … So anticoncentration is a **free $O(1)$ certificate of
> both at once**"
>
> working_notes: "`anticoncentration == relative_weak` **exactly, for T >= 3, at
> n=6 and n=8** … So anticoncentration is a free, `O(1)` certificate of the
> dominant-label claim AND the diagonal collapse at once"

`formulas.md:708` retracts this explicitly, and names this family's own notes
as the source of the error:

> "**It is a one-sided bound on #3, not an identity — correcting a claim that
> circulates in this family's own notes.**"

…backed by `theory/convergence_reductions.tex:707–710`: "$\varepsilon_r$ is
never bounded above by the anticoncentration entry".

`formulas.md` also disaggregates the word "exactly", which the other two do not:

> "| 8 | 0.798 | 0.088 | **0.0** at T = 3,4,5,8,9,10; `≤ 2.7e-15` at T =
> 6,7,11,12 |"

So "exactly, at n=6 and n=8" is bitwise true at `n=6` and at **6 of 10 depths**
at `n=8`. **A retraction landed in one file and left the other two standing.**

### D7 · `formulas.md`'s live-contradiction flag is now stale

`formulas.md:823–834` carries:

> "**⚠ Live contradiction in the shared theory, flagged not fixed.**
> `theory/approximations.tex` **still carries** the **retracted** claim … The
> retraction records propagation to `ORDERING.md` but **not** to
> `approximations.tex`, which **appears unswept**."

`theory/approximations.tex:1381, 1406–1414` is now swept — it states the
corrected claim and records the retraction inline:

> "**The strong gap *equals* the weak gap. Do not compute both.** … **[RETRACTION,
> 2026-08-29.]** This bullet previously read ``Do not infer the strong gap from
> the weak one…''"

The compilation's warning about a stale file is itself stale. **The
single-source document acquired its own drift within a day of being written.**

### D8 · "A6 is the weak link" — a label collision `theory.tex` never resolves

`families/perfect_matching/theory.tex:620`:

> "**Assumption A6 is the weak link.** The upstream derivation's assumption that
> the max over labels is attained at $k=0$ is the one item there that is neither
> definition nor proof, and it is **false in the large-depth regime**."

`families/perfect_matching/theory.tex:814`, same file, ninety lines later:

> "**A6 (reversibility) holds here for a reason worth stating.** … the condition
> is automatic at every depth."

**`theory.tex` says A6 is the weak link and that A6 holds automatically.** The
collision is traceable: `working_notes.md:114` records the origin —

> "their assumption A6 (max over labels attained at `k = 0`) is the one item in
> `derivation.md` §4 that is neither definition nor proof"

— i.e. **upstream's A6 is a different A6 from the project's shared A6**
(`convergence_reductions.tex` §3: A6 = sector reversibility). `theory.tex`
imported the upstream label into a document using project labels.
`formulas.md:880` fixes it by renaming the claim **F2**:

> "**F2's weak link.** The upstream derivation's assumption that the max over
> labels is attained at `k = 0` …"

The fix exists in one file. The collision is still live in `theory.tex`.

### D9 · The same-sign gap window `0.20–0.24` — four objects, one number

| file | text |
|---|---|
| `theory.tex:516` | "same-sign $(2,0)$ & isolated, gap $0.20$--$0.24$" — **no size range** |
| `approximations.tex:845` | "isolated; gap $0.20$--$0.24$ **at $n=32$--$64$**, $0.32$--$0.38$ **at $n=4$--$8$**" |
| `working_notes.md:563` | "`lambda_2` sits at **0.200–0.234** and does not move with n … reproduced independently" |
| `working_notes.md:760` | **the correction**: "That window is an **n=32–64 mixed pair-to-rest** figure; my 0.227/0.200/0.234 at n=4,6,8 is **`lambda_2` alone, a different object** that happens to land in the same 0.04-wide window." |

`approximations.tex:915–928` spells out the trap in full:

> "the same-sign gap $\lambda_1-\lambda_2$ is $0.320$, $0.384$, $0.339$ at
> $n=4,6,8$ --- outside the window and not settling --- while $\lambda_2$
> *alone* is $0.227$, $0.200$, $0.234$, which *is* inside it. **So the quoted
> window can be matched at small $n$ by the wrong object.**"

`theory.tex`'s rank table carries the bare `0.20–0.24` with no size qualifier —
**the exact form the correction was issued against.** `formulas.md` sidesteps it
by quoting only the mixed pair-to-rest gap, so the compilation neither
propagates nor catches the correction.

### D10 · "Nobody has reached the regime" vs "this slope has converged"

`theory/approximations.tex:938–942`:

> "No statement in this document about large-$n$ behaviour should be treated as
> visible at $n\le10$ for `perfect_matching`, and a depth-to-reach slope taken
> there is a pre-asymptotic slope. **Nobody has reached the regime for this
> family yet.**"

`formulas.md:374–376` and `theory.tex:355`:

> "*In `dT/d ln n`:* predicted `1/(2 ln(1/lam_inf)) = 0.5457`; measured `0.543,
> 0.537, 0.534` … **Confirmed to better than 1%** — unlike F-II, this slope
> *has* converged."

The shared claim is scoped to `n≤10`, so this is reconcilable — but the
sentence "Nobody has reached the regime for this family yet" is unqualified, is
in a shared file that seven families will read, and is **false for F-III as
stated**. A standardisation has to decide whether the shared file gets a
per-notion qualifier.

### D11 · The depth accuracy — `0.018` vs `0.02`

`working_notes.md:127–128` (archivist, quoting upstream):

> "`pcg_formula.tex` uses `lam = 2/(q^2+1) + 1/N` (0.006 layers accuracy);
> `pcg_notes.tex` uses `1/(N-1)` (**0.02 layers**)."

`theory.tex:437` and `formulas.md:284`: **`0.018`** in both.

Same quantity, and the file the other two draw their anchor numbers from
carries the rounded one.

### D12 · The mixed gap's closing rate — three forms, two claims

| file | text |
|---|---|
| `theory.tex:495` | "closing like $q^{-n}$ **times a slowly growing factor**" |
| `formulas.md:520` | "closing like `q^{-n}`" |
| `approximations.tex:847` | "$g_{\rm in}=\Theta(q^{-n})$" |

`Θ(q^{-n})` and "`q^{-n}` times a slowly growing factor" are **incompatible**;
`formulas.md` drops the qualifier that makes them so, which is what lets the
incompatibility go unnoticed.

### Also noted — the `n=4` exception's magnitude (recorded, not a new finding)

`working_notes.md:110` carries the inherited **34%**; `working_notes.md:737`,
`theory.tex:609` and `formulas.md:751` carry the measured **51.9%**. All three
files flag it as an unresolved discrepancy, so this is being handled correctly
— but note that **`working_notes.md` states both numbers, 620 lines apart**,
and only the second occurrence says they may not be the same quantity.

---

## 3 · What each file uniquely holds

What a standardisation must not drop.

### `formulas.md` — sole holder of

- **The whole of F-V.** `1.5130`, the singleton-survival mechanism, the
  crossing table (`n=12..64`), the superseded-fit progression `1.384n →
  1.450n → 1.484n`, the un-converged `ln(1/eps)` coefficient (`1.52` → `1.35`
  against `1.0914`). Verified by grep: `1.5130` appears in **no other file**.
  The superseded `1.384n` survives in `theory/sources/eight_notions_plan_
  2026-08-29-snapshot.md` with **nothing linking it to its replacement**.
- **`gamma(2) = 2.159339733126026`, `gamma(3) = 5.1570795532410925`**, and the
  fact that gamma is a computed constant with no closed form (PSLQ to 190
  digits, degree ≤ 12). `theory/convergence_notions.tex:588` has `2.15934`;
  **`theory.tex` uses `A = gamma(q)N` in its central equation and never prints
  the value at all.**
- **The `√(2πA)` amplitude test** — `A = 138.1977`, predicted `29.4673`,
  measured `29.46`, error `−0.025%` at `n=64`. Flagged in-file as "*Computed
  during this compilation … arithmetic on existing numbers, not a new run*".
  It is the family's sharpest own-route confirmation of `gamma` (two orders
  better than the `c(n)` route) and it exists in exactly one place.
- The three-way `1/N` vs `1/(N−1)` comparison table, and the ruling that the
  operational choice stands **because the amplitudes were calibrated against
  it**, not because it is the most accurate.
- The closed-form candidates for `a_2` (`32/21 = 1.523810` inside the bar,
  `π/6 + 1` "looks excluded").
- The ladder's full computed size set — `n = 8, 16, 24, 32, 40, 64, 96, 128,
  160, 200`. **Verified true against `reference/ladder.json` (60 records, those
  exact ten sizes).** `theory.tex` and `working_notes.md` each print only four
  rows and neither states the set.
- The nine-notion status table, the `[C]/[F]/[D]/[V]` provenance column, and
  the seven-of-nine / four-formulas count.
- The seven numbered traps.

### `theory.tex` — sole holder of

- **Equation `eq:closedform` and `eq:depthpcg` as numbered, referenceable
  objects.** Everything else states the formulas as prose or fenced code;
  nothing else can be cited by equation number.
- **The open-questions list**: bounding the `α_d`; uniform Koenigs convergence
  down to `h=0`; the kernel's zero distribution across degrees/blocks (with the
  note that upstream marks the whole problem "proved", which overstates it);
  the `μ^j` factorisation for `j≥2`. **None of these four is in `formulas.md`**,
  whose "What would move the count" is a different, five-item list.
- **The refuted-approaches list as a curated set** (Mehler/OU, Feshbach on
  Fourier–Walsh degree, repeat-pair, single Φ across labels, the instanton
  route to `gamma`).
- The reconciliation note that its open-questions list was rebuilt against
  `fable_review/` because "*The source documents' own open-problem lists are
  STALE and disagree with each other*".
- The `%% T13 convention sweep` comment block recording an in-place index fix.
- The three-panel figure's construction and reading rules.

### `working_notes.md` — sole holder of

- **The convention-correction banner** (lines 3–32), the only statement of the
  λ₁/λ₂ start-index clash *at its source*, with the Theorist's sign-off.
- **The `teeth` corruption table** — C0–C4 with per-guard firing, including C3
  (the renormalised wrong reference: passes normalisation at `4.4e-16`,
  under-reports `eps_r` by 27%, reaches threshold **2.35 layers early**). Both
  `README.md` and `formulas.md` *point at* this table; only here does it exist.
- **The full agreement ledger** — six independent comparisons with windows,
  including "lumped `eps_r` vs `deviation.run` … **504 points** … 9.8e-15" and
  the upstream E0 row at `1.1e-13` layers.
- **The reach corrections**, twice: the interpreter change (`qaravan-env` →
  `rqc-t2`, 16×) and the admission "*My reported reach of n=40 was wrong … a
  reach measured once, under unknown machine load, on a borrowed interpreter,
  is not a reach.*"
- **The floor-and-plateau and reprojection-ablation evidence**, including the
  honest "*at every size this route reaches, the guard cannot be validated
  empirically*" and its later reversal in the ratio gauge.
- **The n=14 entry** (new today): `lam_1 = 0.498401229065` both sectors, the
  `gap_teeth` five-corruption table, the `NonUniformMeasure` guard with the
  wrong kernel that "*is row-stochastic, non-negative and converges to the SAME
  Haar rows*", and the argmax-label-vs-weight reproducibility finding.
- The `n=4` odd-parity block observation `lambda_1 == lambda_2 == lambda_3`.
  **Note:** `formulas.md:549` states odd-parity top-|λ| multiplicities as
  **"3, 6, 1 at `n = 4, 6, 8`"**; `working_notes.md` only ever checked three.
  Not a contradiction — but the `6` at `n=6` has no support in any family file.

### `README.md` — sole holder of

- **The per-stage reach table** (as of today's rewrite): `dense_2n_recursive`
  and `sn_rows` at `n=14`, `subdominant_modulus` at `n=12`, pair chain at
  `n=80`, and a **cap-guarded?** column naming the one unguarded stage.
- The `n=16` memory-wall argument: "`8 * 4^16` = 32.0 GiB against 24 GiB
  physical, and because the step is `16x` **no memory fraction moves it**".
- The ensemble definition and the `PM`/`PCG` sibling-not-nested ruling.

### `theory/approximations.tex` — sole holder of

- **Lemma `lem:kappaeps`** and the numbers that make D1 quantitative: span
  `0.879`, floor `±0.44`, fit residue `±0.47`.
- **The same-sign gap at small `n`**: `0.320, 0.384, 0.339` at `n=4,6,8`, and
  the "*the quoted window can be matched at small `n` by the wrong object*"
  diagnosis.
- The `0.32–0.38` at `n=4–8` half of the gap window (D9).
- The three-way split of the cluster mechanism into shared / not-shared /
  not-proved-at-all.

### `theory/convergence_reductions.tex` — sole holder of

- **`prop:sectorsim` and `prop:mixedparity`** as proofs (D3).
- `rem:gapretraction` and — new — the **back-link paragraph** ("*Where this
  claim propagated, so a future retraction has somewhere to look*") and the
  widened citation rule: "*a claim that some inference is **unavailable** cites
  its ground exactly as a reduction cites its assumption, in any file in
  `theory/`*". **This is the repo's only piece of retraction infrastructure.**
- The A0–A7 statements and the taxonomy coverage table.
- The χ² bridge table — **including the fact that four of its six rows are
  `graphs/complete`, not PM** (see §4).
- The PM `n=4` multiplicity-dropped TVD (`1.1866e-01` true vs `6.9218e-02`).

---

## 4 · Provenance — where it is stated and where it is missing

The project's *ours* / *inherited* and *measured* / *modelled* distinctions are
enforced unevenly.

**`formulas.md` is the only document with systematic provenance.** It has a
"Whose numbers" column, a `[C]/[F]/[D]/[V]` status column, per-formula
**Status** / **Free parameters** / **Verified range** / **Rests on** headers, a
"What is ours" vs "What is not ours" split inside F-II and F-III, and it marks
its own new arithmetic ("*Computed during this compilation … not a new run*").
It closes with the rule: "*if a number does not name its provenance, that is a
defect, not a default.*"

**`theory.tex` has provenance on results and not on numbers.** It tags
[DERIVED]/[VERIFIED]/[FITTED]/[CONJECTURED] and has one excellent explicit
split — "*E0 and E1 are computed by this repo's chains at every size shown. The
functional forms of E2–E5 … are **inherited** from upstream and restated, not
re-derived*". But:

- The **`kappa` row gives no provenance at all** beyond "[FITTED]" — not who
  fitted it, not on what, and (D1) not that the quoted accuracy is a defect.
- `A = gamma(q)N` is used in the central equation with **gamma's value, origin
  and status entirely absent**.
- The **assumptions list is incomplete**: it enumerates A1, A1″, A2, A3, A4, A5
  and says "**All six hold unconditionally**", **omitting A0, A1′, A6 and A7
  from the inherited list**. A7 is what F-I rests on, and `formulas.md`
  identifies it as "**the weakest column in the shared coverage table — every
  entry is a measurement at `n=4,5`**". A reader of `theory.tex` alone would
  not know F-I has a weak dependency at all. A1′ — described in
  `working_notes.md` as "*the one I would most like the next person to read*"
  and in `convergence_reductions.tex` as warned against "*in five separate
  places*" — is absent from `theory.tex` entirely.

**`working_notes.md` has the best provenance in the repo, by construction.**
Every entry is timestamped and signed, the archivist section opens "*Everything
below is a report about another repo's state on 2026-08-29, not a result of
ours*", and it names its interpreter, its machine load, and its corrections.
Its weakness is the opposite one: it is append-only, so **a superseded number
and its replacement both remain, and only the later one knows about the
earlier** (34% at line 110 vs 51.9% at line 737; the reach at n=40 vs the
correction at line 940).

**The shared files mark provenance well but scope it loosely.**
`approximations.tex` tags `rem:kappaunc` "**[VERIFIED, `perfect_matching`,
upstream numbers restated]**" — model provenance. But `convergence_reductions.
tex`'s χ² table is the counter-case, and it propagates:

> `formulas.md:575` — "The χ² bridge's overshoot is nearly saturated and
> *tightening* in the same-sign sector (`1.0218, 1.0195, 1.0060`) but *looser
> and loosening* in mixed (`1.3660, 1.5086, 1.7328`)."

Against the source table (`convergence_reductions.tex:1370–1380`), those six
numbers are **PM `n=4`, `complete` `n=4`, `complete` `n=5`** in each sector.
**Four of the six are a different family.** `formulas.md` keeps the
`[VERIFIED, q=2, n=4 and n=5 only]` range tag — so the *size* provenance
survives and the *family* provenance is lost, inside the document whose stated
rule is that unprovenanced numbers are defects. **This is the specific failure
mode the task names: a form stated in several places with provenance in one —
except here the provenance was present upstream and dropped on the way in.**

---

## 5 · Duplicated verbatim vs duplicated with drift

**Verbatim (redundant, harmless, ~450 lines of overlap).**

- The **ablation ladder table** — identical to four decimals in all three of
  `formulas.md`, `theory.tex`, `working_notes.md` (four rows: 8/32/128/200).
- The **rank-1 cost row** — `+1.99, +11.51, +22.31, +33.41` — identical in
  `theory.tex`, `formulas.md` and `approximations.tex`.
- The **mixed gap table** — `1.48e-2 … 8.66e-24` at `n=16..96` — identical in
  `theory.tex` and `formulas.md`.
- The **dominant-label table** — all seven rows with statuses and ranges,
  identical in `theory.tex` and `formulas.md`.
- The **`0.006`-vs-`0.018` pairing rule** — the same argument, near-identical
  wording, in `theory.tex` and `formulas.md`.
- Our λ₂ vs λ\* table (`64`/`200`, ratios `1.000384`/`1.000035`) — identical in
  all three family documents.

**Drift.** Every item in §2. The pattern across them is consistent and worth
naming:

> **Drift enters at the moment of compression.** `theory.tex` compresses
> `working_notes.md` (D9: the gap window loses its size range; D6: "exactly"
> loses its depth breakdown). `formulas.md` compresses `theory.tex` (D12: the
> closing rate loses "times a slowly growing factor"; §4: the χ² numbers lose
> their family). `SOURCE_INVENTORY.md` compresses upstream (D1: the defect
> becomes an accuracy). **In no case did anyone contradict a number; in every
> case someone dropped a qualifier and the survivor became a different claim.**

A second, rarer pattern: **corrections applied in one direction only.** D6 (the
anticoncentration retraction reached `formulas.md`, not `theory.tex` or
`working_notes.md`), D8 (the A6→F2 relabel reached `formulas.md` only), D9 (the
Manager/Theo gap-window correction reached `working_notes.md` and
`approximations.tex`, not `theory.tex`'s rank table). That is the same
forward-only failure `rem:gapretraction` diagnoses, **three more times.**

---

## 6 · How many documents a correction has to touch

### 6.1 The `kappa` error bar — the task's own example

`grep -rEi "20\.1|20\.09|20\.0875|0\.5 layers"` over `*.md` and `*.tex`,
excluding `_agents/`:

| file | what it says | needs changing? |
|---|---|---|
| `theory/approximations.tex:106` | the corrected statement + `±0.44`/`±0.47` | **the source** |
| `families/perfect_matching/theory.tex:346,357` | `20.1`; `±0.5 layers` as accuracy | **yes** |
| `families/perfect_matching/formulas.md:475,493,500` | `20.1` + full precision; caveat in prose, `±0.5` still under **Accuracy** | **yes** |
| `families/perfect_matching/working_notes.md:162` | `20.1`, "the only free parameter" | append-only — **needs a correcting entry** |
| `SOURCE_INVENTORY.md:443,856,888` | `20.1`; `0.5 layers` paired with `0.004 layers` | **yes — the worst instance** |
| `PATTERN.md:1380` | "a fitted constant of `20.1`" | context-dependent |

**Six files.** The correction was made in `theory/approximations.tex` (commit
`7d19d57`, "*Fix the surviving retraction; kappa's error bar is a model-class
defect*"). **Five files still carry the pre-correction reading**, and the two
most likely to be read by someone porting the formula — `theory.tex` and
`SOURCE_INVENTORY.md` — present the number with no caveat at all.

### 6.2 The `1/N` vs `1/(N−1)` question

`grep -rEi "N-1|N−1"` returns **15 files**. Filtering to ones making a claim
about `lam_*`'s form: `formulas.md`, `theory.tex`, `working_notes.md`,
`auditor_suggestions.md`, `PATTERN.md`, `OPTIMIZATIONS.md`,
`SOURCE_INVENTORY.md`, `theory/numerics.tex`, `families/README.md` — **nine**,
before counting `families/graphs/path/*`, which carries the same pattern for a
different family and would inherit any convention ruling.

The multiplier here is that the ruling is **not** "use `1/(N−1)`" but
`formulas.md`'s trap 1 — *`lam_*` and the amplitudes are one calibration, and
refining one decalibrates the other.* That conditional exists in **two** of the
nine (`formulas.md`, `theory.tex`).

### 6.3 The measured case — what actually happened today

The sharpest number available, because it is not hypothetical. Commit
`2236137` (during this inspection) computed all nine notions, **both sectors**,
at `n=14`. Confirmed against `reference/all_notions.json`: `sweep_fast` carries
sectors `both` and `same` at `n=14` for all nine notions including
`additive_strong`, `relative_strong`, `measurable_strong`.

The commit touched `README.md`, `working_notes.md`, three `.py` files and the
JSON. It did **not** touch `formulas.md` or `theory.tex`. As a result
**`formulas.md` now contains four false statements**, all written the same day:

| line | statement | status |
|---|---|---|
| `:75` | "our own mixed-sector computation reaches only `n ≤ 8` … **nothing above, in any reference file**" | **false** — `n=14`, sector `both` |
| `:705` | "nothing in `reference/*.json` goes beyond the exact `n ≤ 8` sweep" | **false** |
| `:676` | "### What is ours on this notion: `n ≤ 8` only" (F-V) | **false** |
| `README` reach table copied at `:47` | "dense `2^n`, all nine notions, both sectors \| `n = 8`" | **false** — README now says `n=14` |

Two of these are load-bearing. `formulas.md:991` calls the mixed-sector gap
"**The largest provenance hole in the table**" and item 2 of *What would move
the count* is "**Compute the mixed sector on our own route past `n = 8`**" —
**which has now been done, and the document still lists it as the second most
valuable thing anyone could do.**

**So: one implementer run invalidated four statements in the newest document,
one table in a second, and left a top-priority work item standing after its
completion. Elapsed time between the run and this inspection: under an hour.**

### 6.4 The count to quote

| correction | files stating something that needs changing |
|---|---|
| `kappa`'s error bar | **6** |
| `1/N` vs `1/(N−1)` | **9** (+2 in `graphs/path` by inheritance) |
| the retracted strong-gap claim (historical) | **4** — `ORDERING.md`, `PATTERN.md`, `approximations.tex`, and `formulas.md`'s now-stale flag |
| the anticoncentration identity → bound (D6) | **3**, of which **2 are still wrong** |
| the `n=8 → n=14` reach | **4**, of which **2 were not updated** |
| `prop:mixedparity`'s status (D3) | **3**, all three different |

**Median ≈ 4, worst 9.** And in three of the six, the correction was made in
one file and the others still carry the superseded text — which is the argument
that the problem is not the number of copies but that **nothing points
backwards**. `convergence_reductions.tex`'s new back-link paragraph is the only
mechanism in the repo that addresses this, it was added today, and it covers
`theory/` only — not `families/*/`, where five of the six rows above live.

---

## 7 · What I could not check

- **I did not verify any number by running the code.** Every agreement or
  disagreement above is a comparison of text against text, plus four
  cross-checks against `reference/*.json` (the ladder's ten sizes, `sweep_fast`'s
  `n` and sector coverage, the notion list, and `gap_gate_n12`).
- **I did not read upstream** (`../graph_t2_simplified/`). Every claim about
  what upstream says is this repo's report of it. The archivist's own caveat
  applies and I could not discharge it: "*The asymptotics track was uncommitted
  and being edited minutes before and during the survey … Re-verify before
  quoting.*"
- **`theory.tex` does not compile here** — `working_notes.md:983` records that
  there is no TeX toolchain on this machine. I read it as source. Cross-
  references (`\ref{sec:coincide}` etc.) were checked by grep for a matching
  `\label`, not by a build.
- **`auditor_suggestions.md` (115 KB, F1–F29) I did not read in full**, only
  grepped. `formulas.md` cites F23, F26, F27, F28 as load-bearing. If any
  auditor finding retracts something quoted above, I would not have seen it.
  **This is the most likely place for a disagreement I have missed.**
- **I could not resolve D4** (`4.2e-15` vs `6.2e-15`) or **D12** (`Θ(q^{-n})`
  vs "`q^{-n}` times a slowly growing factor`") from the documents alone.
  Both need the underlying series.
- **`formulas.md`'s odd-parity multiplicities "3, 6, 1 at `n = 4, 6, 8`"** — I
  found no supporting measurement in any family file. `working_notes.md` checked
  only the first three eigenvalues at `n=4,6`. The `6` may be right; nothing
  here shows it.
- **The corpus is moving.** `working_notes.md` grew 223 lines and `README.md`
  17 lines during this inspection. Line numbers above are as of the read; the
  `README.md` and `working_notes.md` citations are post-change, the rest
  pre-change. Anything written after ~23:05 on 2026-08-29 is not in this report.
