# Project status

*Manager-maintained. Written for the user; no agent writes to this file. Digests
are given on request rather than on a schedule — keep this file current, but
don't build reporting infrastructure around it. Updated
whenever an agent reports back or a decision lands. Living document — rewritten
in place, not appended to. History is in `git log -p STATUS.md`.*

**Last updated:** 2026-08-30, restoring the file itself. It had accumulated four
copies of item 7, three orphaned table fragments, and a bottom half two days
stale that contradicted its own top half — the exact decay `README.md` warns a
living document against. Nothing was resolved to do it; **content was moved or
dropped only where the file already said elsewhere that it was settled.** Prior
text is in `git log -p STATUS.md`.

---

## Where this stopped, 2026-08-30 evening

**The board is the metric now** — `status/status.png`, rendered from
`status/status.json` by `status/render.py`. **49 of 189 green (26%)**, up from
43/182 when it was first populated. Provenance for every entry is in
`status/provenance.md`.

**Four agents were told to wrap up mid-task**, so their work is landed but
partial: the eigenvector step (§2.5b) on `graphs/complete` and `graphs/cycle`,
`additive_weak` on `graphs/star`, and a per-notion reach audit on
`perfect_matching`. **Read their commits and notes before re-dispatching** — each
was asked to record what it ruled out, so a fresh agent does not re-derive it.

**The one thing I would do first next session:** `perfect_matching`'s §5
mixed-chain numbers for `128 <= n <= 1024` **exist as prose in `theory.tex` and
are in no JSON.** Recording them turns `relative_strong` from unplottable to
plottable **with no new computation at all.** Cheapest cell on the board.

**And the structural finding to carry forward:** plots buy `perfect_matching` +5
and `complete` +3, but only +1 each for cycle, path and brickwork — **because
those families have no forms to plot against.** Forms are the bottleneck, and
§2.5b (derive the dominant eigenvector, then everything follows) is the generator.
It worked completely on the star this afternoon.

---

## Needs you

The running list of decisions waiting on you. This section is the contract: if
it's empty, nothing is blocked on you. Answered items move to *Settled* below.

| # | Decision | When |
|---|---|---|
| 15 | **Is the overnight over — restore the 120s cap?** `CONVENTIONS.md` records the 600s lift as *"OVERNIGHT ONLY (2026-08-30) — restore 120s after"*, and the overnight shift it was raised for is now reported. It was your explicit decision, so unwinding it is too. **Live now**, because agents read the cap as a design constraint and three implementers are mid-run. See also the `README.md` note under *Watch items*. | now |
| 16 | **The strong-relative issue** — the reminder you asked for. Detail below. | you said today |
| 17 | **Tier 1: (a) or (b)** for the strong row, now that its amplitude depends on `T`. Detail below. | overnight decision, still open |
| 7 | **Results naming** for ~60 (family × notion) plots. Deferred three times; it goes live with the plots, and a convention decided after the first batch is decided too late. | today |
| 18 | **Tier 3's contents**, and whether the ablation study belongs in it or earns its own tier — it is the thing the figure already shows. | after Tier 2 |

### 18 — figures: I have been breaking a `[user]`-marked convention

`CONVENTIONS.md` §8 says track no binaries — **rendered `.png` ignored** — with an
escape hatch needing your sign-off. **I have tracked five PNGs since this
afternoon without noticing.** The star agent followed my precedent and then
correctly flagged the conflict rather than quietly matching it.

There is now an argument that did not exist when §8 was written: you have decided
figures sit **beside each formula in the per-family writeup**, so `theory.tex`
will `\includegraphics` them and **the PDFs will not build from a clean checkout
without them.** Either §8 is amended for `figures/`, or figures are generated at
compile time from the tracked scripts and data.

**Your call — the section is marked `[user]`.** Scripts and data series are tracked
either way, so nothing is lost by untracking.

### 16 — the strong-relative issue, in full

- **`relative_strong` is the only notion in a different complexity class** —
  `T = Theta(n)` where the other eight are `Theta(ln n)`. 59 layers against 17
  at n=36, eps=0.01.
- **It merges with nothing** in the summary table, has **no closed-form
  amplitude**, and **no dominant-pair theorem exists for any family** — so its
  constant term is undetermined *by construction, not by drift*.
- Its two quoted eps-coefficients were **withdrawn**: 1.52/1.35 belong to the
  mixed additive row (upstream's slip, inherited through our canonical file into
  my reporting). The surviving 1.28 is not separable from a co-parameter since
  corrected 1.40 -> 1.512942, so it cannot be quoted either.
- Its slope **is** derived: `ln(q^2)/ln((q^2+1)/2) = 1.512942` at q=2.

*Since this was written `relative_strong` gained a closed form (commit
`5eb8864`), and the strong row gained an amplitude and a log n term (`5a08989`).
Whether that changes the question above is the first thing to check when you
pick it up.*

### 17 — the Tier 1 decision

The strong row's amplitude now depends on `T`, so depth-to-reach is **implicit**
and your written-out-and-readable rule pulls against the better model.

| | |
|---|---|
| **(a)** Tier 1 keeps the explicit constant-`kappa` row; the derived form lives in Tier 2 | table stays readable at a glance; the headline number stays one we know is arithmetic |
| **(b)** Tier 1 takes the new form | honest, but adds a log-log term to one row and breaks the shared-shape property that made the table work |

**The red ink's meaning has changed either way.** It currently marks "the one
fitted constant". The row now carries a *derived functional form with a fitted
time origin* — a different and better thing, and the marking should probably say
so.

*On the record, unquotable-as-better-than-it-is: a leftover factor 2.1 at q=2 is
the `l^1`-law rung and is **not** derived; `b` differs (−0.425 vs −2.255)
depending on whether it is fitted on amplitudes or depths, so it is currently a
container for two things.*

---

## The headline: you asked for a zero-free-parameter prediction. Here it is.

**The rung was never a constant.** That is why it resisted derivation for two days.
The linear-in-time amplitude's **slope** is the same for every readout — which is
exactly why the earlier work never saw this — but its **ORIGIN is set by the
readout's saturation level.** A mean-offset readout saturates at `Theta(1)`; an
`l^1`/TVD readout saturates at the `Theta(N^{-1/2})` width of the stationary label
distribution. So the two origins differ by `ln N / (2 ln(1/lambda_inf))`, and

    T_eps(n) - [(alpha + 1/2)/ln(1/lambda_inf)] * ln n   is a function of eps ALONE.

**The coefficient is a closed form of `q` fitted to nothing.** Measured drift across
a factor of **8** in n (2048 -> 16384), over `eps = 1e-1..1e-6`: **at most 0.022
layers at q=2 and 0.016 at q=3.** In the old clock the same quantity drifts
**1.11-1.15**. And `q=3` sits beside `q=2` throughout, with the two derived
coefficients **1.76x apart and both matched** — which is the check that rules out
another q=2 coincidence.

**Being precise about what this is, since the distinction is the whole point:**
*exactly one constant is still fitted* — the origin — **the same count as before.**
What changed is that **its n-dependence is derived rather than absorbed.** That is
the zero-free-parameter prediction of the behaviour in a limit that you asked for,
and it is not the same as a formula with no constants in it.

**And "2.1 at q=2, 1.75 at q=3" is retired explicitly.** The rung is a ratio of two
affine functions of `T` **with equal slopes** — it tends to 1, it has no value of
its own, and it runs **0.46 to 0.93 inside a single working window.** Those two
numbers were that function read at one point of the window it was fitted in — *the
same error as quoting `kappa = 20.0876` to six digits, one level down.* The document
now says **do not quote either number as a factor.**

**Two old puzzles dissolved on the way:** the two `b`s were never two estimates of
one constant — they are **one constant in two clocks** — and the `+/-0.2 layers of
unmodelled drift` we had recorded across n=256..8192 **is exactly this term.**

*He nearly filed the whole thing as refuted: the first pass measured the coefficient
at 0.021 against 0.546, because the raw gauge dies in the tail at n >= 8192 **in a
way that looks like physics.** A cross-gauge check the playbook already recommends
fixed it — and he recorded that he hadn't done it first.*

**The remaining constant is now DERIVED — and exactly half of it is verified.** I am
giving you both halves because they are different claims.

*Derived:* a Mellin double pole splits it into **a pure readout functional plus a
pure law-of-`W` functional** — which is the substance, because it says which half of
the constant each ingredient owns.

*Verified:* the **difference** of the two readouts' origins **cancels the
law-of-`W` part identically**, so that half is checkable with **no branching input
at all.** Predicted **0.5878 / 0.1299** at q=2/3 against measured **0.5937 /
0.1400** — and it **discriminates**: the profile anybody would naturally write down
predicts 1.2814 / 0.8234 and is **excluded by more than a factor of two.** The check
could have failed two independent ways and did neither.

*Not verified:* the **absolute** origins. They fall monotonically **toward** the
predicted value across n=256..16384 **without arriving**, and two ansätze for the
approach (`1/n`, `1/ln n`) extrapolate to +0.28 and −0.02 — **they disagree, so he
quotes neither.**

**So the honest parameter count moves from "one fitted" to "one derived,
half-checked" — not to "zero constants".** And the obstruction moved, which is what
I asked for if it resisted: it is **no longer "we need the full law of `W`"** — we
have that, to ten digits, validated three ways. It is that **the finite-n approach
is slow and its FORM is unidentified.** Settling it needs either sizes past n=16384
or the `O(1/ln n)`-vs-`O(1/n)` question answered analytically — **a proper question,
not a bigger computation.**

---

## Where things stand

**The grid is live, not the bootstrap.** All seven family folders now carry code:
`perfect_matching` (21 modules), `graphs/star` (9), `graphs/complete` (8),
`graphs/cycle` (5), `graphs/path` (3), and both brickwork folders (4 and 3).
`shared/` is five modules — `kernels`, `notions`, `numerics`, `registry`,
`budget` — against 14 test files.

**The summary table is written, TeXed, and compiles.** Nine notions in five rows,
every entry readable without decoding a symbol, red on the one fitted constant.
`families/perfect_matching/theory.tex` leads with it. A TeX toolchain now exists
(`tectonic`, in the `rqc-t2` env) and all five documents compile — before
2026-08-30 **nothing in this project had ever been compiled**, and "structurally
checked" had been standing in for "renders" across four documents.

**The elbow is closed.** You ruled out curve fitting, which dissolved it: no fit,
no window to get wrong. The replacement is adjacent-pair local rates —
`lam(T) = eps(T+1)/eps(T)` — which **reproduces the derived gap to six digits
with nothing fitted** (PM n=256: plateau 0.4039300 against
`2/(q^2+1) + 1/n + a_2/n^2 = 0.4039295`), so both the `1/n` and `1/n^2` terms
fall out of a quantity nobody fitted. Two things kept from it: **the plateau has
an upper end as well as a lower one** — the local rate turns back up at the
float64 floor — and **Richardson is worse than the raw local rate here**,
converging from the wrong side, because the correction in the elbow region is not
`1/T`-shaped. Reported, not leaned on.

## Agents

*As of the last recorded update. Agents live only as long as their session; if
the session ends the roster is respawned from `.claude/agents/`, which now holds
five definitions (auditor, archivist, implementer, speedster, theorist).*

| Agent | Doing |
|---|---|
| Speed Auditor | cost model for the graph families, **reporting first** so the implementers are not running blind |
| Archivist | finding the **brickwork** code (you flagged she may not know where it is) + the graph-family gather you asked for |
| Implementer (cycle) | exact numerics; carries a **testable prediction** — the cycle's parity blocks may be the periodic/antiperiodic free-fermion problems |
| Implementer (star) | exact numerics; **the cheapest test of whether the continuum is about connectivity** — a star is not 1D |
| Implementer (complete) | exact numerics; **all-to-all with the graph layer rule**, so it separates connectivity from layer rule directly |
| Theorist | the `ell^1` rung and `b` — the two quantities the kappa result left underived, and probably one unknown |

Every implementer was told to do structure first and **hold expensive runs until
the Speed Auditor reports**, per your rider. Percy Planner and Adam Auditor have
both reported since (P4, C18b); the auditor left **C18-2/C18-3 (Percy)** and
**C18-4 (star)** open.

The operational task board is `_agents/TASKS.md` — ~6,000 lines, working-record
tier. It is not condensed here any more: the condensation was two days stale and
misreported finished work as open, which is worse than a pointer.

## Constraints that actively bite

- **Brickwork at even depth.** `A1` is **false** there, for both boundary
  conditions, computed at n=4 and 6 — so `additive_strong` and
  `measurable_strong` **must not be computed at even depth** in the brickwork
  folders. The error **under-reports**, i.e. it points toward *certifying a
  design that has not been certified*.
- **The `Theta(N^{-1/2})` width is a CLT hypothesis** on the label statistic,
  stated as a hypothesis and not proved in general. **A family with a different
  width gets a different clock**, so this must travel with the formula rather
  than behind it.
- **The 600s cap is temporary and expires by its own terms.** See item 15.

## Watch items

- **`README.md` §"Standing constraints" still asserts a flat 120s cap** and says
  *"don't raise the cap"* — which contradicts your explicit 600s decision as
  recorded in `CONVENTIONS.md`. Every new agent reads the README. Item 15
  settles which way it should read; **fixing the README is downstream of that
  answer, not independent of it.**
- **A duplicate LaTeX label pair is unfiled.** `eq:Dfamily` and `eq:readouts` are
  each defined in **both** `theory/convergence_notions.tex` and
  `theory/numerics.tex` — the deliberate restatement, but the labels were not
  renamed with it. Harmless in the standalone builds we do; in a master build
  LaTeX resolves every such `\ref` to the *last* definition **without erroring**.
  Distinct from T12 (the `A6` collision) and T13 (notation), both already filed.
- **`graph_t2_simplified` is a moving target**, and the last delta survey is
  `_agents/archivist/upstream-delta-2026-08-29.md`. It is now a day old; re-run
  it rather than trusting it.

## Settled, moved out of *Needs you*

*The conda env exists (`rqc-t2`, with the TeX toolchain in it) — item 13 closed.
The `pip3` boundary incident is closed: disclosed unprompted, reverted, re-run
bit-identical, system interpreter back to no numpy, conda env untouched — item 14
closed, no action taken beyond instruction. Brickwork at even depth is settled
and went the bad way (consequence retained above) — item 10 closed. Percy's two
brief criticisms accepted — item 9 closed. Both notion equivalences proved
generally. The summary table is agreed, written and compiling. The elbow is
closed. PCG phase was a workflow test, not a pivot; TRS holds for PCG and the
label tie is not its instance; PB gets no folder and stays in the assumption
audit trail as the standing counterexample.*
