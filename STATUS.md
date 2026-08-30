# Project status

*Manager-maintained. Written for the user; no agent writes to this file. Digests
are given on request rather than on a schedule — keep this file current, but
don't build reporting infrastructure around it. Updated
whenever an agent reports back or a decision lands. Living document — rewritten
in place, not appended to. History is in `git log -p STATUS.md`.*

**Last updated:** 2026-08-30 ~06:00 ET, after the overnight shift.

*The overnight shift did what you asked and more: **exact numerics are running on
all four graph families and on brickwork**, and three of them produced closed
forms rather than fits. The **cycle's entire same-sign spectrum is exact** —
every one of the `2^n` eigenvalues, with the periodic/antiperiodic parity split
Theo predicted, verified eigenvalue-by-eigenvalue to `7e-15` across two `q`. Its
eigensolver is retired. The **complete graph's `s_inf = 5/6` is now explained
rather than fitted**: it is exactly `1/lim n(1-lambda_1)`, and both that limit and
the amplitude were measured independently of any slope fit. The **star answers Q2
over a window 20x upstream's** and hands back a closed amplitude ratio of
`3^(3/2)`.*

*But the thing I most want you to see is a **near-miss**. The star agent produced
three results — including a refutation of the very upstream claim he had been sent
to test — that were **entirely an artefact of his own tolerance**. Nothing raised.
The numbers moved smoothly. Every shape was one the playbook documents as real. He
caught it by asking **where** the max was attained and finding the answer pinned to
his tolerance rather than to anything physical. The rule he proposed off it is now
project-wide, and I think it is the most valuable single output of the shift.*

*Since that was written: **the star's gap has a closed form too**, where upstream
records none — `1 - lambda_1 = (1-q^-2)/n + O(n^-2)`, five significant figures at
four values of `q`, nothing fitted. That makes it **three of four graph families
with an exact rate.** It also **overturned a guess I had relayed to you**: I passed
along an amplitude ratio of `3^(3/2)`, and the true exponent is `2(1-q^-2)` — the
`3/2` was an artefact of `q=2`, where every 3 is `(q+1)/(q-1)` and `q^2-1` at once.
Corrected everywhere and retracted to Theo, who had it as a hint.*

*Update on brickwork, since I under-sold it to you as "two data points": **the
whole spectrum is now an exact multiset.** Every nonzero eigenvalue of a parity
block is a product of `mu_j^2` over subsets of the halved Brillouin zone, each with
multiplicity **one** — **q=2 and q=3, both parity blocks, n=4..12, agreement
5e-13**, at block dimension 2048. So the exponent rule is tested at **six wall
numbers simultaneously**, not at two points. The `cos` is not the evidence; the
**product structure** is.*

*Two honest limits kept in the documents: **two readings of the layer word still
survive** on the gap alone, separated only by the product structure — and **the
ring is not the chain**, the product form failing on the periodic cell in
cardinality and multiplicity both. Two exact footholds recorded there, with a
leftover factor he had no reading for **and did not invent one for.***

*Brickwork came in last and landed a **closed-form gap in both cells** —
`[(p-r)cos(pi/n)]^2` open, and **exactly its square** periodic — verified to
`2.9e-15`. The spectrum is **free-fermionic** (the fourth eigenvalue is the product
of the first two, to nine figures). The conjectured mechanism **counts wall
crossings per period**: a wall terminates on the open chain's boundary but
**cannot terminate on a ring**, so the ring needs two. That one sentence predicts
the squaring relation *and* predicts which cell's leader is a boundary label —
**two facts it wasn't built to predict, both measured true.** It's with Theo; a
proof would make the family derived rather than fitted.*

*It also did the best methodological thing of the shift: its two cells differ in
one property, so the periodic cell works as a **control**, and three of the four
playbook defects it found turn out to be **open-boundary defects rather than
brickwork defects.** That's a far more useful claim.*

*Six of seven grid cells now have exact numerics.*

*The session limit killed all nine agents at once around 08:10. Nothing was lost —
the suite is **green at 201 passed** and every family's results are on disk — but
they died mid-re-gate against a patched kernel layer, and **they left timing fields
across four families showing regressions of up to 2.4x that never happened.** Eight
agents were measuring at once. A quiet re-run reproduces the original time to
within 2%. **The hazard was the timing:** a reader diffing those files would see a
large regression immediately after a shared-layer patch — exactly where they'd
believe it — and would read the patch as causing a regression it actually
**reverses** (2.2-2.6x faster). Recorded, and the physics in those files is
untouched.*

*That open question is **resolved, and the headline stands.** The n=4096 and n=8192
figures do **not** pass through the masked route — established by monkeypatching
every reference and mask entry point to raise, then running all three sizes with
**zero tripwires fired** and values reproducing bit-for-bit. The number was then
checked separately: a different solver in a different gauge agrees to `1.6e-12`,
and a **rigorous residual certificate** puts `n(1-lambda_1)` at n=8192 within
`3.6e-12`. **`s_inf = 5/6` stays derived. Nothing to withdraw.***

*The reason it was worth asking: **the auditor's conclusion was right and his
argument for it was wrong.** "Results stop at n=256" — they don't; the route is
safe for a structural reason instead. **If someone later changes how that matrix is
symmetrised, the safety evaporates and the stated reason wouldn't flag it.** A
correct conclusion resting on a wrong reason is a latent failure, because the reason
is what future changes get checked against.*

*One bonus: the residual against our two-term form is `12000x` the certified error,
so there's a **real third term**, `-2.935/n^2`. The formula is right as far as it
goes and we now know what's behind it.*

*A correction, and it is mine: **I told you the tolerance bug reached inside
numbers we had already published, and it does not.** The suite is **green again
(201 passed)**, and the blast radius is **empty** — PM's fitted box is q=2, its
lumped and pair-chain routes call no support mask at all, and every recorded PM
value off q=2 is tiny-n. The n=15 crossover is real but it is a **hazard, not a
corruption**, and those are different claims. I took a severity estimate from one
report and passed it to you as a finding.*

*The auditor who checked it named the trap better than I can: **he nearly let the
alarming answer through unchecked, because checking it felt like complacency.**
That is the mirror of the rule we already had, and the harder half — a scary claim
resists verification in a way a comfortable one doesn't.*

*Two further corrections to things I told you, both caught by the playbook keeper
rather than by me. **The rank diagnostic I quoted — `(lam1-lam2)/(1-lam1)` — is
only the small-gap LIMIT of the real quantity.** On PM at n=4 it reads 0.706
against the correct form's 1.458: a factor of two, both plausible, neither
erroring, **on the priority family.** Nobody hit it because every family it was
measured on has a closing gap. The right quantity is
`D = ln(lam_r/lam_next)/ln(1/lam_1)`, and it has a property the ratio lacks —
**it is exactly invariant under a change of depth unit**, so it compares across
layer rules. That is the gates-per-layer repair, obtained without needing the
factor.*

*And **my "reversal" over-corrected.** The star refutes `g_out(1)` as *evidence*
for a continuum; it does not refute connectivity as the *mechanism*. The continuum
sits on exactly the four low-dimensional cells. The clean statement is:
**connectivity fixes the spectral density, the stabiliser fixes which of it is
live** — two facts about two objects, which I had collapsed into one.*

*The process fault underneath is worth more than either: **I append corrections
without marking what they correct**, so in a file agents read at different times,
the wrong version is what some of them find. Now marked at the point of error.*

*And a conclusion I reported to you has been **reversed**. I told you the continuum
question came down to **connectivity**. It does not — it comes down to
**symmetry**. The star's `g_out(1)` decays exactly as the path's does, and a star
isn't 1D, yet it is rank-1-legal. The star and the cycle then turned out to be
telling the same story from opposite geometries: **the subleading eigenvector is
annihilated by the label's own symmetry** — standard rep of `S_{n-1}` against a
leaf-symmetric label on one, momentum against a rotation-invariant label on the
other. So the legal rank depends on **the label's stabiliser**, not on the
spectrum. Percy is restructuring the playbook around it; that's a missing concept
rather than a wrong number.*

*Also: **two believed walls were not walls.** The star's was thought to be `n~20`;
it is `n~512`, where `n=448` finishes in 24 seconds. Same error as
`FIGURE_MAX_N=22` — a recorded stopping point read as a reach. Twice now.*

---

## Needs you

### REMINDER YOU ASKED FOR: the strong-relative issue

You said you would think about it today. What is on the table:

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

### NEW, AND IT IS ABOUT THE DELIVERABLE, NOT A FAMILY

**The eps band we committed to sits inside the elbow.** On the complete graph the
handover depth is **~2.2x the depth-to-reach-1e-3 at every n from 32 to 256**, so
fitting an amplitude anywhere in `eps in [1e-3, 1e-1]` returns a plateau spread of
**5-8% instead of 1e-6**. This is not a complete-graph quirk: **any family whose
`g_out` is `O(1/n)` has this shape**, which is most of the grid.

**A third option arrived while I was writing this, and I think it is better than
either of mine:** quote the residual at **two** targets — one inside the band, one
above the handover. Quoting only the in-band number blames the fits for the elbow;
quoting only the deep number advertises an accuracy nobody can use. The gap between
them **is** the elbow, reported rather than argued about. The complete graph already
does this (`-0.264` layers at 1e-3 against `-0.241` at 1e-8), and it costs nothing.

The original two, if you'd rather the table promise one number:
- **Quote the deep decade only** (1e-2 -> 1e-3), where the numbers are clean and
  the new criterion matches to 0.00% — but the band narrows.
- **Keep the band and carry the spread**, reporting both windows honestly.

There is a real consolation either way: the replacement criterion below **locates
the elbow** rather than merely tolerating it, so we can say per family where the
band goes bad instead of guessing.

### The overnight decision, still open

The strong row's amplitude now depends on `T`, so depth-to-reach is **implicit**
and your written-out-and-readable rule pulls against the better model. Both
options are below in the shift log. **The red ink's meaning has changed either
way** — it marks "one fitted constant", and the row now carries a derived form
with a fitted time origin.

### Live from before

| # | | when |
|---|---|---|
| 7 | **Results naming** for ~60 (family x notion) plots — deferred twice, goes live with plots | today |
| — | **Tier 3's contents**, and whether the ablation study earns its own tier | after Tier 2 |

## The overnight shift, 2026-08-30

**Cap lifted 120s -> 600s**, temporary, recorded as such. Two tests pinned
literals above the old cap and below the new one; fixed by deriving them from
the constant — the same defect the auditor fixed in `test_registry.py`.

**Six agents running:**

| | |
|---|---|
| Speed Auditor | cost model for the graph families, **reporting first** so the implementers are not running blind |
| Archivist | finding the **brickwork** code (you flagged she may not know where it is) + the graph-family gather you asked for |
| Implementer (cycle) | exact numerics; carries a **testable prediction** — the cycle's parity blocks may be the periodic/antiperiodic free-fermion problems |
| Implementer (star) | exact numerics; **the cheapest test of whether the continuum is about connectivity** — a star is not 1D |
| Implementer (complete) | exact numerics; **all-to-all with the graph layer rule**, so it separates connectivity from layer rule directly |
| Theorist | the `ell^1` rung and `b` — the two quantities the kappa result left underived, and probably one unknown |

Every implementer was told to do structure first and **hold expensive runs until
the Speed Auditor reports**, per your rider.

---|---|
| **(a)** Tier 1 keeps the explicit constant-`kappa` row; the derived form lives in Tier 2 | table stays readable at a glance; the headline number stays one we know is arithmetic |
| **(b)** Tier 1 takes the new form | honest, but adds a log-log term to one row and breaks the shared-shape property that made the table work |

**And the red ink's meaning has changed either way.** It currently marks "the one
fitted constant". The row now has a *derived functional form with a fitted time
origin* — which is a different and better thing, and the marking should probably
say so.

*Also on the record, unquotable-as-better-than-it-is: a leftover factor 2.1 at
q=2 is the l^1-law rung and is NOT derived; `b` differs (-0.425 vs -2.255)
depending on whether it is fitted on amplitudes or depths, so it is currently a
container for two things.*

### Still live from before

| # | | when |
|---|---|---|
| 7 | **Results naming** for ~60 (family x notion) plots — deferred twice, goes live with plots | today |
| — | **Tier 3's contents**, and whether the ablation study belongs in it or gets its own tier | after Tier 2 |

---|---|---|
| 7 | **Results naming**, for up to ~60 (family x notion) plots. Deferred twice as not urgent — **it becomes live tomorrow**, since plots are the next thing and a naming convention decided after the first batch is decided too late. | tomorrow |
| — | **Tier 3's contents.** You've scoped it as assumptions, approximations, family-specific justification, ablation studies, detailed plots. Worth pinning down whether the ablation study lives in Tier 3 or gets its own tier, since it is the thing the figure already shows. | after Tier 2 lands |

*Recently settled and moved out: the conda env exists (`rqc-t2`, and a TeX
toolchain is in it); the `pip3` boundary incident is closed — disclosed,
reverted, re-run bit-identical; brickwork at even depth is settled and went the
bad way, with `additive_strong`/`measurable_strong` outside the licence there;
both notion equivalences are proved generally; the summary table is agreed,
written and compiling.*

---|---|---|
| 13 | **Create the conda env?** *Now load-bearing: it does not exist, so the Implementer is running under `qaravan-env` and has recorded that no number is attributable to the pinned environment.* `environment.yml` is being written with the pins. Creating the env is yours — it changes your machine, not the repo. Current interpreter is `qaravan-env` by accident, not choice. | reproducible runs |
| 14 | **An agent ran `pip3 install --user numpy pytest`**, which the environment spec forbids, then **caught it, reverted it, and re-ran every number** — bit-identical, and disclosed unprompted. System interpreter is back to no numpy; the conda env was untouched. Flagging because an agent changed machine state, which I'd said was yours alone. No action needed unless you want the boundary enforced harder than by instruction. | nothing |
| 7 | **Results naming** for ~60 (family × notion) plots. Not urgent. | first results |
| 9 | Percy's two brief criticisms — TRS as a checked precondition, and the asymptotic guess being less family-specific than §6 implies. Accepted. | nothing yet |
| 10 | **SETTLED, and it went the bad way.** Brickwork at even depth is no longer "unestablished" — `convergence_reductions.tex` now carries a proposition showing **A1 is false** there, for both boundary conditions, computed at n=4 and 6. Concrete consequence: `additive_strong` and `measurable_strong` **must not be computed at even depth** in `brickwork/open_boundary` — and the error under-reports, i.e. it points in the direction that **certifies a design which has not been certified**. Recorded because it constrains two of seven folders before either has code. | brickwork families |

*Settled: PCG phase is a workflow test, not a pivot. TRS holds for PCG (proved
in the Belkin paper); the label tie is not its instance. Theo spawns once Anna
has imported enough theory. Percy spawned. Belkin paper goes to `theory/sources/`
with a findings-aid summary one level up, not as a first-class doc. PB gets no
folder — it stays in the assumption audit trail as the standing counterexample.*

---

## Where this stands, 2026-08-30 overnight

**PCG is the only active family.** Path is paused by decision; its findings are
on disk and legible cold.

**The summary table is written, TeXed, and compiles.** Nine notions in five
rows, every entry readable without decoding a symbol, red on the one fitted
constant. `families/perfect_matching/theory.tex` leads with it.

**A TeX toolchain now exists** (`tectonic`, in the `rqc-t2` env). All five
documents compile. Before today **nothing in this project had ever been
compiled**, and "structurally checked" had been standing in for "renders"
across four documents.

### Running overnight

- **Deriving `kappa`** — the family's *one* fitted constant, and the only red
  ink in the table. The user's method: small-eps limit first, then large-n. The
  suspicion is that `kappa` absorbs a **non-commutation of limits**, since the
  mixed sector's extremal label rides into the repelling fixed point as N grows
  while the same-sign label — which needs no fitted constant — reads the
  linearizer in the interior. Falsifiable target: **derive 20.0876**, and
  reproduce `kappa(3) = 15.9`.
- **Tier 2 of the writeup** — one subsection per formula, general `q`, finite-n
  corrections. Symbol rule: *anything with a closed form is written out*, so only
  `gamma(q)` and `kappa(q)` should survive as symbols. A candidate closed form
  for `alpha` turned up while briefing it and is being verified.

### Tomorrow, per the user

**Plots.** And before any work on the graph families, **ask the Archivist first**
— they are expected to be PCG modulo a depth normalisation (one gate per layer
rather than ~n/2), so that is gathering rather than deriving.

## Where things are

Phase 0: **PM (PCG) ensemble bootstrap** — one family, one convergence notion,
doubling as the first live test of the team structure.

No physics code exists yet, by design. The sequencing is survey → decide
structure → port → implement, because the source material
(`../graph_t2_simplified`) is organizationally messy and the point of this repo
is to redo it cleanly rather than inherit its shape.

The folder skeleton now exists — `theory/` and the seven-architecture taxonomy
under `families/` (see `families/README.md`). Set by user decision rather than
waiting on the Planner, so the Archivist has somewhere to place findings as she
finds them. Contents are stubs; the structure is the deliverable.

## Agents

| Agent | State | Doing |
|---|---|---|
| Manfred Manager | alive | this session |
| Anna Archivist | done (A1, A2a–A2f, port stages 1–2) | `shared/` is four modules; 124 tests |
| Percy Planner | **running** | P4 — per-notion playbook; unblocked by the theory pass |
| Iggy Implementer | **running** | I1a (make the registry live), then PATTERN Phase 0 |
| Theo Theorist | done (T8–T11) | `theory/` now ~4,100 lines across four documents |
| Adam Auditor | **running** | C5 — auditing the port, now that it's stable |
| Sammy Speedster | not spawned | deferred until there's real code to review |

Agents live only as long as this session. If the session ends, the roster is
respawned from `.claude/agents/` definitions — that's what those files are for.

## Task board

Condensed from `_agents/TASKS.md` (the operational version).

- **A1** Survey source repo, no porting — *active*, Anna
- **A2** Real import/port pass — *blocked* on A1, on the source repo's live
  sessions landing, and on a target structure existing
- **P1** First-pass `PATTERN.md` — *todo*, Percy
- **I1** Formalize "strong measurable error approximation" for PCG — *todo*,
  scope depends on what A1 finds
- **T1** Fill `theory/convergence_notions.tex` — *todo*, needs the notion
  enumeration from A1 before it can start

## Open questions

Live version of brief §9. Items resolve as they're answered.

1. **What "strong measurable error approximation" means** — undefined in the
   brief. The source repo's git log suggests it may already be formalized there
   (`strong_pcg: Koenigs asymptotics for the strong measurable error`). A1 is
   checking. Resolving this changes the shape of task I1.
2. **The convergence notions are unenumerated** — the goal names "several" but
   lists none. The source repo mentions an "eight-notions plan," so they may
   already exist. A1 is checking.
3. **How much of the source repo is genuinely shared vs. incidentally shared** —
   the central input to the shared/family-specific split. A1's core question.
4. **Eight notions or nine?** The count isn't settled. The source repo's
   "eight-notions plan" should decide it.

## Watch items

- **`graph_t2_simplified` is a moving target.** Four live Claude sessions, 15
  uncommitted files at survey time, baseline HEAD `67ab9b8`. Anything hot gets
  re-surveyed at port time rather than trusted from A1.
- **120s script cap** is project-wide and not negotiable; it's also the forcing
  function for the Speed Auditor later. Watch for it being quietly worked around
  rather than treated as a design constraint.
