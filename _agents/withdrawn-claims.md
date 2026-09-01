# Withdrawn claims — the registry

*Built 2026-08-30 by Adam Auditor, at the Manager's request, after "dropping the
class multiplicity always under-reports" was withdrawn in one notes file and
then found in **thirteen** further files, one at a time, always by someone
tripping over it while doing something else.*

`PATTERN.md` rule 20 says: **when you withdraw a fact, withdraw what rests on
it.** That is an obligation with no mechanism. This file is the mechanism, and
`tests/test_withdrawn_claims.py` is what runs it.

## What this is, and what it is not

**It is a tripwire on reappearance.** It fails when a registered phrase turns up
in a file that did not have it, or turns up more often in a file that did.

**It is not a detector of wrong statements**, and it cannot be one. An
occurrence that *asserts* a withdrawn claim and an occurrence that *records*
that the claim was withdrawn are the same bytes. Every retraction paragraph,
every history note and this file itself contain the phrases on purpose, and
several agents have deliberately kept "this was believed, and here is why it was
wrong" because that record carries weight. **Do not make the test strict enough
to stop people writing history.** The test is named for what it checks —
`test_no_new_copies_of_a_withdrawn_claim` — and not for the stronger property a
reader would like it to have. Naming a check for a property it does not have is
this project's C5 failure shape, and committing it in the tool built to catch
the other failures would be poor taste.

**Two of the five seeded claims could not be pattern-matched at all**, and they
are recorded here as `status: manual` with the reason. That is the honest answer
and it is more useful than a pattern that fires on true sentences.

## How to use it

- **You withdrew something.** Add a block below. Then run
  `python tests/withdrawn_registry.py` to print `allow:` lines for every place
  the phrase currently lives, classify each one, and paste them in.
- **The test went red on your change.** Either you re-introduced a withdrawn
  claim — fix the text — or you legitimately wrote a new history note, in which
  case add one `allow:` line. The friction is deliberate: a new mention of a
  withdrawn claim should be a deliberate act.
- **You fixed a live copy.** Counts may fall freely; the test only fails on
  increases. Tidy the `allow:` line when convenient.

## Fields

| field | meaning |
|---|---|
| `id` | stable handle, cited from findings and commit messages |
| `withdrawn` | date |
| `kind` | `claim` (the statement is false) / `unqualified` (true in one coordinate or context, false in another — the *bare* form is what is withdrawn) / `dependent` (the statement is true; a conclusion resting on it was withdrawn) |
| `status` | `enforced` (pattern is specific enough to test) / `manual` (cannot be pattern-matched; the reason is in the prose) |
| `pattern` | Python regex, matched against the **normalised** text (lowercased, markdown/TeX emphasis stripped, all whitespace collapsed — so a phrase that wraps across lines still matches) |
| `replaced_by` | what is true instead, in one line |
| `dependents` | `re-grounded` / `deleted` / `open` — the rider that stops a true conclusion being deleted with its wrong reason |
| `allow` | `<path> <count> <class> [task]`, class in `history` \| `retraction` \| `live`. A `live` entry **must** name a task. |

---

## WC1 — "dropping the class multiplicity always under-reports the TVD"

```withdrawn
id: WC1
withdrawn: 2026-08-30
kind: unqualified
status: enforced
pattern: always under-?reports
replaced_by: the direction is a property of WHICH corruption, not of the class. Density coordinates (per-representative values summed with no reweighting, every class term divided by m(C)) always UNDER-report - measured 21/21 at n=4,6,8, ratio 0.155-0.762. Mass coordinates (m dropped from the reference only, then renormalised - phase13's C1/C3, and what star and complete measured) always OVER-report - 21/21, ratio 4.0-31.5. The two differ by exactly m(C).
dependents: re-grounded
allow: _agents/planner/PATTERN-archive-2026-09-01.md 3 history
allow: _agents/TASKS.md 9 history
allow: _agents/correctness-auditor/notes.md 4 retraction
allow: _agents/speed-auditor/notes.md 2 history
allow: _agents/theorist/log.md 1 live WC1-a
allow: theory/epsilon_scaling.tex 1 retraction
allow: families/graphs/complete/auditor_suggestions.md 1 retraction
allow: families/graphs/complete/chains.py 1 retraction
allow: families/graphs/complete/working_notes.md 1 retraction
allow: families/perfect_matching/auditor_suggestions.md 6 retraction
allow: families/perfect_matching/formulas.md 1 live WC1-b
allow: families/perfect_matching/lumped.py 1 live WC1-c
allow: families/perfect_matching/phase13.py 1 live WC1-d
allow: theory/convergence_reductions.tex 1 live WC1-e
```

**The conclusion survives and must not be deleted with the reason.** "No
upper-bound assertion can catch a dropped multiplicity" is still true, and the
direction-free reason is stronger than the one it replaces: the bridge
`TVD <= 0.5*sqrt(chi^2)` is Cauchy--Schwarz between two quantities formed from
**the same `(P, Pi)` pair**, so it holds for *every* normalised `Pi > 0` and
never uses the fact that `Pi` is the correct reference. Measured on the
**over**-reporting corruption at `n = 8`, where the direction argument gives the
wrong sign: the bridge passes at every `h` and every `T in {2,4,8}`, 27 of 27.
That is the same mechanism `PATTERN.md` §C already gives for the *wrong
reference row*, so the two bullets are one reason and should be written as one.

**Why it spread so far.** The phrase names two different corruptions. Everyone
who read it substituted the one their own route uses, and both readings are
locally coherent. That is the same density-vs-mass coordinate confusion as
finding F34 (`sum_C m(C) P[C] = 1` prescribed for a mass-coordinate route) —
**third instance in one day**, which is the argument for `kind: unqualified`
existing as a category at all: the repair is not to delete the phrase but to
force it to name its coordinate.

Live copies, each with a task: `WC1-a` theorist's log; `WC1-b` PM `formulas.md`
("always under-reports, never over-reports"); `WC1-c` PM `lumped.py` module
docstring; `WC1-d` PM `phase13.py:24`, which uses it to justify making a gate
**optional** and is the most consequential of the five; `WC1-e`
`convergence_reductions.tex` `rem:onesided`, which is the source the others
inherited from and is why the retraction kept regenerating.

---

## WC2 — "the answer wall is later than the support-set wall"

```withdrawn
id: WC2
withdrawn: 2026-08-30
kind: unqualified
status: enforced
pattern: answer wall is later|later than the support[- ]set
replaced_by: never EARLIER, and the gap belongs to the reference's COORDINATES. On a per-label reference the two walls coincide (mixed) or differ by one (same-sign, from the parity restriction), because the pair functional's argmax is the row's own home label and the mask cuts on that label's own ratio. On a class-mass reference the multiplicity moves the argmax's class off the bottom of the spectrum and they separate (24 -> 105 on graphs/complete). Bounded to SUPPORT_TOL: the absolute masks cut on magnitude, not on pi/pi_max, and the coincidence would need re-arguing for them.
dependents: re-grounded
allow: _agents/planner/PATTERN-archive-2026-09-01.md 1 history
allow: _agents/TASKS.md 5 history
allow: families/graphs/complete/auditor_suggestions.md 1 retraction
allow: families/graphs/complete/working_notes.md 1 history
allow: families/perfect_matching/auditor_suggestions.md 2 retraction
```

Measured in finding F36: `q=3` mixed, `SUPPORT_TOL`, answer wall `= 15 =`
support-set wall, with the outer max under-reporting by `9.08x` at `T=1` rising
to `57.8x` at `T=16`. `graphs/complete`'s own mechanism sentence ("the home
class is the smallest in the row") is refuted by its own two numbers and is
finding F38.

---

## WC3 — the sign-detector promotion — MANUAL, and the seed was mis-stated

```withdrawn
id: WC3
withdrawn: 2026-08-30
kind: dependent
status: manual
pattern: n/a
replaced_by: the primitive IS still good - it needs no reference, no tolerance, and cannot go vacuously green - but it is a floor detector that misses half its floor, so it needs a separate magnitude floor before a value enters the usable set. Without one it admitted a floor value that merely happened to be positive and produced L/ln q = -1.36.
dependents: re-grounded
```

**Why this is `manual`, and it is the most useful thing in this file.** The seed
handed to me was the phrase *"cannot go vacuously green"*. **That phrase is
still true and is still asserted, correctly, in the same paragraph that records
the withdrawal.** What was withdrawn is not the claim but the *conclusion drawn
from it* — that a detector with those three properties is therefore complete and
safe to promote.

Registering the phrase would fire on true sentences at every occurrence,
immediately, which is the "test that cries wolf" failure. **A `dependent`
withdrawal generally has no phrase of its own**, because what was wrong was an
inference, and inferences are not quoted verbatim the way claims are. Record
them here for the reader; do not try to grep them.

---

## WC4 — "every fixed graph in our taxonomy has neither condition" (THEO-L1)

```withdrawn
id: WC4
withdrawn: 2026-08-29
kind: claim
status: enforced
pattern: every fixed graph in our taxonomy has neither|no fixed graph in our taxonomy lumps
replaced_by: partitions that buy REACH need a large group, but a small-index symmetry lumping may still exist and must be looked for per family - the path's reflection lumping is the refuting measurement.
dependents: re-grounded
allow: _agents/TASKS.md 1 history
allow: theory/convergence_reductions.tex 1 retraction
```

Already withdrawn at source as `rem:lumpscope`, with a "where this propagated"
list — rule 20 applied the day it was written, which is why this one has no live
copies. It is in the registry as the worked example of the process going right.

---

## WC6 — "eps < 1e-12 is below the float64 floor; this needs extended precision"

```withdrawn
id: WC6
withdrawn: 2026-08-31
kind: unqualified
status: enforced
pattern: one obstacle in this problem that money can buy off
replaced_by: the floor is a property of the GAUGE, not the arithmetic. Propagate the deviation d = P - Pi with the mass mode projected off each step (d -= sum(d)*Pi) and the readout is relatively accurate: eps = 1e-30 costs what eps = 1e-2 costs, in plain float64, verified against mpmath dps=60 at n=64 and n=256 and by a roundoff-injection test at n=4096. The RAW gauge does floor, at 2.4e-12 at n=4096.
dependents: re-grounded
allow: theory/epsilon_scaling.tex 2 retraction
```

**The pattern is deliberately narrow.** The obvious phrase, *"below the float64
floor"*, is **true** in at least three live places about other objects
(`PATTERN.md`, `families/graphs/notions_sweep.py`,
`families/graphs/star/phase1.py`) — it is a correct description of a real
absolute floor whenever no deviation gauge is available. Enforcing it would fire
on true sentences, which is the WC5 lesson. What is false is only the
*recommendation*, so that is what is matched.

Withdrawn by T24 (`theory/epsilon_scaling.tex` sec:retractions R1, sec:gauge).
The narrower statement about the raw gauge is true and is kept there; what is
withdrawn is the bare form, and in particular the recommendation to spend
precision on it.

---

## WC7 — "the same-sign weak row needs no factor 2, so the notion's 2 is not the missing factor"

```withdrawn
id: WC7
withdrawn: 2026-08-31
kind: dependent
status: enforced
pattern: the same-sign weak row (?:uses|needs) (?:the same closure|no)|it needs no factor 2|it needs \\emph\{no\} factor
replaced_by: the same-sign row carries the notion's 2 as well, measured at n = 8..512 and q = 2,3: amplitude/(2 sqrt(gamma n / 2pi)) = 0.479, 0.797, 0.954, 0.974, 0.986, 0.993, 0.9965. The n=8 datum that supported the refutation is a one-size coincidence, 0.479 x 2 = 0.958. The factor 1.977 IS the notion's 2.
dependents: re-grounded
allow: theory/epsilon_scaling.tex 1 retraction
allow: _agents/fable/t23/README.md 1 history
```

Withdrawn by T24 (`theory/epsilon_scaling.tex` sec:retractions R2,
sec:samesign; independently found by `_agents/fable/t23`). **The conclusion the
refutation was defending — that the mixed row's factor 1.977 is unexplained —
falls with it**: it is explained, and sec:units is the explanation. The
resonance-doublet mechanism that was offered as a second candidate is not
refuted, it is simply not needed; nothing rests on it.

**Why `kind: dependent` and not `claim`.** The n=8 measurement itself is
*correct* — rate 0.573610 is that chain's own lambda_1 and amplitude 1.5884 is
its own asymptotic amplitude. What was withdrawn is the inference drawn from
comparing it against a formula not yet in force at n=8. Per the WC3 note, an
inference has no phrase of its own; the pattern above catches the sentence T22
actually wrote, and nothing more.

---

## WC5 — "the mixed sector's dominant eigenvalue is doubly degenerate" — MANUAL

```withdrawn
id: WC5
withdrawn: 2026-08-30
kind: unqualified
status: manual
pattern: n/a
replaced_by: the gap is strictly positive at every n, so the dominant eigenvalue is SIMPLE. It is CLUSTERED, not degenerate, and the difference is not cosmetic - degenerate says the ambiguity is a free choice of basis, clustered says it is a conditioning statement and you must stop referring to the individual eigenvectors. The 1e-14 readings are correct float64 measurements of a real gap at n=64.
dependents: re-grounded
```

**Why this is `manual`.** *"Doubly degenerate"* is **true** of the unit
eigenvalue — the Haar limit is a rank-2 projector, so `lambda = 1` really does
have multiplicity two in both sectors — and it is stated correctly in at least
three live places (`theory/numerics.tex`, `PATTERN.md`'s `A7` row,
`convergence_reductions.tex`). It is withdrawn only of the **mixed sector's
dominant** eigenvalue. No pattern short of a sentence-level one separates them,
and a sentence-level pattern breaks on the next reword.

**The general rule this establishes:** *a phrase can only be enforced if it is
false in every context it appears in.* Where the same words are true elsewhere,
the registry entry is documentation and the enforcement has to be a human
reading `theory/approximations.tex` `rem:notdegenerate`. Two of five seeds
landed here, which is a real limit on how much of rule 20 can be automated —
about 60% by claim count, and the 40% is not a gap in the tool but a property of
the claims.

---

## WC8 — `graphs/complete`'s mixed additive argmax "is `h = n/4 + 1`"

```withdrawn
id: WC8
withdrawn: 2026-08-31
kind: claim
status: enforced
pattern: h *= *n ?/ ?4 ?\+ ?1
replaced_by: the mixed-sector ADDITIVE argmax on graphs/complete is h = n-1 -- the SAME query weight the relative readout picks -- at every depth from T=2, tie count 1 in query weights (n labels), q=2 and q=3, n=4..64. The n/4+1 table was read off phase1.sweep_n's PADDED array: each row stops at eps_r < 1e-5 and is then held constant, so at the mixed-sector depth where eps_r = 1e-2 (T ~ n^2 there) the frozen light rows overtake the live heavy one. Measured against the unpadded truth at the same depths: wrong by 5.29e3 / 9.81e3 / 2.53e4 at n = 20 / 24 / 32.
dependents: deleted
allow: _agents/TASKS.md 1 live WC8-a
allow: families/graphs/complete/README.md 2 retraction
allow: families/graphs/complete/additive.py 3 retraction
allow: families/graphs/complete/phase1.py 1 retraction
allow: families/graphs/complete/theory_working_notes.tex 1 retraction
allow: families/graphs/complete/working_notes.md 3 retraction
```

**The dependent was a conclusion, and it is deleted rather than re-grounded.**
`working_notes.md` drew from the table that `graphs/complete` is *"the cleanest
possible demonstration"* that the additive and relative dominant-label claims
are different claims — one sector where they coincide, one where they diverge.
The divergence was the artefact. On this family the two argmaxes **agree in
both sectors**, and at `r = 1` in the same-sign sector that agreement is now
*derived* rather than observed: the rank-1 `l1` amplitude is
`|u_1(b)| * E_pi|u_1|`, a `b`-dependent factor times a `b`-independent one, so
`argmax_b` of the additive amplitude and of the relative amplitude `u_1(b)^2`
are the same argmax by inspection. **That does not license reusing a relative
claim as an additive one anywhere else** — it is a derivation on one family at
one rank, and `PATTERN.md` §C 2.1's warning stands untouched.

**What generalises, and it is not about padding.** The measurement was taken at
a depth chosen by *another notion's* curve (`eps_r = 1e-2`) and read off an
array whose validity window is a property of *this* notion's rows. Both halves
were individually reasonable. **An argmax read at a depth past where some rows
stopped is not an argmax**, and the tell was available and unlooked-at: the
recorded tie counts in the same array run `1, 2, 6, 11, ... 55` at `n = 64`,
which is `PATTERN.md` rule 11's floor gate firing and being read as structure.
The fix in code is `additive.tvd_rows`, which propagates every row to a common
`tmax` with no early stop and no padding.
