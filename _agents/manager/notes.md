# Manager — carryover notes

*Append-only. Working record of how running this team actually goes, including
where I've gone wrong.*

## Relaying findings by paraphrase introduces errors. Twice now.

**Incident 1.** I told Theo the near-degenerate pair was "independently
confirmed" by a line in `fastchains.py`. It wasn't independent and it wasn't a
confirmation — it was a float64 measurement at the sizes that code runs, and the
quantity's exact value sits at the measuring tool's own noise floor. He was
mid-document with the framing I gave him.

**Incident 2.** I relayed Adam's F2 to Theo as "the guard you wrote for trap 12
doesn't guard what it says it guards." F2 says no such thing: the guard fires
correctly (0.768 against 1.000, at every depth). What is wrong is a *different*
sentence, in a different section, over-advertising a χ² assertion. Theo:
**"Had I taken the summary as given I'd have gone looking for a defect in a
guard that works."**

**The shape.** Both times I compressed a finding to move fast, and the
compression is where the error entered. Speed was the right instinct — an agent
mid-document needs to know now — but paraphrase is the wrong vehicle for it.

**Practice, from here:**
- **Quote the finding, or point at the filed text.** `auditor_suggestions.md`
  has an entry per finding; a pointer plus a verbatim sentence costs no more
  than a paraphrase and cannot drift.
- **Name the source and its status.** "Adam filed F2, which I have not verified"
  is honest and lets the recipient weight it. "Adam found X" asserts X.
- **When relaying a criticism to the person criticised, be especially literal.**
  That is the case where a paraphrase does most damage: it sends someone
  hunting in the wrong place, and a defect that isn't there is expensive to not
  find.

**Incident 3, smaller but same family.** Relaying F3 to Anna I added
"including, presumably, `assert_reversible` — the one you added." That was my
speculation, not Adam's finding, and it was wrong: `assert_reversible` takes
`(q, sector, parity)` and checks detailed balance on the **one-edge** kernel, so
it never sees a layer at all. Anna's correction is worse than my guess — *no
oracle existed at the layer level*. Speculation attached to a relayed finding
inherits the finding's authority. Don't attach it.

Both agents caught my errors themselves. That is the system working — but it
worked by costing them time, and neither error was hard to avoid.

## What has actually caught errors on this project

Ranked by yield, for scoping future work:
1. **A fresh reader on an existing document.** The retraction, the stale grid
   sentence, the A6 label collision, F2's real target — all found by someone
   re-reading, not by someone computing.
2. **Independent reconstruction.** Adam rebuilding the kernel from scratch
   confirmed one lemma and caught F3, which every existing oracle passes.
3. **Authors auditing their own new work when prompted.** Theo transferred F1 to
   his own `lem:revexp` unprompted, and found his toy chain had "verified its own
   hypothesis" — a product of two-state chains has Gaussian `u_1` by
   construction, so the check could not have failed.

Note what is *not* on this list: running the tests. They pass throughout.


## Fact-checking a procedural document: sweep the shared phases too

The Planner's fact-checker found a wrong instruction ("restrict to parity blocks
in the mixed sector, which has none") in a notion's own section. The Planner then
found **the same instruction in the shared phase list**, which the fact-check had
not flagged — and that instance is the more dangerous one:

> "§2.4 is explicitly a per-sector step, and the one measured cluster in this
> project is in the *mixed* sector — so §2.4 is the step most likely to actually
> be run in the sector where the same-sign recipe silently returns
> `lambda_2 = 1`."

**Instruction for any future fact-check pass: for every instruction found wrong
in a section, sweep the shared/common phases for the same instruction.** A
document with a spine and per-case departures will carry a defect in both, and
the spine copy is executed more often.
