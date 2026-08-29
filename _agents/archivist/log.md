# Archivist log

Append-only. Raw findings, dead ends, questions. Conclusions get promoted to
`SOURCE_INVENTORY.md`; this file keeps the narrative.

---

## 2026-08-29 ~13:00 — Task A1, first survey pass of `graph_t2_simplified`

### Method
Read-only. `find`, `git log`, `grep`, `sed -n`, `wc`. No script from that repo
was executed, no file there written. Two `Explore` subagents dispatched with
explicit read-only instructions for the noisy sweeps (`tools/` + `tests/`;
`pm_ensemble/` + `fable_review/` + root scripts + artifact dirs), so their
file-dump output stayed out of this session.

### Baseline
- HEAD `67ab9b8` "eight-notions plan: correct the cross-sector eps_a vs eps_r
  magnitude", 2026-08-29 12:09:35 -0400.
- 6 modified tracked files, 9 untracked. 15 total, matching the brief.
- Whole repo is **22 commits deep, first commit 2026-08-22**. One week old.
  This matters: nothing here is legacy in the usual sense. What looks stale is
  a week-old dead end, not accumulated history.

### Surprise worth recording
Expectation going in (from our brief and my own role definition) was "messy
repo". Half true, and the half that is false matters more. `README.md` there
is a genuine repo map with a per-module table; `strong_designs_code/README.md`
is a per-file table with phase numbers; `ideas/eight_notions_plan.md` is a
1039-line document with proofs, a verification table naming the script that
proves each proposition, and an explicit phase status line. Module docstrings
carry the mathematics deliberately ("the module docstrings are the real
documentation").
The mess is **structural, not documentary** — see the anti-patterns section of
`SOURCE_INVENTORY.md`. Recording this because it inverts the porting risk:
the danger is not that we cannot tell what their code does, it is that their
docs are good enough to make copying their layout feel safe.

### Terminology mismatch — flagged, cost me a search
Our brief §1/§4 names the two techniques "dominant-eigenvector approximation"
and "dominant-label approximation". First grep for both terms returned nothing
useful. "dominant-eigenvector approximation" appears verbatim exactly once, in
`ideas/claude_pcg_measurable_asymptotics_2026-08-29.md` §0, written today.
**"dominant-label approximation" appears nowhere in that repo in any form.**
Their name for the concept is "max-over-labels", plus per-context phrases
("which row wins", "worst-label crossing", "the argmax over h"). Anyone
grepping that repo for our brief's vocabulary will conclude the technique is
absent. It is not; it is pervasive and load-bearing.

### Dead end
Grepped for a single file that "is" the dominant-label approximation. There
isn't one. It is a recurring move applied per-route, reimplemented in
`tools/fast_filter.py`, `tools/spectral_modes.py` (bracketed version),
`tools/fast_architectures.py:974`, `plots_for_paper/fig_fast_architectures.py`,
`strong_pcg`'s h-argmax, and proved separately for the complete graph in
`ideas/complete_max_over_labels_proofs.md`. That dispersal is itself the
finding, so it moved to the anti-patterns section rather than staying here.

### Volatility measurement
mtimes of the 15 dirty files: 12:13 to 12:58 today. Three of them (README.md,
pcg_asymptotics_2026-08-29.md, test_asymptotics.py at 12:56-12:58) were written
within minutes of this survey starting. The asymptotics track
(`asymptotics.py`, `ablation.py`, `figures_asymptotics.py`, `koenigs.py`,
`fastchains.py`, `reduced_notions.py`) is being actively authored right now.
Anything in that set is a snapshot, not a fact.

### Open questions raised, not resolved
- `pcg_measurable_workplan.md` points at a derivation file
  `claude/strong_irrep_reduction_2026-08-28.tex`. A file of that name exists at
  `pm_ensemble/strong_designs_code/strong_irrep_reduction_2026-08-28.tex` (549
  lines), but the plan's §1.5 says "it is not in the repo, and the Phase-7
  write-up says it was unavailable to that run too". So either it was written
  after the complaint, or the path in the workplan is stale, or they are two
  different documents. Not resolved. Matters because it is nominally the
  document defining what the strong measurable error *is*. Did not chase
  further: §1.2-1.4 of the eight-notions plan supply the same three identities
  in checked-in-code form, so the derivation is not load-bearing for us.
- `theory/mele_strong.tex` is 2715 lines and `theory/belkin_2designs.tex` 1141.
  Neither read in full this pass. `belkin_2designs.tex` is the user's own paper
  (Theorem 1 there is cited repeatedly as the diagonal-collapse theorem);
  `mele_strong.tex` reads as an outside paper kept for reference. Provenance of
  `mele_strong.tex` NOT established — flagged before anything is copied.
