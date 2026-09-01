# Handover — Percy, rank-2 defect pass (started 2026-09-01)

## Task
Incorporate three defects into PATTERN.md, all in the `r>1` branch of §2.5b,
reported from running the playbook on `graphs/complete`'s mixed sector.

1. §2.5b's `r>1` branch is one clause then nothing — everything after is
   about a single vector. Missing step: choose a canonical basis of the
   degenerate plane and justify it. Transferable move: Dirichlet-kill the
   localized member -> two well-conditioned simple problems.
2. §2.5b lists two componentwise-failure shapes (stalls / grows). Third:
   falls like 1/n everywhere EXCEPT an O(1)-wide boundary layer. Repair is
   matched asymptotics, not adiabatic elimination. The mixed argmax label
   lives in that layer, so §2.5b's own done-when detects it.
3. §0.3's "compute the projector, never two amplitudes and a difference"
   is right for a quadratic readout, insufficient for an l1 one:
   additive_strong needs the members separately via |A u_1 + B u_2| and
   the near-cancellation is the content.

Cautions to carry (not facts to restate):
- a cut inside a multiplet gives one real number (trace side, Schur) and
  one moving one (point side, up to 2.2x under exact relabelling)
- graphs/path and brickwork/open: two-fold mixed spectra at every level,
  so only even ranks legal; r=1 or r=3 silently illegal.

## Status
- [x] read §2.5b (PATTERN.md:2455-2650), §0.3 (202-530)
- [ ] read §C (3234-3631)
- [ ] verification agents (2) reporting on complete / path+multiplet claims
- [ ] edits
- [ ] full suite (baseline 500 passed / 14 skipped), commit

## Constraints
Only PATTERN.md + _agents/ editable. Interpreter /opt/miniconda3/envs/rqc-t2/bin/python.
Style: state conditions, don't replace one unconditional claim with another;
playbook not commentary; cite by describing what you point at, never by
section/line number.
