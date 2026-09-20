# pn_q running notes

## Task 1: q=3 n=31 root/leaf N disagreement -- DIAGNOSED

Not the suspected float64 cancellation in N=-phi0/f1(0) (phi0=1.6e-15 but
f1(0) itself is O(2e-5), not below round-off -- ruled out directly).

Root cause: the root-lumped top nontrivial eigenvalue at n=31 is
(near-)EXACTLY triply degenerate: three Ritz values agree to 12-15 digits
(gaps 0, 4.4e-16 at q=3; same pattern at q=2 and q=4 -- see below). Verified
genuine (not a classical-Lanczos ghost-eigenvalue artifact) via a
Cullum-Willoughby test at q=3: deleting the first row/column of the
tridiagonal T (the recursion Lanczos would see starting one step later)
reproduces all 3 near-identical top eigenvalues to 1e-15/1e-16 -- spurious
ghosts from lost orthogonality do NOT survive that deletion, genuine
multiplicities do.

This degeneracy is q-INDEPENDENT (checked q=2,3,4, all show the identical
triple-near-degenerate top-eigenvalue structure in the root-lumped sector at
n=31, gaps 0/~1e-10/~1e-16). A single Lanczos run (root-marked or
leaf-marked) converges to an ARBITRARY combination within the degenerate
eigenspace (whichever the specific starting vector's Krylov sequence
happens to weight), so N/p_n/m_n from any ONE run carry no meaningful error
bar on their own. At q=2 the degenerate combinations happen to agree closely
at the probe label f1(0) (lucky coincidence or an unidentified q=2-specific
symmetry) -- hence root vs leaf agreeing to 1e-4 there was itself not
evidence of a well-defined single slow mode, just a numerical accident. At
q=3 (and presumably q=4) they do NOT agree at that label, exposing the
ambiguity as a 29-41% spread.

Consequence: there is no principled single "corrected" m_n/N number to
report at q=3 n=31 from Route B alone -- pinning the physically-relevant
combination inside the 3-dim degenerate eigenspace requires decomposing it
(a theory task, out of scope/budget here). Instead: `n31_pn_degenerate_spread`
replays pass-2 separately for each near-degenerate Ritz direction and
reports the SPREAD across them as the honest uncertainty (see results below).

**Refinement after running `n31_pn_degenerate_spread`:** of the 3
near-identical top Ritz eigenvalues in the ROOT-lumped run, only ONE has
non-negligible overlap with the starting (query-deviation) vector
(`|V[0,k]|>1e-8`); the other two are the textbook classical-Lanczos
ghost/duplicate artifact (a single starting vector, run for m=400 iterations
without reorthogonalization well past convergence, spuriously re-"finds" an
already-converged eigenvector). So each of `lanczos_run`'s root-only and
leaf-only calls (which already apply this same overlap filter in
`_ritz_top`) individually converges to exactly ONE genuine, non-ghost,
near-machine-precision eigenvector -- there is no per-run ambiguity to
average over (`n31_pn_degenerate_spread(q=3)` found only 1 admissible mode
and reproduced the root run's m_n=2.4065e-6 exactly).

The real story: the parent eigenvalue IS genuinely (near-)degenerate in the
FULL (unlumped) operator -- confirmed by the Cullum-Willoughby persistence
test -- with an eigenspace of dimension >=2. A degenerate eigenspace has no
canonical basis; the root-fixing symmetry group selects the (unique) member
of that eigenspace that is root-symmetric, and the leaf-fixing group
separately selects the (unique, generally DIFFERENT) member that is
leaf-symmetric. Each Route-B run is internally exact for the question it
actually answers ("the top nontrivial root-symmetric mode" /
"...leaf-symmetric mode"), but these are two different physical modes when
the parent eigenvalue is degenerate, not two noisy estimates of one true
answer -- hence NO amount of tighter Lanczos convergence will make them
agree. At q=2 the two symmetry-adapted modes happen to nearly coincide at
the specific probe label f1(0) (root/leaf agreement to 1e-4 there was a
coincidence of that label, not evidence of non-degeneracy: the SAME raw
triple-near-eigenvalue structure is present at q=2's root-lumped spectrum
too, gaps 4e-16/1.6e-10, checked directly). At q=3 (confirmed) and q=4
(same raw spectral pattern, not separately re-checked with the overlap
filter) they do not coincide, exposing a 29-41% spread.

**Task 1 deliverable:** no single corrected q=3 n=31 m_n / ln A1(leaf) /
ln A1(root) is reported. The existing `lanczos_d2_q3_n31_root.json` and
`..._leaf.json` numbers are each individually valid answers to a
well-posed but DIFFERENT question (root-symmetric vs leaf-symmetric slow
mode); picking one over the other, or averaging them, would misrepresent a
genuine two-(or more-)fold physical degeneracy as if it were single-valued.
Resolving which combination (if either) matches the actual finite-n
absorbing-boundary Q-hat requires degenerate-eigenspace perturbation theory
against the true generator -- a theory task, out of this dispatch's budget.


## Task 2: p_n = Qhat(S subset L), c_n = m_n/p_n^2

q=2 reproduced exactly (validation): p_n = 0.075599, 0.013659, 0.0017941 at
n=7,15,31, matching mn_anatomy_tight.md's 0.0756/0.01366/0.001794.

q=3, q=4 exact at n=7,15 (brute force, `exact_pn`). q=3 n=31: only the
root-symmetric branch is reported (see task 1 above) -- treat as one member
of a degenerate pair, not a validated single answer. q=4 n=31: attempted
twice (undersized and full m=400 Lanczos, both self-consistent with each
other but landing on ln p_n=-32.7, a >20-order-of-magnitude break from the
n=7->15 trend) -- flagged UNRELIABLE and excluded from the table rather than
reported at face value; not separately re-diagnosed within budget (plausibly
the same degenerate/wrong-branch family of issue as task 1, worse at larger
q).

Final table and mu*v* comparison in pn_q_tight.md.

## Task 3

Not attempted -- budget fully spent on tasks 1-2 (task 1's degeneracy
diagnosis and the q=4 n=31 failure both took unplanned extra runs). See
pn_q_tight.md for the one-line disposition.
