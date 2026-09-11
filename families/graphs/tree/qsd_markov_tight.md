# Is the exact dual QSD a tree-Markov field?

Script: `qsd_markov.py`. Reuses `dual_qsd.compute_qsd` (exact QSD Q of the
subset chain P, on subsets S ⊆ V) at n=7, 15. Q is worked with directly in
S-coordinates: H = V\S is a per-vertex bit flip, so every quantity below
(MI, SVD spectra) is identical computed on S or on H. **n=31 not attempted**
this pass — no Aut-orbit lumping was built for the subset chain here (only
for the label chain elsewhere); out of budget for this task.

## 1. Conditional independence (MI in nats, mass-weighted over the
conditioning variable)

| conditioning | n=7 MI(L;R\|cond) | n=15 MI(L;R\|cond) | subtree H(·) range |
|---|---|---|---|
| root's own bit only | 0.68 | 0.74 | ~1.0–2.2 |
| (u, parent(u)) → MI(u's 2 child-subtrees) | 0.052 | 0.23 | ~0.2–1.5 |
| (u, parent(u)) → MI(subtree(u)\{u}; rest) | 0.77 | 0.75 | — |

Conditioning on the root's own bit leaves MI at 30–50% of the subtree
entropies — **not** negligible. Adding the parent bit (depth-1 vertex u)
sharply cuts the *children-of-u* MI at n=7 (0.052, small) but only
partially at n=15 (0.23, still a sizeable fraction). Critically, MI between
u's whole subtree and the *rest of the tree* barely moves with this
conditioning (0.77→0.75, 0.68/0.74→0.77): a 1-vertex-plus-parent summary
does **not** screen the subtree from the rest. A clean Markov field needs
this to collapse; it does not.

## 2. Bond dimension (normalized SVD of Q reshaped across a subtree cut)

| n | cut (subtree size) | rank@1e-3 | rank@1e-6 | leading s_norm |
|---|---|---|---|---|
| 7 | depth1 (3) | 6 | 6 | 1, .97, .22, .04 |
| 7 | depth2 (1) | 2 | 2 | 1, .71 |
| 15 | depth1 (7) | 4 | 14 (of 128) | 1, .996, .083, .012 |
| 15 | depth2 (3) | 6 | 6 | 1, .71, .34, .24, .19 |

vs. right eigenvector u's bond dim 2–4 (`wall_reformulation_notes.md`,
"Eigenvector: what it IS"): QSD's rank@1e-3 is in the same 2–6 range, but
at 1e-6 it has a long shallow tail (14/128 at n=15 depth1) u lacks — Q is
compressible but not as cleanly low-rank as u.

## 3. Message identification

Leading left-singular vector of the cut matrix correlates most with
**total holes in the subtree** (|corr| 0.6–0.7 at both matched height-1
subtrees: n=7 depth1 and n=15 depth2), with a secondary walls-at-u
component; no single feature dominates cleanly, and higher singular
vectors mix features (u∈H, total holes, walls-at-u) with no simple
pattern. Height-independence is only roughly supported — same feature,
comparable magnitude, not matching numerically.

## 4. m_n check (exact, no Markov assumption — a direct functional of Q)

m_7 = 0.0862, m_11 = 0.0109, m_15 = 0.0026393 (exact, direct sum over Q,
no Markov assumption). n=15 matches the task's quoted 2.6e-3 almost
exactly; n=7/11 (quoted 0.070, 0.0098) are off 10–25% — likely those
quoted numbers are `fewwall.md`'s *approximate* k=4 wall-truncated
references, not the true exact sum. Given the MI/bond-dimension results,
no transfer-matrix recursion was fit: a clean few-state message wasn't
established, so a recursion here would be decorative, not predictive.

## Verdict

Reject a strict 1-bit-message tree-Markov field. A modest message (bond
~4–6, not 2) captures most but not all of the structure; conditioning on
parent+self helps but does not screen subtree from rest, and the effect
weakens (not strengthens) from n=7 to n=15. Best partial description:
"total holes in subtree" as the dominant scalar message component, with a
walls-at-boundary correction — not proven height-independent.
