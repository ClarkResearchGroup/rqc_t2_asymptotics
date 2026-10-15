# simple/: one construction for mu, nu2, omega, w_R, a_R and the weak-row depths

Code: `tree_constants.py` (340 lines; its docstring derives the model). Log: `validation_log.txt`.

**Construction.** In the symmetric Walsh (particle) basis the label-chain operator is a local real matrix on vertex sets. One complete binary tree of height 60 (heap labels) serves both ends. A leaf seed (one particle) gives nu2 and omega. A root seed (empty set, root edge conjugated by the child-subtree parity) gives mu and w_R; the same eigenvector gives a_R by Monte Carlo for E|f1|. Child swaps lump the sets. Truncation is the k-hop ball, with the leaf's 15-vertex neighbourhood free. Lanczos finds the eigenpair, and level sequences are extrapolated geometrically.

**Results** (reference in brackets; cluster, one thread, 5-13 min per q with 1e6 samples):

| q | mu | nu2 | omega | w_R | a_R |
|-|-|-|-|-|-|
| 2 | 0.337774 (.33777405) | 0.4061384 (.4061385) | 2.34±.01 (2.35) | 2.0995±.0003 (2.102) | 1.2825±.0001 (1.284) |
| 3 | 0.552307 (.55230701) | 0.6497015 (.6497015) | 2.9968±.0008 (2.997) | 2.18806 (2.1884) | 1.2561±.0001 (1.2564) |
| 4 | 0.671731 (.67173073) | 0.7728875 (.7728875) | 2.9497±.0001 (2.950) | 2.20437 (2.2045) | 1.2264±.0001 (1.2264) |
| 8 | 0.849708 (.84971) | 0.9317226 (.9317226) | 2.81206 (2.812) | 2.165377 (2.16538) | 1.14616±.0001 (1.1462) |

Rates are good to 1e-7. Omega at q = 2 is the weak point: hop levels 2-5 give 2.305, 2.326, 2.334, 2.3379 with a drifting contraction ratio, so Aitken gives 2.338 or 2.342, and the code's error estimate is too optimistic. The a_R error is statistical. Depth predictions at q = 2, n = 11-31, are within 7% of exact (eps 1e-2) and 5% (1e-3, 1e-4).

**Simplified away.** The wall operator with its non-symmetric Arnoldi, Perron certificates and tail heuristics; Dijkstra cost weights; separate geometries and canonicalisers; the swap operator and per-script drivers. Cost: slow omega convergence at q = 2, coarse time control (3.5x orbits per hop), about 400 orbits/s.

**Findings.** (1) One edge matrix, one tree and one lumping cover everything; the root differs by a twist and a seed. (2) Walsh mu converges faster than the wall version (1e-9 at 2e4 orbits, q = 2). (3) Cost truncation did not beat the hop ball; the free leaf zone matters for omega (2.24 against 2.34 at q = 2) and hurts the root. (4) E|f1| is stable from 1795 orbits, so a_R needs no large solve. (5) The swap operator was unnecessary.

Word count: 299 (prose, excluding table, code names and headings).
