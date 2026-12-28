# RQC 2nd-Moment Convergence-Rate Asymptotics

Semi-empirical asymptotic formulas for how fast random quantum circuit ensembles'
2nd moments converge to Haar. We give scaling and leading-order constants for many circuit families and several notions of convergence. In most cases our results are supported by numerics and believed to be exact, but a few involve uncontrolled approximations. See [here](https://github.com/ClarkResearchGroup/rqc-lean) for proofs of a few of these results. 

# Summary of results for qubits
<!-- table:start -->

| family | gap rate | anticoncentration | weak additive | weak relative | strong additive | strong relative |
|---|---|---|---|---|---|---|
| ***Graphs, random edges*** | | | | | | |
| [path](families/graphs/path/) | 0.20 | 5.00 ln n | 2.50 ln n | 5.00 ln n | 1.67 n | 6.93 n |
| [cycle](families/graphs/cycle/) | 0.40 | 5.00 ln n | 2.50 ln n | 5.00 ln n | 0.83 n | 3.47 n |
| [complete graph](families/graphs/complete/) | 1.20 | 0.83 ln n | 0.42 ln n | 0.83 ln n | 1.25 ln n | 1.16 n |
| [hypercube](families/graphs/hypercube/) | 1.20 | 0.83 ln n | 0.42 ln n | 0.83 ln n | 1.28 ln n&#42; | 1.16 n |
| [star](families/graphs/star/) | 0.75 | 1.33 ln n | 0.67 ln n | 1.33 ln n | 1.00 ln n | 1.85 n |
| [binary tree](families/graphs/tree/) | 0.34 | 2.46 ln n | 1.23 ln n | 2.46 ln n | 10.65 ln n | 3.41 n&#42; |
| ***Other gate patterns*** | | | | | | |
| [brickwork, open](families/brickwork/open_boundary/) | 0.45 | 2.24 ln n | 1.12 ln n | 2.24 ln n | 0.83 n | 3.11 n |
| [brickwork, periodic](families/brickwork/periodic_boundary/) | 0.89 | 2.24 ln n | 1.12 ln n | 2.24 ln n | 0.42 n | 1.55 n |
| [spiral staircase](families/spiral_staircase/) | 0.81 | 2.47 ln n | 1.23 ln n | 2.47 ln n | 0.27 n | 1.71 n |
| [perfect matching](families/perfect_matching/) | 1.83 | 0.55 ln n | 0.27 ln n | 0.55 ln n | 1.34 ln n | 0.76 n |

<!-- table:end -->

Results with an asterisk involve uncontrolled approximations and may be missing corrections to the leading coefficient. For all other results, formulas for general local dimension can be found in the appropriate theory.tex.

# Where these results come from
The first step is guessing the form of the optimal distinguishing experiment, following the ideas of [2510.23726](https://arxiv.org/abs/2510.23726). We then try to take the limit of large $n$ and small $\epsilon$ along some path and verify numerically that the same behavior holds for the path of interest (first $n$ large, then $\epsilon$ small). A detailed recipe suitable for LLMs to follow may be found in [PATTERN.md](notes/process/PATTERN.md). 

# Surprises
Most of these results came out as expected. However, there were a few surprises, most related to strong additive error.

- On every measure of convergence save one, perfect matching is faster than the complete graph and the complete graph is faster than the star. For strong additive error this order is reversed.
- The hypercube matches the complete graph on every other measure, but appears to be slightly slower on strong additive error.
- On a star, choosing the gates in random order gives depth of order $\ln n$. Repeating one fixed order of gates on the same geometry (the spiral staircase) gives order $n$. This sort of thing only happens for strong additive error, and it only happens for this one architecture.
- Leading constants for weak relative error are exactly twice those for weak additive error in every case. This ratio does not hold exactly for finite $n$, only in the limit of large $n$ at constant $\epsilon$. 

