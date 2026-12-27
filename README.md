# RQC 2nd-Moment Convergence-Rate Asymptotics

Semi-empirical asymptotic formulas for how fast random quantum circuit ensembles'
2nd moments converge to Haar. We give scaling and leading-order constants for many circuit families and several notions of convergence. In most cases our results are supported by numerics and believed to be exact, but a few involve curve fits. See [here](https://github.com/ClarkResearchGroup/rqc-lean) for proofs of a few of these results. 

# Summary of results for qubits
Depth needed to get close to Haar, in gates per site: the leading term for large $n$ at fixed $\epsilon$. On the graphs, each gate acts on a uniformly random edge. Brickwork has fixed layers, the spiral staircase goes round the edges of a star in a fixed order, and perfect matching pairs up all the qubits at random in each layer.

| family | gap rate | anticoncentration | weak additive | weak relative | strong additive | strong relative |
|---|---|---|---|---|---|---|
| ***Graphs, random edges*** | | | | | | |
| [path](families/graphs/path/) | 0.20 | 5.00 ln n | 2.50 ln n | 5.00 ln n | **1.67 n** | **6.93 n** |
| [cycle](families/graphs/cycle/) | 0.40 | 5.00 ln n | 2.50 ln n | 5.00 ln n | **0.83 n** | **3.47 n** |
| [complete graph](families/graphs/complete/) | 1.20 | 0.83 ln n | 0.42 ln n | 0.83 ln n | 1.25 ln n | **1.16 n** |
| [hypercube](families/graphs/hypercube/) | 1.20 | 0.83 ln n | 0.42 ln n | 0.83 ln n | 1.28 ln n\* | **1.16 n** |
| [star](families/graphs/star/) | 0.75 | 1.33 ln n | 0.67 ln n | 1.33 ln n | 1.00 ln n | **1.85 n** |
| [binary tree](families/graphs/tree/) | 0.34 | 2.46 ln n | 1.23 ln n | 2.46 ln n | 10.66 ln n\* | **3.41 n**\* |
| ***Other gate patterns*** | | | | | | |
| [brickwork, open](families/brickwork/open_boundary/) | 0.45 | 2.24 ln n | 1.12 ln n | 2.24 ln n | **0.83 n** | **3.11 n** |
| [brickwork, periodic](families/brickwork/periodic_boundary/) | 0.89 | 2.24 ln n | 1.12 ln n | 2.24 ln n | **0.42 n** | **1.55 n** |
| [spiral staircase](families/spiral_staircase/) | 0.81 | 2.47 ln n | 1.23 ln n | 2.47 ln n | **0.27 n** | **1.71 n** |
| [perfect matching](families/perfect_matching/) | 1.83 | 0.55 ln n | 0.27 ln n | 0.55 ln n | 1.34 ln n | **0.76 n** |

Bold entries are linear in $n$. The gap rate is a speed, so larger is faster. "Strong" means that the experimenter may also use the circuit's inverse, conjugate or transpose.

Results with an asterisk are not settled; their constants are numerical estimates. For all other results, formulas for general local dimension can be found in the `theory.tex` in each family's folder (for perfect matching, in [`docs/theory/`](families/perfect_matching/docs/theory/)). There are two exceptions: the binary tree's constants have no closed form and are tabulated for a few local dimensions, and the hypercube's `theory.tex` covers only qubits.

# Where these results come from
The first step is determining the optimal distinguishing experiment, following the ideas of [2510.23726](https://arxiv.org/abs/2510.23726). We then try to take the limit of large $n$ and small $\epsilon$ along some path and verify numerically that the same behavior holds for the path of interest (first $n$ large, then $\epsilon$ small). A detailed recipe suitable for LLMs to follow may be found in [PATTERN.md](PATTERN.md).

# Surprises: Strong additive error is subtle
Most of these results came out as expected. However, there were a few surprises, all related to strong additive error. On every other measure, all ten families scale the same way. Strong additive depth is logarithmic in five of them and linear in the other five.

- **Repeating the gate order changes logarithmic depth to linear.** On a star, every gate joins the hub to one of the other qubits. Choosing that qubit at random each time gives strong additive depth of order $\ln n$. Going round the qubits in the same order every sweep, which is the spiral staircase, gives order $n$.
- **The ranking of families reverses.** On every other measure, random perfect matchings beat the complete graph, and the complete graph beats the star. On strong additive error the order is exactly the opposite. This only shows at very large $n$: at $\epsilon = 0.01$ we estimate that the star overtakes the complete graph at a few million qubits, and the complete graph overtakes the matchings at about $10^{10}$.
- **The hypercube matches the complete graph on everything else.** Each qubit has only $\log_2 n$ neighbours, yet the leading terms agree on every other measure. On strong additive error the hypercube is slightly slower (1.28 against 1.25), because the far corners of the cube take longer to reach. The 1.28 is an estimate, and the difference is too small to test at the sizes we can compute.
