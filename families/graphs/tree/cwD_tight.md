# Bath-depth convergence of c(y), q = 2 (q = 3 control)

c(y) = L'(theta*), Y(theta*) = y (the first-moment law of `diag_path_tight.md` section 1). Rows: v* = c(0) at s*, then c(.25), c(.5), c(1). "est" = L_ref + fitted differences (approximate, route named below). All fits: L(theta) on 0.26..0.34, deg 7 / quintic spline; code `cwD_lib.py` (matrix-free lumped chain), `cwD_report.py`; output (not tracked) `results/cw/`. D is the bath depth (depth of the off-path subtrees kept), w the window size (path sites kept behind the front).

| D | w | v* | s* | c(.25) | c(.5) | c(1) | N states; run time |
|---|---|---|---|---|---|---|---|
| 1 | 4 (exact) | 5.5579 | .2618 | 6.4990 | 7.3985 | 9.129 | 256 |
| 1 | 6 (separate run) | 5.563 | .260 | 6.506 | 7.412 | ~9.16 | 4096; w to inf: 6.507 |
| 2 | 2 / 5 (exact) | 5.5121 / 5.5376 | .2758 / .2732 | 6.3866 / 6.4210 | 7.2131 / 7.2573 | 8.776 / 8.842 | 144 / 249k; 200 s |
| 3 | 3 (exact) | 5.5659 | .2728 | 6.4498 | 7.2848 | 8.863 | 593k; 361 s |
| 3 | 5 (est) | 5.5682 | .2725 | 6.4530 | 7.2893 | 8.871 | |
| 4 | 2 (4,4) | 5.5513 | .2745 | 6.4293 | 7.2581 | 8.823 | 13.05M; 5 pts x 1100 s |
| 4 | 3 (est) | 5.5750 | .2723 | 6.4603 | 7.2968 | 8.878 | (4,3,2) 3.64M; 2400 s |
| 4 | 4 (est) | 5.5771 | .2721 | 6.4634 | 7.3010 | 8.885 | (4,2,2,2) 6.24M; 5 x 710 s |
| **4** | **5 (est)** | **5.5772** | **.27207** | **6.4636** | **7.3013** | **8.885** | theta* = .29115, .30517, .32499 |
| 5 | est | 5.5793 | .2719 | 6.4662 | 7.3044 | 8.889 | (5,1): 26.1M, 1500 s/theta; (5): 6.5M |

q = 3, w = 3: c(.25) = 4.2729, 4.2706, 4.2735, 4.2739 for D = 1..4; D = 4 est (w 4): v* 3.7092, s* .42695, c = 4.27396 / 4.80706 / 5.81404. D = 3 -> 4 moves c by 0.01-0.02%.

c_leaf (the deepest-leaf analogue of c, `diag_path_tight.md` section 6) at q = 2:

| | y = 0 | .25 | .5 | 1 |
|---|---|---|---|---|
| D = 4, w = 5 (est) | 7.377 | 9.334 | 10.418 | 12.256 |
| **extrapolated in D** | **7.380(2)** | **9.339(2)** | **10.423(3)** | **12.263(3)** |

c_leaf(0) = v* + m, with m = L'(0) the mean crossing time per edge. One linear solve per profile gives m without differentiating: 1.75398 (D = 1, w = 6), 1.79044 (2,2,2,2), 1.79802 (3,3,3), 1.79800 (4,2,2), 1.79913 (4,3,2). Adding the w-corrections and the (4,4) increment gives 1.7996 at D = 4, w = 5, and the limit in D is 1.800(1). Monte Carlo of the front gives 1.8000(15), 1.8008(15), 1.8017(22) at D = 3, 4, 6. The other entries use L on theta = 0..0.34 with these slopes imposed at theta = 0. The `L'(0)` printed by `cwD_report.py` is not used: its polynomial fits of the differences put 0.015 of spurious slope at the end point. The extrapolation in D multiplies the D = 3 -> 4 increments by 0.24, the D = 4 -> 5 ratio found for v*, and sums the geometric series.

At q = 3 and 4, D = 1, the linear solve gives m = 1.2826 and 1.1505, so c_leaf(0) = 4.985 and 4.368; at D = 3 (profile (3,3,2)) these are 4.997 and 4.372.

The lumped generator is applied as sparse per-site operators on a tensor, never assembled; it reproduces cw_depth.py to 1e-8 in L. Per-site class counts are 4, 12, 84, 3612, 6.5M for D = 1..5. (4,3,3), 25M states, needs over 30 min per theta and was skipped; (5,1) finished at 2 thetas only. Large profiles were run on 5 thetas and combined as a reference run plus a polynomial fit of the difference (tested on (4,3,2): c errors under 1e-4). The D = 4 entry is (4,4) + w-corrections from (4,3,2), (4,2,2,2) and D = 2 at w = 5; sites 2 and beyond are at depth 2, a likely +0.0003 and at most +0.002 error. D = 5 adds the site-0 increment (5,1)-(4,1), scaled by the D = 3->4 amplification. At q = 2 the w = infinity values of c(.25) are 6.507, 6.421, 6.453, 6.464, 6.466 for D = 1..5. Only D = 1->2 falls; from D = 2 the increments (+0.032, +0.0106, +0.0026) shrink by about 0.3 per step. Extrapolated limit 6.468 +- 0.003, consistent with the additive extrapolation 6.47 +- 0.01 of diag_path_tight.md. At q = 3 depth does not matter.
