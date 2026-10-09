# Overnight run 2026-10-07

Per-point cap 1200 s; a ladder stops at its first over-cap or failed point.
Status of every point: `results/overnight_2026-10-07/ledger.jsonl`; logs in
`results/overnight_2026-10-07/logs/`. After all runners exit,
`retry_after.sh` reruns failed ladders once (not over-cap ones).

| Job file | Question | Read |
|---|---|---|
| `jobs_brick_open.json` | Does the +0.32 / ln n drift in open-brickwork anticoncentration persist (would break C·log(n/ε))? Which relative_weak extrapolation holds? q=2 to n=1536, q=3 to 256. | `results/overnight_2026-10-07/brick_open/q{q}_n{n}.json`: `resid_anti_vs_constant_form`, `resid_leader_vs_paper_entangled_boundaries`; accuracy `rtol_check_max_dT_*` (ignore `err_bar` above n≈500) |
| `jobs_complete.json` | Does the same-sign exclusion margin cross zero (complete, relative notion)? n=256..500; float64 refuses n≥501. | `families/graphs/complete/results/margin_same_q2_n{n}.json`: `exclusion_margin_nats`, `runner_up_h` |
| `jobs_star.json` | Star strong rows: does measured/derived → 1? `full` = exact row max, `subset` = lower bound with argmax recorded, `bstar` = single row ASSUMED argmax above n=40. | `families/graphs/star/results/strong_reach/n{N}_{mode}_q2.json`: `rel_ratio@ε`, `add_form_over_exact@ε` |
| `jobs_pm.json` | PM same-sign identification n=88, 96, 104 (memory ~3, 4.5, 6.5 GiB). | `results/overnight_2026-10-07/pm/phase13_n{n}.json` — merge by hand into `reference/phase13.json` before `crosssector.py` sees it |
| `jobs_kernel.json` | Runs the new numba kernel (ad7e5cb) brings in reach: random_regular rank-8 n=22 (3 seeds) and n=24 (seed 0); cycle rank-8 n=22, 24; exact cycle n=18, path n=16. | `results/overnight_2026-10-07/{rr,cycle_rank8,exact}/` |

Reads before launch (probe runs, not yet the overnight data):
- brick/open, ε=1e-2, all-zeros label: residual 0.771, 0.865, 0.911, 0.930 at
  n=256, 512, 1024, 1536 — drift slowing to ~0.05 / ln n.
- complete margin: 0.014335 (n=256), 0.008392 (n=320); steeper than 5.4/n,
  linear extrapolation crosses zero near n≈410.
- star relative_strong ratio (bstar route, assumed argmax): 0.924 (40),
  0.942 (64), 0.966 (128), 0.988 (448), 0.989 (480).

Uncommitted code changes made for these jobs (CLI/output options only unless
noted): new `brickwork/open_boundary/tn_point.py`, `graphs/complete/margin_point.py`,
`graphs/star/strong_reach.py`; `brickwork/tn.py` (log-domain `stationary` for
n·ln q ≥ 700); `complete/reach.py` (`runner_up_h`); `--outdir`/`--n`/`--sector`
options in `random_regular/rank8_maxsite.py`, `lps/rank_r_sweep_local.py`,
`hypercube/exact_addstrong.py`, `path/exact_addstrong_check.py`; env-var
output/cap in `perfect_matching/phase13.py`.
