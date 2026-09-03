# Optimizations — incomplete d-ary trees

*Short. Current. A summary of what was done and why it works — not a record of
how it was arrived at. That belongs in `working_notes.md`.*

- `ensemble._build` computes the edge list, per-vertex children/parent maps,
  degree count, BFS depths and diameter directly from one BFS-fill pass plus
  two more BFS passes (depth from root, two-pass diameter) — all `O(n)`,
  never `2^n`. `edges`/`layers`/`instance_info` each call `_build` fresh
  (no cache): unlike `random_regular`'s seeded rejection sampler, this
  construction is a single deterministic `O(n)` pass with no retry loop, so
  there is nothing expensive to cache — re-running it per call costs
  nothing measurable relative to the `2^n`-scale downstream routes that
  consume its output.
- `USE_NUMBA` (`shared/kernels.py`) applies to this family automatically:
  `LAYER_RULE = 'edge_averaged'` with single-edge gate sets and a uniform
  mixture is exactly the fast path's guard condition
  (`_uniform_single_edge_layer`) — no family-specific change needed to
  benefit from it.

Nothing else measured yet — this file is a stub until a speed audit is run
on this family specifically.
