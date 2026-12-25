# Optimizations — random regular graphs

*Short. Current. A summary of what was done and why it works — not a record of
how it was arrived at. That belongs in `working_notes.md`.*

- `ensemble.py` caches each accepted instance's edge list, full adjacency
  spectrum and sampler-attempt count under `(n, d, seed)` (`_CACHE`), so
  `edges`, `layers` and `instance_info` — each called repeatedly by the test
  suite and any downstream sweep — pay the rejection-sampling loop (and the
  dense `eigvalsh`) at most once per instance rather than once per call.
- `DEFAULT_D`/`DEFAULT_SEED` are resolved inside the function bodies of
  `edges`/`layers`/`instance_info`, not bound as literal parameter defaults,
  so an external driver with no seed argument of its own (e.g.
  `families/graphs/lps/rank_r_sweep_local.py`, which calls a family's
  `layers(n)` with only `n`) can still select an instance by assigning to the
  module attribute before calling. No driver-side code change was needed for
  this family's own runs.

Profiling measurements are at the end of `working_notes.md`, under
"Profiling notes".
