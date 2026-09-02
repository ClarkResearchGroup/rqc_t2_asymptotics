# Optimizations — Cayley graphs

*Short. Current. A summary of what was done and why it works — not a record of
how it was arrived at. That belongs in `working_notes.md`.*

- `ensemble.py`'s group-closure is cached per `(m, instance)` (`_CACHE`), so
  `edges`, `layers` and `automorphism_generators` — each called repeatedly by
  the test suite and any downstream sweep — pay the BFS closure at most once
  per instance rather than once per call.
- The automorphism-normalizer search brute-forces conjugation over `G`
  directly (`|G| <= 120` on every instance in numerical reach), rather than
  computing `Aut(S_m)` abstractly: `Aut(S_m) = Inn(S_m)` for every `m` this
  module reaches (`m <= 5`; the exceptional `m=6` outer-automorphism case is
  `n=720`, out of dense reach), so brute-force conjugation already finds
  everything `Aut(G, S)` has to offer, without a group-theory library
  dependency.
