# Optimizations — LPS graphs

*Short. Current. A summary of what was done and why it works — not a record of
how it was arrived at. That belongs in `working_notes.md`.*

- A label's row is propagated on the orbits of its stabiliser (`lumped.py`),
  with the automorphism group built from the Cayley structure (`autgroup.py`).

Profiling measurements are at the end of `working_notes.md`, under
"Profiling notes".
