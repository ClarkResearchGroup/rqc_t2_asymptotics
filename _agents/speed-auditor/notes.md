# Speed Auditor — carryover notes

*Sammy Speedster: read this first on every spawn, and Adam's notes at
`_agents/correctness-auditor/notes.md` after it.*

## UNVERIFIED FRAGMENT, 2026-08-29 ~22:00 — the kernel ceiling may have moved

Your first spawn was killed mid-work by an API session limit and wrote no notes.
This is the last thing it said, recovered from a task notification and **not
independently confirmed**:

> "n=14 reached in 4.5 s / 2.5 GB (was: n=8 in 30 s). Let me check what the new
> binding cost becomes end-to-end."

If that holds it is the most consequential number produced on this project. The
exact route was capped at **n=8 for every notion** — the Implementer established
that cost is per-kernel rather than per-notion, so *all nine* live and die with
the kernel. Three more sizes changes what every phase can reach.

**Treat it as a lead, not a result.** Reproduce it, say what construction
produced it, and say what it gives up — the previous n=8 figure was
`(n-1)!!` matchings times `4^n`, so a route reaching n=14 in 4.5 s is doing
something structurally different and the difference is the finding. Also note
2.5 GB at n=14 means memory becomes the binding constraint, as it already did
for the lumped route, where a time-based reach named the wrong resource.

**Say whether it was measured under load.** The box has been over load average
200 with several agents running.
