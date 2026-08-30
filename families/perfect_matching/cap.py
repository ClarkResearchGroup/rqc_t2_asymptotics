"""Promoted to `shared/budget.py`; this module is a shim.

The in-process 120s cap now lives in `shared/budget.py` -- it was needed by a
second family, and `CONVENTIONS.md` section 9 forbids duplicated
infrastructure. Every name below is re-exported so existing call sites in this
family keep working unchanged.

New code should `from shared import budget` directly. The shared version adds
`predict_bytes` / `dense_bytes` / `memory_ceiling`, which the time cap
structurally cannot cover -- a memory ceiling reported as a time limit has
already misled this project twice.
"""
from shared.budget import *  # noqa: F401,F403 -- promoted to shared/budget.py
from shared.budget import (  # noqa: F401 -- explicit for the six PM call sites
    CapExceeded, hard_cap, clear_cap, capped, remaining, predict, check,
)
