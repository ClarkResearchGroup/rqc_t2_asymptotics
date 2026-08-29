# Working record

Messy tier. Append-only. Not a deliverable, not maintained, never tidied.

- `TASKS.md` — the shared task list. Manager owns it; agents read it and report
  back, but do not silently rewrite it.
- `<role>/log.md` — append-only session log for that role. Timestamped entries,
  raw. Dead ends belong here precisely because they're dead ends: the next
  invocation shouldn't re-walk them.
- `<role>/notes.md` — carryover between invocations of a short-lived role.
  Short-lived agents don't persist, so this file is the role's memory. Every
  spawn reads it first.

Rules:
- Never delete or rewrite history here. Correct by appending.
- Nothing in `_agents/` is authoritative. When something here becomes settled,
  promote it into a living document (see the root `README.md`) and leave the
  raw record in place.
- Conversely, never put narrative-of-how-we-got-here into a living document.
  That's what this folder is for.
