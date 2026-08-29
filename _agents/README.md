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

## The tier is a property of the file, not the folder

`_agents/` is not the only place working-record files live. Each family also has
a `families/<family>/working_notes.md` playing the same role, scoped to a family
instead of to a role — same append-only, timestamped, never-tidied discipline.

The two axes:
- `_agents/<role>/` — scoped by **who is writing**. Cross-family patterns, a
  role's memory between invocations.
- `families/<f>/working_notes.md` — scoped by **what it's about**. Detail that
  belongs next to the family's code and theory.

If a note is about one family, it goes in that family's working notes even
though that folder is otherwise living-tier. If it's a pattern you noticed
across families, it goes in your role folder.

Rules (they apply to every working-record file, wherever it sits):
- Never delete or rewrite history here. Correct by appending.
- Nothing in `_agents/` is authoritative. When something here becomes settled,
  promote it into a living document (see the root `README.md`) and leave the
  raw record in place.
- Conversely, never put narrative-of-how-we-got-here into a living document.
  That's what this folder is for.
