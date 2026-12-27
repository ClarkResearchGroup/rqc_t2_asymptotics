# summary_table

Leading-order second-moment convergence depths for ten random circuit families
and eight measures, in gates per site at q = 2.

- [TABLE.md](TABLE.md): the table, with its legend.
- [STATUS.md](STATUS.md): whether each entry is proved, derived, numerical or an
  estimate, and what it rests on.
- [table_data.json](table_data.json): value, source, status and basis of each
  entry.
- [generate_table.py](generate_table.py): holds the constants and writes all of
  the above and `table.tex`. Edit this file, not its outputs.
- [summary_table.tex](summary_table.tex): the same table as a one-page PDF.

From the repository root (the generator needs `sympy`):

    python summary_table/generate_table.py
    tectonic summary_table/summary_table.tex

The generator also rewrites the shorter table in the main README.
