# Catalogue

Index of the archive. The three `.tsv` tables are records with one row per result, open problem or folder; GitHub shows them as searchable tables. The two browse pages arrange the same records by dimension and by method.

| file | records | contents |
|---|---|---|
| [`results.tsv`](results.tsv) | 311 | every result of the unified paper |
| [`open_problems.tsv`](open_problems.tsv) | 70 | every open problem of the unified paper |
| [`folders.tsv`](folders.tsv) | 207 | every folder to depth two, and every deeper folder with a report |
| [`by-dimension.md`](by-dimension.md) | | results, open problems and folders of Sections 12–22, by dimension |
| [`by-method.md`](by-method.md) | | results, open problems and folders of Sections 1–11, by method |
| [`documents.md`](documents.md) | | all manuscripts with page counts |
| [`replay.md`](replay.md) | | commands that re-run the main checks |

Regenerate the tables, the browse pages and the folder cards (`code/`, `deepen/`, `explore/`, `notes/`, `subject/`) after a change to the paper or to a folder report:

```bash
python3 catalogue/build_catalogue.py
```

## Columns of `results.tsv`

| column | meaning |
|---|---|
| label | LaTeX label of the block in the unified paper, a stable key |
| block | block type and number, e.g. Theorem 6.23 |
| result | short name |
| statement | formula of the result (LaTeX) |
| scope | range of validity: dimensions, loop order, gauge algebra, verified range |
| origin | factors of the kernel the result comes from: word factor W_m, Kirchhoff factor U_hol, Pfaffian factor T_top, current factor J_lambda |
| status | status code, see [README](../README.md#status-codes) |
| dimension | spacetime dimension for Sections 12–22 |
| section, section title, part | position in the unified paper |
| page | page of the block in [`papers/unified/main.pdf`](../papers/unified/main.pdf) |

## Columns of `open_problems.tsv`

| column | meaning |
|---|---|
| id | OP-001 to OP-070, in section order |
| problem, statement | the open question |
| section, section title, dimension | where the problem sits in the unified paper |
| paper block | block of the unified paper that states the partial result |
| source | file and line where the problem was first recorded |

## Columns of `folders.tsv`

| column | meaning |
|---|---|
| folder | path from the repository root |
| title | first line of the folder's report, or a curated title |
| main document | the folder's report: `README.md`, `REPORT.md`, `VERIFY.md`, `REPORT.txt` or another upper-case `.md` file |
| files | number of tracked files in the folder and below |
| collection | subject group used in the browse pages |
| paper section | section of the unified paper that uses the folder |
