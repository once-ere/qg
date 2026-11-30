---
title: "PROJECT QuantumGravity, repository qg: Toward Quantum Gravity"
subtitle: "README: what the project is, its folders, its documents, and how to build and run them"
author: "Patrick Lee Nash, Ph.D. (PROJECT QuantumGravity)"
date: "29 November 2026"
---

# 1. What this project is

This repository holds a research project in theoretical physics. It studies one hypothesis:

> A field of fermions on space-time, called the **dark spinor**, can form pairs of total spin zero; the pairs can
> condense into a superfluid (a state in which a macroscopic number of pairs share one quantum state); and this
> superfluid, or the massive particles that appear when it forms, can be the dark matter or the dark energy of the
> universe, or both.

The words in this statement are defined in the documents of the project, each of which is complete in itself. In
brief, for a reader of this README only:

* **space-time** here is M31, the flat four-dimensional space-time with three space directions and one time
  direction, built from the algebra of the complexified quaternions (the documents define it in full);
* a **fermion** is a particle that obeys the Pauli exclusion principle; its quantum field is built from operators that
  anticommute (Grassmann-valued operators);
* a **gauge group** is a group of transformations that may be chosen independently at every point of space-time;
  requiring that the laws of physics do not change under it forces the existence of **gauge bosons** (force
  carriers);
* the gauge boson that attracts the two dark spinors of a pair is called the **zeugon**, from the Greek word
  zeugos, "a yoked pair".

The work is organized as items [1] to [8] of the author's task (the task record of the project states each item in
full): the dark spinor; its gauge group, the product of a compact group named cg and a non-compact group named ncg that
contains the Poincare group; a self-interaction named Vds with spontaneous symmetry breaking; the pairing and the
condensation of the dark spinor computed by three methods (Cornwall-Jackiw-Tomboulis, Hubbard-Stratonovich,
Kohn-Sham); the effective Lagrangians and the effective potential of the superfluid; the coupling to gravitation
after E. A. Lord's gauge theory of gravitation (1971); the identifications of dark matter and dark energy; and the
research article "Toward Quantum Gravity" for Physical Review D.

# 2. Folders

| folder | what it holds |
|:--|:----------|
| `provenance/` | the task record (every decision, deviation and error, with times) and, later, the MASTER provenance of the symbols with its registry |
| `supplements/` | the supplementary documents, each complete in itself |
| `paper/` | the research article, the cover letter and the submission information |
| `code/rust/` | the exact programs, in the Rust language (standard library only) |
| `code/python/` | the independent checks, in Python 3 (standard library only) |
| `code/wolfram/` | the checks in the Wolfram Language, run with WolframScript on the author's computer |
| `code/scripts/` | the scripts that build the documents |
| `data/`, `reports/`, `figures/` | the outputs of the programs: named values, reports with their verdicts, figures |

Every document exists in three formats: Markdown (`.md`), LaTeX (`.tex`) and PDF (`.pdf`). Where a file `NAME.src.md`
exists, it is the source: `NAME.md` is assembled from it by replacing each placeholder by the output of a program,
so that no computed number is typed by hand.

# 3. Documents

| document | files | state |
|:--|:--|:--|
| README | `README.md`, `.tex`, `.pdf` | this file |
| Task record | `provenance/P0_task_record.md`, `.tex`, `.pdf` | started 29 November 2026 |
| S1: The gauge group cg x ncg of the dark spinor, and its breaking | `supplements/S1_gauge_group.md`, `.tex`, `.pdf` | 29 November 2026; programs `code/rust/qg_group`, `code/python/check_group.py`, `code/wolfram/check_group.wls`; reports `reports/group_*.txt`; values `data/group.tsv` |
| S2: Lord's gauge theory of gravitation, read and understood | `supplements/S2_lord.md`, `.tex`, `.pdf` | 29 November 2026; programs `code/rust/qg_lord`, `code/python/check_lord.py`, `code/wolfram/check_lord.wls`; reports `reports/lord_*.txt` |
| S3: The field theory of the dark spinor, the potential Vds, and the first breaking | `supplements/S3_field_theory.md`, `.tex`, `.pdf` | 29 November 2026; programs `code/rust/qg_vds`, `code/python/check_vds.py`, `code/wolfram/check_vds.wls`; reports `reports/vds_*.txt`; values `data/vds.tsv`; figures `figures/vds_axes`, `figures/vds_contour` |
| Article "Toward Quantum Gravity" (REVTeX 4.2), cover letter, submission information | `paper/toward_quantum_gravity.*`, `paper/cover_letter.*`, `paper/submission_information.*` | 30 November 2026 |
| S4: The spin-zero superfluid of dark spinors (HS, CJT, KS): ground state, gap, effective Lagrangians, second breaking, the bound pair | `supplements/S4_superfluid.md`, `.tex`, `.pdf` | 30 November 2026; programs `code/rust/qg_superfluid`, `code/python/check_superfluid.py`, `code/wolfram/check_superfluid.wls`; reports `reports/superfluid_*.txt`; values `data/superfluid*.tsv`; figures `figures/superfluid_*` (including the evolution `figures/superfluid_quench`) |
| S5: An estimate of the cosmological constant (zero-point energy plus condensation energy) | `supplements/S5_cosmological_constant.md`, `.tex`, `.pdf` | 30 November 2026; programs `code/rust/qg_lambda`, `code/python/check_lambda.py`, `code/wolfram/check_lambda.wls`; reports `reports/lambda_*.txt`; values `data/lambda.tsv`; figure `figures/lambda_cutoff` |

The list grows with every delivery; the task record says what each delivery holds.

# 4. How to build the documents

Needed: Python 3.9 or later (standard library only), pandoc 3.x, and XeLaTeX (TeX Live 2023 or later) with the
REVTeX 4.2 class for the article. From the top folder of the repository:

```text
python3 code/scripts/build_doc.py README provenance/P0_task_record
python3 code/scripts/build_doc.py --all
```

The script assembles each `.md`, converts it to `.tex` with pandoc, typesets the `.pdf` with XeLaTeX, and stops with an
error if the log reports an error, a line that runs into the margin, an undefined reference or a missing character.

# 5. How to run the programs

Each program is described, with the command that compiles and runs it, in the document that uses its results and in
the task record. The Rust programs need Cargo (Rust 1.70 or later); the Python checks need Python 3.9 or later; the
Wolfram Language checks need WolframScript 14 or later.

# 6. License

GNU General Public License, version 3 (the file `LICENSE`).
