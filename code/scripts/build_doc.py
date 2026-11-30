#!/usr/bin/env python3
"""build_doc.py: build the three formats (.md, .tex, .pdf) of a document of PROJECT QuantumGravity (folder qg).

WHAT IT DOES, for each document named on the command line:
  1. ASSEMBLE.  If DOC.src.md exists, DOC.md is made from it: every placeholder is replaced by what it names.
       {{report: FILE}}             the whole text of a program report, printed verbatim;
       {{include: FILE}}            a piece of Markdown that a program wrote (a table, for example);
       {{value: FILE : KEY}}        one named value from a file of lines "KEY<TAB>VALUE" that a program wrote
                                    (a number, or a matrix in the notation of LaTeX); may stand inside a line;
       {{symbols: KINDS}}           the table of the symbols of the document: the rows of the registry of the
                                    symbols, provenance/symbols_qg.csv, whose column "files" names the document
                                    being built and whose kind is one of KINDS (a list separated by commas, such
                                    as "symbol, index, operation, suffix" or "name, check, source"); with KINDS
                                    = "all", every row of the registry, with the documents that use it.
     FILE is relative to the top folder of the repository. A number or a matrix that a program computed is therefore never typed by
     hand into a document. A placeholder that cannot be resolved stops the build with an error.
     If DOC.src.md does not exist, DOC.md is itself the source and is left as it is.
  2. CONVERT.   pandoc turns DOC.md into the standalone LaTeX file DOC.tex.
  3. TYPESET.   XeLaTeX turns DOC.tex into DOC.pdf (run until the table of contents no longer changes).
  4. CHECK.     The log of XeLaTeX is read: any error, any overfull box (a line or a formula that sticks out into
                the margin), any undefined reference and any character missing from the fonts stops the build.
  5. CLEAN.     The by-products of XeLaTeX (.aux, .log, .toc, .out) are removed; .md, .tex and .pdf remain.

HOW TO RUN (from the top folder of the repository):
    python3 code/scripts/build_doc.py provenance/P0_task_record supplements/S1_manifold_M31
    python3 code/scripts/build_doc.py --all        (every document: each *.src.md, and README)
A document is named by its path without extension. Needed: pandoc (3.x) and XeLaTeX (TeX Live 2023 or later) with
the packages fvextra, longtable, booktabs, fancyhdr, geometry; Python 3.9 or later (standard library only).
The exit status is 0 only if every document was built and passed the checks.
"""
import os
import re
import shutil
import subprocess
import sys

ROOT = os.path.abspath(os.path.join(os.path.dirname(__file__), "..", ".."))   # the top folder of the repository qg
SCRIPTS = os.path.join(ROOT, "code", "scripts")
PLACEHOLDER = re.compile(r"\{\{\s*(report|include|value|symbols)\s*:\s*(.*?)\s*\}\}")
REGISTRY = os.path.join(ROOT, "provenance", "symbols_qg.csv")
KINDS = ("symbol", "index", "operation", "suffix", "name", "tool", "check", "entry", "source")
PRD_ARTICLE = "paper/toward_quantum_gravity"
# How a table of symbols names the documents of this repository (never by file name or label: rule R6).
DOC_NAMES = {"README": "README", PRD_ARTICLE: "research article",
             "provenance/P0_task_record": "task record",
             "provenance/P1_master_symbols": "MASTER provenance of the symbols"}
CURRENT = {"doc": None, "tables": True}   # the document being assembled (a path relative to the repository, no extension)


class BuildError(Exception):
    """A document could not be built, or failed a check."""


def read(path):
    with open(path, encoding="utf-8") as f:
        return f.read()


def load_values(path, cache={}):
    """The named values of a file of lines KEY<TAB>VALUE, as a dictionary (each file is read once)."""
    if path not in cache:
        table = {}
        for n, line in enumerate(read(path).splitlines(), 1):
            if not line.strip():
                continue
            if "\t" not in line:
                raise BuildError(f"{path}, line {n}: no tab between key and value")
            key, val = line.split("\t", 1)
            if key in table:
                raise BuildError(f"{path}: the key {key} occurs twice")
            table[key] = val
        cache[path] = table
    return cache[path]


def registry_rows():
    """The rows of the registry of the symbols, as dictionaries, in the order of the file."""
    import csv
    with open(REGISTRY, encoding="utf-8", newline="") as f:
        return list(csv.DictReader(f))


def symbols_block(doc, spec):
    """The table that the placeholder {{symbols: spec}} prints in the document doc, between two markers."""
    rows = registry_rows()
    if spec.strip() == "all":
        sel = rows
    else:
        kinds = [k.strip() for k in spec.split(",") if k.strip()]
        bad = [k for k in kinds if k not in KINDS]
        if bad or not kinds:
            raise BuildError(f"placeholder {{{{symbols: {spec}}}}}: unknown kind {', '.join(bad) or '(none)'}")
        sel = [r for r in rows if r["kind"] in kinds and doc in [d.strip() for d in r["files"].split(";")]]
    cell = lambda t: t.replace("|", "\\|").strip()
    if spec.strip() == "all":
        lines = ["| No. | Symbol | Meaning | Definition; source | Used in |", "|--|------|----------|------------------|------|"]
        for r in sel:
            used = "; ".join(DOC_NAMES.get(d.strip(), d.strip()) for d in r["files"].split(";") if d.strip())
            lines.append(f"| {r['id']} | {cell(r['symbol'])} | {cell(r['meaning'])} | {cell(r['definition'])}; "
                         f"source: {cell(r['source'])} | {used} |")
    else:
        head = "Name" if all(r["kind"] in ("name", "tool", "check", "entry", "source") for r in sel) and sel else "Symbol"
        lines = [f"| {head} | Meaning | Definition |", "|------|----------|------------------|"]
        for r in sel:
            lines.append(f"| {cell(r['symbol'])} | {cell(r['meaning'])} | {cell(r['definition'])} |")
    if len(lines) == 2:
        raise BuildError(f"placeholder {{{{symbols: {spec}}}}} in {doc}: no row of the registry names this document")
    return f"<!-- symbols: begin {spec.strip()} -->\n" + "\n".join(lines) + "\n<!-- symbols: end -->"


def resolve(match):
    """The text that replaces one placeholder."""
    kind, arg = match.group(1), match.group(2)
    if kind == "symbols":
        if CURRENT["doc"] is None:
            raise BuildError(f"placeholder {match.group(0)}: no document is being assembled")
        if not CURRENT["tables"]:      # for check_symbols.py --update-files: the tables are not yet known
            return f"<!-- symbols: begin {arg.strip()} -->\n\n<!-- symbols: end -->"
        return symbols_block(CURRENT["doc"], arg)
    if kind == "value":
        if ":" not in arg:
            raise BuildError(f"placeholder {match.group(0)}: write {{{{value: FILE : KEY}}}}")
        fname, key = [s.strip() for s in arg.rsplit(":", 1)]
        table = load_values(os.path.join(ROOT, fname))
        if key not in table:
            raise BuildError(f"placeholder {match.group(0)}: no key {key} in {fname}")
        return table[key]
    path = os.path.join(ROOT, arg)
    if not os.path.isfile(path):
        raise BuildError(f"placeholder {match.group(0)}: no file {arg}")
    text = read(path).rstrip("\n")
    if kind == "report":
        if "```" in text:
            raise BuildError(f"{arg} contains ``` and cannot be printed in a code block")
        return "```text\n" + text + "\n```"
    return text


def assemble_text(doc, tables=True):
    """The text that DOC.src.md assembles to now (doc is a path without extension, absolute or relative to the repository).
    With tables=False the tables of symbols are left empty (they are made from the column files of the registry,
    which check_symbols.py --update-files computes from this text)."""
    src = os.path.join(ROOT, doc) + ".src.md"
    text = read(src)
    CURRENT["doc"] = os.path.relpath(os.path.join(ROOT, doc), ROOT)
    CURRENT["tables"] = tables
    try:
        # a function is passed to re.sub, so that backslashes of LaTeX in the replacement are kept as they are
        out = PLACEHOLDER.sub(resolve, text)
    finally:
        CURRENT["doc"] = None
        CURRENT["tables"] = True
    # a placeholder of the source that the pattern did not recognize (a misspelt kind, for example); the text that
    # the placeholders put in (LaTeX in a listing may hold two braces) is not searched
    left = re.search(r"\{\{\s*[A-Za-z]+\s*:.*?\}\}", PLACEHOLDER.sub("", text))
    if left:
        raise BuildError(f"{src}: unresolved placeholder {left.group(0)}")
    return out


def assemble(doc):
    """Step 1: DOC.src.md -> DOC.md. Returns True if a source with placeholders existed."""
    src = doc + ".src.md"
    if not os.path.isfile(src):
        if not os.path.isfile(doc + ".md"):
            raise BuildError(f"neither {src} nor {doc}.md exists")
        return False
    out = assemble_text(doc)
    with open(doc + ".md", "w", encoding="utf-8") as f:
        f.write(out)
    return True


def run(cmd, cwd):
    """Runs a command; returns (exit status, combined output)."""
    p = subprocess.run(cmd, cwd=cwd, stdout=subprocess.PIPE, stderr=subprocess.STDOUT)
    return p.returncode, p.stdout.decode("utf-8", errors="replace")


def convert(doc):
    """Step 2: DOC.md -> DOC.tex with pandoc."""
    name = os.path.relpath(doc, ROOT)
    cmd = [
        "pandoc", doc + ".md", "--standalone",
        "--from", "markdown+tex_math_dollars+pipe_tables+smart+yaml_metadata_block",
        "--to", "latex", "--output", doc + ".tex",
        "--lua-filter", os.path.join(SCRIPTS, "doc_filter.lua"),
    ]
    if name == PRD_ARTICLE:
        cmd += ["--template", os.path.join(SCRIPTS, "prd_article.tex")]
    else:
        if name != "paper/cover_letter":
            cmd += ["--toc", "--toc-depth=2"]
        cmd += [
            "-V", "documentclass=article", "-V", "fontsize=10pt",
            "-V", "colorlinks=true", "-V", "linkcolor=black", "-V", "urlcolor=blue", "-V", "toccolor=black",
            "--include-in-header", os.path.join(SCRIPTS, "doc_header.tex"),
        ]
    status, out = run(cmd, ROOT)
    if status != 0:
        raise BuildError(f"pandoc failed for {doc}.md:\n{out}")


def log_problems(log):
    """Step 4: the problems that the log of XeLaTeX reports, as a list of lines."""
    bad = []
    lines = log.splitlines()
    for i, line in enumerate(lines):
        if line.startswith("!"):
            bad.append("error: " + " ".join(lines[i:i + 3]))
        elif line.startswith("Overfull"):
            bad.append(line + " | " + (lines[i + 1][:90] if i + 1 < len(lines) else ""))
        elif "Missing character" in line:
            bad.append(line)
        elif "undefined" in line and ("Reference" in line or "Citation" in line or "references" in line):
            bad.append(line)
    return bad


def typeset(doc):
    """Steps 3 to 5: DOC.tex -> DOC.pdf with XeLaTeX, the check of its log, and the cleaning."""
    folder, base = os.path.split(doc)
    for attempt in range(4):
        status, out = run(["xelatex", "-interaction=nonstopmode", "-halt-on-error", base + ".tex"], folder)
        log = read(os.path.join(folder, base + ".log")) if os.path.isfile(os.path.join(folder, base + ".log")) else out
        if status != 0:
            raise BuildError(f"XeLaTeX failed for {doc}.tex:\n" + "\n".join(log_problems(log)[:20]))
        if "Rerun to get" not in log and "Label(s) may have changed" not in log and attempt >= 1:
            break
    problems = log_problems(log)
    pages = re.search(r"Output written on .*?\((\d+) pages?", log)
    byproducts = (".aux", ".log", ".toc", ".out", ".xdv")
    if os.path.relpath(doc, ROOT) == PRD_ARTICLE:
        byproducts += ("Notes.bib",)
    for ext in byproducts:
        try:
            os.remove(os.path.join(folder, base + ext))
        except FileNotFoundError:
            pass
    if problems:
        raise BuildError(f"{doc}.pdf: {len(problems)} layout problem(s):\n  " + "\n  ".join(problems[:40]))
    return int(pages.group(1)) if pages else 0


def passed_over(folder):
    """True for a folder below the repository whose path inside the repository has a part named target (the builds of Rust) or beginning
    with a dot (a hidden folder): it is passed over, with everything in it."""
    rel = os.path.relpath(folder, ROOT)
    return rel != "." and any(p == "target" or p.startswith(".") for p in rel.split(os.sep))


def all_documents():
    """Every document of the top folder of the repository: README and each file *.src.md, as paths without extension, the folders in
    the order of their paths and the files of a folder in the order of their names."""
    docs = ["README"]
    for folder, _dirs, files in sorted(os.walk(ROOT)):
        if passed_over(folder):
            continue
        for name in sorted(files):
            if name.endswith(".src.md"):
                d = os.path.relpath(os.path.join(folder, name[:-len(".src.md")]), ROOT)
                if d not in docs:
                    docs.append(d)
    return docs


def main(argv):
    if not argv or argv[0] in ("-h", "--help"):
        print(__doc__)
        return 0
    for tool in ("pandoc", "xelatex"):
        if shutil.which(tool) is None:
            print(f"build_doc: the program {tool} is not installed")
            return 1
    names = all_documents() if argv[0] == "--all" else argv
    failed = 0
    for name in names:
        doc = os.path.join(ROOT, re.sub(r"(\.src)?\.md$", "", name))
        try:
            assembled = assemble(doc)
            convert(doc)
            pages = typeset(doc)
            how = "assembled from .src.md" if assembled else ".md is the source"
            print(f"[doc] {name}: .md ({how}), .tex, .pdf ({pages} pages); no error, no overfull box, "
                  "no undefined reference, no missing character")
        except BuildError as err:
            failed += 1
            print(f"[doc] {name}: FAILED\n{err}")
    print(f"[doc] {len(names) - failed} of {len(names)} document(s) built")
    return 1 if failed else 0


if __name__ == "__main__":
    sys.exit(main(sys.argv[1:]))
