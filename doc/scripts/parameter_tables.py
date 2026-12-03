#!/usr/bin/env python3
#
# Pre-render helper for the OpenLB user guide.
#
# Generates the parameter tables of the example pages. A page asks for a table
# by including it with a project absolute path next to its mirror in
# doc/examples/ (see link_examples.sh), e.g. in
# examples/laminar/cavity2d/cavity2d.qmd:
#
#     {{< include /examples/laminar/cavity2d/_ParameterTable.qmd >}}
#
# For every such include, this script generates the table of the program of
# the example with script/doctables/generateTable.py and writes it to exactly
# that path, doc/examples/laminar/cavity2d/_ParameterTable.qmd. The program is
#
#   * for _ParameterTable.qmd, the .cpp in the directory of the include,
#   * for _ParameterTable<Suffix>.qmd, the .cpp in the subdirectory whose path
#     gives the suffix, each component with a capital first letter, e.g.
#     _ParameterTableEoc.qmd for eoc/ and _ParameterTableEulerLagrangeNonSphericals.qmd
#     for eulerLagrange/nonSphericals/, for a page that documents several programs.
#
# The tables only exist in the mirror, which is listed in .gitignore, so they
# are never committed. The script is registered as a pre-render script in
# _quarto.yml and _quarto-book.yml after link_examples.sh and runs in
# `make prepare`: Quarto resolves the includes of all pages before it runs its
# pre-render scripts, so on a fresh checkout the tables have to be in place
# beforehand. It is idempotent and can also be run by hand. If a table cannot
# be generated, it exits with an error, so that the render stops with a message
# naming the page instead of a missing include.

import contextlib
import io
import os
import re
import sys
from pathlib import Path

doc_dir = Path(__file__).resolve().parent.parent
root_dir = doc_dir.parent
src_dir = root_dir / "examples"

# generateTable.py is imported once, rather than started for every table
sys.path.insert(0, str(root_dir / "script" / "doctables"))
import generateTable as generator

re_include = re.compile(r'\{\{<\s*include\s+(/examples/(\S+?)/(_ParameterTable(\w*)\.qmd))\s*>\}\}')


def log(msg):
    print(f"parameter_tables: {msg}", file=sys.stderr)


def find_program(example_dir, suffix):
    """Return the .cpp for the table with the given suffix, or an error message."""
    programs = []
    for program in sorted(example_dir.rglob("*.cpp")):
        parts = program.parent.relative_to(example_dir).parts
        if "".join(part[:1].upper() + part[1:] for part in parts) == suffix:
            programs.append(program)
    if len(programs) != 1:
        found = ", ".join(str(p.relative_to(root_dir)) for p in programs) or "none"
        return None, f"needs exactly one matching .cpp below {example_dir.relative_to(root_dir)}, found {found}"
    return programs[0], None


def main():
    # `make` runs this script in its prepare target before Quarto; the variable
    # tells the pre-render step of that same build not to run it again.
    if os.environ.get("OLB_DOC_PREPARED"):
        log("already run by make prepare")
        return
    failed = []
    unmapped = set()
    written = 0
    for page in sorted(src_dir.rglob("*.qmd")):
        for match in re_include.finditer(page.read_text(encoding="utf-8")):
            include, example, name, suffix = match.groups()
            where = page.relative_to(root_dir)
            program, error = find_program(src_dir / example, suffix)
            if error:
                failed.append(f"{where}: {name} {error}")
                continue
            table = doc_dir / include.lstrip("/")
            table.parent.mkdir(parents=True, exist_ok=True)
            table.unlink(missing_ok=True)   # no stale table if this one fails
            warnings = io.StringIO()
            try:
                with contextlib.redirect_stderr(warnings):
                    markdown = generator.generateTable(program)
            except Exception as err:
                markdown = None
                warnings.write(f"Error: {type(err).__name__}: {err}\n")
            if markdown is not None:
                table.write_text(markdown + "\n", encoding="utf-8")
            for line in warnings.getvalue().splitlines():
                # parameters without an entry are listed once at the end
                missing = re.match(r'Warning: (\S+) has no entry in parameterMap\.py', line)
                if missing:
                    unmapped.add(missing.group(1))
                else:
                    log(f"{where}: {line}")
            if markdown is None:
                failed.append(f"{where}: {name} could not be generated from {program.relative_to(root_dir)}")
                continue
            written += 1
    if unmapped:
        log(f"{len(unmapped)} parameters without an entry in parameterMap.py: {', '.join(sorted(unmapped))}")
    for message in failed:
        log(message)
    log(f"wrote {written} tables")
    sys.exit(1 if failed else 0)


if __name__ == "__main__":
    main()
