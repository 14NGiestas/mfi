#!/usr/bin/env python3
"""Check that the coverage documentation is consistent with the sources.

The COLLECT lists in src/f77/{blas,lapack}.fpp and src/mfi/{blas,lapack}.fpp
are the source of truth for what MFI exposes; docs/COVERAGE.md must mention
every one of them (as :+1: or f77).

It also derives the LAPACK coverage counts from docs/COVERAGE.md and the
vendored Reference-LAPACK listing (ci/lapack_src.txt), and checks that
docs/ROADMAP.md's summary line matches and that its "missing" tables do not
list routines that are already covered.

Usage: ci/check_docs.py [--fix]   (--fix rewrites docs/ROADMAP.md)
"""
import re
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parent.parent
SOURCES = [
    ROOT / "src/f77/blas.fpp",
    ROOT / "src/f77/lapack.fpp",
    ROOT / "src/mfi/blas.fpp",
    ROOT / "src/mfi/lapack.fpp",
]
DOCS = ROOT / "docs/COVERAGE.md"
ROADMAP = ROOT / "docs/ROADMAP.md"
LAPACK_LIST = ROOT / "ci/lapack_src.txt"

entry_re = re.compile(r"\('\?([a-z0-9_]+)'")
# Provided by the BLAS extensions module rather than a COLLECT list.
EXTENSIONS = {"dsdot", "sdsdot", "iamax", "iamin"}
name_re = re.compile(r"[a-z0-9_]+")
summary_re = re.compile(
    r"\*\*Summary:\*\* 697 LAPACK base routines · (\d+) covered by MFI · "
    r"(\d+) missing · (\d+) of the missing are auxiliary helpers"
)


def registered():
    names = set()
    for src in SOURCES:
        text = src.read_text()
        collect = text.split("COLLECT", 1)
        if len(collect) < 2:
            continue
        names.update(entry_re.findall(collect[1]))
    return names


def documented():
    """Routine names from the name column of :+1:/f77 rows (and mfi_ rows)."""
    names = set()
    for line in DOCS.read_text().splitlines():
        cells = [cell.strip() for cell in line.strip().strip("|").split("|")]
        if not cells:
            continue
        if cells[0] in (":+1:", "f77"):
            for cell in cells[1:]:
                if name_re.fullmatch(cell):
                    names.add(cell)
                    break
        elif cells[0].startswith("mfi_"):
            names.add(cells[0][4:])
    return names


def lapack_base_names():
    names = set()
    for line in LAPACK_LIST.read_text().splitlines():
        line = line.strip()
        if not line or line.startswith("#"):
            continue
        base = line.rsplit(".", 1)[0]
        if len(base) > 1 and base[0] in "sdcz":
            base = base[1:]
        names.add(base)
    return names


def coverage_counts():
    # Only the LAPACK table counts towards LAPACK coverage.
    lapack_section = DOCS.read_text().split("## LAPACK", 1)[1]
    doc = set()
    for line in lapack_section.splitlines():
        cells = [cell.strip() for cell in line.strip().strip("|").split("|")]
        if not cells:
            continue
        if cells[0] in (":+1:", "f77"):
            for cell in cells[1:]:
                if name_re.fullmatch(cell):
                    doc.add(cell)
                    break
        elif cells[0].startswith("mfi_"):
            doc.add(cells[0][4:])
    base = lapack_base_names()
    covered = base & doc
    missing = base - doc
    auxiliary = {name for name in missing if name.startswith(("la", "ila", "xe", "ipa", "dis"))}
    return covered, missing, auxiliary


def check_roadmap(fix):
    covered, missing, auxiliary = coverage_counts()
    text = ROADMAP.read_text()
    errors = []

    expected = (
        f"**Summary:** 697 LAPACK base routines · {len(covered)} covered by MFI · "
        f"{len(missing)} missing · {len(auxiliary)} of the missing are auxiliary helpers"
    )
    match = summary_re.search(text)
    if match is None:
        errors.append("roadmap summary line not found")
    elif match.group(0) != expected:
        errors.append(f"roadmap summary is stale:\n  found:    {match.group(0)}\n  expected: {expected}")
        text = text.replace(match.group(0), expected, 1) if fix else text

    lines = text.split("\n")
    in_missing = False
    for i, line in enumerate(lines):
        if line.startswith("## "):
            in_missing = line.startswith(
                ("## Missing driver routines", "## Notable other computational routines")
            )
        if not in_missing or not line.startswith("|") or "?" not in line:
            continue
        stale = [tok for tok in re.findall(r"\?([a-z0-9_]+)", line) if tok in covered]
        if stale:
            errors.append(f"roadmap lists covered routines as missing: {', '.join('?' + s for s in stale)}")
            if fix:
                kept = [tok for tok in re.findall(r"\?[a-z0-9_]+", line) if tok[1:] not in covered]
                cells = [c.strip() for c in line.strip().strip("|").split("|")]
                lines[i] = f"| {cells[0]} | " + (", ".join(kept) if kept else "(none)") + " |"
    if fix:
        ROADMAP.write_text("\n".join(lines))
    return errors


def main():
    fix = "--fix" in sys.argv[1:]
    failed = False

    if not DOCS.exists():
        print(f"missing {DOCS}", file=sys.stderr)
        return 1
    missing = sorted(registered() - documented())
    if missing:
        failed = True
        print("undocumented routines in docs/COVERAGE.md:", file=sys.stderr)
        for name in missing:
            print(f"  ?{name}", file=sys.stderr)
    else:
        overclaimed = sorted(documented() - registered() - EXTENSIONS)
        if overclaimed:
            failed = True
            print("routines documented in docs/COVERAGE.md but not registered:", file=sys.stderr)
            for name in overclaimed:
                print(f"  ?{name}", file=sys.stderr)
        else:
            print(f"docs coverage check OK ({len(registered())} registered routines)")

    if ROADMAP.exists() and LAPACK_LIST.exists():
        errors = check_roadmap(fix)
        for error in errors:
            failed = True
            print(error, file=sys.stderr)
        if not errors:
            print("roadmap check OK")
        elif fix:
            print("roadmap updated by --fix")

    return 1 if failed and not fix else 0


if __name__ == "__main__":
    sys.exit(main())
