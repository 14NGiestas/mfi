#!/usr/bin/env python3
"""Check that every routine registered in the MFI modules is documented.

The COLLECT lists in src/f77/{blas,lapack}.fpp and src/mfi/{blas,lapack}.fpp
are the source of truth for what MFI exposes; docs/COVERAGE.md must mention
every one of them (as :+1: or f77).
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

entry_re = re.compile(r"\('\?([a-z0-9_]+)'")


def registered():
    names = set()
    for src in SOURCES:
        text = src.read_text()
        collect = text.split("COLLECT", 1)
        if len(collect) < 2:
            continue
        names.update(entry_re.findall(collect[1]))
    return names


name_re = re.compile(r"[a-z0-9_]+")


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


def main():
    if not DOCS.exists():
        print(f"missing {DOCS}", file=sys.stderr)
        return 1
    missing = sorted(registered() - documented())
    if missing:
        print("undocumented routines in docs/COVERAGE.md:", file=sys.stderr)
        for name in missing:
            print(f"  ?{name}", file=sys.stderr)
        return 1
    print(f"docs coverage check OK ({len(registered())} registered routines)")
    return 0


if __name__ == "__main__":
    sys.exit(main())
