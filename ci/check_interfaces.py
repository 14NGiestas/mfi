#!/usr/bin/env python3
"""Check the ergonomics of the MFI modern interfaces.

Scans every ``subroutine ${MFI_NAME}$(...)`` in src/mfi/**/*.fypp and flags:

  R1  an optional ``intent(out)`` dummy before an ``intent(in)``/``inout``
      dummy (forces keyword arguments for the later, usually more important,
      arguments),
  R2  a dummy named ``info`` that is not the last argument.

Known pre-existing violations are listed in ci/interface_baseline.txt
(one ``file:rule:argument`` per line, ``#`` comments allowed) so that CI only
fails on new ones. Remove entries from the baseline as they are fixed.
"""
import re
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parent.parent
BASELINE = ROOT / "ci/interface_baseline.txt"


def split_args(text):
    text = re.sub(r"\$\{[^}]*\}\$", "X", text)
    depth = 0
    current = ""
    args = []
    for ch in text:
        if ch == "(":
            depth += 1
        elif ch == ")":
            depth -= 1
        if ch == "," and depth == 0:
            args.append(current.strip())
            current = ""
        else:
            current += ch
    if current.strip():
        args.append(current.strip())
    return [a.split("=")[0].strip() for a in args if a.strip()]


def names(field):
    return [n.strip().split("(")[0] for n in field.split(",") if n.strip()]


def analyse(path):
    text = path.read_text()
    found = []
    for match in re.finditer(r"subroutine\s+\$\{MFI_NAME\}\$\s*\(", text):
        start = match.end() - 1
        depth = 0
        i = start
        while i < len(text):
            if text[i] == "(":
                depth += 1
            elif text[i] == ")":
                depth -= 1
                if depth == 0:
                    break
            i += 1
        args = split_args(text[start + 1:i])
        body = text[i:i + 6000]
        meta = {}  # name -> (optional, intent)

        def add(name, optional, intent):
            meta.setdefault(name, (False, None))
            opt, old = meta[name]
            meta[name] = (opt or optional, old or intent)

        for om in re.finditer(r"@:optional\(([^,]+),\s*([^,]+),\s*([^)\n]+)\)", body):
            for name in names(om.group(3)):
                add(name, True, om.group(2).strip())
        for am in re.finditer(r"@:args\(([^,]+),\s*([^,]+),\s*([^)\n]+)\)", body):
            for name in names(am.group(3)):
                add(name, False, am.group(2).strip())
        for line in body.split("\n")[:120]:
            if line.strip().startswith("!"):
                continue
            dm = re.search(r"::\s*(.+)$", line)
            if not dm:
                continue
            intent = re.search(r"intent\(([^)]+)\)", line)
            optional = "optional" in line
            if not intent and not optional:
                continue
            for name in names(dm.group(1)):
                add(name, optional, intent.group(1) if intent else None)

        for pos, arg in enumerate(args):
            optional, intent = meta.get(arg, (False, None))
            if optional and intent == "out":
                for later in args[pos + 1:]:
                    l_opt, l_int = meta.get(later, (False, None))
                    if l_int in ("in", "inout"):
                        found.append(("R1", arg, later, path))
                        break
            if arg == "info" and pos != len(args) - 1:
                found.append(("R2", "info", args[-1], path))
    return found


def main():
    baseline = set()
    if BASELINE.exists():
        for line in BASELINE.read_text().splitlines():
            line = line.split("#", 1)[0].strip()
            if line:
                baseline.add(line)
    violations = []
    for path in sorted((ROOT / "src/mfi").rglob("*.fypp")):
        for rule, arg, other, file in analyse(path):
            rel = str(file.relative_to(ROOT))
            violations.append(f"{rel}:{rule}:{arg}")
    new = [v for v in violations if v not in baseline]
    stale = [b for b in baseline if b not in violations]
    if new:
        print("new interface ergonomics violations:", file=sys.stderr)
        for v in new:
            print(f"  {v}", file=sys.stderr)
        return 1
    if stale:
        print("baseline entries that no longer apply (remove them):", file=sys.stderr)
        for v in stale:
            print(f"  {v}", file=sys.stderr)
        return 1
    print(f"interface check OK ({len(violations)} known, {len(new)} new)")
    return 0


if __name__ == "__main__":
    sys.exit(main())
