#!/usr/bin/env python3
"""Check that README.md and README-de.md stay structurally in sync.

Compares the heading levels (in order), the number of fenced code blocks
and the multiset of CLI option names mentioned in both files. Prose may
differ freely; only the structure and the documented options must match.

Usage: python3 tests/check_readme_sync.py  (exit code 1 on mismatch)
"""

import re
import sys
from collections import Counter
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
READMES = [ROOT / "README.md", ROOT / "README-de.md"]


def structure(text: str) -> tuple[list[str], int, Counter]:
    headings = [len(m.group(1)) for m in
                (re.match(r"^(#{1,6}) ", line) for line in text.splitlines())
                if m]
    fences = len(re.findall(r"^```", text, flags=re.MULTILINE))
    options = Counter(re.findall(r"(?<![\w-])--[a-z][a-z0-9-]*", text))
    return headings, fences, options


def main() -> int:
    en, de = (structure(p.read_text(encoding="utf-8")) for p in READMES)
    problems = []
    if en[0] != de[0]:
        problems.append(f"heading levels differ:\n  en: {en[0]}\n  de: {de[0]}")
    if en[1] != de[1]:
        problems.append(f"code block count differs: en={en[1]} de={de[1]}")
    if en[2] != de[2]:
        missing = en[2] - de[2]
        extra = de[2] - en[2]
        problems.append(
            "CLI option mentions differ:\n"
            f"  only in README.md:    {dict(missing)}\n"
            f"  only in README-de.md: {dict(extra)}")
    if problems:
        print("README sync check FAILED:")
        for p in problems:
            print("-", p)
        return 1
    print("README sync check OK: headings, code blocks and CLI options match.")
    return 0


if __name__ == "__main__":
    sys.exit(main())
