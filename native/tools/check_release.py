#!/usr/bin/env python3
"""Verify or regenerate the release manifest without requiring GNU sha256sum.

Usage: python3 tools/check_release.py [--strict | --write]
Run --write before distributing a modified release; then --strict.
"""
from __future__ import annotations
import argparse
import hashlib
import re
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
MANIFEST = ROOT / "SHA256SUMS"
SKIP_DIRS = {"build", "runs", "results", "combined-results", "logs", "__pycache__", ".git", ".pytest_cache", ".mypy_cache", ".tox", "dist", ".venv"}
SKIP_FILES = {"SHA256SUMS", "Hurwitz_quotients.xlsx", "Hurwitz_homology.xlsx", ".DS_Store"}
SKIP_SUFFIXES = {".pyc", ".pyo", ".tmp", ".lock", ".bak", ".log"}


def source_files():
    for path in sorted(ROOT.rglob("*")):
        if not path.is_file() or path.is_symlink():
            continue
        rel = path.relative_to(ROOT)
        if any(part in SKIP_DIRS for part in rel.parts[:-1]):
            continue
        if path.name in SKIP_FILES or path.suffix in SKIP_SUFFIXES:
            continue
        yield rel.as_posix(), path


def digest(path):
    h = hashlib.sha256()
    with path.open("rb") as handle:
        for chunk in iter(lambda: handle.read(1 << 20), b""):
            h.update(chunk)
    return h.hexdigest()


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    group = parser.add_mutually_exclusive_group()
    group.add_argument("--write", action="store_true", help="replace SHA256SUMS with checksums of all source files")
    group.add_argument("--strict", action="store_true", help="also reject source files missing from the manifest")
    args = parser.parse_args()
    actual = dict(source_files())
    if args.write:
        MANIFEST.write_text("".join(f"{digest(path)}  {rel}\n" for rel, path in actual.items()))
        print(f"Wrote {len(actual)} checksums to {MANIFEST.relative_to(ROOT)}")
        return
    if not MANIFEST.exists():
        parser.exit(1, "FAIL: missing SHA256SUMS. Run with --write to create it.\n")
    bad = []
    seen = set()
    for line_no, line in enumerate(MANIFEST.read_text().splitlines(), 1):
        match = re.fullmatch(r"([0-9a-f]{64})  (.+)", line)
        if not match:
            bad.append(f"line {line_no}: malformed entry")
            continue
        expected, name = match.groups()
        path = ROOT / name
        if name in seen or name not in actual or path != actual.get(name):
            bad.append(f"{name}: duplicate, invalid, missing, or non-release file")
        elif digest(actual[name]) != expected:
            bad.append(f"{name}: checksum mismatch")
        seen.add(name)
    if args.strict:
        bad.extend(f"{name}: not in SHA256SUMS" for name in sorted(set(actual) - seen))
    if bad:
        for error in bad:
            print("FAIL:", error)
        parser.exit(1, f"{len(bad)} release integrity failure(s)\n")
    print(f"PASS: {len(seen)} SHA-256 checksums match" + ("; complete source coverage" if args.strict else ""))


if __name__ == "__main__":
    main()
