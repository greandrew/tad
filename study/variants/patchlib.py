"""Helpers for Tier D ablation snapshot patches (study/variants/patches/*.py).

A patch edits the blinded snapshot of one derivation run before any session starts
(PROTOCOL.md §3, study/lib/derive_run.py: `python3 <patch> <run_dir> <name>`). Every edit is an
exact text operation that must match the frozen layer: an `old` string that is not found the
expected number of times aborts the run (exit 1), so a patch can never silently drift from the
layer it was written against. Each patch ends with a residue check (`forbid`) over the files it
was meant to clean.

The variants change the instruction layer only — CLAUDE.md, DESIGN.md, README.md, PROMPTS.md,
docs/decisions.md and .claude/ — never code: the library headers, the installed adjoints, tests,
forward functions, adjoints.toml and tools/ are the same in every variant.
"""
from __future__ import annotations

import re
import shutil
import sys
from pathlib import Path

LAYER_FILES = ["CLAUDE.md", "DESIGN.md", "README.md", "PROMPTS.md", "docs/decisions.md"]


class PatchError(SystemExit):
    pass


class Snap:
    def __init__(self, root: str | Path):
        self.root = Path(root)
        if not (self.root / "adjoints.toml").exists():
            raise PatchError(f"patch: {self.root} is not a snapshot (no adjoints.toml)")
        self.log: list[str] = []

    # -- files ---------------------------------------------------------------------------------
    def layer_files(self) -> list[str]:
        """The instruction layer present in the snapshot (top-level docs and every .claude/*.md)."""
        out = [f for f in LAYER_FILES if (self.root / f).exists()]
        c = self.root / ".claude"
        if c.exists():
            out += sorted(p.relative_to(self.root).as_posix() for p in c.rglob("*.md"))
        return out

    def read(self, rel: str) -> str:
        return (self.root / rel).read_text()

    def write(self, rel: str, text: str) -> None:
        (self.root / rel).write_text(text)

    def rm(self, rel: str) -> None:
        p = self.root / rel
        if not p.exists():
            raise PatchError(f"patch: {rel} does not exist")
        shutil.rmtree(p) if p.is_dir() else p.unlink()
        self.log.append(f"removed {rel}")

    # -- text edits ----------------------------------------------------------------------------
    def replace(self, rel: str, old: str, new: str, count: int = 1) -> None:
        """Replace `old` by `new`; `old` must occur exactly `count` times (0 = at least once)."""
        t = self.read(rel)
        n = t.count(old)
        if (count and n != count) or n == 0:
            raise PatchError(f"patch: {rel}: expected {count or '>=1'} occurrence(s) of {old[:70]!r}, found {n}")
        self.write(rel, t.replace(old, new))
        self.log.append(f"{rel}: replaced {n}x {old[:60]!r}")

    def sub(self, rel: str, pattern: str, repl, min_count: int = 1, flags: int = 0) -> int:
        t = self.read(rel)
        new, n = re.subn(pattern, repl, t, flags=flags)
        if n < min_count:
            raise PatchError(f"patch: {rel}: pattern {pattern!r} matched {n} time(s), expected >= {min_count}")
        self.write(rel, new)
        if n:
            self.log.append(f"{rel}: {n}x re {pattern[:60]!r}")
        return n

    def cut(self, rel: str, start: str, end: str | None, keep_end: bool = True, replacement: str = "") -> str:
        """Remove the text from the first occurrence of `start` up to `end` (kept unless keep_end is
        False; None = end of file); both must occur exactly once. Returns the removed text."""
        t = self.read(rel)
        if t.count(start) != 1:
            raise PatchError(f"patch: {rel}: start marker {start[:60]!r} occurs {t.count(start)} times")
        i = t.index(start)
        if end is None:
            j = len(t)
        else:
            if t.count(end) != 1 or t.index(end) < i:
                raise PatchError(f"patch: {rel}: end marker {end[:60]!r} not found once after the start")
            j = t.index(end) + (0 if keep_end else len(end))
        removed = t[i:j]
        self.write(rel, t[:i] + replacement + t[j:])
        self.log.append(f"{rel}: cut {len(removed.splitlines())} lines from {start.strip()[:50]!r}")
        return removed

    # -- checks --------------------------------------------------------------------------------
    def forbid(self, pattern: str, files: list[str], allow: list[tuple[str, str]] = ()) -> None:
        """No line of `files` may match `pattern`, except lines containing an allowed (file, substring)."""
        hits = []
        for rel in files:
            if not (self.root / rel).exists():
                continue
            for k, line in enumerate(self.read(rel).splitlines(), 1):
                if re.search(pattern, line) and not any(rel == f and s in line for f, s in allow):
                    hits.append(f"{rel}:{k}: {line.strip()[:120]}")
        if hits:
            raise PatchError("patch: residue of " + repr(pattern) + ":\n  " + "\n  ".join(hits))

    def done(self) -> None:
        print("\n".join(self.log))


def main(patch_fn) -> None:
    if len(sys.argv) < 2:
        sys.exit(f"usage: {sys.argv[0]} <run_dir> [<name>]")
    s = Snap(sys.argv[1])
    patch_fn(s, sys.argv[2] if len(sys.argv) > 2 else None)
    s.done()
