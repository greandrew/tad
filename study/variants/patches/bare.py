#!/usr/bin/env python3
"""Variant `bare` (Tier D2): one agent, the plain prompt, and the code — no project documentation.

One change from `no-skills` (ladder full → no-reviewer → no-skills → bare): CLAUDE.md and
DESIGN.md are removed as well, so the snapshot holds no instruction layer at all: no CLAUDE.md,
DESIGN.md, README.md, PROMPTS.md, docs/decisions.md, `.claude/skills/` or `.claude/agents/`.
What remains is the code base as it is in every variant — the library headers in include/aad/
(with their Doxygen comments), tests/adjoint/verify.hpp, the forward functions, the installed
adjoints and tests of other functions, adjoints.toml, tools/ — and `.claude/settings.json`
(permissions and the check_stale hook, the project's tooling).
"""
from __future__ import annotations

import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from patchlib import Snap, main  # noqa: E402


def patch(s: Snap, name: str | None) -> None:
    for rel in (".claude/skills", ".claude/agents", "CLAUDE.md", "DESIGN.md", "README.md", "PROMPTS.md", "docs/decisions.md"):
        s.rm(rel)
    left = s.layer_files()
    if left:
        raise SystemExit(f"patch: instruction-layer files left in the bare snapshot: {left}")


if __name__ == "__main__":
    main(patch)
