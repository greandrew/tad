#!/usr/bin/env python3
"""Variant `no-skills` (Tier D2): no skills and no subagents — CLAUDE.md and DESIGN.md only, one agent.

One change from `no-reviewer` (the rung above it on the ladder full → no-reviewer → no-skills →
bare): `.claude/skills/` and `.claude/agents/` are removed, together with the other documents that
restate them (README.md, PROMPTS.md, docs/decisions.md), and CLAUDE.md loses its pointers to the
removed skills and agents. DESIGN.md is unchanged (its pointers to `.claude/skills/...` dangle).
`.claude/settings.json` (permissions, the check_stale PostToolUse hook) stays: it is the
project's tooling, present in every variant. The writer is a single top-level session started
with the variant's plain prompt (no /derive-adjoint, no fork); there is no reviewer.
"""
from __future__ import annotations

import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from patchlib import Snap, main  # noqa: E402


def patch(s: Snap, name: str | None) -> None:
    for rel in (".claude/skills", ".claude/agents", "README.md", "PROMPTS.md", "docs/decisions.md"):
        s.rm(rel)
    c = "CLAUDE.md"
    s.replace(c, "- `src/adjoint/`: hand-written adjoints `<name>_adj`. Never edit these by hand outside the `derive-adjoint` workflow.\n",
              "- `src/adjoint/`: hand-written adjoints `<name>_adj`.\n")
    s.replace(c, "- `.claude/`: agents (`adjoint-writer`, `adjoint-reviewer`, `documentation-engineer`), skills (`aad-semantics`, `derive-adjoint`, `verify-adjoint`, `adjoint-registry`, `doxygen-author`).\n", "")
    s.replace(c, "(DESIGN.md §3–§5, `.claude/skills/aad-semantics`)", "(DESIGN.md §3–§5)")
    s.replace(c, "- Any new or changed forward function → run `/derive-adjoint <path>::<name>`; never hand-edit `src/adjoint/`.\n",
              "- Any new or changed forward function → derive its adjoint.\n")
    s.replace(c, "- When DESIGN.md changes, update `.claude/skills/aad-semantics` in the same change.\n", "")
    s.replace(c, "- Doxygen follows `.claude/skills/doxygen-author`: `///` blocks,", "- Doxygen: `///` blocks,")
    s.forbid(r"\.claude/(skills|agents)|derive-adjoint|aad-semantics|verify-adjoint|adjoint-registry|doxygen-author|adjoint-writer|adjoint-reviewer|documentation-engineer",
             [c])


if __name__ == "__main__":
    main(patch)
