#!/usr/bin/env python3
"""Variant `no-tbr` (Tier D2, one change from `full`): the TBR (to-be-recorded) step is removed.

The writer's procedure loses step 3's liveness analysis and the `// TBR:` comment line (steps 2-3
merged: step 3 keeps only the argument classification, written as the `// ARGS:` line); the
reviewer no longer re-derives TBR liveness or checks a TBR line; the canonical forms, worked
examples and documentation lose their TBR lines and wording. Everything else — rules R1-R9
(including R6 snapshots and R5 per-iteration storage), the canonical forms, SSA, ARGS
classification, tests, registry — is unchanged. Code (installed adjoints, headers) is not edited.
"""
from __future__ import annotations

import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from patchlib import Snap, main  # noqa: E402

DA = ".claude/skills/derive-adjoint/SKILL.md"
EX = ".claude/skills/derive-adjoint/references/examples.md"
SEM = ".claude/skills/aad-semantics/SKILL.md"
W = ".claude/agents/adjoint-writer.md"
R = ".claude/agents/adjoint-reviewer.md"
VER = ".claude/skills/verify-adjoint/SKILL.md"


def patch(s: Snap, name: str | None) -> None:
    # ---- derive-adjoint: steps 2-3 merged (no TBR analysis, no TBR line) ---------------------
    s.replace(DA, "Do not start writing code until step 3 is written down.",
              "Do not start writing code until steps 2 and 3 are written down.")
    s.cut(DA, "## 3. TBR (to-be-recorded) analysis", "## 4. Write", replacement=(
        "## 3. Argument line — write this as the comment line at the top of the adjoint\n"
        "Record the argument classification of step 1 in the normative format, one comment line\n"
        "`// ARGS:` however long (no continuation lines); the reviewer reports any deviation as a\n"
        "format finding:\n"
        "```\n"
        "// ARGS: x private; grid shared-scattered; k uniform\n"
        "```\n"
        "The ARGS line lists, in signature order, every\n"
        "argument that receives an accumulation — inputs, in-out slots, array output slots — and never the\n"
        "scalar return output (it is seeded, not accumulated). Test points near kinks use the harness step\n"
        "`h_i = ε^{1/3}·max(|x_i|, max(|lo_i|,|hi_i|))`, not a floor of 1.\n\n"))
    s.replace(DA, "Body = TBR block, `// ---- forward sweep ----`,", "Body = ARGS line, `// ---- forward sweep ----`,")
    s.replace(DA, "If V2 fails but V1 passes, the bug is almost always a TBR/aliasing error — go back to step 3.",
              "If V2 fails but V1 passes, the bug is almost always an aliasing error — go back to step 2.")
    s.replace(DA, "Return a short report: SSA list, TBR conclusions, argument classification,",
              "Return a short report: SSA list, argument classification,")

    # ---- adjoint-writer ----------------------------------------------------------------------
    s.replace(W, "SSA list, the TBR analysis and the argument classification down",
              "SSA list and the argument classification down")
    s.replace(W, "TBR: <conclusions>\n", "")

    # ---- adjoint-reviewer --------------------------------------------------------------------
    s.replace(R, "re-derives the SSA list and TBR liveness from the forward source",
              "re-derives the SSA list from the forward source")
    s.replace(R, "Write down your own SSA list (canonical forms in\n   `aad-semantics`), your own TBR liveness conclusions (which values each statement's partials\n   need at the reverse position, and whether anything must be stored or snapshotted), your own\n   argument classification",
              "Write down your own SSA list (canonical forms in\n   `aad-semantics`), your own\n   argument classification")
    s.replace(R, "Body is exactly TBR block + `// ---- forward sweep ----`",
              "Body is exactly the ARGS line + `// ---- forward sweep ----`")
    s.cut(R, "   - The TBR block and ARGS line exist and agree", "3. Read the test.", replacement=(
        "   - The ARGS line exists and agrees with your step-1 classification, and follows the\n"
        "     normative format: exactly one comment line `// ARGS:` (no continuation lines), naming\n"
        "     inputs, in-out slots and array output slots in signature order and never the scalar return\n"
        "     output (it is seeded, not accumulated). An output or a missing argument on the ARGS line,\n"
        "     prose beyond the `;`-separated items, or a second line is a **format finding** (report it\n"
        "     under Findings with the fix; it does not by itself reject, but it is not \"harmless\").\n"))
    s.replace(R, "Independent SSA/TBR agree: yes/no", "Independent SSA agrees: yes/no")

    # ---- aad-semantics: shape, markers, loop note, the block definition ----------------------
    s.replace(SEM, "    // TBR: <local> (stmt k) live; ...          ← normative format, see below",
              "    // ARGS: <arg> private; ...                 ← normative format, see below")
    s.replace(SEM, "**Markers.** The body is exactly: the `// TBR:` block,",
              "**Markers.** The body is exactly: the `// ARGS:` line,")
    s.replace(SEM, "A fixed loop is this form with `n = N`; the TBR line reads `s[i], d[i] stored per iteration,\nn recorded (R5)`.",
              "A fixed loop is this form with `n = N`.")
    s.cut(SEM, "**TBR block** (normative;", "ARGS classes (DESIGN §8)", replacement=(
        "**ARGS line** (normative; the reviewer reports deviations as a format finding): exactly one\n"
        "comment line, `// ARGS:`, however long — no continuation lines.\n"
        "```\n"
        "// ARGS: x private; grid shared-scattered; k uniform\n"
        "```\n"))

    # ---- verify-adjoint symptom table ----------------------------------------------------------
    s.replace(VER, "wrong partial, TBR/aliasing error,", "wrong partial, aliasing error,")

    # ---- worked examples: no TBR lines, no TBR wording in the verdict lines -------------------
    s.replace(EX, "the TBR/ARGS block, the final adjoint body", "the ARGS line, the final adjoint body")
    s.sub(EX, r"\*\*TBR block\*\*\n```\n// TBR:[^\n]*\n", "**ARGS line**\n```\n", min_count=9)
    s.sub(EX, r"(?m)^[ \t]*// TBR:[^\n]*\n", "", min_count=9)
    for old, new in [("SSA/TBR/ARGS agree", "SSA/ARGS agree"), (", TBR none, x,y private", ", x,y private"),
                     ("TBR/ARGS format normative", "ARGS format normative"), ("TBR line now normative; ", ""),
                     ("SSA/TBR agree independently (t0, t1 live, no storage, x/y private)", "SSA agrees independently (x/y private)"),
                     ("SSA/TBR agree (t live)", "SSA agrees"), ("SSA/TBR agree independently (m live, x/y private)", "SSA agrees independently (x/y private)"),
                     ("Independent SSA/TBR matches", "Independent SSA matches"),
                     ("TBR none and u private agree", "u private agrees"), ("R1-R9 and TBR format clean", "R1-R9 and ARGS format clean")]:
        s.replace(EX, old, new, count=0)

    # ---- documentation outside .claude/ -------------------------------------------------------
    s.replace("DESIGN.md", "; TBR lines naming inputs or using prose/continuation lines are a reviewer format finding (§9, skills).",
              " (§9, skills).")
    s.replace("docs/decisions.md", "V2 catches TBR errors V1 misses.", "V2 catches errors V1 misses.")
    s.cut("docs/decisions.md", "- 2026-09-23 — TBR block format", "- 2026-09-23 — Session 3")
    s.replace("PROMPTS.md", " Show me the TBR block the writer\n> produced before you show me the code.",
              " Show me the SSA list the writer\n> produced before you show me the code.")
    s.replace("PROMPTS.md", "with its SSA list, TBR block, and final adjoint.", "with its SSA list and final adjoint.")

    # residue: "TBR" survives only as the DESIGN §1 non-goal (automatic TBR analysis in C++: the library)
    s.forbid(r"TBR", s.layer_files(), allow=[("DESIGN.md", "automatic TBR analysis in C++")])


if __name__ == "__main__":
    main(patch)
