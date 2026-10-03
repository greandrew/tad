#!/usr/bin/env python3
"""Variant `no-rules` (Tier D2, one change from `full`): the rule set is removed.

Removed: DESIGN.md §5 (R1-R9); the `aad-semantics` sections "Rules R1-R9" and "Canonical forms"
(the rules in pattern form: branch, loops, in-out slot, snapshot, composite call, shared leaf) —
except the TBR/ARGS block definition, which is the TBR step's format (variant `no-tbr` ablates it)
and stays as its own section; derive-adjoint step 2's canonical-form bullets; the writer agent's
rule item; the reviewer's R1-R9 checklist, its "Rules:" report line and "reject on any rule
violation"; every rule tag (R1-R9, §5, "canonical forms") elsewhere in the layer.
Kept: DESIGN §1-§4 and §6-§11 (the assignment semantics of §3 whole, with its consequences; the
function contracts and signature mapping of §4), the derive-adjoint procedure steps (read, SSA
list, TBR, write, test, verify, register, report), the worked examples' code, the verification
protocol, partials, registry. Code (installed adjoints, headers, tests) is not edited: the
installed adjoints still show the forms by example.
"""
from __future__ import annotations

import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from patchlib import Snap, main  # noqa: E402

DA = ".claude/skills/derive-adjoint/SKILL.md"
EX = ".claude/skills/derive-adjoint/references/examples.md"
SEM = ".claude/skills/aad-semantics/SKILL.md"
PART = ".claude/skills/aad-semantics/references/partials.md"
W = ".claude/agents/adjoint-writer.md"
R = ".claude/agents/adjoint-reviewer.md"
VER = ".claude/skills/verify-adjoint/SKILL.md"
REG = ".claude/skills/adjoint-registry/SKILL.md"
DOX = ".claude/skills/doxygen-author/SKILL.md"

# Generic tag removal, applied after the specific edits below (order matters).
TAGS = [
    (r"\s*\((?:rule\s+)?R[1-9](?:\s*[,/+]\s*R[1-9])*\)", ""),                     # (R5) (R4, R5) (rule R8)
    (r",\s*(?:DESIGN(?:\.md)?\s+)?R[1-9](?:/R[1-9])*(?=\))", ""),                  # (§8, R9) (`AAD_HOST`, DESIGN.md R5)
    (r"\(R[1-9]:\s*", "("),                                                        # (R7: `int n`, ...)
    (r"\s+—\s+R[1-9](?:/R[1-9])*(?=\n)", ""),                                      # ... — R7/R4
]


def patch(s: Snap, name: str | None) -> None:
    # ---- DESIGN.md -----------------------------------------------------------------------------
    s.cut("DESIGN.md", "## 5. Rules for adjoint bodies", "## 6. Expression templates")
    for old, new in [
        ("and mechanically reviewable (§5).", "and mechanically reviewable."),
        ("the value it had when the statement ran (§5).", "the value it had when the statement ran."),
        (" Hence rule R2.", ""),
        ("(c is an R7 constant)", "(c is a constant)"),
        ("external state under R6: the forward", "external state: the forward"),
        ("values that R1 guarantees unchanged", "values that stay unchanged"),
        ("adjoint body (R9): under R4 divergence they are unsafe", "adjoint body: under divergent branches they are unsafe"),
        ("Identity node `+x` and R8: `ad<T>` objects", "Identity node `+x`: `ad<T>` objects"),
        ("- 2026-09-26 R5 relaxed: besides fixed trip counts", "- 2026-09-26 Loops relaxed: besides fixed trip counts"),
        ("recorded in an `int n` as R4 records a `bool`", "recorded in an `int n` as a branch records a `bool`"),
        ("(§1, §4, §5, §8, §9)", "(§1, §4, §8, §9)"),
    ]:
        s.replace("DESIGN.md", old, new)

    # ---- CLAUDE.md -----------------------------------------------------------------------------
    s.replace("CLAUDE.md", " Adjoint bodies are\nSSA, alias-free, never copy an `ad<T>` object (value copies are `+x`, R8), contain no device\n"
              "primitives (shared leaves go through `aad::shared`, R9), and the reverse sweep is the forward sweep\n"
              "mirrored per the canonical forms (DESIGN.md §3–§5, `.claude/skills/aad-semantics`).",
              " See DESIGN.md §3–§4 and `.claude/skills/aad-semantics`.")

    # ---- aad-semantics -------------------------------------------------------------------------
    s.replace(SEM, "expression nodes, canonical adjoint forms (branch, loop, snapshot, composite call, shared leaf) and math partials.",
              "expression nodes and math partials.")
    s.replace(SEM, "R7 parameters keep\ntheir forward type", "non-differentiated parameters keep\ntheir forward type")
    s.replace(SEM, "`AAD_HOST` when host-only, R5 — the adjoint", "`AAD_HOST` when host-only — the adjoint")
    s.cut(SEM, "## Rules R1–R9 (short form; full text in DESIGN.md §5)", "## Canonical forms")
    s.cut(SEM, "## Canonical forms (normative", "**TBR block** (normative;", replacement="## TBR block\n\n")
    s.replace(SEM, "never inputs (R1 makes them live);", "never inputs;")

    # ---- derive-adjoint ------------------------------------------------------------------------
    s.replace(DA, "Load `aad-semantics` first; its **Canonical forms** section is normative for every step below.\n",
              "Load `aad-semantics` first.\n")
    s.replace(DA, "every loop (and whether its\ntrip count is fixed, bounded or uncapped, R5),",
              "every loop (and whether its\ntrip count is fixed, bounded or uncapped),")
    s.cut(DA, "Rewrite the body as a numbered list of single-assignment statements", "If a statement cannot be put into this form",
          replacement="Rewrite the body as a numbered list of single-assignment statements `v_k = e_k(v_<k)`.\n")
    s.replace(DA, "Under R1/R2 this is automatic for locals;", "This is automatic for single-assignment locals;")
    s.replace(DA, "control flow mirrored per the canonical forms, and", "control flow mirrored, and")

    # ---- adjoint-writer ------------------------------------------------------------------------
    s.replace(W, "so a\nsecond agent can check it by inspection against the canonical forms in `aad-semantics`.",
              "so a\nsecond agent can check it by inspection.")
    s.cut(W, "3. The reverse sweep is the forward sweep mirrored (R3).", "4. Run the tests yourself.")
    for k in (4, 5, 6, 7):
        s.replace(W, f"\n{k}. ", f"\n{k - 1}. ")

    # ---- adjoint-reviewer ----------------------------------------------------------------------
    s.replace(R, "checks rules R1–R9 by inspection against the canonical forms, reruns verification",
              "checks it by inspection, reruns verification")
    s.replace(R, "Write down your own SSA list (canonical forms in\n   `aad-semantics`), your own",
              "Write down your own SSA list, your own")
    s.replace(R, "Check, statement by statement, against the canonical forms:", "Check, statement by statement:")
    s.cut(R, "   - R1 every local assigned once per path", "   - Signature mapping and argument order",
          replacement="   - The reverse sweep computes the adjoint of the forward sweep under the assignment semantics\n"
                      "     (DESIGN.md §3).\n")
    s.replace(R, "Reject on any rule violation even if tests pass — passing tests with\n   a rule violation means the tests are missing a case. For each finding give file:line, the rule,\n   and the fix.",
              "Reject on any error even if tests pass — passing tests with\n   an error means the tests are missing a case. For each finding give file:line, what is wrong,\n   and the fix.")
    s.replace(R, "Rules: R1 ok R2 ok R3 ok R4 ok/n/a R5 ok/n/a R6 ok/n/a R7 ok R8 ok R9 ok/n/a\n", "")

    # ---- verify-adjoint, registry, doxygen-author, partials -------------------------------------
    s.replace(VER, "reverse sweep statement order, R1/R2/R8 |", "reverse sweep statement order |")
    s.replace(VER, "| R3 |", "| reverse sweep |")
    s.replace(VER, "| R1 |", "| forward sweep |")
    s.replace(VER, "| R9, registry `shared` list |", "| registry `shared` list |")
    s.replace(REG, "functions, DESIGN R5; omitted otherwise", "functions; omitted otherwise")
    s.replace(DOX, "on device, R9; §8 math", "on device; §8 math")
    s.replace(PART, "on leaf values R1 keeps unchanged", "on leaf values that stay unchanged")
    s.replace(PART, "; R4 applies to source-level `if`.", ".")

    # ---- worked examples: verdict lines lose their rule citations --------------------------------
    for old, new in [("; R1-R9 clean, TBR/ARGS format normative;", "; TBR/ARGS format normative;"),
                     ("; R1-R9 clean (in-out snapshot/mirror per canonical form,", "; (in-out snapshot/mirror,"),
                     ("; R1-R9 and TBR format clean;", "; TBR format clean;"),
                     ("exact mirror, R1-R9 clean;", "exact mirror;"),
                     ("; R1-R9 clean;", ";"), ("; R1-R9 ok;", ";")]:
        s.replace(EX, old, new, count=0)

    # ---- README, PROMPTS, decisions --------------------------------------------------------------
    s.replace("README.md", "§4 (function contract), §5 (rules R1–R7) and §9", "§4 (function contract) and §9")
    s.replace("README.md", "change §2 and §3\n  and the R3 wording together.", "change §2 and §3\n  together.")
    s.replace("PROMPTS.md", "any rule in DESIGN.md\n> §3–§5 that", "any rule in DESIGN.md\n> §3–§4 that")
    s.replace("PROMPTS.md", "so I expect R5 and R6 to be exercised.", "so I expect the loop and in-place forms to be exercised.")
    s.replace("PROMPTS.md", "spot-check that the adjoint\n> file still satisfies R3 by mechanically mirroring",
              "spot-check the adjoint\n> file by mechanically mirroring")
    s.replace("docs/decisions.md", "Identity node `+x` and rule R8 (never copy an `ad<T>` object in an adjoint body) —",
              "Identity node `+x` —")
    s.replace("docs/decisions.md", "`__CUDA_ARCH__`), rule R9 keeps atomics/warp intrinsics out of adjoint bodies;",
              "`__CUDA_ARCH__`);")
    s.replace("docs/decisions.md", "keeps R3 textual mirroring and host/device-identical adjoints", "keeps host/device-identical adjoints")
    s.replace("docs/decisions.md", "(unsafe under R4 divergence)", "(unsafe under divergent branches)")
    s.replace("docs/decisions.md", "— the R6 snapshot form already produces exactly this, so no new rule;",
              "— the snapshot form already produces exactly this;")
    s.replace("docs/decisions.md", "restore statements that break R3)", "restore statements that break the mirror)")

    # ---- generic tags, then the residue check -----------------------------------------------------
    for rel in s.layer_files():
        for pat, rep in TAGS:
            s.sub(rel, pat, rep, min_count=0)
    files = s.layer_files()
    s.forbid(r"\bR[1-9]\b", files)
    s.forbid(r"§5", files)
    s.forbid(r"[Cc]anonical", files)


if __name__ == "__main__":
    main(patch)
