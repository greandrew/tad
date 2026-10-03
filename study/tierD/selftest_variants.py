#!/usr/bin/env python3
"""Self-test of the Tier D2 variants on real blinded snapshots (free; no session).

    study/tierD/selftest_variants.py [variant ...]

For every variant with a snapshot patch and every Tier B function: build the run's blinded snapshot exactly as
derive_run.py does (studylib.make_snapshot), apply the variant's patch, and check that it succeeds, that the
instruction layer left is what the variant says (skills/agents/CLAUDE.md/DESIGN.md present or not), that the
leak check still holds, and that the writer prompt formats. The per-variant *blinding* self-test (a session that
must be flagged for reading a denied path) is `study/run_derivation.sh B <target> <variant> 0 --selftest-blinding`.
"""
from __future__ import annotations

import json
import shutil
import subprocess
import sys
from pathlib import Path

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent / "lib"))
import studylib as S  # noqa: E402

TARGETS = ["roe_flux", "burgers_steps", "lorenz_rk4", "stencil_inplace", "libor_pathwise", "piecewise_mix"]
EXPECT = {   # path -> present?
    "no-tbr":    {".claude/skills": True, ".claude/agents": True, "CLAUDE.md": True, "DESIGN.md": True},
    "no-rules":  {".claude/skills": True, ".claude/agents": True, "CLAUDE.md": True, "DESIGN.md": True},
    "no-skills": {".claude/skills": False, ".claude/agents": False, "CLAUDE.md": True, "DESIGN.md": True},
    "bare":      {".claude/skills": False, ".claude/agents": False, "CLAUDE.md": False, "DESIGN.md": False},
}


def main(variants: list[str]) -> int:
    bad = 0
    for v in variants or list(EXPECT):
        var = json.loads((S.STUDY / "variants" / f"{v}.json").read_text())
        for name in TARGETS:
            ff = f"src/forward/tierB/{name}.hpp"
            run_dir = Path("/tmp/aad-study") / f"selftest-{v}-{name}"
            snap = S.make_snapshot(S.REPO, run_dir, name, ff)
            r = subprocess.run([sys.executable, str(S.STUDY / var["snapshot_patch"]), str(run_dir), name],
                               capture_output=True, text=True)
            problems = []
            if r.returncode:
                problems.append("patch failed: " + (r.stderr or r.stdout)[-300:])
            for p, present in EXPECT[v].items():
                if (run_dir / p).exists() != present:
                    problems.append(f"{p} {'missing' if present else 'present'}")
            if not snap["leak_check_ok"] or S.grep_token(run_dir, f"{name}_adj") and any(
                    not x.startswith(S.LEAK_ALLOWLIST_PREFIXES) and not x.startswith("src/forward/")
                    for x in S.grep_token(run_dir, f"{name}_adj")):
                problems.append(f"leak: {S.grep_token(run_dir, f'{name}_adj')}")
            prompt = var["writer_prompt"].format(target=f"{ff}::{name}", name=name, file=ff, findings="")
            if "{" in prompt.replace("{target}", ""):
                problems.append("unformatted placeholder in the writer prompt")
            print(f"{'ok  ' if not problems else 'FAIL'} {v:9s} {name:16s} {'; '.join(problems)}")
            bad += bool(problems)
            shutil.rmtree(run_dir, ignore_errors=True)
    print(f"selftest_variants: {bad} problem(s)")
    return 1 if bad else 0


if __name__ == "__main__":
    sys.exit(main(sys.argv[1:]))
