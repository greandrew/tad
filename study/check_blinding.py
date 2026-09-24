#!/usr/bin/env python3
"""Re-run the blinding check on existing run records or on a session.

    check_blinding.py study/results/runs/**/r*.json      re-scan the copied transcripts of each record
    check_blinding.py --session <sid> --cwd <dir> --settings <settings.study.json> [--run-dir <dir>]

The check is the one run_derivation.sh applies before writing a record (studylib.scan_transcripts):
every tool_use in the session's main and subagent transcripts is matched against the Read(...)
deny rules of the study settings (path tools by resolved path, Bash by command text) and any
WebFetch/WebSearch call is a violation. An attempt counts even if the permission system blocked
it. Exit 3 if any violation is found, else 0.
"""
from __future__ import annotations

import argparse
import json
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent / "lib"))
import studylib as S  # noqa: E402


def scan_record(path: Path) -> list[str]:
    rec = json.loads(path.read_text())
    deny = rec["blinding"]["denied"]
    run_dir = Path(rec["harness"]["run_dir"])
    tdir = S.REPO / rec["harness"]["artifacts_dir"] / "transcripts"
    violations = []
    for step in rec["steps"]:
        sid = step["session_id"]
        files = [tdir / f"{sid}.jsonl"] + sorted(tdir.glob("agent-*.jsonl"))
        # reuse the scanner on copied files by pointing it at a fake cwd layout
        violations += _scan_files([f for f in files if f.exists()], sid, deny, run_dir)
    return violations


def _scan_files(files, sid, deny, run_dir):
    # studylib.scan_transcripts locates files by cwd; here we have them already.
    import tempfile, shutil, os
    with tempfile.TemporaryDirectory() as td:
        fake_cwd = Path(td) / "cwd"
        fake_cwd.mkdir()
        proj = S.transcript_dir_for(fake_cwd)
        (proj / sid / "subagents").mkdir(parents=True)
        for f in files:
            dest = proj / f.name if f.name == f"{sid}.jsonl" else proj / sid / "subagents" / f.name
            shutil.copy2(f, dest)
        try:
            return S.scan_transcripts(fake_cwd, sid, deny, run_dir)["violations"]
        finally:
            shutil.rmtree(proj, ignore_errors=True)


def main() -> int:
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("records", nargs="*")
    ap.add_argument("--session")
    ap.add_argument("--cwd")
    ap.add_argument("--settings")
    ap.add_argument("--run-dir")
    a = ap.parse_args()
    total = 0
    if a.session:
        if not (a.cwd and a.settings):
            sys.exit("--session needs --cwd and --settings")
        deny = json.loads(Path(a.settings).read_text())["permissions"]["deny"]
        res = S.scan_transcripts(Path(a.cwd), a.session, deny, Path(a.run_dir or a.cwd))
        for v in res["violations"]:
            print("VIOLATION", v)
        print(f"{len(res['files'])} transcript file(s), {res['tool_uses']} tool uses, {len(res['violations'])} violation(s)")
        total += len(res["violations"])
    for r in a.records:
        vs = scan_record(Path(r))
        for v in vs:
            print("VIOLATION", r, v)
        print(f"{r}: {len(vs)} violation(s)")
        total += len(vs)
    return 3 if total else 0


if __name__ == "__main__":
    sys.exit(main())
