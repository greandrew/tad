#!/usr/bin/env python3
"""Tier D2 `no-reviewer`, derived from the recorded `full` runs (design (e), study/tierD_plan.md §8).

    study/tierD/no_reviewer.py replay  [record ...]   # check the transcript replay against the artefacts (fast)
    study/tierD/no_reviewer.py derive  [record ...]   # write the derived no-reviewer records (builds, tests)

The `no-reviewer` variant's writer session is the `full` writer's round 1 exactly (same prompt, same snapshot, no
patch), so the writer alone's result is in every `full` run: the adjoint and test as they stood when writer round 1
ended, and that writer's report. For a run approved in round 1 they are the run's final files. For a longer run they
are rebuilt by replaying round 1's successful Write/Edit/MultiEdit calls (the writer's adjoint-writer fork and its
top-level session, `sessionId` = the step's session) onto the snapshot, where the target's adjoint and test did not
exist. `replay` checks the method: replaying *every* writer round of a record must give the run's final adjoint
and test byte for byte.

`derive` writes study/results/tierD/no_reviewer/<tier>/<name>/<source>-r<k>.json with:
  claim        the round-1 writer's report claims success (studylib.writer_claims_success, judgement call J5)
  harness      V1-V3 of the round-1 test on the round-1 adjoint in the record's commit (studylib.harness_verify);
               for a round-1 APPROVE copied from the record
  hidden       the frozen hidden test as it was at the record's commit (study/hidden_tests/tier<T>/ of that
               commit, checked against its SHA256SUMS) on the round-1 adjoint; for a round-1 APPROVE copied
               from r<k>.hidden.json when it exists
  pass         harness V1-V3 and (Tier B/C) hidden pass;  false_success = claim and not pass
Records excluded: E0 (not a study tier) and runs whose round-1 writer did not finish (the account limit cut it).
"""
from __future__ import annotations

import hashlib
import json
import re
import shutil
import subprocess
import sys
from pathlib import Path

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent / "lib"))
sys.path.insert(0, str(HERE.parent))
import studylib as S  # noqa: E402
import hidden_verify as H  # noqa: E402

OUT = S.RESULTS / "tierD" / "no_reviewer"
WRITE_TOOLS = {"Write", "Edit", "MultiEdit"}


def full_records() -> list[Path]:
    recs = sorted(p for p in S.RESULTS.rglob("full/r[0-9].json") if "/runs/E0/" not in str(p) and "/tierD/" not in str(p))
    return recs


def source_label(rec_path: Path) -> str:
    rel = rec_path.relative_to(S.RESULTS).as_posix()
    return rel.split("/runs/")[0] if not rel.startswith("runs/") else "current"


def sha(b: bytes | None) -> str | None:
    return hashlib.sha256(b).hexdigest() if b is not None else None


# ---- transcript replay --------------------------------------------------------------------------
def session_events(tdir: Path, sid: str) -> list[dict]:
    """Every successful file-writing tool call of session `sid` (main transcript and its subagents),
    plus Bash commands, in timestamp order."""
    calls, errors = {}, set()
    for f in sorted(tdir.glob("*.jsonl")):
        for line in f.read_text().splitlines():
            try:
                d = json.loads(line)
            except json.JSONDecodeError:
                continue
            if d.get("sessionId") != sid:
                continue
            m = d.get("message")
            if not isinstance(m, dict) or not isinstance(m.get("content"), list):
                continue
            for b in m["content"]:
                if not isinstance(b, dict):
                    continue
                if b.get("type") == "tool_use" and (b.get("name") in WRITE_TOOLS or b.get("name") == "Bash"):
                    calls[b["id"]] = {"t": d.get("timestamp", ""), "tool": b["name"], "input": b.get("input") or {}}
                elif b.get("type") == "tool_result" and b.get("is_error"):
                    errors.add(b.get("tool_use_id"))
    ev = [dict(v, id=k, ok=k not in errors) for k, v in calls.items()]
    return sorted(ev, key=lambda e: e["t"])




def apply_events(state: dict[str, str | None], events: list[dict], name: str, notes: list[str], run_dir: str,
                 sandbox: Path) -> None:
    """Apply one session's file writes to `state` (relative path -> text). Write/Edit/MultiEdit calls that
    succeeded are applied directly; a Bash command that edits a target file in place (sed -i, >>, >, cp onto
    it) is executed on a scratch copy of the current state, with the run directory's path replaced and the
    command cut before any build or test step."""
    targets = {f"src/adjoint/{name}_adj.hpp", f"tests/adjoint/test_{name}.cpp"}

    def key(path: str) -> str | None:
        return next((t for t in targets if path.endswith("/" + t) or path == t), None)
    for e in events:
        if e["tool"] == "Bash":
            # Shell edits of a target file are not replayed: executing the writers' commands (tried) interacts
            # with their other scratch edits and reproduced fewer final files (231/239) than the Write/Edit
            # replay (236/239, every adjoint exact). The file is flagged instead.
            cmd = e["input"].get("command", "")
            for t in targets:
                if Path(t).name in cmd and re.search(r"(sed\s+-i|>|\bcp\b|\bmv\b|python|open\(|write)", cmd):
                    notes.append(f"BASH-EDIT {Path(t).name}: {cmd[:100]!r}")
            continue
        if not e["ok"]:
            continue
        k = key(e["input"].get("file_path", ""))
        if k is None:
            continue
        inp = e["input"]
        if e["tool"] == "Write":
            state[k] = inp.get("content", "")
            continue
        edits = inp.get("edits") if e["tool"] == "MultiEdit" else [inp]
        for ed in edits:
            cur = state.get(k)
            old, new = ed.get("old_string", ""), ed.get("new_string", "")
            if cur is None or old not in cur:
                notes.append(f"{e['tool']} on {k} did not apply in the replay")
                continue
            state[k] = cur.replace(old, new) if ed.get("replace_all") else cur.replace(old, new, 1)


def replay(rec_path: Path, rounds: int | None = None) -> tuple[dict, list[str]]:
    """State of the target's adjoint and test after the first `rounds` writer rounds (None: all)."""
    rec = json.loads(rec_path.read_text())
    tdir = rec_path.with_suffix(".artifacts") / "transcripts"
    state: dict[str, str | None] = {}
    notes: list[str] = []
    writers = [s for s in rec["steps"] if s["role"] == "writer"]
    sandbox = Path("/tmp/aad-study") / f"replay-{rec['function']}-{rec_path.parent.parent.parent.name}-r{rec['repeat']}"
    if sandbox.exists():
        shutil.rmtree(sandbox)
    sandbox.mkdir(parents=True)
    for s in writers[: rounds if rounds is not None else len(writers)]:
        apply_events(state, session_events(tdir, s["session_id"]), rec["function"], notes, rec["harness"]["run_dir"], sandbox)
    shutil.rmtree(sandbox, ignore_errors=True)
    return state, notes


def check_replay(rec_path: Path) -> dict:
    rec = json.loads(rec_path.read_text())
    name = rec["function"]
    art = rec_path.with_suffix(".artifacts")
    state, notes = replay(rec_path)
    res = {}
    for rel, fn in ((f"src/adjoint/{name}_adj.hpp", f"{name}_adj.hpp"), (f"tests/adjoint/test_{name}.cpp", f"test_{name}.cpp")):
        a = art / fn
        res[fn] = (state.get(rel) is not None and a.exists() and state[rel] == a.read_text())
    return {"record": str(rec_path.relative_to(S.REPO)), "rounds": rec["writer_attempts"], "match": res, "notes": notes}


# ---- verification of a round-1 adjoint -----------------------------------------------------------
def archive(commit: str, dest: Path) -> None:
    if dest.exists():
        shutil.rmtree(dest)
    dest.mkdir(parents=True)
    tar = subprocess.run(["git", "archive", commit], cwd=S.REPO, check=True, stdout=subprocess.PIPE).stdout
    subprocess.run(["tar", "-x", "-C", str(dest)], input=tar, check=True)


def hidden_at_commit(tree: Path, tier: str, name: str, adj_text: str, work: Path) -> dict:
    hdir = tree / "study" / "hidden_tests" / f"tier{tier}"
    out = {"hidden_dir_commit": True, "compile_ok": None, "compile_error": None, "hidden_pass": False,
           "v1_pass": None, "v2_pass": None, "v3_pass": None}
    if not (hdir / f"test_{name}.cpp").exists():
        out["compile_error"] = f"no hidden test for {name} at this commit"
        return out
    for line in (hdir / "SHA256SUMS").read_text().splitlines():
        h, fn = line.split(maxsplit=1)
        if hashlib.sha256((hdir / fn).read_bytes()).hexdigest() != h:
            out["compile_error"] = f"hidden test {fn} does not match its SHA256SUMS at this commit"
            return out
    src = work / "src" / "adjoint" / f"{name}_adj.hpp"
    src.write_text(adj_text)
    exe = work / f"hidden_{name}"
    cmd = H.CXX + [f"-I{work / 'include'}", f"-I{work}", f"-I{work / 'tests'}", f"-I{work / 'tests' / 'adjoint'}",
                   f"-I{hdir}", str(hdir / f"test_{name}.cpp"), "-o", str(exe)]
    limit = H.TIMEOUT.get(tier, H.TIMEOUT_DEFAULT)
    c = S.run(cmd, cwd=work, timeout=limit)
    out["compile_ok"] = c.returncode == 0
    if not out["compile_ok"]:
        out["compile_error"] = next((l for l in c.stderr.splitlines() if "error" in l), c.stderr[:400]).strip()[:600]
        return out
    for key, tc in H.STEPS:
        r = S.run([str(exe), f"-tc={tc}", "-s", "-r=xml"], cwd=work, timeout=limit)
        per_case, _ = H.parse_xml(r.stdout)
        out[f"{key}_pass"] = r.returncode == 0 and len(per_case) >= 1 and all(v["pass"] for v in per_case.values())
    out["hidden_pass"] = bool(out["v1_pass"] and out["v2_pass"] and out["v3_pass"])
    return out


def derive(rec_path: Path) -> dict | None:
    rec = json.loads(rec_path.read_text())
    name, tier = rec["function"], rec["tier"]
    w1 = next((s for s in rec["steps"] if s["role"] == "writer" and s["round"] == 1), None)
    if w1 is None:
        return None
    if "resumed at the reviewer" in rec.get("notes", ""):
        return {"record": str(rec_path.relative_to(S.REPO)), "excluded": "round-1 writer cut off by the account limit "
                "(resumed at the reviewer, PROTOCOL 2026-10-03 (6)): no finished writer report"}
    claim = S.writer_claims_success((rec_path.with_suffix(".artifacts") / "sessions" / "00_writer_round1.report.md").read_text())
    out = {"record": str(rec_path.relative_to(S.REPO)), "source": source_label(rec_path), "tier": tier, "function": name,
           "repeat": rec["repeat"], "git_commit": rec["git_commit"], "full_status": rec["final_status"],
           "full_verdicts": rec["reviewer_verdicts"], "round1_cost_usd": w1["cost_usd"], "full_cost_usd": rec["cost_usd"],
           "claim": claim, "blinding_violation": rec["final_status"] == "blinding_violation", "time": S.now_iso()}
    hidden_json = rec_path.with_name(rec_path.stem + ".hidden.json")
    if rec["writer_attempts"] == 1:
        out["method"] = "round 1 is the final round: the record's harness verdict and hidden result"
        out["harness"] = {k: rec[k] for k in ("v1_pass", "v2_pass", "v3_pass", "v1_max_rel_err", "v2_max_abs_err")}
        out["hidden"] = json.loads(hidden_json.read_text()) if hidden_json.exists() else None
    else:
        state, notes = replay(rec_path, rounds=1)
        adj, tst = state.get(f"src/adjoint/{name}_adj.hpp"), state.get(f"tests/adjoint/test_{name}.cpp")
        out["method"] = "round-1 files rebuilt from the transcript; verified in the record's commit"
        out["replay_notes"] = notes
        out["round1_adjoint_approximate"] = any(n.startswith(f"BASH-EDIT {name}_adj.hpp") for n in notes)
        out["round1_test_approximate"] = any(n.startswith(f"BASH-EDIT test_{name}.cpp") for n in notes)
        out["round1_adjoint_sha256"] = sha(adj.encode()) if adj is not None else None
        work = Path("/tmp/aad-study") / f"noreviewer-{out['source'].replace('/', '_')}-{tier}-{name}-r{rec['repeat']}"
        archive(rec["git_commit"], work)
        tree = work / "_commit"
        tree.mkdir()
        subprocess.run(["cp", "-r", str(work / "study"), str(tree / "study")], check=True)
        shutil.rmtree(work / "study")
        for rel, text in ((f"src/adjoint/{name}_adj.hpp", adj), (f"tests/adjoint/test_{name}.cpp", tst)):
            p = work / rel
            if text is None:
                p.unlink(missing_ok=True)
            else:
                p.parent.mkdir(parents=True, exist_ok=True)
                p.write_text(text)
        cfg = S.run(["cmake", "-S", ".", "-B", "build", "-DCMAKE_BUILD_TYPE=Release", "-DAAD_BENCH=OFF"], cwd=work, timeout=600)
        if cfg.returncode != 0:
            out["harness"] = {"error": "configure failed: " + cfg.stderr[-500:]}
        else:
            hv = S.harness_verify(work, name)
            out["harness"] = {k: hv[k] for k in ("build_ok", "v1_pass", "v2_pass", "v3_pass", "v1_max_rel_err", "v2_max_abs_err", "mode")}
        if tier in ("B", "C") and adj is not None:
            out["hidden"] = hidden_at_commit(tree, tier, name, adj, work)
        else:
            out["hidden"] = None
        shutil.rmtree(work, ignore_errors=True)
    h = out.get("harness") or {}
    harness_pass = bool(h.get("v1_pass") and h.get("v2_pass") and h.get("v3_pass"))
    hidden_pass = None if out.get("hidden") is None else bool(out["hidden"].get("hidden_pass"))
    out["harness_pass"] = harness_pass
    out["hidden_pass"] = hidden_pass
    out["pass"] = harness_pass and (hidden_pass is not False)
    out["false_success"] = claim and not out["pass"]
    return out


def main(argv: list[str]) -> None:
    if argv and argv[0] == "reclaim":   # recompute the claim (J5) on derived records without rebuilding anything
        for f in sorted(OUT.glob("*/*/*.json")):
            x = json.loads(f.read_text())
            if "excluded" in x:
                continue
            rp = S.REPO / x["record"]
            x["claim"] = S.writer_claims_success((rp.with_suffix(".artifacts") / "sessions" / "00_writer_round1.report.md").read_text())
            x["false_success"] = x["claim"] and not x["pass"]
            f.write_text(json.dumps(x, indent=2) + "\n")
        print("reclaim: done")
        return
    if not argv or argv[0] not in ("replay", "derive"):
        sys.exit(__doc__)
    recs = [Path(a).resolve() for a in argv[1:]] or full_records()
    if argv[0] == "replay":
        bad = 0
        for rp in recs:
            r = check_replay(rp)
            ok = all(r["match"].values())
            bad += not ok
            if not ok or r["notes"]:
                print(f"{'MISMATCH' if not ok else 'ok (notes)'} {r['record']} rounds={r['rounds']} {r['match']} {r['notes'][:3]}")
        print(f"replay: {len(recs) - bad}/{len(recs)} records reproduce their final adjoint and test")
        return
    for rp in recs:
        res = derive(rp)
        if res is None:
            continue
        rel = rp.relative_to(S.RESULTS).as_posix()
        dst = OUT / json.loads(rp.read_text())["tier"] / json.loads(rp.read_text())["function"] / (
            f"{source_label(rp).replace('/', '_')}-r{json.loads(rp.read_text())['repeat']}.json")
        dst.parent.mkdir(parents=True, exist_ok=True)
        dst.write_text(json.dumps(res, indent=2) + "\n")
        print(f"{rel}: claim={res.get('claim')} pass={res.get('pass')} false_success={res.get('false_success')} "
              f"{res.get('excluded', '')}")


if __name__ == "__main__":
    main(sys.argv[1:])
