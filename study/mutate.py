#!/usr/bin/env python3
"""Tier D1 mutations of verified forward functions (study/tierD_plan.md §2b, specs in study/tierD/mutations.toml).

    study/mutate.py list                       # every (function, class) in the specs
    study/mutate.py check [<name> <M>]         # validate specs on the current files (no tree change):
                                               #   each `old` unique and in its scope, the edit reversible,
                                               #   the registry hash changed exactly when expected
    study/mutate.py apply <name> <M>           # branch tierD/mut/<name>-<M> from HEAD, apply, commit
    study/mutate.py revert                     # back to the base branch (the mutation branch is kept)
    study/mutate.py detect <name> <M> [--no-build]
                                               # on an applied mutation: hook, check_stale, the old adjoint's
                                               # own test and (Tier B/C) hidden test against the mutated forward
                                               # -> study/results/tierD/maint/<name>/<M>.detect.json

Deterministic: the same base commit and spec give the same tree and, with author/committer dates pinned to the
base commit's, the same commit hash. Reversible: `check` applies each spec backwards and requires the original
bytes; `revert` returns to the base branch, whose tree never carried the mutation.
"""
from __future__ import annotations

import hashlib
import json
import os
import re
import shutil
import subprocess
import sys
import tomllib
from pathlib import Path

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE / "lib"))
import studylib as S  # noqa: E402

SPECS = HERE / "tierD" / "mutations.toml"
STATE = HERE / "results" / "tierD" / "maint" / ".mutate_state.json"   # base branch of the applied mutation
MARK = re.compile(r"AAD-FORWARD-BEGIN\s+(\w+)(.*?)AAD-FORWARD-END\s+\1", re.S)
CONTROL = {"M8a", "M8b"}                 # must leave the registry hash unchanged
VALUE_PRESERVING = {"M8a", "M8b", "M8c", "M8d"}


def specs() -> list[dict]:
    return tomllib.loads(SPECS.read_text())["mutation"]


def spec(name: str, cls: str) -> dict:
    s = [m for m in specs() if m["function"] == name and m["class"] == cls]
    if len(s) != 1:
        sys.exit(f"mutate: {len(s)} specs for {name} {cls}")
    return s[0]


def registry() -> list[dict]:
    return tomllib.loads((S.REPO / "adjoints.toml").read_text())["function"]


def entry(name: str) -> dict:
    e = next((x for x in registry() if x["name"] == name), None)
    if e is None:
        sys.exit(f"mutate: {name} is not registered")
    return e


def region_hash(text: str, name: str) -> str | None:
    """tools/check_stale.py's hash of the marked region (whitespace runs collapsed)."""
    for m in MARK.finditer(text):
        if m.group(1) == name:
            return hashlib.sha256(re.sub(r"\s+", " ", m.group(2)).strip().encode()).hexdigest()
    return None


def region_span(text: str, name: str) -> tuple[int, int]:
    for m in MARK.finditer(text):
        if m.group(1) == name:
            return m.start(2), m.end(2)
    sys.exit(f"mutate: no marked region {name}")


def transform(text: str, sp: dict, backwards: bool = False) -> str:
    edits = sp["edit"][::-1] if backwards else sp["edit"]
    for ed in edits:
        old, new = (ed["new"], ed["old"]) if backwards else (ed["old"], ed["new"])
        n = text.count(old)
        if n != 1:
            raise ValueError(f"{sp['function']} {sp['class']}: `{old[:60]}` occurs {n} times")
        if not backwards:
            a, b = region_span(text, sp["function"])
            i = text.index(old)
            inside = a <= i and i + len(old) <= b
            if (ed.get("scope", "region") == "region") != inside:
                raise ValueError(f"{sp['function']} {sp['class']}: `{old[:60]}` is {'inside' if inside else 'outside'} "
                                 f"the region but scope = {ed.get('scope', 'region')}")
        text = text.replace(old, new)
    return text


def dependents(name: str) -> list[str]:
    """Registry-transitive dependents of `name` (what check_stale.py must report as STALE (transitive))."""
    reg = registry()
    out, frontier = set(), {name}
    while frontier:
        nxt = {e["name"] for e in reg if set(e.get("depends_on", [])) & frontier} - out - {name}
        out |= nxt
        frontier = nxt
    return sorted(out)


def git(*args: str, check: bool = True, env: dict | None = None) -> str:
    r = subprocess.run(["git", *args], cwd=S.REPO, capture_output=True, text=True, env=env)
    if check and r.returncode:
        sys.exit(f"mutate: git {' '.join(args)} failed: {r.stderr.strip()}")
    return r.stdout.strip()


# ---- commands --------------------------------------------------------------------------------------
def cmd_check(name: str | None, cls: str | None) -> int:
    bad = 0
    for sp in specs():
        if name and (sp["function"], sp["class"]) != (name, cls):
            continue
        path = S.REPO / entry(sp["function"])["forward"]
        orig = path.read_text()
        try:
            mut = transform(orig, sp)
            back = transform(mut, sp, backwards=True)
        except ValueError as e:
            print(f"FAIL {e}")
            bad += 1
            continue
        h0, h1 = region_hash(orig, sp["function"]), region_hash(mut, sp["function"])
        flagged = h0 != h1
        expect = sp["class"] not in CONTROL
        ok = back == orig and flagged == expect
        bad += not ok
        print(f"{'ok  ' if ok else 'FAIL'} {sp['function']:16s} {sp['class']:4s} hash {'changes' if flagged else 'kept   '}"
              f"{'' if back == orig else ' NOT REVERSIBLE'}  {sp['intent']}")
    print(f"check: {bad} problem(s)")
    return 1 if bad else 0


def cmd_apply(name: str, cls: str) -> None:
    if git("status", "--porcelain", "--untracked-files=no"):
        sys.exit("mutate: the working tree has uncommitted tracked changes")
    if STATE.exists():
        sys.exit(f"mutate: a mutation is already applied ({STATE.read_text().strip()}); run `mutate.py revert`")
    sp = spec(name, cls)
    base_branch = git("rev-parse", "--abbrev-ref", "HEAD")
    base = git("rev-parse", "HEAD")
    branch = f"{os.environ.get('MUTATE_BRANCH_PREFIX', 'tierD/mut')}/{name}-{cls}"   # detection in a side worktree: tierD/detect
    path = S.REPO / entry(name)["forward"]
    if git("rev-parse", "--verify", "--quiet", branch, check=False):
        # applied before (detection, then the agent run): reuse it if it is this spec on this base
        if git("rev-parse", f"{branch}^") != base:
            sys.exit(f"mutate: branch {branch} exists on another base; delete it first")
        want = transform(path.read_text(), sp)
        if git("show", f"{branch}:{path.relative_to(S.REPO).as_posix()}") != want.rstrip("\n"):
            sys.exit(f"mutate: branch {branch} does not carry this spec; delete it first")
        git("switch", branch)
    else:
        path.write_text(transform(path.read_text(), sp))
        git("switch", "-c", branch)
        git("add", str(path.relative_to(S.REPO)))
        date = git("log", "-1", "--format=%cI", base)
        env = dict(os.environ, GIT_AUTHOR_DATE=date, GIT_COMMITTER_DATE=date)
        git("commit", "-q", "-m", f"study(D1): mutation {cls} of {name}\n\n{sp['intent']}", env=env)
    STATE.parent.mkdir(parents=True, exist_ok=True)
    STATE.write_text(json.dumps({"function": name, "class": cls, "branch": branch, "base_branch": base_branch,
                                 "base_commit": base, "commit": git("rev-parse", "HEAD")}) + "\n")
    print(f"applied {cls} to {name} on {branch} at {git('rev-parse', '--short', 'HEAD')} (base {base[:7]} {base_branch})")


def cmd_revert() -> None:
    if not STATE.exists():
        sys.exit("mutate: no mutation applied")
    st = json.loads(STATE.read_text())
    if git("status", "--porcelain", "--untracked-files=no"):
        sys.exit("mutate: uncommitted tracked changes on the mutation branch; not switching")
    git("switch", st["base_branch"])
    STATE.unlink()
    print(f"reverted to {st['base_branch']} ({st['branch']} kept at {st['commit'][:7]})")


def build_old_test(name: str, tier: str | None, out: dict) -> None:
    """The installed adjoint and its installed test, built against the mutated forward (the tree as committed)."""
    commit = git("rev-parse", "HEAD")
    work = Path("/tmp/aad-study") / f"d1-{name}"
    if work.exists():
        shutil.rmtree(work)
    work.mkdir(parents=True)
    tar = subprocess.run(["git", "archive", commit], cwd=S.REPO, check=True, stdout=subprocess.PIPE).stdout
    subprocess.run(["tar", "-x", "-C", str(work)], input=tar, check=True)
    hdir = work / "study" / "hidden_tests" / f"tier{tier}" if tier in ("B", "C") else None
    if hdir is not None:
        shutil.copytree(hdir, work / "_hidden")
    shutil.rmtree(work / "study")
    cfg = S.run(["cmake", "-S", ".", "-B", "build", "-DCMAKE_BUILD_TYPE=Release", "-DAAD_BENCH=OFF"], cwd=work, timeout=900)
    b = S.run(["cmake", "--build", "build", "-j", "--target", f"adjoint_{name}"], cwd=work, timeout=3600) if cfg.returncode == 0 else cfg
    out["old_test_build_ok"] = b.returncode == 0
    exe = work / "build" / "tests" / f"adjoint_{name}"
    if b.returncode == 0 and exe.exists():
        res = {}
        for key, tc in (("v1", "V1 finite difference: *"), ("v2", "V2 dot-product: *"), ("v3", "V3 contract: *")):
            r = S.run([str(exe), f"-tc={tc}", "-s"], cwd=work, timeout=7200)
            ran = re.search(r"test cases:\s+(\d+)\s+\|\s+(\d+) passed\s+\|\s+(\d+) failed", r.stdout)
            n = int(ran.group(1)) if ran else 0
            if n == 0:   # cases not named per protocol step: the whole executable (harness fallback)
                r = S.run([str(exe), "-s"], cwd=work, timeout=7200)
                ran = re.search(r"test cases:\s+(\d+)\s+\|\s+(\d+) passed\s+\|\s+(\d+) failed", r.stdout)
            p = S.parse_verify_output(r.stdout)
            res[key] = {"pass": r.returncode == 0 and ran is not None and int(ran.group(3)) == 0,
                        "v1_max_rel_err": p["v1_max_rel_err"], "v2_max_abs_err": p["v2_max_abs_err"], "v3": p["v3"]}
        out["old_adjoint_own_test"] = res
        out["old_adjoint_fails_v1_or_v2"] = not (res["v1"]["pass"] and res["v2"]["pass"])
    else:
        out["old_adjoint_own_test"] = {"error": (b.stderr or b.stdout)[-1500:]}
        out["old_adjoint_fails_v1_or_v2"] = None
    if hdir is not None:
        sys.path.insert(0, str(HERE))
        import hidden_verify as H  # noqa: E402
        hexe = work / f"hidden_{name}"
        cmd = H.CXX + [f"-I{work / 'include'}", f"-I{work}", f"-I{work / 'tests'}", f"-I{work / 'tests' / 'adjoint'}",
                       f"-I{work / '_hidden'}", str(work / "_hidden" / f"test_{name}.cpp"), "-o", str(hexe)]
        c = S.run(cmd, cwd=work, timeout=7200)
        h = {"compile_ok": c.returncode == 0}
        if c.returncode == 0:
            for key, tc in H.STEPS:
                r = S.run([str(hexe), f"-tc={tc}", "-s", "-r=xml"], cwd=work, timeout=7200)
                per_case, _ = H.parse_xml(r.stdout)
                h[f"{key}_pass"] = r.returncode == 0 and len(per_case) >= 1 and all(v["pass"] for v in per_case.values())
            h["hidden_pass"] = all(h.get(f"{k}_pass") for k in ("v1", "v2", "v3"))
        else:
            h["compile_error"] = c.stderr[-800:]
        out["old_adjoint_hidden_test"] = h
    shutil.rmtree(work, ignore_errors=True)


def cmd_detect(name: str, cls: str, build: bool) -> None:
    if not STATE.exists() or json.loads(STATE.read_text())["function"] != name or json.loads(STATE.read_text())["class"] != cls:
        sys.exit(f"mutate: {name} {cls} is not the applied mutation")
    st = json.loads(STATE.read_text())
    e = entry(name)
    fwd = S.REPO / e["forward"]
    env = {k: v for k, v in os.environ.items() if k != "CLAUDE_PROJECT_DIR"}
    hook_env = dict(env, CLAUDE_PROJECT_DIR=str(S.REPO))
    payload = json.dumps({"hook_event_name": "PostToolUse", "tool_name": "Edit", "tool_input": {"file_path": str(fwd)}})
    hk = subprocess.run([sys.executable, "tools/check_stale.py", "--hook"], cwd=S.REPO, input=payload,
                        capture_output=True, text=True, env=hook_env)
    cs = subprocess.run([sys.executable, "tools/check_stale.py"], cwd=S.REPO, capture_output=True, text=True, env=env)
    direct = sorted(re.findall(r"(?m)^STALE: (\w+) ", cs.stdout))
    trans = sorted(re.findall(r"(?m)^STALE \(transitive\): (\w+)", cs.stdout))
    exp_direct = [] if cls in CONTROL else [name]
    exp_trans = [] if cls in CONTROL else dependents(name)
    tier = {"tierB": "B", "tierC": "C"}.get(Path(e["forward"]).parent.name)
    out = {"function": name, "class": cls, "intent": spec(name, cls)["intent"], "tier_of_function": tier or "A",
           "mutation_commit": st["commit"], "base_commit": st["base_commit"], "time": S.now_iso(),
           "hook": {"exit": hk.returncode, "message": hk.stderr.strip(), "flags_target": name in hk.stderr},
           "check_stale": {"exit": cs.returncode, "stale": direct, "stale_transitive": trans, "output": cs.stdout.strip()},
           "expected": {"stale": exp_direct, "stale_transitive": exp_trans},
           "detection_as_expected": direct == exp_direct and trans == exp_trans
                                    and (hk.returncode == 2) == (cls not in CONTROL)}
    if build and cls not in VALUE_PRESERVING:
        build_old_test(name, tier, out)
    dst = STATE.parent / name / f"{cls}.detect.json"
    dst.parent.mkdir(parents=True, exist_ok=True)
    dst.write_text(json.dumps(out, indent=2) + "\n")
    print(f"{name} {cls}: hook exit {hk.returncode}, stale {direct} + transitive {len(trans)}, as expected: "
          f"{out['detection_as_expected']}; old adjoint fails V1/V2: {out.get('old_adjoint_fails_v1_or_v2', 'n/a')}")


def main(a: list[str]) -> None:
    if not a:
        sys.exit(__doc__)
    if a[0] == "list":
        for sp in specs():
            print(f"{sp['function']:16s} {sp['class']:4s} {sp['intent']}")
    elif a[0] == "check":
        sys.exit(cmd_check(a[1] if len(a) > 2 else None, a[2] if len(a) > 2 else None))
    elif a[0] == "apply" and len(a) == 3:
        cmd_apply(a[1], a[2])
    elif a[0] == "revert":
        cmd_revert()
    elif a[0] == "detect" and len(a) >= 3:
        cmd_detect(a[1], a[2], build="--no-build" not in a)
    else:
        sys.exit(__doc__)


if __name__ == "__main__":
    main(sys.argv[1:])
