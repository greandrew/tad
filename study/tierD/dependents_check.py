#!/usr/bin/env python3
"""Tier D1: do the transitive dependents' *old* adjoints survive a re-derived callee? (free; no session)

    study/tierD/dependents_check.py [record ...]     # default: every D-maint record of a function with dependents

For each maintenance run whose re-derivation was verified: the tree of the run's commit (the mutated forward),
the run's re-derived adjoint and test in place of the target's, and every registry-transitive dependent left with
its installed (old) adjoint and test — what the production policy's signature rule would leave alone. Each
dependent's own test is built and run per protocol step (V1, V2, V3), and for Tier B/C dependents the frozen
hidden test too. A dependent whose old adjoint passes is one the hash rule re-derives needlessly; one that fails
is one the signature rule would miss. Also recorded: whether the target adjoint's signature changed (the
signature rule's trigger). Output: study/results/tierD/maint/<name>/<class>.r<k>.dependents.json.
"""
from __future__ import annotations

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
import mutate as M  # noqa: E402

SIG = re.compile(r"template\s*<[^>]*>\s*(?:AAD_HD|AAD_HOST)?\s*void\s+(\w+_adj)\s*\(([^)]*)\)", re.S)


def signature(text: str, name: str) -> str | None:
    for m in SIG.finditer(text):
        if m.group(1) == f"{name}_adj":
            return re.sub(r"\s+", " ", m.group(2)).strip()
    return None


def run_steps(exe: Path, cwd: Path, timeout: int) -> dict:
    res = {}
    for key, tc in (("v1", "V1 finite difference: *"), ("v2", "V2 dot-product: *"), ("v3", "V3 contract: *")):
        r = S.run([str(exe), f"-tc={tc}", "-s"], cwd=cwd, timeout=timeout)
        ran = re.search(r"test cases:\s+(\d+)\s+\|\s+(\d+) passed\s+\|\s+(\d+) failed", r.stdout)
        if ran is None or int(ran.group(1)) == 0:
            r = S.run([str(exe), "-s"], cwd=cwd, timeout=timeout)
            ran = re.search(r"test cases:\s+(\d+)\s+\|\s+(\d+) passed\s+\|\s+(\d+) failed", r.stdout)
        res[key] = r.returncode == 0 and ran is not None and int(ran.group(3)) == 0
    res["pass"] = all(res.values())
    return res


def check(rec_path: Path) -> dict | None:
    rec = json.loads(rec_path.read_text())
    name, cls = rec["function"], rec["variant"].removeprefix("maint-")
    deps = M.dependents(name)
    if not deps:
        return None
    out = {"record": str(rec_path.relative_to(S.REPO)), "function": name, "class": cls, "git_commit": rec["git_commit"],
           "record_status": rec["final_status"], "dependents": {}, "time": S.now_iso()}
    art = rec_path.with_suffix(".artifacts")
    adj = art / f"{name}_adj.hpp"
    if rec["final_status"] != "verified" or not adj.exists():
        out["skipped"] = "re-derivation not verified"
        return out
    work = Path("/tmp/aad-study") / f"deps-{name}-{cls}-r{rec['repeat']}"
    if work.exists():
        shutil.rmtree(work)
    work.mkdir(parents=True)
    tar = subprocess.run(["git", "archive", rec["git_commit"]], cwd=S.REPO, check=True, stdout=subprocess.PIPE).stdout
    subprocess.run(["tar", "-x", "-C", str(work)], input=tar, check=True)
    hroot = work / "_hidden"
    shutil.copytree(work / "study" / "hidden_tests", hroot)
    shutil.rmtree(work / "study")
    old_text = (work / "src" / "adjoint" / f"{name}_adj.hpp").read_text()
    old_sig = signature(old_text, name)
    new_text = adj.read_text()
    out["signature_changed"] = old_sig != signature(new_text, name)
    (work / "src" / "adjoint" / f"{name}_adj.hpp").write_text(new_text)
    tst = art / f"test_{name}.cpp"
    if tst.exists():
        shutil.copy2(tst, work / "tests" / "adjoint" / tst.name)
    cfg = S.run(["cmake", "-S", ".", "-B", "build", "-DCMAKE_BUILD_TYPE=Release", "-DAAD_BENCH=OFF"], cwd=work, timeout=900)
    reg = {e["name"]: e for e in M.registry()}
    for d in deps:
        r = {"installed_adjoint_sha256": S.sha256_file(work / reg[d]["adjoint"])}
        b = S.run(["cmake", "--build", "build", "-j", "--target", f"adjoint_{d}"], cwd=work, timeout=7200) if cfg.returncode == 0 else cfg
        r["build_ok"] = b.returncode == 0
        exe = work / "build" / "tests" / f"adjoint_{d}"
        r["own_test"] = run_steps(exe, work, 14400) if r["build_ok"] and exe.exists() else {"pass": False, "error": b.stderr[-600:]}
        t = {"tierB": "B", "tierC": "C"}.get(Path(reg[d]["forward"]).parent.name)
        hd = hroot / f"tier{t}" if t else None
        if hd is not None and (hd / f"test_{d}.cpp").exists():
            hexe = work / f"hidden_{d}"
            cmd = H.CXX + [f"-I{work / 'include'}", f"-I{work}", f"-I{work / 'tests'}", f"-I{work / 'tests' / 'adjoint'}",
                           f"-I{hd}", str(hd / f"test_{d}.cpp"), "-o", str(hexe)]
            c = S.run(cmd, cwd=work, timeout=7200)
            h = {"compile_ok": c.returncode == 0}
            if c.returncode == 0:
                for key, tc in H.STEPS:
                    rr = S.run([str(hexe), f"-tc={tc}", "-s", "-r=xml"], cwd=work, timeout=14400)
                    per_case, _ = H.parse_xml(rr.stdout)
                    h[f"{key}_pass"] = rr.returncode == 0 and len(per_case) >= 1 and all(v["pass"] for v in per_case.values())
                h["pass"] = all(h.get(f"{k}_pass") for k in ("v1", "v2", "v3"))
            r["hidden_test"] = h
        out["dependents"][d] = r
        print(f"  {name} {cls} r{rec['repeat']} -> {d}: own {r['own_test'].get('pass')}, hidden {r.get('hidden_test', {}).get('pass')}", flush=True)
    # Control: the direct dependents' own tests with the *stale* callee adjoint (the installed one) against the
    # mutated forward. They should fail; if they pass, the dependent's test cannot see the callee's change and its
    # pass above is no evidence.
    (work / "src" / "adjoint" / f"{name}_adj.hpp").write_text(old_text)
    out["control_stale_callee"] = {}
    for d in [e for e in deps if name in reg[e].get("depends_on", [])]:
        b = S.run(["cmake", "--build", "build", "-j", "--target", f"adjoint_{d}"], cwd=work, timeout=7200)
        exe = work / "build" / "tests" / f"adjoint_{d}"
        res = run_steps(exe, work, 14400) if b.returncode == 0 and exe.exists() else {"pass": None, "error": b.stderr[-600:]}
        out["control_stale_callee"][d] = res
        print(f"  control {name} {cls} r{rec['repeat']} -> {d} with the stale callee adjoint: own {res.get('pass')}", flush=True)
    shutil.rmtree(work, ignore_errors=True)
    return out


def main(argv: list[str]) -> None:
    recs = [Path(a).resolve() for a in argv] or sorted((S.RESULTS / "runs" / "D-maint").glob("*/*/r[0-9].json"))
    for rp in recs:
        res = check(rp)
        if res is None:
            continue
        rec = json.loads(rp.read_text())
        dst = S.RESULTS / "tierD" / "maint" / rec["function"] / f"{res['class']}.r{rec['repeat']}.dependents.json"
        dst.parent.mkdir(parents=True, exist_ok=True)
        dst.write_text(json.dumps(res, indent=2) + "\n")


if __name__ == "__main__":
    main(sys.argv[1:])
