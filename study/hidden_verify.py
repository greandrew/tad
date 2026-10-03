#!/usr/bin/env python3
"""Run the experimenter's hidden V1-V3 test on the adjoint each Tier B / Tier C run produced.

    study/hidden_verify.py <record.json> [...]
    study/hidden_verify.py --tier B          # every r<k>.json under study/results/runs/B/ (likewise C)

For each record: rebuild the source tree of the record's git commit (`git archive`, without study/),
put the run's adjoint (r<k>.artifacts/<name>_adj.hpp) in place, compile the frozen hidden test
study/hidden_tests/<tier>/test_<name>.cpp against it, run it once per protocol step ("hidden V1: *",
"hidden V2: *", "hidden V3: *"), and write r<k>.hidden.json next to the record. The run record itself
is never changed (PROTOCOL.md §12 and the amendment of 2026-09-25): a repeat verified by its own test
that fails here is a post-hoc failure, reported by the tier report, not re-run.

Before anything is compiled, every hidden-test file is checked against study/hidden_tests/<tier>/
SHA256SUMS, and the sha256 of SHA256SUMS against the value PROTOCOL.md records for that tier (§12 for
Tier B, §13 for Tier C: the first "the sha256 of `SHA256SUMS` is `…`" after the paragraph's mention of
`study/hidden_tests/tier<T>/SHA256SUMS`); a mismatch stops the script (the tests are frozen). A hidden test that does not compile against the run's adjoint
is recorded as `compile_ok: false` with the compiler's first error, so a signature deviation
(DESIGN.md §4) is visible and can be judged by hand.
"""
from __future__ import annotations

import hashlib
import json
import re
import shutil
import subprocess
import sys
import xml.etree.ElementTree as ET
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent / "lib"))
import studylib as S  # noqa: E402

CXX = ["g++", "-std=c++20", "-O2", "-Wall", "-Wextra"]
STEPS = (("v1", "hidden V1: *"), ("v2", "hidden V2: *"), ("v3", "hidden V3: *"))
TIMEOUT = {"B": 1800}   # seconds per compile and per protocol step; Tier C's host-only layers need longer
TIMEOUT_DEFAULT = 7200


def sha256(p: Path) -> str:
    return hashlib.sha256(p.read_bytes()).hexdigest()


def check_frozen(tier: str) -> tuple[Path, str]:
    d = S.STUDY / "hidden_tests" / f"tier{tier}"
    sums = d / "SHA256SUMS"
    if not sums.exists():
        sys.exit(f"hidden_verify: no {sums}")
    recorded = re.findall(rf"study/hidden_tests/tier{tier}/SHA256SUMS`[^`]*?the sha256\s+of `SHA256SUMS` is `([0-9a-f]{{64}})`",
                          (S.STUDY / "PROTOCOL.md").read_text(), re.S)
    if not recorded:
        sys.exit(f"hidden_verify: PROTOCOL.md records no sha256 of the tier {tier} SHA256SUMS")
    got = sha256(sums)
    if got != recorded[0]:
        sys.exit(f"hidden_verify: SHA256SUMS is {got}, PROTOCOL.md records {recorded[0]}: the hidden tests changed")
    for line in sums.read_text().splitlines():
        h, name = line.split(maxsplit=1)
        if sha256(d / name) != h:
            sys.exit(f"hidden_verify: {d / name} does not match SHA256SUMS: the hidden tests changed")
    return d, got


def parse_xml(xml: str) -> tuple[dict[str, dict], str]:
    """doctest -r=xml: per test case {pass, first_failure}, and every message text (the drivers'
    'V1 max rel err ...' summary lines) joined for studylib.parse_verify_output."""
    res, texts = {}, []
    try:
        root = ET.fromstring(xml[xml.index("<?xml"):] if "<?xml" in xml else xml)
    except (ET.ParseError, ValueError):
        return res, xml
    for tc in root.iter("TestCase"):
        if tc.get("skipped") == "true":   # filtered out by -tc: listed, not run
            continue
        o = tc.find("OverallResultsAsserts")
        first = next(((e.findtext("Info") or "".join(e.itertext())) for e in tc.iter("Expression")
                      if e.get("success") == "false"), None)
        res[tc.get("name")] = {"pass": o is not None and o.get("test_case_success") == "true",
                               "first_failure": " ".join(first.split()) if first else None}
        texts += ["".join(m.itertext()) for m in tc.iter("Message")]
    return res, "\n".join(texts)


def hidden_verify(rec_path: Path, hdir: Path, sums_sha: str) -> dict:
    rec = json.loads(rec_path.read_text())
    name, commit, tier = rec["function"], rec["git_commit"], rec["tier"]
    art = S.REPO / rec["harness"]["artifacts_dir"]
    adj = art / f"{name}_adj.hpp"
    out = {
        "record": str(rec_path.relative_to(S.REPO)), "tier": tier, "function": name, "variant": rec["variant"],
        "repeat": rec["repeat"], "record_status": rec["final_status"], "time": S.now_iso(),
        "harness_commit": subprocess.run(["git", "rev-parse", "--short", "HEAD"], cwd=S.REPO,
                                         stdout=subprocess.PIPE, text=True).stdout.strip(),
        "hidden_sums_sha256": sums_sha, "adjoint_sha256": sha256(adj) if adj.exists() else None,
        "compile_ok": None, "compile_error": None, "cases": {}, "v1_pass": None, "v2_pass": None,
        "v3_pass": None, "v1_max_rel_err": None, "v2_max_abs_err": None, "hidden_pass": False,
    }
    if not adj.exists():
        out["compile_error"] = "the run produced no adjoint"
        return out
    work = Path("/tmp/aad-study") / f"hidden-{tier}-{name}-{rec['variant']}-r{rec['repeat']}"
    if work.exists():
        shutil.rmtree(work)
    work.mkdir(parents=True)
    tar = subprocess.run(["git", "archive", commit], cwd=S.REPO, check=True, stdout=subprocess.PIPE).stdout
    subprocess.run(["tar", "-x", "-C", str(work)], input=tar, check=True)
    shutil.rmtree(work / "study", ignore_errors=True)
    (work / "src" / "adjoint").mkdir(parents=True, exist_ok=True)
    shutil.copy2(adj, work / "src" / "adjoint" / adj.name)
    exe = work / f"hidden_{name}"
    cmd = CXX + [f"-I{work / 'include'}", f"-I{work}", f"-I{work / 'tests'}", f"-I{work / 'tests' / 'adjoint'}",
                 f"-I{hdir}", str(hdir / f"test_{name}.cpp"), "-o", str(exe)]
    limit = TIMEOUT.get(tier, TIMEOUT_DEFAULT)
    c = S.run(cmd, cwd=work, timeout=limit)
    out["compile_ok"] = c.returncode == 0
    log = ["$ " + " ".join(cmd), c.stdout[-4000:], c.stderr[-8000:]]
    if not out["compile_ok"]:
        err = next((l for l in c.stderr.splitlines() if "error" in l), c.stderr[:400])
        out["compile_error"] = err.strip()[:600]
    else:
        for key, tc in STEPS:
            r = S.run([str(exe), f"-tc={tc}", "-s", "-r=xml"], cwd=work, timeout=limit)
            log.append(f"$ {exe.name} -tc={tc!r} -r=xml\n" + r.stdout[-20000:])
            per_case, text = parse_xml(r.stdout)
            out["cases"].update(per_case)
            out[f"{key}_pass"] = r.returncode == 0 and len(per_case) >= 1 and all(c["pass"] for c in per_case.values())
            p = S.parse_verify_output(text)
            if key == "v1":
                out["v1_max_rel_err"] = p["v1_max_rel_err"]
            if key == "v2":
                out["v2_max_abs_err"] = p["v2_max_abs_err"]
        out["hidden_pass"] = bool(out["v1_pass"] and out["v2_pass"] and out["v3_pass"])
    (art / "hidden_verify.log").write_text("\n".join(log))
    shutil.rmtree(work, ignore_errors=True)
    return out


def main(argv: list[str]) -> None:
    if not argv:
        sys.exit(__doc__)
    if argv[0] == "--tier":
        tier = argv[1]
        recs = sorted((S.STUDY / "results" / "runs" / tier).glob("*/*/r[0-9].json"))
    else:
        recs = [Path(a).resolve() for a in argv]
        tier = json.loads(recs[0].read_text())["tier"]
    if tier == "D-maint":
        # Tier D1 maintenance records: the hidden test of the function's own tier (B or C), run against the
        # mutated forward of the record's commit; Tier A functions have no hidden test.
        by_tier: dict[str, list[Path]] = {}
        for rp in recs:
            ff = json.loads(rp.read_text())["forward_file"]
            t = {"tierB": "B", "tierC": "C"}.get(Path(ff).parent.name)
            if t:
                by_tier.setdefault(t, []).append(rp)
        for t, rs in by_tier.items():
            run_records(rs, *check_frozen(t))
        return
    run_records(recs, *check_frozen(tier))


def run_records(recs: list[Path], hdir: Path, sums_sha: str) -> None:
    for rp in recs:
        res = hidden_verify(rp, hdir, sums_sha)
        dst = rp.with_name(rp.stem + ".hidden.json")
        dst.write_text(json.dumps(res, indent=2) + "\n")
        state = ("PASS" if res["hidden_pass"] else "FAIL") if res["compile_ok"] else f"NO BUILD ({res['compile_error']})"
        print(f"{dst.relative_to(S.REPO)}: {state} (record {res['record_status']}; v1 {res['v1_max_rel_err']}, "
              f"v2 {res['v2_max_abs_err']}, v3 {res['v3_pass']})")


if __name__ == "__main__":
    main(sys.argv[1:])
