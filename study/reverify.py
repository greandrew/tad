#!/usr/bin/env python3
"""Re-run the harness's own V1–V3 verification on finished runs, without re-running any agent.

    study/reverify.py <record.json> [...]

For each record: rebuild the snapshot's source tree from the record's git commit (`git archive`),
put the run's produced adjoint, test and registry (from r<k>.artifacts/) in place, configure and build
as the harness does, run studylib.harness_verify, and rewrite the record's verification fields,
final_status and false_success. The previous record is kept as r<k>.superseded-<n>.json (ignored by
collect.py) and the note says why. Use it only for harness bugs in the verification step (PROTOCOL.md
§7); the agents' work and every other field are unchanged.
"""
from __future__ import annotations

import json
import shutil
import subprocess
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent / "lib"))
import studylib as S  # noqa: E402


def reverify(rec_path: Path, why: str) -> None:
    rec = json.loads(rec_path.read_text())
    name, commit = rec["function"], rec["git_commit"]
    art = S.REPO / rec["harness"]["artifacts_dir"]
    work = Path("/tmp/aad-study") / f"reverify-{rec['tier']}-{name}-{rec['variant']}-r{rec['repeat']}"
    if work.exists():
        shutil.rmtree(work)
    work.mkdir(parents=True)
    tar = subprocess.run(["git", "archive", commit], cwd=S.REPO, check=True, stdout=subprocess.PIPE).stdout
    subprocess.run(["tar", "-x", "-C", str(work)], input=tar, check=True)
    shutil.rmtree(work / "study", ignore_errors=True)
    for src, dst in ((art / f"{name}_adj.hpp", work / "src" / "adjoint" / f"{name}_adj.hpp"),
                     (art / f"test_{name}.cpp", work / "tests" / "adjoint" / f"test_{name}.cpp"),
                     (art / "adjoints.toml", work / "adjoints.toml")):
        if src.exists():
            dst.parent.mkdir(parents=True, exist_ok=True)
            shutil.copy2(src, dst)
    cfg = S.run(["cmake", "-S", ".", "-B", "build", "-DCMAKE_BUILD_TYPE=Release", "-DAAD_BENCH=OFF"], cwd=work, timeout=600)
    if cfg.returncode != 0:
        sys.exit(f"reverify: configure failed for {rec_path}:\n{cfg.stderr[-2000:]}")
    hv = S.harness_verify(work, name)
    (art / "harness_verify.reverify.log").write_text(hv["log"])

    n = 1
    while (rec_path.parent / f"r{rec['repeat']}.superseded-{n}.json").exists():
        n += 1
    sup = rec_path.parent / f"r{rec['repeat']}.superseded-{n}.json"
    shutil.copy2(rec_path, sup)

    agents_claim = bool(rec["false_success"]) or rec["final_status"] == "verified"
    harness_pass = bool(hv["v1_pass"] and hv["v2_pass"] and hv["v3_pass"])
    old_status = rec["final_status"]
    if old_status not in ("blinding_violation", "error"):
        rec["final_status"] = "verified" if (agents_claim and harness_pass) else "failed"
    rec["false_success"] = agents_claim and not harness_pass
    for k in ("v1_max_rel_err", "v2_max_abs_err", "v1_pass", "v2_pass", "v3_pass", "check_stale_ok"):
        rec[k] = hv[k]
    harness_commit = subprocess.run(["git", "rev-parse", "--short", "HEAD"], cwd=S.REPO, stdout=subprocess.PIPE, text=True).stdout.strip()
    rec["notes"] = (rec["notes"] + "; " if rec["notes"] else "") + (
        f"re-verified {S.now_iso()} with harness {harness_commit} ({why}); verification {hv.get('mode')}; "
        f"status {old_status} -> {rec['final_status']}; previous record kept as {sup.name}")
    errs = S.validate_record(rec)
    if errs:
        sys.exit(f"reverify: record does not validate: {errs}")
    rec_path.write_text(json.dumps(rec, indent=2) + "\n")
    shutil.rmtree(work, ignore_errors=True)
    print(f"{rec_path.relative_to(S.REPO)}: {old_status} -> {rec['final_status']} "
          f"(v1 {rec['v1_max_rel_err']}, v2 {rec['v2_max_abs_err']}, v3 {rec['v3_pass']}, {hv.get('mode')})")


if __name__ == "__main__":
    if len(sys.argv) < 2:
        sys.exit(__doc__)
    for a in sys.argv[1:]:
        reverify(Path(a).resolve(), "harness verification matched no test case: names not per protocol step")
