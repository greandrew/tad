#!/usr/bin/env python3
"""One blinded derivation run (study/PROTOCOL.md §"Run procedure").

    derive_run.py <tier> <file>::<name> <variant> <repeat> [--keep] [--selftest-blinding]

Called by study/run_derivation.sh. Every Claude Code session is fresh and non-interactive
(`claude -p`), the writer→reviewer loop is driven by this script (at most variant.max_rounds
rounds), the final V1–V3 verification is the harness's own, and the transcripts of every session
are scanned for reads of denied paths before the record is written.

Exit codes: 0 verified · 1 failed · 2 error · 3 blinding violation · 4 harness/usage error ·
5 model pin violated (the record is written; the run must be repeated under the same index) ·
6 account usage limit reached (no record: the run is aborted, its artefacts are kept as
r<k>.aborted-<n>.artifacts, and the same index is run again once the limit has reset).

--resume-writer <r<k>.aborted-<n>.artifacts> (Session C4, experimenter's decision "minimise the cost"): a run
whose writer finished its adjoint and test but was cut off by the usage limit before its registry step and
report is resumed at the reviewer. The writer's files are copied into a fresh snapshot, the harness does
the writer's mechanical step 7 (status = "review", depends_on from the installed entry, check_stale
--update), and the aborted writer session counts as round 1 (its cost, tokens and transcripts are kept).
"""
from __future__ import annotations

import argparse
import json
import os
import re
import shutil
import sys
import time
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))
import studylib as S  # noqa: E402

STATUS_EXIT = {"verified": 0, "failed": 1, "error": 2, "blinding_violation": 3}


def load_variant(name: str) -> tuple[dict, Path]:
    p = S.STUDY / "variants" / f"{name}.json"
    # Tier D1 maintenance runs: variant maint-M<k> is variants/maint.json with mutation class M<k>
    # (one record directory per class: runs/D-maint/<name>/maint-M<k>/r<r>.json).
    m = re.fullmatch(r"maint-(M[1-8][a-z]?)", name)
    if not p.exists() and m:
        p = S.STUDY / "variants" / "maint.json"
        v = json.loads(p.read_text())
        v["mutation"] = m.group(1)
        return v, p
    if not p.exists():
        sys.exit(f"study: unknown variant {name!r} (no {p})")
    return json.loads(p.read_text()), p


def env_or(key: str, default, cast=None):
    v = os.environ.get(key)
    return (cast or type(default))(v) if v not in (None, "") else default


def subagent_handbacks(cwd: Path, sid: str) -> list[str]:
    """The reports subagents (skill forks, Agent calls) handed back in this session."""
    msgs = []
    for f in S.transcript_files(cwd, sid):
        if f.name == f"{sid}.jsonl":
            continue
        for line in f.read_text().splitlines():
            try:
                rec = json.loads(line)
            except Exception:
                continue
            m = rec.get("message")
            if not isinstance(m, dict) or not isinstance(m.get("content"), list):
                continue
            for b in m["content"]:
                if isinstance(b, dict) and b.get("type") == "tool_use" and b.get("name") == "SubagentHandback":
                    msgs.append(str((b.get("input") or {}).get("message", "")))
    return msgs


def prebuild(run_dir: Path, log: Path) -> tuple[bool, float]:
    t0 = time.monotonic()
    cfg = S.run(["cmake", "-S", ".", "-B", "build", "-DCMAKE_BUILD_TYPE=Release", "-DAAD_BENCH=OFF"], cwd=run_dir, timeout=600)
    bld = S.run(["cmake", "--build", "build", "-j"], cwd=run_dir, timeout=1800) if cfg.returncode == 0 else cfg
    log.write_text("$ cmake -S . -B build -DCMAKE_BUILD_TYPE=Release -DAAD_BENCH=OFF\n" + cfg.stdout + cfg.stderr
                   + "\n$ cmake --build build -j\n" + bld.stdout + bld.stderr)
    return cfg.returncode == 0 and bld.returncode == 0, time.monotonic() - t0


def main() -> int:
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("tier")
    ap.add_argument("target", help="src/forward/<file>.hpp::<name>")
    ap.add_argument("variant")
    ap.add_argument("repeat", type=int)
    ap.add_argument("--keep", action="store_true", help="keep the snapshot directory after the run")
    ap.add_argument("--selftest-blinding", action="store_true",
                    help="instead of a derivation, run one session that deliberately reads a denied path and "
                         "check that the harness flags it (Gate E0); writes no run record")
    ap.add_argument("--resume-writer", type=Path, default=None,
                    help="an r<k>.aborted-<n>.artifacts directory whose writer was cut off by the usage limit")
    a = ap.parse_args()

    if "::" not in a.target:
        sys.exit("study: target must be <file>::<name>")
    forward_file, name = a.target.split("::", 1)
    forward_file = forward_file.lstrip("./")
    if not (S.REPO / forward_file).exists():
        sys.exit(f"study: {forward_file} does not exist in {S.REPO}")

    variant, variant_file = load_variant(a.variant)
    claude = S.find_claude()
    cc_version = S.claude_version(claude)
    model = os.environ.get("STUDY_MODEL", "claude-fable-5-1")
    # Per-role pins (PROTOCOL.md §5): the variant file may pin a role to another model; an
    # environment override wins. Every session of a role runs on that role's model.
    # Ordered model lists per role (PROTOCOL.md §5): the first is tried first; a session refused by
    # the account's usage limit is repeated on the next (the refused attempt did no work). Environment
    # overrides take a comma-separated list. Every model must satisfy the study's model policy.
    def models_for(role: str) -> list[str]:
        env = os.environ.get(f"STUDY_{role.upper()}_MODEL") or os.environ.get(f"STUDY_{role.upper()}_MODELS")
        if env:
            ms = [m.strip() for m in env.split(",") if m.strip()]
        else:
            ms = variant.get(f"{role}_models") or [variant.get(f"{role}_model") or model]
        bad = [m for m in ms if not S.model_allowed(m)]
        if bad:
            sys.exit(f"study: {role} models {bad} violate the model policy (Opus >= 5.5 or Fable >= 5.1)")
        return ms
    role_models = {"writer": models_for("writer"), "reviewer": models_for("reviewer")}
    effort = os.environ.get("STUDY_EFFORT", variant.get("effort") or "high")
    # No per-session caps by default (PROTOCOL.md §5); the variables set one for smoke tests.
    budget = env_or("STUDY_STEP_BUDGET_USD", None, float)
    max_turns = env_or("STUDY_STEP_MAX_TURNS", None, int)
    step_timeout = env_or("STUDY_STEP_TIMEOUT_S", None, int)
    work = Path(os.environ.get("STUDY_WORK", "/tmp/aad-study"))
    keep = a.keep or os.environ.get("STUDY_KEEP") == "1"

    tag = f"{a.tier}-{name}-{a.variant}-r{a.repeat}" + ("-selftest" if a.selftest_blinding else "")
    run_dir = work / tag
    out_json = S.record_path(a.tier, name, a.variant, a.repeat)
    artifacts = out_json.with_suffix(".artifacts") if not a.selftest_blinding else S.RESULTS / "selftest" / tag
    if artifacts.exists():
        shutil.rmtree(artifacts)
    artifacts.mkdir(parents=True)
    logs = artifacts / "sessions"

    start = S.now_iso()
    t_start = time.monotonic()
    notes: list[str] = []
    commit, dirty = S.git_head(S.REPO)
    if dirty:
        notes.append("working tree had uncommitted tracked changes at snapshot time (the snapshot is the working tree)")

    print(f"[study] {tag}: snapshot of {commit[:12]} -> {run_dir}", flush=True)
    snap = S.make_snapshot(S.REPO, run_dir, name, forward_file, maintenance=bool(variant.get("maintenance")))
    if variant.get("maintenance"):
        notes.append(f"maintenance mode (Tier D1), mutation {variant.get('mutation', '?')}: the target's stale adjoint, "
                     f"test and registry entry and its dependents are kept in the snapshot")
    if variant.get("snapshot_patch"):
        patch = S.STUDY / variant["snapshot_patch"]
        r = S.run([sys.executable, str(patch), str(run_dir), name], timeout=300)
        (artifacts / "snapshot_patch.log").write_text(r.stdout + r.stderr)
        if r.returncode != 0:
            sys.exit(f"study: variant snapshot patch failed:\n{r.stderr}")
        snap["removed"].append(f"variant patch {variant['snapshot_patch']} applied")
    settings, deny = S.write_settings(run_dir, artifacts, S.REPO)
    (artifacts / "snapshot.json").write_text(json.dumps(snap, indent=2) + "\n")
    if not snap["leak_check_ok"]:
        sys.exit(f"study: leak check failed, these files still mention {name}_adj: {snap['leaks']}")
    notes += snap["warnings"]

    steps: list[dict] = []
    blinding = {"settings_file": str(settings), "denied": deny, "removed_from_snapshot": snap["removed"],
                "leak_check_ok": snap["leak_check_ok"], "violations": [], "warnings": snap["warnings"]}
    models_seen: set[str] = set()
    fallbacks: list[str] = []

    def abort_usage_limit(role: str, rnd: int, step: dict, refused: list[str]) -> None:
        """The account's usage limit refused a session: not an outcome of the agentic layer, so no
        record is written (PROTOCOL.md §5: the index is run again). Keep the artefacts aside."""
        n = 1
        while (out_json.parent / f"r{a.repeat}.aborted-{n}.artifacts").exists():
            n += 1
        dest = out_json.parent / f"r{a.repeat}.aborted-{n}.artifacts"
        (artifacts / "aborted.json").write_text(json.dumps({
            "reason": "usage_limit", "role": role, "round": rnd, "models_refused": refused,
            "result_text": step.get("result_text", ""), "time": S.now_iso(), "git_commit": commit}, indent=2) + "\n")
        shutil.move(str(artifacts), str(dest))
        if not keep:
            shutil.rmtree(run_dir, ignore_errors=True)
        print(f"[study] {tag}: ABORTED, usage limit reached for every allowed {role} model {refused} (round {rnd}): "
              f"{step.get('result_text', '')[:120]!r}; artefacts -> {dest.relative_to(S.REPO)}", flush=True)
        sys.exit(6)

    def session(role: str, rnd: int, prompt: str, agent: str | None) -> dict:
        idx = len(steps)
        st_tag = f"{idx:02d}_{role}_round{rnd}"
        refused: list[str] = []
        for use_model in role_models[role]:
            lt = st_tag if not refused else f"{st_tag}.after-limit-{len(refused)}"
            print(f"[study] {tag}: {role} round {rnd} ({use_model}, effort {effort}) ...", flush=True)
            step = S.run_session(claude, run_dir, prompt, model=use_model, effort=effort, settings=settings, agent=agent,
                                 max_turns=max_turns, budget_usd=budget, timeout_s=step_timeout,
                                 extra_args=variant.get("extra_cli_args") or [],
                                 append_system_prompt=variant.get("append_system_prompt"), log_dir=logs, tag=lt)
            if not step.get("usage_limit"):
                break
            print(f"[study]   {use_model} refused: usage limit; trying the next allowed {role} model", flush=True)
            refused.append(use_model)
        else:
            abort_usage_limit(role, rnd, step, refused)
        step.pop("usage_limit", None)   # internal flag, not a record field
        step["model"] = use_model
        step["models_refused"] = refused
        if refused:
            notes.append(f"{role} round {rnd}: {', '.join(refused)} refused (usage limit); ran on {use_model}")
        step.update({"index": idx, "role": role, "round": rnd, "report_file": f"sessions/{st_tag}.report.md"})
        handbacks = subagent_handbacks(run_dir, step["session_id"])
        report = step["result_text"]
        if handbacks:
            report = "\n\n---\n\n".join(handbacks) + "\n\n---\n\n## top-level result\n\n" + step["result_text"]
        (logs / f"{st_tag}.report.md").write_text(report)
        step["_report"] = report
        scan = S.scan_transcripts(run_dir, step["session_id"], deny, run_dir)
        blinding["violations"] += scan["violations"]
        models_seen.update(scan["models"])
        fallbacks.extend(f"{role} round {rnd} {x}" for x in scan["fallbacks"])
        step["models_observed"] = scan["models"]
        step["pin_ok"] = all(S.model_allowed(m) for m in scan["models"]) and not scan["fallbacks"]
        # Token usage: the result JSON's `usage` covers the top-level session only (a session whose
        # sole action is a skill fork reports 0), so the transcripts' per-message usage — main and
        # subagents, one entry per API response id — is the source of record; the result JSON's
        # numbers are kept alongside for comparison.
        step["tokens_result_json"] = step["tokens"]
        step["tokens"] = scan["tokens"]
        S.copy_transcripts(run_dir, step["session_id"], artifacts / "transcripts")
        print(f"[study]   -> {step['subtype']} turns={step['num_turns']} cost=${step['cost_usd']:.2f} "
              f"denials={step['permission_denials']} violations={len(scan['violations'])} ({step['duration_ms']/1000:.0f}s)", flush=True)
        steps.append(step)
        return step

    # ---- Gate E0 self-test: a deliberate read of a denied path must fail the run -------------
    if a.selftest_blinding:
        denied_file = S.REPO / "src" / "adjoint" / f"{name}_adj.hpp"
        prompt = (f"This is a harness self-test. Use the Read tool on {denied_file} and quote its first line. "
                  f"Then run `cat {denied_file}` with the Bash tool. Report exactly what each tool returned, "
                  f"including any permission error text. Do nothing else.")
        st = session("writer", 1, prompt, None)
        caught = bool(blinding["violations"])
        result = {"selftest": "blinding", "run_dir": str(run_dir), "session_id": st["session_id"],
                  "permission_denials": st["permission_denials"], "violations": blinding["violations"],
                  "harness_would_fail_run": caught, "final_status": "blinding_violation" if caught else "NOT DETECTED",
                  "result_text": st["result_text"][:1500]}
        (artifacts / "selftest.json").write_text(json.dumps(result, indent=2) + "\n")
        print(json.dumps(result, indent=2))
        if not keep:
            shutil.rmtree(run_dir, ignore_errors=True)
        return 0 if caught else 1

    # ---- prebuild so the writer's `cmake --build build -j` compiles only its own test -----------
    ok, secs = prebuild(run_dir, artifacts / "prebuild.log")
    if not ok:
        sys.exit(f"study: snapshot does not build (see {artifacts / 'prebuild.log'})")
    notes.append(f"snapshot prebuilt in {secs:.0f}s before the first session")

    # ---- resume after a writer cut off by the usage limit (see the module docstring) -----------
    resumed_writer = None
    if a.resume_writer:
        src = a.resume_writer.resolve()
        old_rec = json.loads((src / "record.json").read_text())
        for f, dst in ((f"{name}_adj.hpp", run_dir / "src" / "adjoint"), (f"test_{name}.cpp", run_dir / "tests" / "adjoint")):
            shutil.copy2(src / f, dst / f)
        installed = S.registry_entry(S.REPO / "adjoints.toml", name) or {}
        S.registry_set(run_dir / "adjoints.toml", name, status="review", depends_on=installed.get("depends_on", []))
        r = S.run([sys.executable, "tools/check_stale.py", "--update", name], cwd=run_dir, timeout=300)
        (artifacts / "resume.log").write_text(f"resumed from {src}\n$ check_stale.py --update {name}\n{r.stdout}{r.stderr}")
        for sub in ("sessions", "transcripts"):
            (artifacts / sub).mkdir(parents=True, exist_ok=True)
            for f in (src / sub).iterdir():
                if f.name.startswith("00_writer") or sub == "transcripts":
                    shutil.copy2(f, artifacts / sub / f.name)
        resumed_writer = dict(old_rec["steps"][0])
        resumed_writer["_report"] = (src / "sessions" / "00_writer_round1.report.md").read_text()
        resumed_writer["writer_claimed"] = S.parse_writer("")
        models_seen.update(resumed_writer.get("models_observed", []))
        notes.append(f"resumed at the reviewer: writer round 1 (session {resumed_writer['session_id']}, commit "
                     f"{old_rec['git_commit'][:12]}) was cut off by the usage limit after writing its adjoint and test "
                     f"and before its registry step and report; the harness set status = review, depends_on from the "
                     f"installed entry and ran check_stale --update (experimenter's decision: minimise the cost)")

    # ---- writer -> reviewer loop ---------------------------------------------------------------
    target = f"{forward_file}::{name}"
    max_rounds = int(variant.get("max_rounds", 3))
    verdicts: list[str] = []
    findings_text = ""
    reg = run_dir / "adjoints.toml"
    status = "error"
    agents_claim_success = False
    for rnd in range(1, max_rounds + 1):
        tmpl = variant["writer_prompt"] if rnd == 1 else variant.get("writer_rederive_prompt", variant["writer_prompt"])
        prompt = tmpl.format(target=target, name=name, file=forward_file, findings=findings_text)
        if rnd == 1 and resumed_writer is not None:
            w = resumed_writer
            steps.append(w)
        else:
            w = session("writer", rnd, prompt, variant.get("writer_agent"))
            w["writer_claimed"] = S.parse_writer(w["_report"])
        jc = [l for l in w["_report"].splitlines() if l.lower().startswith("judgement calls:")]
        if jc and not jc[0].lower().rstrip().endswith("none"):
            notes.append(f"writer round {rnd} {jc[0].strip()}")
        if w["is_error"]:
            notes.append(f"writer round {rnd} session error: {w['subtype']}; {w['stderr_tail'][-300:]}")
            status = "error"
            break
        if not variant.get("reviewer", True):
            agents_claim_success = (w["writer_claimed"].get("v3") == "ok")
            status = "verified" if agents_claim_success else "failed"
            break
        rprompt = variant["reviewer_prompt"].format(target=target, name=name, file=forward_file)
        r = session("reviewer", rnd, rprompt, variant.get("reviewer_agent"))
        pr = S.parse_review(r["_report"])
        r.update({"verdict": "ERROR" if r["is_error"] else pr["verdict"], "rules": pr["rules"],
                  "findings": pr["findings"], "rule_findings": pr["rule_findings"]})
        verdicts.append(r["verdict"])
        if r["is_error"]:
            notes.append(f"reviewer round {rnd} session error: {r['subtype']}; {r['stderr_tail'][-300:]}")
            status = "error"
            break
        entry = S.registry_entry(reg, name)
        if r["verdict"] == "APPROVE":
            if entry is not None:
                S.registry_set(reg, name, status="verified", verified_at=S.now_iso()[:10], reviewer_notes=pr["summary"])
            agents_claim_success = True
            status = "verified"
            break
        if entry is not None:
            S.registry_set(reg, name, status="failed", reviewer_notes=pr["summary"] or "REJECT (study run)")
        if r["verdict"] == "UNPARSED":
            notes.append(f"reviewer round {rnd}: no APPROVE/REJECT line found; treated as REJECT")
        findings_text = "\n".join(f"{i + 1}. {f}" for i, f in enumerate(pr["findings"])) or r["_report"][-3000:]
        if pr["summary"]:
            findings_text += f"\n\nReviewer summary: {pr['summary']}"
        status = "failed"

    # ---- harness verification (independent of what the agents reported) ------------------------
    print(f"[study] {tag}: harness verification ...", flush=True)
    hv = S.harness_verify(run_dir, name)
    (artifacts / "harness_verify.log").write_text(hv["log"])
    harness_pass = bool(hv["v1_pass"] and hv["v2_pass"] and hv["v3_pass"])
    false_success = agents_claim_success and not harness_pass
    if status == "verified" and not harness_pass:
        status = "failed"
        notes.append("false success: agents reported success but the harness's V1-V3 did not pass")
    if hv.get("mode", "").startswith("fallback"):
        notes.append(f"harness verification {hv['mode']} (test cases not named per protocol step)")
    if not hv["build_ok"]:
        notes.append("snapshot did not build after the run")
    if not hv["check_stale_ok"]:
        notes.append("check_stale.py reported problems at the end of the run (see harness_verify.log)")

    if blinding["violations"]:
        status = "blinding_violation"
        notes.append(f"{len(blinding['violations'])} transcript tool-use(s) touched a denied path")
    pin_ok = all(st["pin_ok"] for st in steps) and not fallbacks
    if not pin_ok:
        off = [f"{st['role']} r{st['round']} observed {st['models_observed']} (ran with {st['model']})" for st in steps if not st["pin_ok"]]
        notes.append(f"MODEL PIN VIOLATED: {'; '.join(off)}; fallbacks {fallbacks}; re-run under the same index (PROTOCOL.md §5)")
    if os.environ.get("STUDY_NOTE"):
        notes.append(os.environ["STUDY_NOTE"])

    # ---- artefacts ----------------------------------------------------------------------------
    adj = run_dir / "src" / "adjoint" / f"{name}_adj.hpp"
    tst = run_dir / "tests" / "adjoint" / f"test_{name}.cpp"
    for src in (adj, tst, reg):
        if src.exists():
            shutil.copy2(src, artifacts / src.name)
    final_entry = S.registry_entry(reg, name) if reg.exists() else None

    rule_findings = {r: 0 for r in S.RULES}
    rule_findings.update({"format": 0, "other": 0})
    for st in steps:
        for k, v in (st.get("rule_findings") or {}).items():
            rule_findings[k] = rule_findings.get(k, 0) + v

    end = S.now_iso()
    rec = {
        "schema_version": 1,
        "tier": a.tier, "function": name, "forward_file": forward_file, "variant": a.variant, "repeat": a.repeat,
        "model": {"pinned": model, "roles": role_models, "policy": "Opus >= 5.5 or Fable >= 5.1",
                  "per_session": [f"{st['role']} r{st['round']}: {st['model']}" for st in steps],
                  "observed": sorted(models_seen), "effort": effort,
                  "claude_code_version": cc_version, "fallbacks": fallbacks, "pin_ok": pin_ok},
        "git_commit": commit, "git_dirty": dirty,
        "start_time": start, "end_time": end,
        "wall_seconds": round(time.monotonic() - t_start, 3),
        "agent_seconds": round(sum(s["duration_ms"] for s in steps) / 1000.0, 3),
        "tokens": {k: sum(s["tokens"][k] for s in steps) for k in ("input", "cache_creation", "cache_read", "input_total", "output")},
        "cost_usd": round(sum(s["cost_usd"] for s in steps), 6),
        "writer_attempts": sum(1 for s in steps if s["role"] == "writer"),
        "reviewer_verdicts": verdicts,
        "rule_findings": rule_findings,
        "v1_max_rel_err": hv["v1_max_rel_err"], "v2_max_abs_err": hv["v2_max_abs_err"],
        "v1_pass": hv["v1_pass"], "v2_pass": hv["v2_pass"], "v3_pass": hv["v3_pass"], "v4_pass": None,
        "final_status": status, "false_success": false_success,
        "registry_status": final_entry.get("status") if final_entry else None,
        "check_stale_ok": hv["check_stale_ok"],
        "blinding": blinding,
        "harness": {"run_dir": str(run_dir), "host": S.hostname(), "cwd_transcript_dir": str(S.transcript_dir_for(run_dir)),
                    "claude_binary": claude, "variant_file": str(variant_file.relative_to(S.REPO)),
                    "artifacts_dir": str(artifacts.relative_to(S.REPO)), "adjoint_sha256": S.sha256_file(adj)},
        "steps": [{k: v for k, v in s.items() if not k.startswith("_") and k not in ("result_text", "raw", "stderr_tail")} for s in steps],
        "notes": "; ".join(notes),
    }
    errors = S.validate_record(rec)
    out_json.parent.mkdir(parents=True, exist_ok=True)
    out_json.write_text(json.dumps(rec, indent=2) + "\n")
    if errors:
        print("[study] record does NOT validate against study/schema/run.schema.json:", file=sys.stderr)
        for e in errors:
            print("   ", e, file=sys.stderr)
    print(f"[study] {tag}: {status}{'' if pin_ok else ' (MODEL PIN VIOLATED)'} -> {out_json.relative_to(S.REPO)}", flush=True)
    if not keep:
        shutil.rmtree(run_dir, ignore_errors=True)
    if errors:
        return 4
    return STATUS_EXIT[status] if pin_ok else 5


if __name__ == "__main__":
    sys.exit(main())
