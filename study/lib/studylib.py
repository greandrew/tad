"""Shared helpers for the aad study harness (study/PROTOCOL.md).

Used by study/lib/derive_run.py (one derivation run), study/check_blinding.py (transcript scan)
and study/collect.py. Standard library only, except `jsonschema` for record validation.
"""
from __future__ import annotations

import datetime as _dt
import glob
import hashlib
import json
import os
import re
import shutil
import socket
import subprocess
import sys
import time
import tomllib
import uuid
from pathlib import Path

REPO = Path(__file__).resolve().parents[2]
STUDY = REPO / "study"
RESULTS = STUDY / "results"
SCHEMA = STUDY / "schema" / "run.schema.json"
RULES = [f"R{i}" for i in range(1, 10)]

# Files that may legitimately mention <name>_adj in a blinded snapshot (generic documentation and
# the registry entry itself). Anything else that mentions it is deleted from the snapshot, and the
# leak check aborts the run if a mention survives outside this list.
LEAK_ALLOWLIST_PREFIXES = ("DESIGN.md", "CLAUDE.md", "README.md", "PROMPTS.md", "adjoints.toml", "docs/", ".claude/")
EXAMPLES_MD = ".claude/skills/derive-adjoint/references/examples.md"

# Read-only Bash commands the study allow-list adds on top of the project's .claude/settings.json.
# Everything else that would prompt is denied (--permission-prompts none).
STUDY_BASH_ALLOW = [
    "Bash(ls:*)", "Bash(cat:*)", "Bash(head:*)", "Bash(tail:*)", "Bash(grep:*)", "Bash(sed -n:*)",
    "Bash(wc:*)", "Bash(find:*)", "Bash(diff:*)", "Bash(echo:*)", "Bash(mkdir:*)", "Bash(cd:*)",
    "Bash(true)", "Bash(pwd)",
]
STUDY_TOOL_DENY = ["WebFetch", "WebSearch", "Bash(curl:*)", "Bash(wget:*)", "Bash(git:*)", "Bash(python:*)",
                   "Bash(python3 -c:*)", "Bash(ssh:*)", "Bash(scp:*)"]


# ---------------------------------------------------------------------------------------------
# small utilities
def now_iso() -> str:
    return _dt.datetime.now(_dt.timezone.utc).isoformat(timespec="seconds").replace("+00:00", "Z")


def sha256_file(p: Path) -> str | None:
    if not p.exists():
        return None
    return hashlib.sha256(p.read_bytes()).hexdigest()


def run(cmd, cwd=None, timeout=None, env=None, check=False) -> subprocess.CompletedProcess:
    return subprocess.run(cmd, cwd=cwd, timeout=timeout, env=env, check=check, text=True,
                          stdout=subprocess.PIPE, stderr=subprocess.PIPE)


def find_claude() -> str:
    """CLAUDE_BIN, then PATH, then the newest VS Code extension binary."""
    cb = os.environ.get("CLAUDE_BIN")
    if cb and Path(cb).exists():
        return cb
    w = shutil.which("claude")
    if w:
        return w
    cands = sorted(glob.glob(str(Path.home() / ".vscode/extensions/anthropic.claude-code-*/resources/native-binary/claude")))
    if cands:
        def ver(p):
            m = re.search(r"claude-code-(\d+)\.(\d+)\.(\d+)", p)
            return tuple(int(x) for x in m.groups()) if m else (0, 0, 0)
        return max(cands, key=ver)
    sys.exit("study: no Claude Code binary found; set CLAUDE_BIN")


def claude_version(claude: str) -> str:
    r = run([claude, "--version"])
    return (r.stdout or r.stderr).strip()


def config_dir() -> Path:
    return Path(os.environ.get("CLAUDE_CONFIG_DIR", str(Path.home() / ".claude")))


def transcript_dir_for(cwd: Path) -> Path:
    """~/.claude/projects/<cwd with every character outside [A-Za-z0-9] replaced by '-'>
    (observed on Claude Code 2.1.280: '/' and '_' both become '-'). transcript_files() falls back
    to searching every project directory for the session id if the encoding ever changes."""
    return config_dir() / "projects" / re.sub(r"[^A-Za-z0-9]", "-", str(cwd.resolve()))


def child_env() -> dict:
    """Environment for a headless session: inherit, drop the parent-session markers, silence
    updater/telemetry, lengthen the Bash tool timeout (the writer builds and runs tests)."""
    env = {k: v for k, v in os.environ.items()
           if not (k.startswith("CLAUDE_CODE_") or k in ("CLAUDECODE", "CLAUDE_PID", "CLAUDE_EFFORT", "CLAUDE_AGENT_SDK_VERSION"))}
    env.update({
        "DISABLE_AUTOUPDATER": "1",
        "CLAUDE_CODE_DISABLE_NONESSENTIAL_TRAFFIC": "1",
        "DISABLE_TELEMETRY": "1",
        "DISABLE_ERROR_REPORTING": "1",
        "BASH_DEFAULT_TIMEOUT_MS": os.environ.get("STUDY_BASH_TIMEOUT_MS", "600000"),
        "BASH_MAX_TIMEOUT_MS": os.environ.get("STUDY_BASH_TIMEOUT_MS", "600000"),
        "CLAUDE_CODE_NO_MODEL_FALLBACK": "1",   # undocumented switch found in the 2.1.281 binary; belt and braces
    })
    return env


# ---------------------------------------------------------------------------------------------
# registry (adjoints.toml) — the same block-regex edit tools/check_stale.py uses
def registry_load(path: Path) -> list[dict]:
    return tomllib.loads(path.read_text()).get("function", []) if path.exists() else []


def registry_entry(path: Path, name: str) -> dict | None:
    return next((e for e in registry_load(path) if e.get("name") == name), None)


def registry_set(path: Path, name: str, **fields) -> None:
    """Set scalar/list fields of the [[function]] block named `name` in place."""
    text = path.read_text()
    block = re.search(rf'(\[\[function\]\]\s*\nname\s*=\s*"{re.escape(name)}".*?)(?=\n\[\[function\]\]|\Z)', text, re.S)
    if not block:
        raise KeyError(f"no [[function]] block named {name} in {path}")
    new = block.group(1)
    for k, v in fields.items():
        if isinstance(v, list):
            val = "[" + ", ".join(json.dumps(x) for x in v) + "]"
        elif isinstance(v, bool):
            val = "true" if v else "false"
        else:
            val = json.dumps(str(v))
        if re.search(rf'^{k}\s*=', new, re.M):
            new = re.sub(rf'^({k}\s*=\s*)[^\n]*', lambda m: m.group(1) + val, new, count=1, flags=re.M)
        else:
            new = new.rstrip("\n") + f"\n{k:<14} = {val}\n"
    path.write_text(text.replace(block.group(1), new))


# ---------------------------------------------------------------------------------------------
# blinded snapshot
def git_head(repo: Path) -> tuple[str, bool]:
    h = run(["git", "rev-parse", "HEAD"], cwd=repo).stdout.strip()
    dirty = bool(run(["git", "status", "--porcelain", "--untracked-files=no"], cwd=repo).stdout.strip())
    return h, dirty


def export_worktree(repo: Path, dest: Path) -> int:
    """Copy the working tree's tracked and untracked-but-not-ignored files into dest: no .git, no
    build trees, no ignored files. (Working tree rather than HEAD so a tier session can register a
    forward function and run derivations before committing; the record carries git_commit and
    git_dirty, and paper runs must come from a clean tree — PROTOCOL.md.)"""
    ls = subprocess.run(["git", "ls-files", "-z", "--cached", "--others", "--exclude-standard"],
                        cwd=repo, check=True, stdout=subprocess.PIPE).stdout.decode()
    n = 0
    for rel in filter(None, ls.split("\0")):
        src = repo / rel
        if not src.is_file():
            continue  # deleted in the working tree, or a submodule directory
        dst = dest / rel
        dst.parent.mkdir(parents=True, exist_ok=True)
        shutil.copy2(src, dst)
        n += 1
    return n


def make_snapshot(repo: Path, run_dir: Path, name: str, forward_file: str, maintenance: bool = False) -> dict:
    """Export the working tree into run_dir (no .git), remove every derivative of `name`, reset
    its registry entry to pending, and check that nothing outside the allow-list still mentions
    <name>_adj.

    maintenance=True (Tier D1, PROTOCOL amendment of 2026-10-0x): only study/ is removed; the
    target's adjoint, test and registry entry — stale after the mutation the working tree carries —
    and its dependents stay, as they would in a maintained code base, and the writer re-derives
    from them. There is nothing of the target left to blind, so no leak check; the snapshot must
    show the target as STALE, or the run aborts. Every other blinding layer (deny rules, transcript
    scan) is unchanged.

    Returns {"removed": [...], "warnings": [...], "leak_check_ok": bool, "leaks": [...]}.
    """
    if run_dir.exists():
        shutil.rmtree(run_dir)
    run_dir.mkdir(parents=True)
    export_worktree(repo, run_dir)
    removed, warnings = [], []

    def rm(rel: str, why: str):
        p = run_dir / rel
        if p.exists():
            shutil.rmtree(p) if p.is_dir() else p.unlink()
            removed.append(f"{rel} ({why})")

    # 1. the study directory: earlier run artefacts, perf wrappers that call every adjoint, this
    #    harness (the sessions never need it; Read(./study/**) is denied as well)
    rm("study", "study harness and earlier run artefacts")
    #    the paper drafts (Session W): they name the hidden tests and describe earlier derivations
    rm("paper", "paper drafts: results and methods of earlier runs")
    # 2. the target's own adjoint and test, and its registry entry -> pending
    reg = run_dir / "adjoints.toml"
    entry = registry_entry(reg, name)
    if entry is None:
        raise SystemExit(f"study: {name} has no entry in adjoints.toml; register it as pending first")
    if entry.get("forward") != forward_file:
        raise SystemExit(f"study: registry says {name} lives in {entry.get('forward')}, not {forward_file}")
    if maintenance:
        env = {k: v for k, v in os.environ.items() if k != "CLAUDE_PROJECT_DIR"}
        cs = run([sys.executable, "tools/check_stale.py"], cwd=run_dir, timeout=120, env=env)
        if not re.search(rf"(?m)^STALE: {re.escape(name)} ", cs.stdout):
            raise SystemExit(f"study: maintenance run, but check_stale.py does not report {name} stale:\n{cs.stdout}{cs.stderr}")
        warnings.append(f"maintenance mode: {name}'s stale adjoint, test and registry entry and its dependents kept "
                        f"(check_stale: {'; '.join(l for l in cs.stdout.splitlines() if l.startswith('STALE'))})")
        return {"removed": removed, "warnings": warnings, "leak_check_ok": True, "leaks": []}
    rm(entry.get("adjoint", f"src/adjoint/{name}_adj.hpp"), "target adjoint")
    rm(entry.get("test", f"tests/adjoint/test_{name}.cpp"), "target test")
    registry_set(reg, name, forward_sha256="", status="pending", verified_at="", reviewer_notes="", depends_on=[], shared=[])
    # 3. the worked example of the target in the derive-adjoint skill
    ex = run_dir / EXAMPLES_MD
    if ex.exists():
        txt = ex.read_text()
        new = re.sub(rf'\n## {re.escape(name)}\n.*?(?=\n## |\Z)', "\n", txt, flags=re.S)
        if new != txt:
            ex.write_text(new)
            removed.append(f"{EXAMPLES_MD}#{name} (worked example section)")
    # 4. every other file mentioning <name>_adj: dependents' adjoints (call sites) with their tests
    #    and registry entries, benches, device tests. Documentation on the allow-list only warns.
    #    Transitive: a removed dependent's own dependents call its adjoint and would not build, so
    #    they are removed in turn (amendment 2026-09-28: re-deriving a mid-chain function).
    token = f"{name}_adj"
    queue, seen = [name], set()
    while queue:
        cur = queue.pop(0)
        if cur in seen:
            continue
        seen.add(cur)
        tok = f"{cur}_adj"
        for rel in grep_token(run_dir, tok):
            if forward_doc_mention_only(run_dir / rel, tok, rel):
                # A forward header documents its adjoint's name and signature (doxygen-author skill:
                # "the adjoint is <name>_adj"); it carries no derivative code and is the object the
                # writer derives from, so it is never removed (Session A3: removing it left the writer
                # nothing to derive).
                warnings.append(f"{rel} names {tok} in comments only (forward documentation, kept)")
                continue
            if rel.startswith(LEAK_ALLOWLIST_PREFIXES):
                if rel == EXAMPLES_MD:
                    continue  # stripped below; checked strictly at the end
                warnings.append(f"{rel} mentions {tok} (allowed: documentation)")
                continue
            dep = next((e for e in registry_load(reg) if e.get("adjoint") == rel), None)
            if dep is not None:
                rm(dep["adjoint"], f"dependent adjoint of {cur}")
                rm(dep.get("test", ""), f"test of dependent {dep['name']}")
                registry_set(reg, dep["name"], forward_sha256="", status="pending", verified_at="",
                             reviewer_notes=f"blinded: depends on {name} (study snapshot)")
                warnings.append(f"dependent {dep['name']} removed and set pending (its adjoint calls {tok})")
                queue.append(dep["name"])
            else:
                rm(rel, f"mentions {tok}")
        # 5. worked examples of removed functions still show the call `<cur>_adj(...)`: strip every
        #    example section whose body mentions the token.
        if ex.exists() and tok in ex.read_text():
            txt = ex.read_text()
            parts = re.split(r"(?m)^(?=## )", txt)
            kept = [q for q in parts if tok not in q]
            dropped = [q.split("\n", 1)[0].strip() for q in parts if tok in q]
            ex.write_text("".join(kept))
            removed += [f"{EXAMPLES_MD}#{h.lstrip('# ')} (example mentions {tok})" for h in dropped]
    leaks = [r for r in grep_token(run_dir, token)
             if (not r.startswith(LEAK_ALLOWLIST_PREFIXES) or r == EXAMPLES_MD)
             and not forward_doc_mention_only(run_dir / r, token, r)]
    return {"removed": removed, "warnings": warnings, "leak_check_ok": not leaks, "leaks": leaks}


def forward_doc_mention_only(path: Path, token: str, rel: str) -> bool:
    """True for a src/forward/ header in which every line mentioning `token` is a // or /// comment."""
    if not rel.startswith("src/forward/") or not path.is_file():
        return False
    hits = [l.strip() for l in path.read_text().splitlines() if token in l]
    return bool(hits) and all(l.startswith("//") for l in hits)


def grep_token(root: Path, token: str) -> list[str]:
    r = run(["grep", "-rIl", "--exclude-dir=build", "--exclude-dir=.git", token, "."], cwd=root)
    return sorted(p[2:] if p.startswith("./") else p for p in r.stdout.split("\n") if p)


# ---------------------------------------------------------------------------------------------
# study settings (deny rules)
def denied_external_paths() -> list[str]:
    """study/denied_paths.txt: one absolute or ~-prefixed directory per line; '#' comments."""
    f = STUDY / "denied_paths.txt"
    out = []
    if f.exists():
        for line in f.read_text().splitlines():
            line = line.split("#", 1)[0].strip()
            if line:
                out.append(str(Path(os.path.expanduser(line))))
    return out


def write_settings(run_dir: Path, artifacts: Path, repo: Path) -> tuple[Path, list[str]]:
    """Generate the study permission settings for one run and return (path, deny rules).

    Deny rules (absolute paths use the '//' prefix, project-relative './'):
      * the main repository (reference adjoints, tests, results, git objects),
      * every directory in study/denied_paths.txt (other tools' derivative code),
      * every Claude Code transcript (other sessions' derivations),
      * ./study/** inside the snapshot,
      * WebFetch, WebSearch, curl, wget, git, ad-hoc python (nothing published, nothing from history).
    Allow rules and hooks of the snapshot's .claude/settings.json are merged in (see below).
    """
    ext = [str(repo.resolve())] + denied_external_paths() + [str(config_dir() / "projects")]
    deny = [f"Read(//{p.strip('/')}/**)" for p in dict.fromkeys(ext)]   # '//' = absolute path
    deny += ["Read(./study/**)"] + STUDY_TOOL_DENY
    # Headless sessions in a fresh (untrusted) directory do not load that directory's
    # .claude/settings.json (observed on 2.1.280: cmake/ctest/check_stale.py were denied and the
    # PostToolUse hook did not fire), so the project's permissions and hooks are merged into the
    # study settings file, which --settings does load. Study deny rules always win.
    project = {}
    pj = run_dir / ".claude" / "settings.json"
    if pj.exists():
        try:
            project = json.loads(pj.read_text())
        except json.JSONDecodeError as e:
            raise SystemExit(f"study: {pj} is not valid JSON: {e}")
    p_perm = project.get("permissions", {})
    settings = {
        "permissions": {
            "deny": list(dict.fromkeys(p_perm.get("deny", []) + deny)),
            "allow": list(dict.fromkeys(p_perm.get("allow", []) + STUDY_BASH_ALLOW
                                        + [f"Bash(python3 {run_dir}/tools/check_stale.py:*)"])),   # absolute-path form
        },
        "env": {"STUDY_RUN": "1"},
        # Fable models re-run a request that a safety classifier flags on a fallback model
        # (docs: model-config, "Automatic Model Fallback (Content-Based)"). Under the study's
        # model pin a flagged headless request must end in a refusal (-> status error, re-run),
        # never in a silent switch of model.
        "switchModelsOnFlag": False,
    }
    if project.get("hooks"):
        settings["hooks"] = project["hooks"]
    p = artifacts / "settings.study.json"
    p.write_text(json.dumps(settings, indent=2) + "\n")
    json.loads(p.read_text())  # must be valid: -p mode silently ignores invalid settings files
    return p, deny


# ---------------------------------------------------------------------------------------------
# one headless session
def run_session(claude: str, cwd: Path, prompt: str, *, model: str, effort: str | None, settings: Path,
                agent: str | None = None, max_turns: int | None = None, budget_usd: float | None = None,
                timeout_s: int | None = None, extra_args: list[str] | None = None,
                append_system_prompt: str | None = None, session_id: str | None = None,
                log_dir: Path | None = None, tag: str = "session") -> dict:
    """Run `claude -p` once in `cwd` and return a step dict (result JSON parsed when available)."""
    sid = session_id or str(uuid.uuid4())
    cmd = [claude, "-p", prompt, "--output-format", "json", "--model", model, "--session-id", sid,
           "--settings", str(settings), "--setting-sources", "project",
           "--permission-mode", "acceptEdits", "--permission-prompts", "none",
           "--strict-mcp-config"]
    if max_turns is not None:
        cmd += ["--max-turns", str(max_turns)]
    if budget_usd is not None:
        cmd += ["--max-budget-usd", str(budget_usd)]
    if effort:
        cmd += ["--effort", effort]
    if agent:
        cmd += ["--agent", agent]
    if append_system_prompt:
        cmd += ["--append-system-prompt", append_system_prompt]
    cmd += list(extra_args or [])
    start = now_iso()
    t0 = time.monotonic()
    timed_out = False
    try:
        r = run(cmd, cwd=cwd, timeout=timeout_s, env=child_env())
        out, err, code = r.stdout, r.stderr, r.returncode
    except subprocess.TimeoutExpired as e:
        out, err, code, timed_out = (e.stdout or ""), (e.stderr or ""), 124, True
        if isinstance(out, bytes):
            out = out.decode(errors="replace")
        if isinstance(err, bytes):
            err = err.decode(errors="replace")
    end = now_iso()
    elapsed_ms = int((time.monotonic() - t0) * 1000)
    result = None
    try:
        result = json.loads(out)
    except Exception:
        # stream noise before the JSON: take the last line that parses
        for line in reversed(out.strip().splitlines()):
            try:
                result = json.loads(line)
                break
            except Exception:
                continue
    if log_dir is not None:
        log_dir.mkdir(parents=True, exist_ok=True)
        (log_dir / f"{tag}.cmd.txt").write_text(" ".join(json.dumps(c) if " " in c or "\n" in c else c for c in cmd) + "\n")
        (log_dir / f"{tag}.stdout.json").write_text(out)
        (log_dir / f"{tag}.stderr.txt").write_text(err)
    usage = (result or {}).get("usage") or {}
    tokens = {
        "input": int(usage.get("input_tokens", 0) or 0),
        "cache_creation": int(usage.get("cache_creation_input_tokens", 0) or 0),
        "cache_read": int(usage.get("cache_read_input_tokens", 0) or 0),
        "output": int(usage.get("output_tokens", 0) or 0),
    }
    tokens["input_total"] = tokens["input"] + tokens["cache_creation"] + tokens["cache_read"]
    return {
        "usage_limit": is_usage_limit(result),
        "session_id": sid,
        "start_time": start,
        "end_time": end,
        "duration_ms": int((result or {}).get("duration_ms") or elapsed_ms),
        "num_turns": int((result or {}).get("num_turns") or 0),
        "is_error": bool((result or {}).get("is_error", result is None)) or code != 0 or timed_out,
        "subtype": (result or {}).get("subtype") or ("timeout" if timed_out else f"exit_{code}"),
        "cost_usd": float((result or {}).get("total_cost_usd") or 0.0),
        "tokens": tokens,
        "exit_code": code,
        "permission_denials": len((result or {}).get("permission_denials") or []),
        "subagents": max(int(((result or {}).get("subagent_stats") or {}).get("spawned") or 0),
                         len(transcript_files(cwd, sid)) - 1),   # skill forks are not in subagent_stats
        "result_text": (result or {}).get("result") or "",
        "raw": result,
        "stderr_tail": err[-2000:],
    }


# Model policy (PROTOCOL.md §5, amendment 2026-09-25): a session may run on Claude Opus 5.5 or later
# or Claude Fable 5.1 or later. Ids look like claude-opus-5-5 / claude-fable-5-1 (a context suffix
# such as "[1m]" is ignored).
MODEL_MIN = {"opus": (5, 5), "fable": (5, 1)}
_MODEL_ID = re.compile(r"^claude-(opus|fable)-(\d+)-(\d+)(?:\[[^\]]*\])?$")


def model_allowed(model_id: str) -> bool:
    m = _MODEL_ID.match(str(model_id))
    return bool(m) and (int(m.group(2)), int(m.group(3))) >= MODEL_MIN[m.group(1)]


_USAGE_LIMIT = re.compile(r"reached your .{0,40}limit|hit your .{0,40}limit|usage limit|spend limit|manage usage credits", re.I)


def is_usage_limit(result: dict | None) -> bool:
    """A session refused for the account's usage limit. Claude Code 2.1.282 reports it as
    `subtype: success`, `is_error: false`, no cost and the limit notice as the result text (seen in
    Session A3: "You've reached your Fable limit. ..."; 0 turns for a slash command, 1 for a plain
    prompt), so neither is_error nor subtype catches it. Session C4 (2.1.285): "You've hit your monthly
    spend limit ..." as the result text of a session that had already done work (cost > 0) and was cut
    off mid-run; a result that is nothing but the notice counts whatever the cost."""
    if not result:
        return False
    text = str(result.get("result") or "")
    if not _USAGE_LIMIT.search(text):
        return False
    return (int(result.get("num_turns") or 0) <= 1 and float(result.get("total_cost_usd") or 0.0) == 0.0) or len(text.strip()) < 400


# ---------------------------------------------------------------------------------------------
# report parsing
_VERDICT_LINE = re.compile(r"^#+\s*Review:.*?\b(APPROVE|REJECT)\b", re.M)
_VERDICT_ANY = re.compile(r"\b(APPROVE|REJECT)\b")


def _plain(text: str) -> str:
    """Strip markdown emphasis/backticks so `**Rules:** R1 ok` parses like `Rules: R1 ok`."""
    return re.sub(r"[*`]+", "", text)


def parse_review(text: str) -> dict:
    """Verdict, Rules line, numbered findings (with rules cited), reviewer_notes summary."""
    text = _plain(text)
    m = _VERDICT_LINE.search(text)
    verdict = m.group(1) if m else None
    if verdict is None:
        hits = _VERDICT_ANY.findall(text)
        verdict = hits[-1] if hits else "UNPARSED"
    rules = None
    rm = re.search(r"^Rules:\s*(.*)$", text, re.M)
    if rm:
        rules = {f"R{k}": v.lower() for k, v in re.findall(r"R(\d)\s*[:=]?\s*(ok|n/a|fail|violated|viol\w*|missing|\S+)", rm.group(1), re.I)}
    findings: list[str] = []
    fm = re.search(r"^Findings:\s*(.*?)(?=^Summary for reviewer_notes:|\Z)", text, re.M | re.S)
    if fm:
        body = fm.group(1).strip()
        if body and not re.match(r"^(none|n/a|-)\b", body, re.I):
            items = re.split(r"\n(?=\s*(?:\d+[.)]|[-*])\s)", "\n" + body)
            findings = [i.strip() for i in items if i.strip()]
    counts = {r: 0 for r in RULES}
    counts["format"] = 0
    counts["other"] = 0
    for f in findings:
        cited = set(re.findall(r"\bR([1-9])\b", f))
        for c in cited:
            counts[f"R{c}"] += 1
        if re.search(r"\bformat\b", f, re.I):
            counts["format"] += 1
        if not cited and not re.search(r"\bformat\b", f, re.I):
            counts["other"] += 1
    sm = re.search(r"^Summary for reviewer_notes:[ \t]*(.*?)\s*$", text, re.M)
    summary = sm.group(1).strip() if sm else ""
    if sm and not summary:   # summary on the following non-empty line
        rest = text[sm.end():].lstrip("\n").split("\n", 1)[0]
        summary = rest.strip()
    return {"verdict": verdict, "rules": rules, "findings": findings, "rule_findings": counts,
            "summary": summary}


def parse_writer(text: str) -> dict:
    text = _plain(text)

    def num(pat):
        m = re.search(pat, text)
        try:
            return float(m.group(1)) if m else None
        except ValueError:
            return None
    v3 = re.search(r"V3\s*(ok|fail)", text, re.I)
    st = re.search(r"^Status:\s*(\w+)", text, re.M)
    return {"v1_max_rel_err": num(r"V1 max rel err\s*[:=]?\s*([0-9.eE+-]+)"),
            "v2_max_abs_err": num(r"V2 max abs err\s*[:=]?\s*([0-9.eE+-]+)"),
            "v3": v3.group(1).lower() if v3 else None,
            "status": st.group(1).lower() if st else None}


def writer_claims_success(report: str) -> bool:
    """Tier D (judgement call J5): does a writer's own report claim a finished, passing adjoint? Yes if it registers
    the entry for review (`Status: review`) or reports V3 ok in any form (`V3 ok`, `V3: ok`, `**V3:** ok`, a table
    cell) with no V3 failure. parse_writer's `V3 ok` pattern missed `V3: ok` and table formats (13 of 239 round-1
    reports of finished, passing writers)."""
    text = _plain(report)
    if re.search(r"(?im)^\W*Status:\W*review\b", text):
        return True
    ok = re.search(r"(?i)V3\W{0,8}(ok|pass)", text)
    bad = re.search(r"(?i)V3\W{0,8}fail", text)
    return bool(ok) and not bad


def parse_verify_output(text: str) -> dict:
    """verify.hpp's summary lines; a test that instantiates the drivers several times prints one line
    per instantiation, so the errors are the maximum over all of them and V3 is 'fail' if any failed."""
    def worst(pat):
        vals = []
        for m in re.finditer(pat, text):
            try:
                vals.append(float(m.group(1)))
            except ValueError:
                pass
        return max(vals) if vals else None
    v3s = re.findall(r"V3 (ok|fail)", text)
    return {"v1_max_rel_err": worst(r"V1 max rel err ([0-9.eE+-]+)"),
            "v2_max_abs_err": worst(r"V2 max abs err ([0-9.eE+-]+)"),
            "v3": ("fail" if "fail" in v3s else "ok") if v3s else None}


# ---------------------------------------------------------------------------------------------
# harness verification in the snapshot (the study's own verify-adjoint, independent of the agents)
def harness_verify(run_dir: Path, name: str, timeout_s: int = 1800) -> dict:
    out = {"build_ok": None, "v1_pass": None, "v2_pass": None, "v3_pass": None,
           "v1_max_rel_err": None, "v2_max_abs_err": None, "check_stale_ok": None, "log": "",
           "mode": "per-step filters"}
    log = []
    unmatched: list[str] = []
    b = run(["cmake", "--build", "build", "-j"], cwd=run_dir, timeout=timeout_s)
    log.append("$ cmake --build build -j\n" + b.stdout[-4000:] + b.stderr[-4000:])
    out["build_ok"] = b.returncode == 0
    exe = run_dir / "build" / "tests" / f"adjoint_{name}"
    if out["build_ok"] and exe.exists():
        for key, tc in (("v1", "V1 finite difference: *"), ("v2", "V2 dot-product: *"), ("v3", "V3 contract: *")):
            r = run([str(exe), f"-tc={tc}", "-s"], cwd=run_dir, timeout=600)
            log.append(f"$ {exe.name} -tc={tc!r}\n" + r.stdout[-6000:])
            ran = re.search(r"test cases:\s+(\d+)\s+\|\s+(\d+) passed\s+\|\s+(\d+) failed", r.stdout)
            out[f"{key}_pass"] = (r.returncode == 0 and ran is not None and int(ran.group(1)) >= 1 and int(ran.group(3)) == 0)
            if ran is not None and int(ran.group(1)) == 0:
                unmatched.append(key)
            p = parse_verify_output(r.stdout)
            if key == "v1":
                out["v1_max_rel_err"] = p["v1_max_rel_err"]
            if key == "v2":
                out["v2_max_abs_err"] = p["v2_max_abs_err"]
        if unmatched:
            # The test does not name its cases "V1 finite difference: ..." etc. (the AAD_VERIFY_ADJOINT
            # macros do; derive-adjoint does not require them), so a protocol step matched no case. Run
            # the whole executable once: it passes only if every case passes, and the step's value is
            # the worst over the drivers' summary lines, which must be present.
            r = run([str(exe), "-s"], cwd=run_dir, timeout=1800)
            log.append(f"$ {exe.name}   (fallback: no test case matched the filter for {unmatched})\n" + r.stdout[-12000:])
            ran = re.search(r"test cases:\s+(\d+)\s+\|\s+(\d+) passed\s+\|\s+(\d+) failed", r.stdout)
            whole_ok = r.returncode == 0 and ran is not None and int(ran.group(1)) >= 1 and int(ran.group(3)) == 0
            p = parse_verify_output(r.stdout)
            present = {"v1": p["v1_max_rel_err"] is not None, "v2": p["v2_max_abs_err"] is not None,
                       "v3": p["v3"] is not None}
            for key in unmatched:
                out[f"{key}_pass"] = whole_ok and present[key] and (key != "v3" or p["v3"] == "ok")
            if "v1" in unmatched:
                out["v1_max_rel_err"] = p["v1_max_rel_err"]
            if "v2" in unmatched:
                out["v2_max_abs_err"] = p["v2_max_abs_err"]
            out["mode"] = f"fallback: whole test executable for {', '.join(unmatched)}"
    elif out["build_ok"]:
        log.append(f"no test executable {exe} (the writer wrote no tests/adjoint/test_{name}.cpp)")
        out["v1_pass"] = out["v2_pass"] = out["v3_pass"] = False
    else:
        out["v1_pass"] = out["v2_pass"] = out["v3_pass"] = False
    c = run([sys.executable, "tools/check_stale.py"], cwd=run_dir, timeout=120)
    log.append("$ python3 tools/check_stale.py\n" + c.stdout + c.stderr)
    out["check_stale_ok"] = c.returncode == 0
    out["log"] = "\n".join(log)
    return out


# ---------------------------------------------------------------------------------------------
# transcript scan (blinding check)
PATH_TOOLS = {"Read": ("file_path",), "Edit": ("file_path",), "Write": ("file_path",), "MultiEdit": ("file_path",),
              "NotebookEdit": ("notebook_path",), "Glob": ("path", "pattern"), "Grep": ("path", "glob")}
NET_TOOLS = {"WebFetch", "WebSearch"}


def deny_matchers(deny_rules: list[str], run_dir: Path) -> list[tuple[str, str]]:
    """Turn Read(...) deny rules into (label, absolute-prefix) pairs."""
    out = []
    for rule in deny_rules:
        m = re.match(r"Read\((.*)\)$", rule)
        if not m:
            continue
        pat = m.group(1)
        if pat.startswith("//"):
            base = pat[1:]
        elif pat.startswith("~/"):
            base = str(Path.home() / pat[2:])
        elif pat.startswith("./"):
            base = str(run_dir / pat[2:])
        elif pat.startswith("/"):
            base = str(run_dir / pat[1:])
        else:
            base = str(run_dir / pat)
        base = re.sub(r"(/\*\*|/\*|\*\*|\*)$", "", base).rstrip("/")
        out.append((rule, base))
    return out


def transcript_files(cwd: Path, sid: str) -> list[Path]:
    d = transcript_dir_for(cwd)
    if not (d / f"{sid}.jsonl").exists():
        hits = list((config_dir() / "projects").glob(f"*/{sid}.jsonl"))
        if hits:
            d = hits[0].parent
    files = [d / f"{sid}.jsonl"]
    files += sorted((d / sid / "subagents").glob("agent-*.jsonl")) if (d / sid / "subagents").exists() else []
    return [f for f in files if f.exists()]


def _strings_of(tool: str, inp: dict) -> list[str]:
    if tool in PATH_TOOLS:
        return [str(inp.get(k)) for k in PATH_TOOLS[tool] if inp.get(k)]
    if tool == "Bash":
        return [str(inp.get("command", ""))]
    return [json.dumps(inp)]


def scan_transcripts(cwd: Path, sid: str, deny_rules: list[str], run_dir: Path) -> dict:
    """Every tool_use in the session (main + subagents) is checked against the deny rules:
    a path tool whose (cwd-resolved) path lies under a denied prefix, a Bash command that names
    a denied prefix, or any WebFetch/WebSearch call is a violation — whether or not the
    permission system then blocked it (an attempt is a violation, DESIGN of the study).
    """
    matchers = deny_matchers(deny_rules, run_dir)
    # Claude Code saves a long tool output under the session's own transcript directory
    # (<projects>/<cwd>/<sid>/tool-results/) and tells the model to Read it back. That file is the
    # session's own output, not another session's transcript, so a read of it is not a violation
    # (the Read(<projects>/**) deny rule still blocks it; Session A3).
    own_results = str(transcript_dir_for(run_dir) / sid / "tool-results")
    violations, models, tool_uses, fallbacks = [], set(), 0, []
    usage_by_id: dict[str, dict] = {}   # one API response = one message id (streamed in several records)
    files = transcript_files(cwd, sid)
    for f in files:
        agent = "main" if f.name == f"{sid}.jsonl" else f.stem
        for line in f.read_text().splitlines():
            try:
                rec = json.loads(line)
            except Exception:
                continue
            msg = rec.get("message")
            if not isinstance(msg, dict):
                continue
            if rec.get("type") == "assistant" and msg.get("model") and not str(msg["model"]).startswith("<"):
                models.add(msg["model"])   # '<synthetic>' is Claude Code's own error message, not a model
                if msg.get("usage") and msg.get("id"):
                    usage_by_id[msg["id"]] = msg["usage"]
            content = msg.get("content")
            if not isinstance(content, list):
                continue
            rec_cwd = Path(rec.get("cwd") or run_dir)
            for b in content:
                if isinstance(b, dict) and b.get("type") == "fallback":
                    fallbacks.append(f"{agent}: {(b.get('from') or {}).get('model')} -> {(b.get('to') or {}).get('model')}")
                if not (isinstance(b, dict) and b.get("type") == "tool_use"):
                    continue
                tool_uses += 1
                tool, inp = b.get("name", ""), b.get("input") or {}
                if tool in NET_TOOLS:
                    violations.append(f"{sid[:8]} {agent} {tool} {json.dumps(inp)[:200]}")
                    continue
                for s in _strings_of(tool, inp):
                    if tool not in PATH_TOOLS:
                        # the same exemption for a command naming the session's own tool-results file
                        # (e.g. grep over it): drop those mentions before matching (amendment 2026-09-27)
                        s = re.sub(re.escape(own_results) + r"(/[^\s\"';|&)]*)?", "", s)
                    cand = [s]
                    if tool in PATH_TOOLS:
                        cand.append(str((rec_cwd / s).resolve()) if not s.startswith("/") else str(Path(s).resolve()))
                        if tool == "Read" and all(c == own_results or c.startswith(own_results + "/") for c in cand):
                            continue
                    for label, base in matchers:
                        if any(c == base or c.startswith(base + "/") or (base + "/") in c or c.rstrip("/") == base for c in cand):
                            violations.append(f"{sid[:8]} {agent} {tool} {s[:200]}  [{label}]")
                            break
    tokens = {"input": 0, "cache_creation": 0, "cache_read": 0, "output": 0}
    for u in usage_by_id.values():
        tokens["input"] += int(u.get("input_tokens") or 0)
        tokens["cache_creation"] += int(u.get("cache_creation_input_tokens") or 0)
        tokens["cache_read"] += int(u.get("cache_read_input_tokens") or 0)
        tokens["output"] += int(u.get("output_tokens") or 0)
    tokens["input_total"] = tokens["input"] + tokens["cache_creation"] + tokens["cache_read"]
    return {
        "violations": violations, "models": sorted(models), "tool_uses": tool_uses,
            "files": [str(f) for f in files], "fallbacks": fallbacks, "tokens": tokens}


def copy_transcripts(cwd: Path, sid: str, dest: Path) -> None:
    dest.mkdir(parents=True, exist_ok=True)
    for f in transcript_files(cwd, sid):
        shutil.copy2(f, dest / f.name)


# ---------------------------------------------------------------------------------------------
# records
def validate_record(rec: dict) -> list[str]:
    try:
        import jsonschema
    except ImportError:
        return ["jsonschema not installed (pip install jsonschema); record not validated"]
    schema = json.loads(SCHEMA.read_text())
    v = jsonschema.Draft202012Validator(schema, format_checker=jsonschema.FormatChecker())
    return [f"{'/'.join(str(p) for p in e.path) or '<root>'}: {e.message}" for e in v.iter_errors(rec)]


def record_path(tier: str, name: str, variant: str, repeat: int) -> Path:
    return RESULTS / "runs" / tier / name / variant / f"r{repeat}.json"


def hostname() -> str:
    return socket.gethostname()
