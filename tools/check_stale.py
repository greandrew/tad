#!/usr/bin/env python3
"""Adjoint registry consistency checker.

  check_stale.py            report stale / missing / unregistered; exit 1 if any problem
  check_stale.py --update N recompute and store forward_sha256 for function N
  check_stale.py --hook     PostToolUse hook: read tool input JSON on stdin; if the edited
                            file is a registered forward file whose hash changed, or a forward
                            file containing a marked function with no entry, print a message to
                            stderr and exit 2 so Claude sees it.
Only the text between `AAD-FORWARD-BEGIN <name>` and `AAD-FORWARD-END <name>` is hashed, so
edits elsewhere in the file (comments, other functions) do not mark the adjoint stale.
Status semantics (see .claude/skills/adjoint-registry): `pending` entries are informational
(no adjoint yet, hash may be empty); `review`/`verified` must have files and a matching hash;
`failed` is a problem. `stale` is derived here, never stored.
"""
import hashlib, json, os, re, sys, tomllib
from pathlib import Path

ROOT = Path(os.environ.get("CLAUDE_PROJECT_DIR", Path(__file__).resolve().parent.parent))
REG = ROOT / "adjoints.toml"
MARK = re.compile(r"AAD-FORWARD-BEGIN\s+(\w+)(.*?)AAD-FORWARD-END\s+\1", re.S)


def load():
    if not REG.exists():
        return []
    return tomllib.loads(REG.read_text()).get("function", [])


NO_MARKERS = "no-markers"


def region_hash(path: Path, name: str):
    """sha256 of the marked region; None if the file is missing; NO_MARKERS if the file exists
    but has no `AAD-FORWARD-BEGIN <name>` region."""
    if not path.exists():
        return None
    for m in MARK.finditer(path.read_text()):
        if m.group(1) == name:
            body = re.sub(r"\s+", " ", m.group(2)).strip()  # whitespace-insensitive
            return hashlib.sha256(body.encode()).hexdigest()
    return NO_MARKERS


def marked_functions():
    found = {}
    for p in (ROOT / "src" / "forward").rglob("*.hpp"):   # incl. src/forward/gradbench/ (Tier A)
        for m in MARK.finditer(p.read_text()):
            found[m.group(1)] = p.relative_to(ROOT).as_posix()
    return found


STATUSES = {"pending", "review", "verified", "failed"}


def report():
    entries = load()
    problems, info = [], []
    names = {e["name"] for e in entries}
    for e in entries:
        fwd = ROOT / e["forward"]
        h = region_hash(fwd, e["name"])
        if h is None:
            problems.append(f"MISSING forward file: {e['name']} -> {e['forward']}")
            continue
        if h == NO_MARKERS:
            problems.append(f"MISSING MARKERS: {e['name']} has no AAD-FORWARD-BEGIN/END region in {e['forward']}")
            continue
        status = e.get("status", "pending")
        if status not in STATUSES:
            problems.append(f"BAD STATUS: {e['name']} status={status!r} (expected one of {sorted(STATUSES)})")
        for d in e.get("depends_on", []):
            if d not in names:
                problems.append(f"UNREGISTERED dependency: {e['name']} depends on {d}")
        if status == "pending":
            info.append(f"PENDING: {e['name']} (adjoint not derived yet)")
            if e.get("forward_sha256") and e["forward_sha256"] != h:   # a stored hash is always compared
                problems.append(f"STALE: {e['name']} (forward changed since its hash was recorded)")
            continue
        for k in ("adjoint", "test"):
            if e.get(k) and not (ROOT / e[k]).exists():
                problems.append(f"MISSING {k} file: {e['name']} -> {e[k]}")
        if status == "failed":
            problems.append(f"FAILED: {e['name']} ({e.get('reviewer_notes','')})")
        if e.get("forward_sha256", "") != h:
            problems.append(f"STALE: {e['name']} (forward changed since derivation)")
    for name, path in marked_functions().items():
        if name not in names:
            problems.append(f"UNREGISTERED forward function: {name} in {path}")
    # transitive staleness
    stale = {p.split()[1] for p in problems if p.startswith("STALE")}
    changed = True
    while changed:
        changed = False
        for e in entries:
            if e["name"] not in stale and set(e.get("depends_on", [])) & stale:
                stale.add(e["name"]); changed = True
                problems.append(f"STALE (transitive): {e['name']}")
    return problems, info


def update(name: str):
    text = REG.read_text()
    entries = load()
    e = next((x for x in entries if x["name"] == name), None)
    if e is None:
        sys.exit(f"no entry named {name}")
    h = region_hash(ROOT / e["forward"], name)
    # replace the forward_sha256 line inside this entry's block
    block = re.search(rf'(\[\[function\]\]\s*\nname\s*=\s*"{name}".*?)(?=\n\[\[function\]\]|\Z)', text, re.S)
    if not block:
        sys.exit(f"could not locate block for {name}")
    new = re.sub(r'forward_sha256\s*=\s*"[^"]*"', f'forward_sha256 = "{h}"', block.group(1))
    REG.write_text(text.replace(block.group(1), new))
    print(f"updated {name}: {h[:12]}…")


def hook():
    try:
        data = json.load(sys.stdin)
    except Exception:
        return 0
    fp = (data.get("tool_input") or {}).get("file_path", "")
    if not fp:
        return 0
    rel = Path(fp).resolve()
    try:
        rel = rel.relative_to(ROOT).as_posix()
    except ValueError:
        return 0
    entries = load()
    hits = [e for e in entries
            if e["forward"] == rel and e.get("forward_sha256")  # empty hash: nothing to go stale
            and e.get("forward_sha256") != region_hash(ROOT / rel, e["name"])]
    msgs = []
    if hits:
        names = ", ".join(e["name"] for e in hits)
        msgs.append(f"[adjoint-registry] forward source changed for: {names}. "
                    f"Its adjoint is now stale — run /derive-adjoint before continuing.")
    if rel.startswith("src/forward/"):
        registered = {e["name"] for e in entries}
        new = [m.group(1) for m in MARK.finditer((ROOT / rel).read_text()) if m.group(1) not in registered]
        if new:
            msgs.append(f"[adjoint-registry] unregistered forward function(s) in {rel}: {', '.join(new)}. "
                        f"Add a pending entry to adjoints.toml, then run /derive-adjoint.")
    if msgs:
        print("\n".join(msgs), file=sys.stderr)
        return 2
    return 0


if __name__ == "__main__":
    if "--hook" in sys.argv:
        sys.exit(hook())
    if "--update" in sys.argv:
        update(sys.argv[sys.argv.index("--update") + 1]); sys.exit(0)
    probs, info = report()
    print("\n".join(info + probs) if (info or probs) else "registry OK")
    if info and not probs:
        print("registry OK")
    sys.exit(1 if probs else 0)
