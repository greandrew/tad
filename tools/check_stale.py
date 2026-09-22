#!/usr/bin/env python3
"""Adjoint registry consistency checker.

  check_stale.py            report stale / missing / unregistered; exit 1 if any problem
  check_stale.py --update N recompute and store forward_sha256 for function N
  check_stale.py --hook     PostToolUse hook: read tool input JSON on stdin; if the edited
                            file is a registered forward file whose hash changed, print a
                            message to stderr and exit 2 so Claude sees it.
Only the text between `AAD-FORWARD-BEGIN <name>` and `AAD-FORWARD-END <name>` is hashed, so
edits elsewhere in the file (comments, other functions) do not mark the adjoint stale.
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


def region_hash(path: Path, name: str):
    if not path.exists():
        return None
    for m in MARK.finditer(path.read_text()):
        if m.group(1) == name:
            body = re.sub(r"\s+", " ", m.group(2)).strip()  # whitespace-insensitive
            return hashlib.sha256(body.encode()).hexdigest()
    return hashlib.sha256(path.read_bytes()).hexdigest()  # fallback: whole file


def marked_functions():
    found = {}
    for p in (ROOT / "src" / "forward").glob("*.hpp"):
        for m in MARK.finditer(p.read_text()):
            found[m.group(1)] = p.relative_to(ROOT).as_posix()
    return found


def report():
    entries = load()
    problems = []
    names = {e["name"] for e in entries}
    for e in entries:
        fwd = ROOT / e["forward"]
        h = region_hash(fwd, e["name"])
        if h is None:
            problems.append(f"MISSING forward file: {e['name']} -> {e['forward']}")
            continue
        for k in ("adjoint", "test"):
            if e.get(k) and not (ROOT / e[k]).exists():
                problems.append(f"MISSING {k} file: {e['name']} -> {e[k]}")
        if e.get("status") == "failed":
            problems.append(f"FAILED: {e['name']} ({e.get('reviewer_notes','')})")
        if e.get("forward_sha256", "") != h:
            problems.append(f"STALE: {e['name']} (forward changed since verification)")
        for d in e.get("depends_on", []):
            if d not in names:
                problems.append(f"UNREGISTERED dependency: {e['name']} depends on {d}")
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
    return problems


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
    hits = [e for e in load() if e["forward"] == rel and e.get("forward_sha256") != region_hash(ROOT / rel, e["name"])]
    if hits:
        names = ", ".join(e["name"] for e in hits)
        print(f"[adjoint-registry] forward source changed for: {names}. "
              f"Its adjoint is now stale — run /derive-adjoint before continuing.", file=sys.stderr)
        return 2
    return 0


if __name__ == "__main__":
    if "--hook" in sys.argv:
        sys.exit(hook())
    if "--update" in sys.argv:
        update(sys.argv[sys.argv.index("--update") + 1]); sys.exit(0)
    probs = report()
    print("\n".join(probs) if probs else "registry OK")
    sys.exit(1 if probs else 0)
