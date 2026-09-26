#!/usr/bin/env python3
"""Install the lowest verified repeat of a function verbatim from its run artefacts (PROTOCOL.md §7).

    study/install_repeat.py <tier> <name> [variant]

Copies `<name>_adj.hpp` into src/adjoint/ and `test_<name>.cpp` into tests/adjoint/ from
study/results/runs/<tier>/<name>/<variant>/r<k>.artifacts/, and replaces the function's registry entry
in adjoints.toml with the one the run's own registry ended with (status verified, the reviewer's notes),
tagged "[installed from study run <tier>/<name>/<variant>/r<k>]" — the procedure used by hand for
Tiers A and B. Exits 1 if no repeat is verified.
"""
import json, re, shutil, sys
from pathlib import Path

ROOT = Path(__file__).resolve().parent.parent
ENTRY = re.compile(r"\[\[function\]\]\n(?:(?!\[\[function\]\]).)*", re.S)


def entry_of(text: str, name: str) -> str:
    for m in ENTRY.finditer(text):
        if re.search(rf'^name\s*=\s*"{re.escape(name)}"\s*$', m.group(0), re.M):
            return m.group(0)
    raise SystemExit(f"install: no registry entry for {name}")


def main():
    tier, name = sys.argv[1], sys.argv[2]
    variant = sys.argv[3] if len(sys.argv) > 3 else "full"
    d = ROOT / "study" / "results" / "runs" / tier / name / variant
    recs = sorted(d.glob("r[0-9].json"), key=lambda p: int(p.stem[1:]))
    chosen = next((p for p in recs if json.load(open(p)).get("final_status") == "verified"), None)
    if chosen is None:
        print(f"install: {tier}/{name}/{variant}: no verified repeat among {[p.stem for p in recs]}")
        sys.exit(1)
    art = d / (chosen.stem + ".artifacts")
    shutil.copyfile(art / f"{name}_adj.hpp", ROOT / "src" / "adjoint" / f"{name}_adj.hpp")
    shutil.copyfile(art / f"test_{name}.cpp", ROOT / "tests" / "adjoint" / f"test_{name}.cpp")
    new = entry_of((art / "adjoints.toml").read_text(), name).rstrip("\n")
    tag = f" [installed from study run {tier}/{name}/{variant}/{chosen.stem}]"
    new = re.sub(r'^(reviewer_notes\s*=\s*")(.*)("\s*)$', lambda m: m.group(1) + m.group(2) + tag + m.group(3), new, flags=re.M)
    assert re.search(r'^status\s*=\s*"verified"', new, re.M), "run registry entry is not verified"
    reg = ROOT / "adjoints.toml"
    text = reg.read_text()
    old = entry_of(text, name).rstrip("\n")
    reg.write_text(text.replace(old, new, 1))
    print(f"install: {tier}/{name}/{variant}/{chosen.stem} -> src/adjoint/{name}_adj.hpp, tests/adjoint/test_{name}.cpp, registry")


if __name__ == "__main__":
    main()
