#!/usr/bin/env python3
"""Tier D static device-accumulation check (study/tierD_plan.md §3d; free, no build).

    study/tierD/device_check.py [record ...]    # default: every D2 (runs/B/*/<ablation>/) and D1 (runs/D-maint/) record

The D1/D2 verdicts are host-only, so an adjoint that accumulates into a shared-scattered argument with a plain `+=`
(no `aad::shared`), or carries a device primitive, passes every host test and races on device. For each run's
adjoint this lists the arguments wrapped in `aad::shared(...)`, any `atomic`/`__shfl`/`__sync`/`#if` token, the
`// ARGS:` line and the registry `shared` list the run left, and compares them with the installed `full` adjoint
and registry entry. Output: study/results/tierD/device_check.json; deviations are the runs to put through V4.
"""
from __future__ import annotations

import json
import re
import sys
import tomllib
from pathlib import Path

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent / "lib"))
import studylib as S  # noqa: E402

ABLATIONS = ("no-tbr", "no-rules", "no-skills", "bare")
PRIM = re.compile(r"\batomic\w*|__shfl\w*|__sync\w*|^\s*#\s*if", re.M)


def facts(adj_text: str) -> dict:
    args = re.search(r"(?m)^\s*//\s*ARGS:(.*)$", adj_text)
    return {"shared_wrapped": sorted(set(re.findall(r"aad::shared\(\s*(\w+)", adj_text))),
            "device_primitives": sorted(set(m.group(0).strip() for m in PRIM.finditer(adj_text))),
            "args_line": args.group(1).strip() if args else None}


def registry_shared(path: Path, name: str) -> list[str] | None:
    try:
        e = next((x for x in tomllib.loads(path.read_text())["function"] if x["name"] == name), None)
    except Exception:
        return None
    return sorted(e.get("shared", [])) if e else None


def main(argv: list[str]) -> None:
    recs = [Path(a).resolve() for a in argv] or (
        [p for v in ABLATIONS for p in sorted((S.RESULTS / "runs" / "B").glob(f"*/{v}/r[0-9].json"))]
        + sorted((S.RESULTS / "runs" / "D-maint").glob("*/*/r[0-9].json")))
    reg = {e["name"]: e for e in tomllib.loads((S.REPO / "adjoints.toml").read_text())["function"]}
    rows = []
    for rp in recs:
        rec = json.loads(rp.read_text())
        name = rec["function"]
        art = rp.with_suffix(".artifacts")
        adj = art / f"{name}_adj.hpp"
        ref = facts((S.REPO / reg[name]["adjoint"]).read_text())
        row = {"record": str(rp.relative_to(S.REPO)), "function": name, "variant": rec["variant"],
               "final_status": rec["final_status"], "reference": ref, "reference_registry_shared": sorted(reg[name].get("shared", []))}
        if not adj.exists():
            row["run"] = None
            row["deviation"] = "no adjoint"
        else:
            run = facts(adj.read_text())
            row["run"] = run
            row["run_registry_shared"] = registry_shared(art / "adjoints.toml", name)
            dev = []
            if run["shared_wrapped"] != ref["shared_wrapped"]:
                dev.append(f"aad::shared on {run['shared_wrapped']} (installed: {ref['shared_wrapped']})")
            if run["device_primitives"]:
                dev.append(f"device primitives {run['device_primitives']}")
            if row["run_registry_shared"] is not None and row["run_registry_shared"] != row["reference_registry_shared"]:
                dev.append(f"registry shared {row['run_registry_shared']} (installed: {row['reference_registry_shared']})")
            row["deviation"] = "; ".join(dev) or None
        rows.append(row)
        print(f"{row['record']}: {row['deviation'] or 'as installed'}")
    out = S.RESULTS / "tierD" / "device_check.json"
    out.parent.mkdir(parents=True, exist_ok=True)
    out.write_text(json.dumps(rows, indent=2) + "\n")


if __name__ == "__main__":
    main(sys.argv[1:])
