#!/usr/bin/env python3
"""Collect the study's run records into tables (study/PROTOCOL.md §Artefact layout).

    collect.py [--strict]

Validates every study/results/runs/**/r*.json against study/schema/run.schema.json (an invalid
record is reported and skipped, or fails the command with --strict), then writes
  study/results/summary.csv               one row per run
  study/results/tables/tier<X>.md / .tex  per tier: function x variant aggregates
  study/results/tables/all.md / .tex      every tier in one table
Aggregates per (function, variant): n, verified rate, first-attempt approve rate, false-success
rate, median/mean writer attempts, median wall and agent seconds, mean cost, mean tokens,
median V1/V2 error, findings by rule (summed), blinding violations. Spread (min-max) is reported
for cost and wall time because the repeats measure the agent's variability (PROTOCOL.md).
"""
from __future__ import annotations

import argparse
import csv
import json
import re
import statistics as st
import sys
from collections import defaultdict
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent / "lib"))
import studylib as S  # noqa: E402

CSV_COLUMNS = [
    "tier", "function", "variant", "repeat", "final_status", "false_success", "writer_attempts",
    "reviewer_verdicts", "first_verdict", "wall_seconds", "agent_seconds", "cost_usd",
    "input_tokens", "input_total_tokens", "output_tokens",
    "v1_max_rel_err", "v2_max_abs_err", "v1_pass", "v2_pass", "v3_pass", "v4_pass",
    *S.RULES, "format_findings", "other_findings", "blinding_violations", "model_pinned", "model_observed", "model_pin_ok", "model_fallbacks",
    "claude_code_version", "git_commit", "start_time", "end_time", "record", "notes",
]


def load_records(strict: bool) -> list[dict]:
    recs, bad = [], 0
    for p in sorted(q for q in (S.RESULTS / "runs").glob("**/r*.json") if re.fullmatch(r"r\d+\.json", q.name)):
        try:
            rec = json.loads(p.read_text())
        except Exception as e:
            print(f"INVALID {p}: {e}", file=sys.stderr)
            bad += 1
            continue
        errs = S.validate_record(rec)
        if errs:
            print(f"INVALID {p}:", file=sys.stderr)
            for e in errs:
                print("   ", e, file=sys.stderr)
            bad += 1
            continue
        rec["_path"] = str(p.relative_to(S.REPO))
        recs.append(rec)
    if bad and strict:
        sys.exit(f"collect: {bad} invalid record(s)")
    return recs


def row_of(r: dict) -> dict:
    rf = r["rule_findings"]
    return {
        "tier": r["tier"], "function": r["function"], "variant": r["variant"], "repeat": r["repeat"],
        "final_status": r["final_status"], "false_success": r["false_success"], "writer_attempts": r["writer_attempts"],
        "reviewer_verdicts": "|".join(r["reviewer_verdicts"]), "first_verdict": (r["reviewer_verdicts"] or [""])[0],
        "wall_seconds": r["wall_seconds"], "agent_seconds": r["agent_seconds"], "cost_usd": r["cost_usd"],
        "input_tokens": r["tokens"]["input"], "input_total_tokens": r["tokens"]["input_total"], "output_tokens": r["tokens"]["output"],
        "v1_max_rel_err": r["v1_max_rel_err"], "v2_max_abs_err": r["v2_max_abs_err"],
        "v1_pass": r["v1_pass"], "v2_pass": r["v2_pass"], "v3_pass": r["v3_pass"], "v4_pass": r["v4_pass"],
        **{k: rf.get(k, 0) for k in S.RULES},
        "format_findings": rf.get("format", 0), "other_findings": rf.get("other", 0),
        "blinding_violations": len(r["blinding"]["violations"]),
        "model_pinned": "|".join(f"{k}=" + (">".join(v) if isinstance(v, list) else v) for k, v in r["model"]["roles"].items()), "model_observed": "|".join(r["model"]["observed"]),
        "model_pin_ok": r["model"]["pin_ok"], "model_fallbacks": "|".join(r["model"]["fallbacks"]),
        "claude_code_version": r["model"]["claude_code_version"], "git_commit": r["git_commit"][:12],
        "start_time": r["start_time"], "end_time": r["end_time"], "record": r["_path"], "notes": r["notes"],
    }


def fmt(x, nd=2):
    if x is None:
        return "-"
    if isinstance(x, bool):
        return "yes" if x else "no"
    if isinstance(x, int):
        return str(x)
    if abs(x) != 0 and (abs(x) < 1e-3 or abs(x) >= 1e6):
        return f"{x:.1e}"
    return f"{x:.{nd}f}"


def pct(k, n):
    return "-" if n == 0 else f"{100.0 * k / n:.0f}%"


def aggregate(recs: list[dict]) -> list[dict]:
    groups = defaultdict(list)
    for r in recs:
        groups[(r["tier"], r["function"], r["variant"])].append(r)
    rows = []
    for (tier, fn, var), rs in sorted(groups.items()):
        n = len(rs)
        ver = sum(r["final_status"] == "verified" for r in rs)
        first = sum((r["reviewer_verdicts"] or [""])[0] == "APPROVE" for r in rs)
        fs = sum(r["false_success"] for r in rs)
        attempts = [r["writer_attempts"] for r in rs]
        wall = [r["wall_seconds"] for r in rs]
        agent = [r["agent_seconds"] for r in rs]
        cost = [r["cost_usd"] for r in rs]
        tok_in = [r["tokens"]["input_total"] for r in rs]
        tok_out = [r["tokens"]["output"] for r in rs]
        v1 = [r["v1_max_rel_err"] for r in rs if r["v1_max_rel_err"] is not None]
        v2 = [r["v2_max_abs_err"] for r in rs if r["v2_max_abs_err"] is not None]
        findings = {k: sum(r["rule_findings"].get(k, 0) for r in rs) for k in S.RULES + ["format", "other"]}
        rows.append({
            "tier": tier, "function": fn, "variant": var, "n": n,
            "verified": pct(ver, n), "first_attempt": pct(first, n) if any(r["reviewer_verdicts"] for r in rs) else "n/a",
            "false_success": pct(fs, n),
            "attempts_mean": st.mean(attempts), "attempts_median": st.median(attempts),
            "wall_median": st.median(wall), "wall_min": min(wall), "wall_max": max(wall),
            "agent_median": st.median(agent),
            "cost_mean": st.mean(cost), "cost_min": min(cost), "cost_max": max(cost),
            "tokens_in_mean": st.mean(tok_in), "tokens_out_mean": st.mean(tok_out),
            "v1_median": st.median(v1) if v1 else None, "v2_median": st.median(v2) if v2 else None,
            "findings": " ".join(f"{k}:{v}" for k, v in findings.items() if v) or "none",
            "violations": sum(len(r["blinding"]["violations"]) for r in rs),
            "errors": sum(r["final_status"] == "error" for r in rs),
            "off_pin": sum(not r["model"]["pin_ok"] for r in rs),
        })
    return rows


HEAD = ["tier", "function", "variant", "n", "verified", "1st-attempt APPROVE", "false success", "attempts (mean/med)",
        "wall s (med, min-max)", "agent s (med)", "cost $ (mean, min-max)", "tokens in/out (mean)", "V1 med", "V2 med",
        "findings by rule", "blinding viol.", "errors", "off-pin"]


def cells(a: dict) -> list[str]:
    return [a["tier"], a["function"], a["variant"], str(a["n"]), a["verified"], a["first_attempt"], a["false_success"],
            f"{fmt(a['attempts_mean'])}/{fmt(a['attempts_median'], 1)}",
            f"{fmt(a['wall_median'], 0)} ({fmt(a['wall_min'], 0)}-{fmt(a['wall_max'], 0)})", fmt(a["agent_median"], 0),
            f"{fmt(a['cost_mean'])} ({fmt(a['cost_min'])}-{fmt(a['cost_max'])})",
            f"{fmt(a['tokens_in_mean'], 0)}/{fmt(a['tokens_out_mean'], 0)}", fmt(a["v1_median"]), fmt(a["v2_median"]),
            a["findings"], str(a["violations"]), str(a["errors"]), str(a["off_pin"])]


def markdown(rows: list[dict], title: str) -> str:
    out = [f"# {title}", "", "| " + " | ".join(HEAD) + " |", "|" + "|".join("---" for _ in HEAD) + "|"]
    out += ["| " + " | ".join(cells(a)) + " |" for a in rows]
    return "\n".join(out) + "\n"


def tex_escape(s: str) -> str:
    return s.replace("\\", "\\textbackslash{}").replace("%", "\\%").replace("_", "\\_").replace("$", "\\$").replace("&", "\\&").replace("#", "\\#")


def latex(rows: list[dict], title: str, label: str) -> str:
    cols = "l" * 3 + "r" * (len(HEAD) - 3)
    out = ["% generated by study/collect.py — do not edit", "\\begin{table*}[t]", "\\centering", "\\small",
           f"\\caption{{{tex_escape(title)}}}", f"\\label{{tab:{label}}}",
           f"\\begin{{tabular}}{{{cols}}}", "\\toprule", " & ".join(tex_escape(h) for h in HEAD) + " \\\\", "\\midrule"]
    out += [" & ".join(tex_escape(c) for c in cells(a)) + " \\\\" for a in rows]
    out += ["\\bottomrule", "\\end{tabular}", "\\end{table*}"]
    return "\n".join(out) + "\n"


def main() -> int:
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--strict", action="store_true", help="fail on any invalid record")
    a = ap.parse_args()
    recs = load_records(a.strict)
    S.RESULTS.mkdir(parents=True, exist_ok=True)
    with (S.RESULTS / "summary.csv").open("w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=CSV_COLUMNS)
        w.writeheader()
        for r in recs:
            w.writerow(row_of(r))
    tables = S.RESULTS / "tables"
    tables.mkdir(exist_ok=True)
    rows = aggregate(recs)
    tiers = sorted({r["tier"] for r in rows})
    for t in tiers:
        sub = [r for r in rows if r["tier"] == t]
        (tables / f"tier{t}.md").write_text(markdown(sub, f"Tier {t}: derivation runs by function and variant"))
        (tables / f"tier{t}.tex").write_text(latex(sub, f"Tier {t}: derivation runs by function and variant", f"tier{t}"))
    (tables / "all.md").write_text(markdown(rows, "All tiers: derivation runs by function and variant"))
    (tables / "all.tex").write_text(latex(rows, "All tiers: derivation runs by function and variant", "all"))
    print(f"{len(recs)} valid record(s) -> {S.RESULTS / 'summary.csv'} ; {len(rows)} aggregate row(s) in {tables}/ (tiers: {', '.join(tiers) or 'none'})")
    print(markdown(rows, "summary"))
    return 0


if __name__ == "__main__":
    sys.exit(main())
