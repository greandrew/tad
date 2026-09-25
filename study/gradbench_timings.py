#!/usr/bin/env python3
"""Extract per-evaluation timings from GradBench message logs into a CSV.

    study/gradbench_timings.py <logdir> <out.csv>

<logdir> is a `gradbench repo run -o` directory (<eval>/<tool>.jsonl). One row per evaluate
message: eval, tool, function, workload (the message description), success, valid (the eval's
analysis), runs, median and minimum of the tool's `evaluate` timings in ns.
"""
import csv, glob, json, os, statistics, sys


def rows_of(path):
    ev, tool = path.split(os.sep)[-2], os.path.basename(path)[:-len(".jsonl")]
    msgs, out, by_id = {}, [], {}
    for line in open(path):
        r = json.loads(line)
        if "message" in r:
            m = r["message"]; msgs[m["id"]] = m
            if m.get("kind") == "analysis" and m.get("of") in by_id:
                by_id[m["of"]]["valid"] = m.get("valid")
        elif "response" in r:
            resp = r["response"]; m = msgs.get(resp.get("id"))
            if m and m.get("kind") == "evaluate":
                ts = [t["nanoseconds"] for t in resp.get("timings", []) if t["name"] == "evaluate"]
                row = dict(eval=ev, tool=tool, function=m["function"], workload=m.get("description", ""),
                           success=resp.get("success"), valid=None, runs=len(ts),
                           median_ns=int(statistics.median(ts)) if ts else "", min_ns=min(ts) if ts else "")
                by_id[m["id"]] = row; out.append(row)
    return out


if __name__ == "__main__":
    if len(sys.argv) != 3:
        sys.exit(__doc__)
    rows = [r for f in sorted(glob.glob(os.path.join(sys.argv[1], "*", "*.jsonl"))) for r in rows_of(f)]
    with open(sys.argv[2], "w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=list(rows[0])); w.writeheader(); w.writerows(rows)
    print(f"{len(rows)} rows -> {sys.argv[2]}")
