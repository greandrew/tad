#!/usr/bin/env bash
# study/baselines/tierB/run_baselines.sh [name ...]
#
# Tier B derivative baselines (study/PROTOCOL.md §12): builds baseline_bench twice against the
# installed adjoints in src/adjoint/ and times primal, aad and the baseline tool on the same points:
#   gcc     host g++ -O2 with CoDiPack (CODIPACK_DIR, default the copy fetched by L-Galaxies-AD's build;
#           the library headers only)                                      -> primal, aad, codi
#   clang   clang 19 -O2 with the Enzyme plugin inside GradBench's tool-enzyme image -> primal, aad, enzyme
# Pinned to STUDY_PERF_CORE (default 2) with taskset / docker --cpuset-cpus; the governor is recorded
# as found. Writes study/results/perf/B-baselines/<entry>.<gcc|clang>.json with the environment and
# the sha256 of every adjoint timed. Environment: STUDY_PERF_POINTS (65536), STUDY_PERF_RUNS (20),
# STUDY_PERF_WARMUPS (3), ENZYME_IMAGE (ghcr.io/gradbench/tool-enzyme:latest).
set -euo pipefail
here="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
repo="$(cd "$here/../../.." && pwd)"
core="${STUDY_PERF_CORE:-2}"
points="${STUDY_PERF_POINTS:-65536}"; runs="${STUDY_PERF_RUNS:-20}"; warm="${STUDY_PERF_WARMUPS:-3}"
codi="${CODIPACK_DIR:-$HOME/GitHub/L-Galaxies-AD/build/_deps/codipack-src/include}"
image="${ENZYME_IMAGE:-ghcr.io/gradbench/tool-enzyme:latest}"
out="$repo/study/results/perf/B-baselines"; mkdir -p "$out"
tmp="$(mktemp -d)"
cd "$repo"

g++ -std=c++20 -O2 -DSTUDY_HAVE_CODIPACK -Iinclude -I. -isystem "$codi" \
    study/baselines/tierB/baseline_bench.cpp -o "$tmp/bb-gcc" -pthread
taskset -c "$core" "$tmp/bb-gcc" --points "$points" --runs "$runs" --warmups "$warm" "$@" > "$tmp/gcc.jsonl"

docker run --rm --cpuset-cpus "$core" -v "$repo":/src:ro -v "$tmp":/out --entrypoint sh "$image" -c \
  "cd /src && clang++ -std=c++20 -O2 -DSTUDY_HAVE_ENZYME -fplugin=/gradbench/enzyme-build/Enzyme/ClangEnzyme-19.so \
     -Iinclude -I. study/baselines/tierB/baseline_bench.cpp -o /out/bb-clang -pthread \
   && /out/bb-clang --points $points --runs $runs --warmups $warm $* > /out/clang.jsonl \
   && clang++ --version | head -1 > /out/clang.version"

python3 - "$tmp" "$out" "$core" "$image" "$codi" <<'PY'
import json, sys, subprocess, hashlib, datetime, platform
from pathlib import Path
tmp, out, core, image, codi = sys.argv[1:6]
sh = lambda c: subprocess.run(c, shell=True, text=True, capture_output=True).stdout.strip()
gov = sh(f"cat /sys/devices/system/cpu/cpu{core}/cpufreq/scaling_governor") or "unknown"
commit = sh("git rev-parse HEAD"); dirty = bool(sh("git status --porcelain --untracked-files=no"))
def sha(p):
    p = Path(p); return hashlib.sha256(p.read_bytes()).hexdigest() if p.exists() else None
for build, tool in (("gcc", "codi"), ("clang", "enzyme")):
    f = Path(tmp, f"{build}.jsonl")
    for line in (f.read_text().splitlines() if f.exists() else []):
        d = json.loads(line)
        rec = {"schema": "study/baselines tierB record v1", "function": d["function"], "base_function": d["base"],
               "build": build, "baseline_tool": tool, "date": datetime.datetime.now(datetime.timezone.utc).isoformat(timespec="seconds"),
               "git_commit": commit, "git_dirty": dirty,
               "adjoint_file": f"src/adjoint/{d['base']}_adj.hpp", "adjoint_sha256": sha(f"src/adjoint/{d['base']}_adj.hpp"),
               "protocol": {"warmups": d["warmups"], "runs": d["runs"], "statistic": "median", "pinned_core": int(core),
                            "cpu_governor": gov, "optimisation": "-O2", "points": d["points"]},
               "result": d,
               "environment": {"hostname": platform.node(), "cpu": sh("lscpu | sed -n 's/^Model name: *//p'"),
                               "compiler": d["compiler"], "enzyme_image": image if build == "clang" else None,
                               "codipack_dir": codi if build == "gcc" else None, "kernel": platform.release()}}
        Path(out, f"{d['function']}.{build}.json").write_text(json.dumps(rec, indent=2) + "\n")
        t = d.get(f"{tool}_ns")
        print(f"  {d['function']:<24} {build:<5} primal {d['primal_ns']:10.1f}  aad {d['aad_ns']:10.1f}  {tool} {t:10.1f}  "
              f"aad/primal {d['aad_ns']/d['primal_ns']:5.2f}  {tool}/aad {t/d['aad_ns']:6.2f}  grad maxrel {d.get(f'grad_maxrel_{tool}_vs_aad')}")
print(f"[baselines] -> {out}  (governor {gov}; core {core})")
PY
rm -r "$tmp"
