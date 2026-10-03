#!/usr/bin/env bash
# study/baselines/tierA/run_baselines.sh [name ...]
#
# Tier A derivative baselines (study/PROTOCOL.md §8, §11; the matrix of the 2026-09-26 amendment, Session W): builds baseline_bench against the installed
# adjoints in src/adjoint/ as a matrix of compiler × optimisation level and times primal, aad and the
# baseline tools on the same points in every build:
#   gcc-O2, gcc-O3       host g++ with CoDiPack (CODIPACK_DIR; the library headers only)  -> primal, aad, codi
#   clang-O2, clang-O3   clang 19 inside GradBench's tool-enzyme image, with CoDiPack (headers mounted)
#                        and the Enzyme plugin                                            -> primal, aad, codi, enzyme
# Ratios are formed only within one build. Pinned to STUDY_PERF_CORE (default 2) with taskset /
# docker --cpuset-cpus; the governor is recorded as found. Writes
# study/results/perf/A-baselines/<entry>.<compiler>-<opt>.json with the environment and the sha256 of
# every adjoint timed. Points per entry as in study/bench/functions_tierA.hpp. Environment: STUDY_PERF_RUNS (20),
# STUDY_PERF_WARMUPS (3), ENZYME_IMAGE (ghcr.io/gradbench/tool-enzyme:latest), BUILDS (default
# "gcc-O2 gcc-O3 clang-O2 clang-O3").
set -euo pipefail
here="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
repo="$(cd "$here/../../.." && pwd)"
core="${STUDY_PERF_CORE:-2}"
points="${STUDY_PERF_POINTS:-65536}"; runs="${STUDY_PERF_RUNS:-20}"; warm="${STUDY_PERF_WARMUPS:-3}"
codi="${CODIPACK_DIR:-$HOME/GitHub/L-Galaxies-AD/build/_deps/codipack-src/include}"
image="${ENZYME_IMAGE:-ghcr.io/gradbench/tool-enzyme:latest}"
out="$repo/study/results/perf/A-baselines"; mkdir -p "$out"
tmp="$(mktemp -d)"
cd "$repo"

for b in ${BUILDS:-gcc-O2 gcc-O3 clang-O2 clang-O3}; do
  comp=${b%-*}; opt=-${b##*-}
  if [ "$comp" = gcc ]; then
    g++ -std=c++20 "$opt" -DSTUDY_HAVE_CODIPACK -Iinclude -I. -isystem "$codi" \
        study/baselines/tierA/baseline_bench.cpp -o "$tmp/bb-$b" -pthread
    taskset -c "$core" "$tmp/bb-$b" --runs "$runs" --warmups "$warm" "$@" > "$tmp/$b.jsonl"
  else
    docker run --rm --cpuset-cpus "$core" -v "$repo":/src:ro -v "$codi":/codi:ro -v "$tmp":/out --entrypoint sh "$image" -c \
      "cd /src && clang++ -std=c++20 $opt -DSTUDY_HAVE_CODIPACK -DSTUDY_HAVE_ENZYME -isystem /codi \
         -fplugin=/gradbench/enzyme-build/Enzyme/ClangEnzyme-19.so -Iinclude -I. study/baselines/tierA/baseline_bench.cpp \
         -o /out/bb-$b -pthread && /out/bb-$b --runs $runs --warmups $warm $* > /out/$b.jsonl"
  fi
  echo "[baselines] $b done" >&2
done

python3 - "$tmp" "$out" "$core" "$image" "$codi" <<'PY'
import json, sys, subprocess, hashlib, datetime, platform
from pathlib import Path
tmp, out, core, image, codi = sys.argv[1:6]
sh = lambda c: subprocess.run(c, shell=True, text=True, capture_output=True).stdout.strip()
gov = sh(f"cat /sys/devices/system/cpu/cpu{core}/cpufreq/scaling_governor") or "unknown"
commit = sh("git rev-parse HEAD"); dirty = bool(sh("git status --porcelain --untracked-files=no"))
def sha(p):
    p = Path(p); return hashlib.sha256(p.read_bytes()).hexdigest() if p.exists() else None
for f in sorted(Path(tmp).glob("*.jsonl")):
    build = f.stem
    for line in f.read_text().splitlines():
        d = json.loads(line)
        tools = [t for t in ("codi", "enzyme") if d.get(f"{t}_ns") is not None]
        rec = {"schema": "study/baselines tierA record v1", "function": d["function"], "base_function": d["base"],
               "build": build, "baseline_tools": tools, "date": datetime.datetime.now(datetime.timezone.utc).isoformat(timespec="seconds"),
               "git_commit": commit, "git_dirty": dirty,
               "adjoint_file": f"src/adjoint/{d['base']}_adj.hpp", "adjoint_sha256": sha(f"src/adjoint/{d['base']}_adj.hpp"),
               "protocol": {"warmups": d["warmups"], "runs": d["runs"], "statistic": "median", "pinned_core": int(core),
                            "cpu_governor": gov, "optimisation": "-" + build.split("-")[1], "points": d["points"]},
               "result": d,
               "environment": {"hostname": platform.node(), "cpu": sh("lscpu | sed -n 's/^Model name: *//p'"),
                               "compiler": d["compiler"], "enzyme_image": image if build.startswith("clang") else None,
                               "codipack_dir": codi, "kernel": platform.release()}}
        Path(out, f"{d['function']}.{build}.json").write_text(json.dumps(rec, indent=2) + "\n")
        cols = "  ".join(f"{t} {d[t + '_ns']:10.1f} ({d[t + '_ns'] / d['aad_ns']:5.2f}x aad, grad {d.get('grad_maxrel_' + t + '_vs_aad')})" for t in tools)
        print(f"  {d['function']:<24} {build:<9} primal {d['primal_ns']:10.1f}  aad {d['aad_ns']:10.1f} ({d['aad_ns']/d['primal_ns']:4.2f}x)  {cols}")
print(f"[baselines] -> {out}  (governor {gov}; core {core})")
PY
rm -r "$tmp"
