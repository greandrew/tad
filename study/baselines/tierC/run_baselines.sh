#!/usr/bin/env bash
# study/baselines/tierC/run_baselines.sh [name ...]
#
# Tier C derivative baselines (Session C3; study/PROTOCOL.md §8, §12, amendment of 2026-09-26): builds
# baseline_bench against the installed adjoints as a matrix of compiler × optimisation level and times primal,
# aad and the baseline tools on the same points in every build:
#   gcc-O2, gcc-O3       host g++ with CoDiPack (CODIPACK_DIR)                               -> primal, aad, codi
#   clang-O2, clang-O3   clang 19 in GradBench's tool-enzyme image, with CoDiPack (mounted) and the Enzyme
#                        plugin                                                              -> primal, aad, codi, enzyme
# One forward line differs from src/: CoDiPack's expression templates reject a conditional whose branches are
# different expressions (integrate_layer.hpp: `dm = dir > 0 ? m - gM : gM - Mtot + m`), so every build compiles
# a generated copy of integrate_layer.hpp with both branches cast to S (the identity for double: aad and
# Enzyme time the same code). The substitution is checked to match exactly once; src/ is not touched.
# Enzyme differentiates entries 0-9 (debye3 … evolve_step). It aborts on integrate_layer and so on shot_residual,
# which calls it: Enzyme 0.0.172 (this image) on an internal assertion (GradientUtils::eraseFictiousPHIs,
# `pp->getNumUses() == 0`) at -O2 and -O3; the host clang-20 plugin (Enzyme ef0adc1, 2026-08-19) with "Enzyme:
# Illegal replace ficticious phi" on the phi of evolve_step's return value in integrate_layer's adaptive loop
# (Session C3). The clang builds therefore pass STUDY_ENZYME_MASK=0x7e3ff (entries 0-9 and the Stage B ice-phase leaves
# 13-18; C4); the layers and shots report enzyme = null.
# Ratios are formed only within one build. Pinned to STUDY_PERF_CORE (default 2) with taskset / docker
# --cpuset-cpus; the governor is recorded as found. Writes study/results/perf/C-baselines/<entry>.<build>.json
# with the environment and the sha256 of every adjoint and of the patched header. Environment:
# STUDY_PERF_POINTS (65536; the composites cap their own), STUDY_PERF_RUNS (20), STUDY_PERF_WARMUPS (3),
# ENZYME_IMAGE (ghcr.io/gradbench/tool-enzyme:latest), BUILDS (default "gcc-O2 gcc-O3 clang-O2 clang-O3").
set -euo pipefail
here="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
repo="$(cd "$here/../../.." && pwd)"
core="${STUDY_PERF_CORE:-2}"
points="${STUDY_PERF_POINTS:-65536}"; runs="${STUDY_PERF_RUNS:-20}"; warm="${STUDY_PERF_WARMUPS:-3}"
codi="${CODIPACK_DIR:-$HOME/GitHub/L-Galaxies-AD/build/_deps/codipack-src/include}"
image="${ENZYME_IMAGE:-ghcr.io/gradbench/tool-enzyme:latest}"
out="$repo/study/results/perf/${STUDY_PERF_OUT:-C-baselines}"; mkdir -p "$out"   # Stage B (C4): STUDY_PERF_OUT=C-B-baselines
tmp="$(mktemp -d)"
cd "$repo"

mkdir -p "$tmp/patched/src/forward/tierC"
python3 - "$tmp/patched/src/forward/tierC/integrate_layer.hpp" <<'PY'
import sys
from pathlib import Path
src = Path('src/forward/tierC/integrate_layer.hpp').read_text()
old = 'const S dm = (dir > 0) ? m - gM : gM - Mtot + m;'
assert src.count(old) == 1, 'integrate_layer.hpp changed: update the baseline patch'
Path(sys.argv[1]).write_text(src.replace(old, 'const S dm = (dir > 0) ? S(m - gM) : S(gM - Mtot + m);   // baseline copy: one type for CoDiPack'))
PY

for b in ${BUILDS:-gcc-O2 gcc-O3 clang-O2 clang-O3}; do
  comp=${b%-*}; opt=-${b##*-}
  if [ "$comp" = gcc ]; then
    g++ -std=c++20 "$opt" -DSTUDY_HAVE_CODIPACK -I"$tmp/patched" -Iinclude -I. -isystem "$codi" \
        study/baselines/tierC/baseline_bench.cpp -o "$tmp/bb-$b" -pthread
    taskset -c "$core" "$tmp/bb-$b" --points "$points" --runs "$runs" --warmups "$warm" "$@" > "$tmp/$b.jsonl"
  else
    docker run --rm --cpuset-cpus "$core" -v "$repo":/src:ro -v "$codi":/codi:ro -v "$tmp":/out --entrypoint sh "$image" -c \
      "cd /src && clang++ -std=c++20 $opt -DSTUDY_HAVE_CODIPACK -DSTUDY_HAVE_ENZYME -DSTUDY_ENZYME_MASK=0x7e3ff -isystem /codi \
         -fplugin=/gradbench/enzyme-build/Enzyme/ClangEnzyme-19.so -I/out/patched -Iinclude -I. study/baselines/tierC/baseline_bench.cpp \
         -o /out/bb-$b -pthread && /out/bb-$b --points $points --runs $runs --warmups $warm $* > /out/$b.jsonl"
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
patched = sha(Path(tmp, "patched/src/forward/tierC/integrate_layer.hpp"))
for f in sorted(Path(tmp).glob("*.jsonl")):
    build = f.stem
    for line in f.read_text().splitlines():
        d = json.loads(line)
        tools = [t for t in ("codi", "enzyme") if d.get(f"{t}_ns") is not None]
        rec = {"schema": "study/baselines tierC record v1", "function": d["function"], "base_function": d["base"],
               "build": build, "baseline_tools": tools, "date": datetime.datetime.now(datetime.timezone.utc).isoformat(timespec="seconds"),
               "git_commit": commit, "git_dirty": dirty,
               "adjoint_file": f"src/adjoint/{d['base']}_adj.hpp", "adjoint_sha256": sha(f"src/adjoint/{d['base']}_adj.hpp"),
               "patched_integrate_layer_sha256": patched,
               "protocol": {"warmups": d["warmups"], "runs": d["runs"], "statistic": "median", "pinned_core": int(core),
                            "cpu_governor": gov, "optimisation": "-" + build.split("-")[1], "points": d["points"],
                            "grad_check": "elasticity-scaled max_i |g_i - g_aad,i|·|x_i| / max_j |g_aad,j·x_j| on up to 16 points"},
               "result": d,
               "environment": {"hostname": platform.node(), "cpu": sh("lscpu | sed -n 's/^Model name: *//p'"),
                               "compiler": d["compiler"], "enzyme_image": image if build.startswith("clang") else None,
                               "codipack_dir": codi, "kernel": platform.release()}}
        Path(out, f"{d['function']}.{build}.json").write_text(json.dumps(rec, indent=2) + "\n")
        cols = "  ".join(f"{t} {d[t + '_ns']:12.0f} ({d[t + '_ns'] / d['aad_ns']:5.2f}x aad, grad {d.get('grad_maxrel_' + t + '_vs_aad')})" for t in tools)
        print(f"  {d['function']:<24} {build:<9} primal {d['primal_ns']:12.0f}  aad {d['aad_ns']:12.0f} ({d['aad_ns']/d['primal_ns']:5.2f}x)  {cols}")
print(f"[baselines] -> {out}  (governor {gov}; core {core})")
PY
rm -r "$tmp"
