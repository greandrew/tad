#!/usr/bin/env bash
# study/bench/run_perf.sh <tier> [name ...]
#
# The study's timing protocol (study/PROTOCOL.md §Performance protocol): builds study/bench at
# -O2 in build-study/ (host) and, when a CUDA compiler is available or AAD_STUDY_CUDA=1, in
# build-study-cuda/ (device, default FMA contraction), then times every registered function (or
# those named) — primal and adjoint per point, median of 20 passes after 3 warm-ups, pinned to
# one core with taskset, CPU governor set to `performance` when cpupower can (else recorded as
# found) — and writes study/results/perf/<tier>/<name>.json with the environment
# (CPU, governor, core, compiler, flags, GPU, CUDA, git commit, adjoint sha256).
#
# Environment: STUDY_PERF_CORE (default 2), STUDY_PERF_RUNS (20), STUDY_PERF_WARMUPS (3),
#   STUDY_PERF_POINTS (host 65536), STUDY_PERF_POINTS_DEVICE (1048576), AAD_STUDY_CUDA=0|1,
#   CUDACXX (default /usr/local/cuda-13.0/bin/nvcc if present), STUDY_PERF_NO_GOVERNOR=1.
set -euo pipefail
here="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
repo="$(cd "$here/../.." && pwd)"
if [ "$#" -lt 1 ]; then sed -n '2,15p' "$0" | sed 's/^# \{0,1\}//'; exit 4; fi
tier="$1"; shift
names=("$@")
core="${STUDY_PERF_CORE:-2}"
runs="${STUDY_PERF_RUNS:-20}"; warm="${STUDY_PERF_WARMUPS:-3}"
points="${STUDY_PERF_POINTS:-65536}"; dpoints="${STUDY_PERF_POINTS_DEVICE:-1048576}"
out="$repo/study/results/perf/$tier"; mkdir -p "$out"
cd "$repo"

# ---- host build ------------------------------------------------------------------------------
cmake -S . -B build-study -DCMAKE_BUILD_TYPE=Release -DAAD_STUDY_BENCH=ON -DAAD_BENCH=OFF -DBUILD_TESTING=OFF > /dev/null
cmake --build build-study --target perf_bench -j > /dev/null

# ---- device build (optional) ------------------------------------------------------------------
nvcc="${CUDACXX:-}"
[ -z "$nvcc" ] && [ -x /usr/local/cuda-13.0/bin/nvcc ] && nvcc=/usr/local/cuda-13.0/bin/nvcc
[ -z "$nvcc" ] && command -v nvcc > /dev/null && nvcc="$(command -v nvcc)"
want_cuda="${AAD_STUDY_CUDA:-auto}"
have_cuda=0
if [ "$want_cuda" != "0" ] && [ -n "$nvcc" ]; then
  if cmake -S . -B build-study-cuda -DCMAKE_BUILD_TYPE=Release -DAAD_STUDY_BENCH=ON -DAAD_BENCH=OFF -DBUILD_TESTING=OFF \
        -DAAD_CUDA=ON -DCMAKE_CUDA_COMPILER="$nvcc" > build-study-cuda.cmake.log 2>&1 \
     && cmake --build build-study-cuda --target perf_bench_cuda -j >> build-study-cuda.cmake.log 2>&1; then
    have_cuda=1; rm -f build-study-cuda.cmake.log
  else
    echo "[perf] device build failed (see build-study-cuda.cmake.log); device numbers omitted" >&2
    [ "$want_cuda" = "1" ] && exit 1
  fi
fi

# ---- CPU frequency: fixed where possible ---------------------------------------------------------
gov_file="/sys/devices/system/cpu/cpu$core/cpufreq/scaling_governor"
gov_before="$(cat "$gov_file" 2>/dev/null || echo unknown)"
gov_set="no"
if [ "${STUDY_PERF_NO_GOVERNOR:-0}" != "1" ] && command -v cpupower > /dev/null && [ "$gov_before" != "performance" ]; then
  if [ "$(id -u)" = "0" ]; then cpupower -c "$core" frequency-set -g performance > /dev/null 2>&1 && gov_set="yes"
  elif sudo -n true 2> /dev/null; then sudo -n cpupower -c "$core" frequency-set -g performance > /dev/null 2>&1 && gov_set="yes"
  fi
fi
gov="$(cat "$gov_file" 2>/dev/null || echo unknown)"

# ---- run, pinned ------------------------------------------------------------------------------
pin=(taskset -c "$core"); command -v taskset > /dev/null || pin=()
host_json="$(mktemp)"; dev_json="$(mktemp)"
"${pin[@]}" build-study/study/bench/perf_bench --points "$points" --runs "$runs" --warmups "$warm" "${names[@]}" > "$host_json"
if [ "$have_cuda" = "1" ]; then
  "${pin[@]}" build-study-cuda/study/bench/perf_bench_cuda --points "$dpoints" --runs "$runs" --warmups "$warm" "${names[@]}" > "$dev_json"
fi
[ "$gov_set" = "yes" ] && { sudo -n cpupower -c "$core" frequency-set -g "$gov_before" > /dev/null 2>&1 || cpupower -c "$core" frequency-set -g "$gov_before" > /dev/null 2>&1 || true; }

# ---- assemble study/results/perf/<tier>/<name>.json ---------------------------------------------
python3 - "$tier" "$out" "$host_json" "$dev_json" "$core" "$gov" "$gov_set" "$have_cuda" "$nvcc" <<'EOF'
import json, sys, subprocess, hashlib, datetime, platform, re
from pathlib import Path
tier, out, host_json, dev_json, core, gov, gov_set, have_cuda, nvcc = sys.argv[1:10]
def sh(cmd):
    try: return subprocess.run(cmd, shell=True, text=True, capture_output=True).stdout.strip()
    except Exception: return ""
commit = sh("git rev-parse HEAD"); dirty = bool(sh("git status --porcelain --untracked-files=no"))
cpu = sh("lscpu | sed -n 's/^Model name: *//p'"); cxx = sh("c++ --version | head -1")
cuda_v = sh(f"{nvcc} --version | sed -n 's/.*release \\([0-9.]*\\).*/\\1/p'") if have_cuda == "1" else ""
host = {json.loads(l)["function"]: json.loads(l) for l in Path(host_json).read_text().splitlines() if l.strip()}
dev = {json.loads(l)["function"]: json.loads(l) for l in Path(dev_json).read_text().splitlines() if l.strip()} if have_cuda == "1" else {}
def sha(p):
    p = Path(p); return hashlib.sha256(p.read_bytes()).hexdigest() if p.exists() else None
for name, h in host.items():
    rec = {
        "schema": "study/bench perf record v1", "function": name, "tier": tier,
        "date": datetime.datetime.now(datetime.timezone.utc).isoformat(timespec="seconds"),
        "git_commit": commit, "git_dirty": dirty,
        "base_function": h.get("base", name),
        "adjoint_file": f"src/adjoint/{h.get('base', name)}_adj.hpp", "adjoint_sha256": sha(f"src/adjoint/{h.get('base', name)}_adj.hpp"),
        "protocol": {"warmups": h["warmups"], "runs": h["runs"], "statistic": "median", "pinned_core": int(core),
                     "cpu_governor": gov, "governor_set_by_harness": gov_set == "yes", "optimisation": "-O2"},
        "host": {k: v for k, v in h.items() if k not in ("function", "backend", "base")},
        "device": ({k: v for k, v in dev[name].items() if k not in ("function", "backend")} if name in dev else None),
        "environment": {"hostname": platform.node(), "cpu": cpu, "compiler": cxx,
                        "gpu": (dev[name]["gpu"] if name in dev else None),   # the device the kernel ran on
                        "cuda": cuda_v or None, "nvcc": nvcc if have_cuda == "1" else None, "kernel": platform.release()},
    }
    Path(out, f"{name}.json").write_text(json.dumps(rec, indent=2) + "\n")
    d = rec["device"]
    print(f"  {name:<18} host primal {h['primal_ns']:9.1f} ns  adjoint {h['adjoint_ns']:9.1f} ns  ratio {h['ratio']:6.2f}"
          + (f"   | device primal {d['primal_ns']:8.3f} ns  adjoint {d['adjoint_ns']:8.3f} ns  ratio {d['ratio']:6.2f}" if d else "   | device n/a"))
print(f"[perf] {len(host)} record(s) -> {out}/  (governor {gov}{', set by harness' if gov_set == 'yes' else ''}; core {core})")
EOF
rm -f "$host_json" "$dev_json"
