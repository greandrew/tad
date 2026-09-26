#!/usr/bin/env bash
# study/gradbench_memory.sh [tool ...]
#
# Peak resident memory (ru_maxrss of the tool process) of the primal and the derivative at
# representative workloads of the Tier A evals, for each GradBench tool (default: aad and the eight
# C++ baselines), inside the tool's own Docker image (built by `gradbench repo build-tool`). Inputs
# are the evaluate messages of the aad GradBench logs (study/results/gradbench/logs/aad, from the
# timing run), with min_runs 1 / min_seconds 0, so every tool gets identical inputs and runs once.
# Output: study/results/gradbench/memory_peak.csv (tool, eval, workload, function, exit, peak_kib).
set -euo pipefail
here="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
tools=("$@"); [ "${#tools[@]}" -gt 0 ] || tools=(aad manual enzyme tapenade codipack adept adol-c cppad ad-hpp)
work="$(mktemp -d)"; trap 'rm -r "$work"' EXIT
python3 - "$here/results/gradbench/logs/aad" "$work" <<'PY'
import json, sys
logs, work = sys.argv[1:3]
want = {"gmm": ["2_5_1000", "64_5_1000", "64_100_1000"],
        "ba": ["ba1_n49_m7776_p31843", "ba8_n88_m64298_p383937", "ba14_n356_m226730_p1255268"],
        "ode": ["n=1000,s=1", "n=10000,s=10", "n=100000,s=100"], "llsq": ["n=512,m=128", "n=16392,m=128"]}
for ev, wls in want.items():
    got = set()
    for line in open(f"{logs}/{ev}/aad.jsonl"):
        m = json.loads(line).get("message", {})
        d = m.get("description")
        if m.get("kind") == "evaluate" and d in wls and d not in got:
            got.add(d); inp = dict(m["input"]); inp.update(min_runs=1, min_seconds=0)
            json.dump(inp, open(f"{work}/{ev}__{wls.index(d)}.json", "w"))
            open(f"{work}/{ev}__{wls.index(d)}.name", "w").write(d)
PY
cat > "$work/peak.py" <<'PY'
import resource, subprocess, sys
p = subprocess.run(sys.argv[1:], stdout=subprocess.DEVNULL, stderr=subprocess.DEVNULL)
print(p.returncode, resource.getrusage(resource.RUSAGE_CHILDREN).ru_maxrss)
PY
out="$here/results/gradbench/memory_peak.csv"
echo "tool,eval,workload,function,exit,peak_kib" > "$out"
for t in "${tools[@]}"; do
  docker run --rm -v "$work":/io --entrypoint sh "ghcr.io/gradbench/tool-$t:latest" -c '
    t='"$t"'
    for f in /io/*.json; do b=$(basename $f .json); ev=${b%%__*}; wl=$(cat /io/$b.name)
      [ -x tools/$t/bin/$ev ] || make -s -C tools/$t bin/$ev MULTITHREADED=no >/dev/null 2>&1 || { echo "$t,$ev,\"$wl\",build,1,"; continue; }
      case $ev in gmm|ba) fns="objective jacobian";; *) fns="primal gradient";; esac
      for fn in $fns; do set -- $(python3 /io/peak.py tools/$t/bin/$ev $f $fn); echo "$t,$ev,\"$wl\",$fn,$1,$2"; done
    done' | tee -a "$out"
done
echo "[memory] -> $out"
