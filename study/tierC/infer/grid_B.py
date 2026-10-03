#!/usr/bin/env python3
"""Reference posteriors on grids (Session C4, Stage B): log L from `infer_B serve` (loglik, the chains' objective,
loose tolerances) at every node.
- earth: 61 × 61 nodes in (M, fw), M ∈ [0.92, 1.16], fw ∈ [0.0025, 0.3025] (the Earth-like ratio line).
- broad: 17 masses M ∈ [0.935, 1.143] × the interior nodes of a triangular grid of spacing 1/80 on the simplex
  (fc = i/80, fm = j/80, i, j ≥ 1, i + j ≤ 79): 17 × 3081 nodes.
Moments follow by quadrature (analyse_B.py): the corrected targets p ∝ L (uniform priors), Mode 8's p ∝ L·N(M).

Usage: grid_B.py <earth|broad> cpu [cpu ...]   (writes study/results/tierC/stageB/inference/grid_<kind>.json)
"""
import json
import sys
import threading
import time

import numpy as np

from tierc_serve_B import OUT, Server, earth


def nodes_of(kind):
    if kind == "earth":
        Ms, fws = np.linspace(0.92, 1.16, 61), np.linspace(0.0025, 0.3025, 61)
        return [(float(M), *earth(float(fw))) for M in Ms for fw in fws], {"M": Ms.tolist(), "fw": fws.tolist()}
    Ms = np.linspace(0.935, 1.143, 17)
    tri = [(i / 80, j / 80) for i in range(1, 80) for j in range(1, 80) if i + j <= 79]
    return [(float(M), fc, fm) for M in Ms for fc, fm in tri], {"M": Ms.tolist(), "n_simplex": len(tri), "spacing": 1 / 80}


def main():
    kind = sys.argv[1]
    cpus = [int(c) for c in sys.argv[2:]] or [None]
    nodes, axes = nodes_of(kind)
    res = [None] * len(nodes)
    lock, nxt = threading.Lock(), [0]
    t0 = time.perf_counter()

    def worker(cpu):
        with Server(cpu) as srv:
            while True:
                with lock:
                    if nxt[0] >= len(nodes):
                        return
                    k = nxt[0]
                    nxt[0] += 1
                ok, l, r, rd, _ = srv.f(*nodes[k])
                res[k] = (l if ok else None, r if ok else None, rd)

    ts = [threading.Thread(target=worker, args=(c,)) for c in cpus]
    for t in ts:
        t.start()
    for t in ts:
        t.join()
    OUT.mkdir(parents=True, exist_ok=True)
    failed = sum(r[0] is None for r in res)
    (OUT / f"grid_{kind}.json").write_text(json.dumps({"kind": kind, "axes": axes, "nodes": nodes, "logL": [r[0] for r in res],
                                                        "R": [r[1] for r in res], "rounds": [r[2] for r in res], "failed": failed,
                                                        "wall_s": time.perf_counter() - t0, "cpus": cpus}) + "\n")
    print(f"grid {kind}: {len(nodes)} nodes, failed {failed}, max rounds {max(r[2] for r in res)}, {time.perf_counter() - t0:.0f} s")


if __name__ == "__main__":
    main()
