#!/usr/bin/env python3
"""Reference posterior on a grid (Session C3): log L(M, f_core) from `infer serve` (loglik, the chain's
objective) at every node of a 61 × 61 grid, M ∈ [0.90, 1.18], f_core ∈ [0.0025, 0.4525]. The posterior moments
of both chain targets follow by quadrature: corrected p ∝ L, Mode 8's p ∝ L·N(M; M_obs, σ_M).

Usage: grid.py cpu [cpu ...]   (one solver process per CPU; writes study/results/tierC/inference/grid.json)
"""
import json
import sys
import threading
import time

import numpy as np

from tierc_serve import OUT, Server

M_GRID = np.linspace(0.90, 1.18, 61)
FC_GRID = np.linspace(0.0025, 0.4525, 61)


def main():
    cpus = [int(c) for c in sys.argv[1:]] or [None]
    nodes = [(i, j) for i in range(len(M_GRID)) for j in range(len(FC_GRID))]
    L = np.full((len(M_GRID), len(FC_GRID)), np.nan)
    R = np.full_like(L, np.nan)
    rounds = np.zeros(L.shape, int)
    lock, nxt = threading.Lock(), [0]
    t0 = time.perf_counter()

    def worker(cpu):
        with Server(cpu) as srv:
            while True:
                with lock:
                    if nxt[0] >= len(nodes):
                        return
                    i, j = nodes[nxt[0]]
                    nxt[0] += 1
                ok, l, r, rd, _ = srv.f(float(M_GRID[i]), float(FC_GRID[j]))
                L[i, j], R[i, j], rounds[i, j] = (l, r, rd) if ok else (np.nan, np.nan, rd)

    ts = [threading.Thread(target=worker, args=(c,)) for c in cpus]
    for t in ts:
        t.start()
    for t in ts:
        t.join()
    OUT.mkdir(parents=True, exist_ok=True)
    (OUT / "grid.json").write_text(json.dumps({"M": M_GRID.tolist(), "fc": FC_GRID.tolist(), "logL": L.tolist(), "R": R.tolist(),
                                               "rounds": rounds.tolist(), "failed": int(np.isnan(L).sum()),
                                               "wall_s": time.perf_counter() - t0, "cpus": cpus}) + "\n")
    print(f"grid {L.shape}, failed {int(np.isnan(L).sum())}, max rounds {rounds.max()}, {time.perf_counter() - t0:.0f} s -> {OUT / 'grid.json'}")


if __name__ == "__main__":
    main()
