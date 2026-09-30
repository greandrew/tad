"""Client for `infer_B serve` (study/tierC/infer/infer_B.cpp, Stage B): one solver process per instance, run from the
MAGRATHEA root and optionally pinned to a CPU. `grad(M, fc, fm)` returns (ok, logL, g_M, g_fc, g_fm, finite, rounds,
wall_s) from log_likelihood_gradient (dual3 J + one shot_residual_adj); `f(M, fc, fm)` returns (ok, logL, R, rounds,
wall_s). Parameterisations used by the optimiser and the analysis: EARTH_C, earth(), softmax()."""
import os
import subprocess
from pathlib import Path

import numpy as np

REPO = Path(__file__).resolve().parents[3]
BIN = Path(os.environ.get("INFER_B_BIN", REPO / "study/tierC/build/infer_B"))
MAG = Path(os.environ.get("MAG", Path.home() / "Downloads/Magrathea"))
OUT = REPO / "study/results/tierC/stageB/inference"
EARTH_C = 0.33                         # fc / (fc + fm) in the Earth-like ratio setting (infer_B.cpp)
MOBS, SM, ROBS, SR = 1.039, 0.031, 1.045, 0.013


def earth(fw):
    """(fc, fm) of the Earth-like ratio setting at water fraction fw."""
    return EARTH_C * (1 - fw), (1 - EARTH_C) * (1 - fw)


def softmax(a1, a2):
    """Additive log-ratio (water as reference) to (fc, fm, fw) on the open simplex."""
    m = max(0.0, a1, a2)
    e = np.exp(np.array([a1 - m, a2 - m, -m]))
    s = e.sum()
    return e[0] / s, e[1] / s, e[2] / s


class Server:
    def __init__(self, cpu=None):
        argv = [str(BIN), "serve"]
        if cpu is not None:
            argv = ["taskset", "-c", str(cpu)] + argv
        self.p = subprocess.Popen(argv, cwd=MAG, stdin=subprocess.PIPE, stdout=subprocess.PIPE, stderr=subprocess.DEVNULL, text=True, bufsize=1)
        assert self.p.stdout.readline().strip() == "ready"

    def _ask(self, line):
        self.p.stdin.write(line + "\n")
        self.p.stdin.flush()
        return self.p.stdout.readline().split()

    def grad(self, M, fc, fm):
        w = self._ask(f"g {float(M)!r} {float(fc)!r} {float(fm)!r}")
        return (bool(int(w[0])), float(w[1]), float(w[2]), float(w[3]), float(w[4]), bool(int(w[5])), int(w[6]), float(w[7]))

    def f(self, M, fc, fm):
        w = self._ask(f"f {float(M)!r} {float(fc)!r} {float(fm)!r}")
        return bool(int(w[0])), float(w[1]), float(w[2]), int(w[3]), float(w[4])

    def close(self):
        try:
            self.p.stdin.write("q\n")
            self.p.stdin.flush()
        except BrokenPipeError:
            pass
        self.p.wait()

    def __enter__(self):
        return self

    def __exit__(self, *a):
        self.close()
