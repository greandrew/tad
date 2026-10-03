"""Client for `infer serve` (study/tierC/infer/infer.cpp): one solver process per instance, run from the
MAGRATHEA root and optionally pinned to a CPU. `grad(M, fc)` returns (ok, logL, dlogL/dM, dlogL/dfc, finite,
rounds, wall_s) from log_likelihood_gradient (dual3); `f(M, fc)` returns (ok, logL, R, rounds, wall_s)."""
import os
import subprocess
from pathlib import Path

REPO = Path(__file__).resolve().parents[3]
BIN = REPO / "study/tierC/build/infer"
MAG = Path(os.environ.get("MAG", Path.home() / "Downloads/Magrathea"))
OUT = REPO / "study/results/tierC/inference"


class Server:
    def __init__(self, cpu=None):
        argv = [str(BIN), "serve"]
        if cpu is not None:
            argv = ["taskset", "-c", str(cpu)] + argv
        self.p = subprocess.Popen(argv, cwd=MAG, stdin=subprocess.PIPE, stdout=subprocess.PIPE, text=True, bufsize=1)
        assert self.p.stdout.readline().strip() == "ready"

    def _ask(self, line):
        self.p.stdin.write(line + "\n")
        self.p.stdin.flush()
        return self.p.stdout.readline().split()

    def grad(self, M, fc):
        w = self._ask(f"g {float(M)!r} {float(fc)!r}")
        return bool(int(w[0])), float(w[1]), float(w[2]), float(w[3]), bool(int(w[4])), int(w[5]), float(w[6])

    def f(self, M, fc):
        w = self._ask(f"f {float(M)!r} {float(fc)!r}")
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
