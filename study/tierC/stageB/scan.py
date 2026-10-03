#!/usr/bin/env python3
"""Stage B Part 1 scans on unmodified MAGRATHEA (experimenter code, study/tierC/stageB).

  scan.py noise  <out.jsonl> [workers]   fine grids and FD h-sweeps of R(theta) at the Stage B nominal points,
                                         per parameter, at the loose (fit 1e-9 / ODE 1e-12) and tight
                                         (fit 1e-12 / ODE 1e-14, ode0 1e-9, R_eps 1e-7) settings
  scan.py domain <out.jsonl> [workers]   phase reach, dummy status, faces of the simplex (loose and tight)
  scan.py report <noise.jsonl> <domain.jsonl>   summary tables (markdown) on stdout

Runs build/probe_b from the MAGRATHEA root; theta = (M, f_core, f_mantle), f_water = 1 - f_core - f_mantle.
"""
import json
import math
import os
import subprocess
import sys
from concurrent.futures import ThreadPoolExecutor

HERE = os.path.dirname(os.path.abspath(__file__))
PROBE = os.path.join(HERE, "..", "build", "probe_b")
MAG = os.path.expanduser("~/Downloads/Magrathea")
SETTINGS = {"loose": ["1e-9", "1e-12"], "tight": ["1e-12", "1e-14", "1e-9", "1e-7"], "default": []}
M_OBS, S_M, R_OBS, S_R = 1.039, 0.031, 1.045, 0.013   # run/mode8.cfg (Agol et al. 2021)
POINTS = {"median": (1.039, 0.307, 0.624),   # Rice et al. 2025 median model, Earth-like ratio
          "wet": (1.039, 0.200, 0.638)}      # f_water = 0.162, the broad-prior mean of Rice et al.
FINE_N, FINE_D = 10, 2e-7                    # fine grid: 21 points at spacing 2e-7 (relative in M)
HS = [1e-2, 1e-3, 1e-4, 1e-5, 1e-6, 1e-7, 1e-8]


def run(job):
    M, fc, fm, setting = job["M"], job["fc"], job["fm"], job["setting"]
    args = [PROBE, "model", repr(M), repr(fc), repr(fm)] + SETTINGS[setting]
    p = subprocess.run(args, cwd=MAG, capture_output=True, text=True)
    rec = dict(job)
    for tok in p.stdout.split():
        if "=" in tok:
            k, v = tok.split("=", 1)
            rec[k] = v
    return rec


def shift(pt, par, d):
    M, fc, fm = pt
    if par == "M":
        return (M * (1 + d), fc, fm)
    if par == "fc":
        return (M, fc + d, fm)
    return (M, fc, fm + d)


def noise_jobs():
    jobs = []
    for name, pt in POINTS.items():
        for setting in ("loose", "tight"):
            for par in ("M", "fc", "fm"):
                for k in range(-FINE_N, FINE_N + 1):
                    M, fc, fm = shift(pt, par, k * FINE_D)
                    jobs.append(dict(kind="fine", point=name, setting=setting, par=par, k=k, M=M, fc=fc, fm=fm))
                for h in HS:
                    for s in (-1, 1):
                        M, fc, fm = shift(pt, par, s * h)
                        jobs.append(dict(kind="fd", point=name, setting=setting, par=par, h=h, s=s, M=M, fc=fc, fm=fm))
    return jobs


def domain_jobs():
    jobs = []
    M = 1.039

    def add(tag, fc, fm):
        for setting in ("loose", "tight"):
            jobs.append(dict(kind="domain", tag=tag, setting=setting, M=M, fc=fc, fm=fm))
    # water fraction at the Earth-like mantle:core ratio of the median (0.624 : 0.307)
    r = 0.307 / (0.307 + 0.624)
    for fw in [0.0, 1e-12, 1e-9, 1e-6, 1e-4, 1e-2, 0.069, 0.162, 0.25, 0.35, 0.5, 0.7, 0.9]:
        add(f"fw={fw:g} earth-ratio", r * (1 - fw), (1 - r) * (1 - fw))
    # core face at f_water 0.069 and 0.162
    for fw in (0.069, 0.162):
        for fc in [0.0, 1e-12, 1e-9, 1e-6, 1e-4, 1e-2]:
            add(f"fc={fc:g} fw={fw:g}", fc, 1 - fw - fc)
    # mantle face at f_water 0.069 and 0.162
    for fw in (0.069, 0.162):
        for fm in [0.0, 1e-12, 1e-9, 1e-6, 1e-4, 1e-2]:
            add(f"fm={fm:g} fw={fw:g}", 1 - fw - fm, fm)
    # corners and the broad prior's edges
    for fc, fm in [(0.9, 0.05), (0.05, 0.9), (0.05, 0.45), (0.6, 0.3), (0.1, 0.3), (0.0, 0.5), (0.5, 0.0)]:
        add(f"fc={fc:g} fm={fm:g}", fc, fm)
    return jobs


def execute(jobs, out, workers):
    with ThreadPoolExecutor(max_workers=workers) as ex, open(out, "w") as f:
        for rec in ex.map(run, jobs):
            f.write(json.dumps(rec) + "\n")
            f.flush()


def load(path):
    with open(path) as f:
        return [json.loads(l) for l in f]


def logL(M, R):
    return -0.5 * (((M - M_OBS) / S_M) ** 2 + ((R - R_OBS) / S_R) ** 2)


def quad_resid(xs, ys):
    """max |residual| of a least-squares quadratic (numpy-free normal equations)."""
    n = len(xs)
    x0 = sum(xs) / n
    X = [[1.0, x - x0, (x - x0) ** 2] for x in xs]
    A = [[sum(X[i][a] * X[i][b] for i in range(n)) for b in range(3)] for a in range(3)]
    bb = [sum(X[i][a] * ys[i] for i in range(n)) for a in range(3)]
    # solve 3x3
    import copy
    M_ = copy.deepcopy(A)
    v = bb[:]
    for c in range(3):
        p = max(range(c, 3), key=lambda r: abs(M_[r][c]))
        M_[c], M_[p] = M_[p], M_[c]
        v[c], v[p] = v[p], v[c]
        for r in range(c + 1, 3):
            f = M_[r][c] / M_[c][c]
            for k in range(c, 3):
                M_[r][k] -= f * M_[c][k]
            v[r] -= f * v[c]
    co = [0.0] * 3
    for r in (2, 1, 0):
        co[r] = (v[r] - sum(M_[r][k] * co[k] for k in range(r + 1, 3))) / M_[r][r]
    res = [ys[i] - sum(co[a] * X[i][a] for a in range(3)) for i in range(n)]
    return max(abs(r) for r in res), math.sqrt(sum(r * r for r in res) / n)


def report(noise_path, domain_path):
    recs = load(noise_path)
    ok = [r for r in recs if r.get("ok") == "1"]
    print(f"noise scan: {len(recs)} solves, {len(recs) - len(ok)} failed\n")
    print("| point | setting | parameter | fine grid: max / rms |ΔR| from a quadratic (R⊕) | same in log 𝓛 | mean wall per solve |")
    print("|---|---|---|---|---|---|")
    for name in POINTS:
        for setting in ("loose", "tight"):
            for par in ("M", "fc", "fm"):
                g = sorted([r for r in ok if r["kind"] == "fine" and r["point"] == name and r["setting"] == setting
                            and r["par"] == par], key=lambda r: r["k"])
                if len(g) < 5:
                    continue
                xs = [r["k"] * FINE_D for r in g]
                Rs = [float(r["R"]) for r in g]
                Ls = [logL(float(r["M"]), float(r["R"])) for r in g]
                mx, rms = quad_resid(xs, Rs)
                lmx, lrms = quad_resid(xs, Ls)
                wall = sum(float(r["wall"]) for r in g) / len(g)
                print(f"| {name} | {setting} | {par} | {mx:.1e} / {rms:.1e} | {lmx:.1e} / {lrms:.1e} | {wall:.2f} s |")
    print("\nCentral differences of R (relative spread against the median over h = 1e-4…1e-6):\n")
    print("| point | setting | parameter | " + " | ".join(f"h={h:g}" for h in HS) + " |")
    print("|---|---|---|" + "---|" * len(HS))
    for name in POINTS:
        for setting in ("loose", "tight"):
            for par in ("M", "fc", "fm"):
                row = []
                for h in HS:
                    g = {r["s"]: r for r in ok if r["kind"] == "fd" and r["point"] == name and r["setting"] == setting
                         and r["par"] == par and r["h"] == h}
                    if 1 in g and -1 in g:
                        d = (float(g[1]["R"]) - float(g[-1]["R"])) / (2 * h * (POINTS[name][0] if par == "M" else 1))
                        row.append(d)
                    else:
                        row.append(float("nan"))
                print(f"| {name} | {setting} | {par} | " + " | ".join(f"{d:.9f}" for d in row) + " |")
    if not domain_path:
        return
    recs = load(domain_path)
    print("\nDomain probes (M = 1.039):\n")
    print("| case | setting | ok | R | status | dummy | water base P GPa, T K | max T | ice > 300 K | water phases | wall | shots |")
    print("|---|---|---|---|---|---|---|---|---|---|---|---|")
    for r in recs:
        if r.get("ok") != "1":
            print(f"| {r['tag']} | {r['setting']} | **fail** | | | | | | | | {r.get('wall', '')} | {r.get('shots', '')} |")
            continue
        seq = r.get("water_seq", "").replace("_(Bezacier)", "").replace("_", " ")
        print(f"| {r['tag']} | {r['setting']} | 1 | {float(r['R']):.10f} | {r['status']} | {r['dummy']} | "
              f"{float(r['water_base_P_GPa']):.4g}, {float(r['water_base_T']):.4g} | {float(r['water_Tmax']):.4g} | "
              f"{r['ice_above_T0']} | {seq} | {float(r['wall']):.2f} | {r['shots']} |")


if __name__ == "__main__":
    cmd = sys.argv[1]
    if cmd in ("noise", "domain"):
        workers = int(sys.argv[3]) if len(sys.argv) > 3 else 16
        execute(noise_jobs() if cmd == "noise" else domain_jobs(), sys.argv[2], workers)
    elif cmd == "report":
        report(sys.argv[2], sys.argv[3] if len(sys.argv) > 3 else None)
