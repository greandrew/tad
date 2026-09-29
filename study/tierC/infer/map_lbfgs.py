#!/usr/bin/env python3
"""MAP of the Tier C Stage A posterior by L-BFGS on log_likelihood_gradient (brief §10, Session C3).

Posterior: p(θ|D) ∝ L(θ)·U(f_core on (0, 1)), flat in M (the stated posterior the corrected chain samples), so
−log p = −log L inside the support. The optimiser works in u = (M, logit f_core), which keeps f_core in (0, 1)
without clipping; the objective is still −log p(θ(u)) with no Jacobian term, so the optimum is the MAP in θ
(a density in u would move it). Gradient in u by the chain rule: ∂/∂u₂ = ∂/∂f_core · f_core(1 − f_core).
SciPy L-BFGS-B without bounds; gtol on the u-gradient. Then the Hessian of −log p in θ at the optimum by central
differences of the AD gradient (h = 1e-3 and 1e-4 relative), symmetrised; its inverse is the Laplace covariance.

Usage: map_lbfgs.py [cpu]   (from anywhere; writes study/results/tierC/inference/map.json)
"""
import json
import sys
import time

import numpy as np
from scipy.optimize import minimize

from tierc_serve import OUT, Server

STARTS = [(1.039, 0.30), (0.95, 0.10), (1.12, 0.45), (1.0, 0.325)]


def logit(p):
    return np.log(p / (1 - p))


def expit(x):
    return 1 / (1 + np.exp(-x))


def run(srv, start):
    evals, path = [], [list(start)]

    def fun(u):
        M, fc = float(u[0]), float(expit(u[1]))
        ok, L, gM, gfc, finite, rounds, wall = srv.grad(M, fc)
        evals.append({"M": M, "fc": fc, "ok": ok, "logL": L, "g": [gM, gfc], "finite": finite, "rounds": rounds, "wall_s": wall})
        if not (ok and finite):
            return 1e30, np.zeros(2)
        return -L, -np.array([gM, gfc * fc * (1 - fc)])

    def cb(u):
        path.append([float(u[0]), float(expit(u[1]))])

    t0 = time.perf_counter()
    res = minimize(fun, np.array([start[0], logit(start[1])]), jac=True, method="L-BFGS-B", callback=cb,
                   options={"maxiter": 200, "gtol": 1e-7, "ftol": 1e-15, "maxcor": 10})
    wall = time.perf_counter() - t0
    M, fc = float(res.x[0]), float(expit(res.x[1]))
    return {"start": list(start), "success": bool(res.success), "message": str(res.message), "nit": int(res.nit),
            "nfev": int(res.nfev), "njev": int(res.njev), "wall_s": wall, "M": M, "fc": fc, "logL": -float(res.fun),
            "grad_theta": evals[-1]["g"] if evals else None, "path": path, "evals": evals,
            "max_rounds": max(e["rounds"] for e in evals), "all_finite": all(e["finite"] for e in evals)}


def hessian(srv, M, fc, rel):
    th = np.array([M, fc])
    H = np.zeros((2, 2))
    for j in range(2):
        d = rel * th[j]
        tp, tm = th.copy(), th.copy()
        tp[j] += d
        tm[j] -= d
        gp, gm = srv.grad(*tp), srv.grad(*tm)
        H[:, j] = -(np.array(gp[2:4]) - np.array(gm[2:4])) / (tp[j] - tm[j])   # Hessian of −log p
    return H


def main():
    cpu = int(sys.argv[1]) if len(sys.argv) > 1 else None
    out = {"objective": "-log p(θ|D) = -log L(θ) (flat in M, uniform f_core on (0,1)); optimiser variable u = (M, logit f_core), no Jacobian",
           "optimiser": "scipy.optimize.minimize L-BFGS-B, no bounds, gtol 1e-7 (u-gradient), ftol 1e-15, maxcor 10",
           "tolerances": {"fit_eps_rel": 1e-9, "ode_eps_rel1": 1e-12}, "runs": []}
    with Server(cpu) as srv:
        for s in STARTS:
            r = run(srv, s)
            out["runs"].append(r)
            print(f"start {s}: {r['message']}; nit {r['nit']} nfev {r['nfev']} njev {r['njev']} wall {r['wall_s']:.1f} s -> "
                  f"M {r['M']:.8f} fc {r['fc']:.8f} logL {r['logL']:.3e} grad {r['grad_theta']}", flush=True)
        best = max(out["runs"], key=lambda r: r["logL"])
        out["map"] = {"M": best["M"], "fc": best["fc"], "logL": best["logL"]}
        out["spread"] = {"M": max(r["M"] for r in out["runs"]) - min(r["M"] for r in out["runs"]),
                         "fc": max(r["fc"] for r in out["runs"]) - min(r["fc"] for r in out["runs"])}
        out["hessian"] = {}
        for rel in (1e-3, 1e-4):
            H = hessian(srv, best["M"], best["fc"], rel)
            Hs = 0.5 * (H + H.T)
            C = np.linalg.inv(Hs)
            out["hessian"][f"{rel:.0e}"] = {"H": H.tolist(), "asym": float(abs(H[0, 1] - H[1, 0]) / abs(Hs[0, 1])),
                                            "cov": C.tolist(), "sd": np.sqrt(np.diag(C)).tolist(),
                                            "corr": float(C[0, 1] / np.sqrt(C[0, 0] * C[1, 1]))}
            print(f"Hessian h={rel:.0e}: {Hs.tolist()} sd {np.sqrt(np.diag(C))} corr {C[0, 1] / np.sqrt(C[0, 0] * C[1, 1]):.4f}", flush=True)
    OUT.mkdir(parents=True, exist_ok=True)
    (OUT / "map.json").write_text(json.dumps(out, indent=1) + "\n")
    print(f"-> {OUT / 'map.json'}")


if __name__ == "__main__":
    main()
