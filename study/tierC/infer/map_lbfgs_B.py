#!/usr/bin/env python3
"""MAP of the Tier C Stage B posteriors by L-BFGS on log_likelihood_gradient (brief §10, Session C4; plan §5).

Three objectives, each from >= 3 starts (SciPy L-BFGS-B without bounds, gtol on the u-gradient):
- "earth": the Earth-like ratio setting, θ = (M, fw) with fc = C(1 − fw), fm = (1 − C)(1 − fw), prior flat in M and
  uniform in fw; u = (M, logit fw); objective −log p = −log L in θ (no Jacobian, as C3: the optimum is the MAP in θ).
  Two parameters, two data: the MAP is the exact fit. Hessian of −log p in θ by central differences of the AD gradient
  (h = 1e-3, 1e-4 relative); its inverse is the Laplace covariance, compared with the chain in analyse_B.py.
- "broad-theta": the broad prior (uniform on the simplex, flat in M), u = (M, ln(fc/fw), ln(fm/fw)) (additive log-ratio),
  objective −log L (the density in θ, no Jacobian). With three parameters and two data its maximum is a ridge
  (M = M_obs, R(θ) = R_obs): the starts end at different ridge points, all with log L ≈ 0, and the Hessian of −log L in
  u has a (near-)zero eigenvalue along the ridge — the documented non-identifiability.
- "broad-u": the density of u, −log L − ln(fc·fm·fw) (the additive log-ratio's Jacobian, up to a constant): the
  density the chain explores in u, with a unique interior mode; its Hessian in u gives a Laplace covariance in u.
Gradients in u by the chain rule from ∇θ log L (softmax partials). Writes study/results/tierC/stageB/inference/map.json.

Usage: map_lbfgs_B.py [cpu]
"""
import json
import sys
import time

import numpy as np
from scipy.optimize import minimize

from tierc_serve_B import EARTH_C, OUT, Server, earth, softmax

STARTS = {
    "earth": [(1.039, 0.069), (0.98, 0.02), (1.10, 0.15), (1.039, 0.30)],                       # (M, fw)
    "broad-theta": [(1.039, 0.307, 0.624), (1.00, 0.50, 0.40), (1.08, 0.15, 0.55), (1.039, 0.60, 0.10)],   # (M, fc, fm)
    "broad-u": [(1.039, 0.307, 0.624), (1.00, 0.50, 0.40), (1.08, 0.15, 0.55), (1.039, 0.60, 0.10)],
}


def logit(p):
    return np.log(p / (1 - p))


def expit(x):
    return 1 / (1 + np.exp(-x))


def theta_of(kind, u):
    if kind == "earth":
        fw = float(expit(u[1]))
        fc, fm = earth(fw)
        return float(u[0]), fc, fm
    fc, fm, _ = softmax(float(u[1]), float(u[2]))
    return float(u[0]), float(fc), float(fm)


def u_of(kind, start):
    if kind == "earth":
        return np.array([start[0], logit(start[1])])
    M, fc, fm = start
    fw = 1 - fc - fm
    return np.array([M, np.log(fc / fw), np.log(fm / fw)])


def objective(kind, srv, u, log):
    M, fc, fm = theta_of(kind, u)
    fw = 1 - fc - fm
    ok, L, gM, gfc, gfm, finite, rounds, wall = srv.grad(M, fc, fm)
    log.append({"M": M, "fc": fc, "fm": fm, "ok": ok, "logL": L, "g": [gM, gfc, gfm], "finite": finite, "rounds": rounds, "wall_s": wall})
    if not (ok and finite):
        return 1e30, np.zeros(len(u))
    if kind == "earth":
        # d/dfw along the ratio line, times dfw/du2 = fw(1 − fw)
        gfw = -EARTH_C * gfc - (1 - EARTH_C) * gfm
        return -L, -np.array([gM, gfw * fw * (1 - fw)])
    # softmax partials: dfc/da1 = fc(1 − fc), dfm/da1 = −fc fm, dfc/da2 = −fc fm, dfm/da2 = fm(1 − fm)
    g1 = gfc * fc * (1 - fc) - gfm * fc * fm
    g2 = -gfc * fc * fm + gfm * fm * (1 - fm)
    val, grad = -L, -np.array([gM, g1, g2])
    if kind == "broad-u":
        # −ln(fc fm fw) with ln fc = a1 − lse, ln fm = a2 − lse, ln fw = −lse; d lse/da_i = f_i
        val -= np.log(fc) + np.log(fm) + np.log(fw)
        grad -= np.array([0.0, 1 - 3 * fc, 1 - 3 * fm])
    return val, grad


def run(kind, srv, start):
    evals, path = [], [list(start)]

    def cb(u):
        path.append(list(theta_of(kind, u)))

    t0 = time.perf_counter()
    res = minimize(lambda u: objective(kind, srv, u, evals), u_of(kind, start), jac=True, method="L-BFGS-B", callback=cb,
                   options={"maxiter": 300, "gtol": 1e-7, "ftol": 1e-15, "maxcor": 10})
    M, fc, fm = theta_of(kind, res.x)
    return {"start": list(start), "success": bool(res.success), "message": str(res.message), "nit": int(res.nit), "nfev": int(res.nfev),
            "wall_s": time.perf_counter() - t0, "u": res.x.tolist(), "M": M, "fc": fc, "fm": fm, "fw": 1 - fc - fm,
            "objective": float(res.fun), "logL": evals[-1]["logL"] if evals else None, "grad_theta": evals[-1]["g"] if evals else None,
            "path": path, "evals": len(evals), "max_rounds": max(e["rounds"] for e in evals), "all_finite": all(e["finite"] for e in evals)}


def hessian_u(kind, srv, u, rel):
    """Hessian of the objective in u by central differences of its gradient (absolute steps rel·max(1, |u_j|))."""
    n = len(u)
    H = np.zeros((n, n))
    for j in range(n):
        d = rel * max(1.0, abs(u[j]))
        up, um = u.copy(), u.copy()
        up[j] += d
        um[j] -= d
        H[:, j] = (objective(kind, srv, up, [])[1] - objective(kind, srv, um, [])[1]) / (2 * d)
    return H


def hessian_theta_earth(srv, M, fw, rel):
    """Hessian of −log L in θ = (M, fw) for the Earth-like setting (central differences of the AD gradient)."""
    def g(M, fw):
        fc, fm = earth(fw)
        ok, L, gM, gfc, gfm, finite, rounds, wall = srv.grad(M, fc, fm)
        return -np.array([gM, -EARTH_C * gfc - (1 - EARTH_C) * gfm])
    th = np.array([M, fw])
    H = np.zeros((2, 2))
    for j in range(2):
        d = rel * th[j]
        tp, tm = th.copy(), th.copy()
        tp[j] += d
        tm[j] -= d
        H[:, j] = (g(*tp) - g(*tm)) / (2 * d)
    return H


def main():
    cpu = int(sys.argv[1]) if len(sys.argv) > 1 else None
    out = {"optimiser": "scipy.optimize.minimize L-BFGS-B, no bounds, gtol 1e-7 (u-gradient), ftol 1e-15, maxcor 10",
           "tolerances": {"fit_eps_rel": 1e-9, "ode_eps_rel1": 1e-12}, "earth_ratio_C": EARTH_C, "kinds": {}}
    with Server(cpu) as srv:
        for kind, starts in STARTS.items():
            runs = []
            for s in starts:
                r = run(kind, srv, s)
                runs.append(r)
                print(f"{kind} start {s}: {r['message']}; nit {r['nit']} nfev {r['nfev']} {r['wall_s']:.1f} s -> M {r['M']:.7f} fc {r['fc']:.7f} "
                      f"fm {r['fm']:.7f} fw {r['fw']:.7f} logL {r['logL']:.3e} obj {r['objective']:.6g}", flush=True)
            best = min(runs, key=lambda r: r["objective"])
            K = {"runs": runs, "best": {k: best[k] for k in ("M", "fc", "fm", "fw", "logL", "objective", "u")},
                 "spread": {k: max(r[k] for r in runs) - min(r[k] for r in runs) for k in ("M", "fc", "fm", "fw")}, "hessian": {}}
            for rel in (1e-3, 1e-4):
                if kind == "earth":
                    H = hessian_theta_earth(srv, best["M"], best["fw"], rel)
                else:
                    H = hessian_u(kind, srv, np.array(best["u"]), rel)
                Hs = 0.5 * (H + H.T)
                ev = np.linalg.eigvalsh(Hs)
                entry = {"H": H.tolist(), "eigenvalues": ev.tolist(), "asym": float(np.abs(H - H.T).max() / np.abs(Hs).max())}
                if ev.min() > 0:
                    C = np.linalg.inv(Hs)
                    entry.update({"cov": C.tolist(), "sd": np.sqrt(np.diag(C)).tolist()})
                K["hessian"][f"{rel:.0e}"] = entry
                print(f"  {kind} Hessian h={rel:.0e}: eigenvalues {ev}", flush=True)
            out["kinds"][kind] = K
    OUT.mkdir(parents=True, exist_ok=True)
    (OUT / "map.json").write_text(json.dumps(out, indent=1) + "\n")
    print(f"-> {OUT / 'map.json'}")


if __name__ == "__main__":
    main()
