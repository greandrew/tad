#!/usr/bin/env python3
"""Analyse the C4 (Stage B) inference runs (study/results/tierC/stageB/inference/): chains, grids, MAP.

- chains/<variant>_c<c>.tsv (corrected = broad prior, earth = Earth-like ratio, mode8 = Mode 8's L = 3 sampler as
  written): the first WARM steps discarded; split-R̂ and bulk/tail ESS (Vehtari et al. 2021; analyse.py's functions)
  for M, fc, fm, fw; posterior mean, sd, median and 16/84 % quantiles of the water fraction; acceptance, out-of-simplex
  proposals (corrected, earth), re-draws (mode8), failed solves.
- the broad chain reweighted to a prior uniform in the refractory core fraction c = fc/(fc + fm) and in fw (weights
  ∝ 1/(1 − fw), the Jacobian of (fc, fm) → (c, fw)): a sensitivity check of the prior, no new solves.
- grid_earth.json / grid_broad.json: quadrature moments of the corrected targets (p ∝ L) and of Mode 8's (p ∝ L·N(M))
  for the broad prior; chain vs grid in MCSE.
- map.json: the Earth-like MAP (exact fit) and its Laplace covariance in θ = (M, fw) vs the earth chain; the broad-u mode
  and its Laplace covariance in u = (M, ln(fc/fw), ln(fm/fw)) vs the broad chain's covariance of u; the broad-theta
  optima (the ridge) and their Hessian eigenvalues.
- the comparison with Rice et al. (2025): fw = 16.2 % ± 9.9 % (broad), 6.9 % ± 2.0 % (Earth-like ratio).
Writes inference.json and the figure study/results/tierC_stageB_inference.png.
"""
import json
import lzma
from pathlib import Path

import numpy as np
from scipy.stats import norm

from analyse import diagnostics

ROOT = Path(__file__).resolve().parents[3]
D = ROOT / "study/results/tierC/stageB/inference"
WARM = 1000
MOBS, SM = 1.039, 0.031
RICE = {"corrected": (0.162, 0.099), "earth": (0.069, 0.020)}


def load(path):
    text = lzma.decompress(path.read_bytes()).decode() if path.suffix == ".xz" else path.read_text()
    rows = [l.split("\t") for l in text.splitlines() if l and not l.startswith("#")]
    head, data = rows[0], np.array(rows[1:], float)
    return {h: data[:, i] for i, h in enumerate(head)}


def wquant(x, w, qs):
    o = np.argsort(x)
    c = np.cumsum(w[o]) / w.sum()
    return [float(x[o][np.searchsorted(c, q)]) for q in qs]


def chain_summary(variant):
    files = sorted((D / "chains").glob(f"{variant}_c*.tsv")) + sorted((D / "chains").glob(f"{variant}_c*.tsv.xz"))   # the long chains are stored xz-compressed
    if not files:
        return None, None
    cs = [load(f) for f in files]
    n = min(len(c["step"]) for c in cs)
    P = {k: np.array([c[col][WARM:n] for c in cs]) for k, col in (("M", "Mass"), ("fc", "fCore"), ("fm", "fMantle"), ("fw", "fWater"))}
    diag = {k: diagnostics(v) for k, v in P.items() if not (variant == "earth" and k in ("fc", "fm"))}
    fw = P["fw"].ravel()
    X = np.vstack([P[k].ravel() for k in ("M", "fc", "fm")])
    mean, cov = X.mean(1), np.cov(X)
    walls = [c["wall_s"][n - 1] for c in cs]
    s = {"variant": variant, "chains": len(cs), "steps": int(n - 1), "warmup": WARM, "draws": int(fw.size),
         "acceptance": float(np.mean([c["accepted"][1:n].mean() for c in cs])),
         "out_of_bounds": int(sum(c["out_of_bounds"][1:n].sum() for c in cs)),
         "redraws": int(sum(c["redraws"][1:n].sum() for c in cs)),
         "failed_solves": int(sum(((c["prop_ok"][1:n] == 0) & (c["out_of_bounds"][1:n] == 0)).sum() for c in cs)),
         "max_rounds": int(max(c["prop_rounds"][1:n].max() for c in cs)),
         "mean": mean.tolist(), "cov": cov.tolist(), "sd": np.sqrt(np.diag(cov)).tolist(),
         "fw": {"mean": float(fw.mean()), "sd": float(fw.std(ddof=1)), "median": float(np.median(fw)),
                "q16_84": np.quantile(fw, [0.16, 0.84]).tolist(), "q025_975": np.quantile(fw, [0.025, 0.975]).tolist(),
                "mcse_mean": float(fw.std(ddof=1) / np.sqrt(diag["fw"]["ess_mean"]))},
         "M_sd_over_sigma_M": float(P["M"].std(ddof=1) / SM), "diagnostics": diag,
         "wall_s_per_chain": [float(w) for w in walls], "s_per_step": float(np.mean(walls) / (n - 1))}
    if variant == "corrected":
        w = 1 / (1 - fw)
        s["fw_refractory_cmf_prior"] = {"mean": float(np.average(fw, weights=w)),
                                        "sd": float(np.sqrt(np.average((fw - np.average(fw, weights=w)) ** 2, weights=w))),
                                        "median": wquant(fw, w, [0.5])[0], "q16_84": wquant(fw, w, [0.16, 0.84])}
        U = np.vstack([P["M"].ravel(), np.log(P["fc"].ravel() / fw), np.log(P["fm"].ravel() / fw)])
        s["u_mean"], s["u_cov"] = U.mean(1).tolist(), np.cov(U).tolist()
    if variant == "earth":
        Y = np.vstack([P["M"].ravel(), fw])
        s["theta2_mean"], s["theta2_cov"] = Y.mean(1).tolist(), np.cov(Y).tolist()
    return s, P


def grid_moments(G, mode8=False):
    nodes = np.array(G["nodes"], float)
    L = np.array([np.nan if v is None else v for v in G["logL"]], float)
    lp = L + (norm.logpdf(nodes[:, 0], MOBS, SM) if mode8 else 0)
    lp = np.where(np.isfinite(lp), lp, -np.inf)
    w = np.exp(lp - lp.max())
    w /= w.sum()
    fw = 1 - nodes[:, 1] - nodes[:, 2]
    X = np.vstack([nodes[:, 0], nodes[:, 1], nodes[:, 2], fw])
    mean = (X * w).sum(1)
    sd = np.sqrt(((X - mean[:, None]) ** 2 * w).sum(1))
    return {"mean": mean.tolist(), "sd": sd.tolist(), "fw_median": wquant(fw, w, [0.5])[0], "fw_q16_84": wquant(fw, w, [0.16, 0.84]),
            "failed": int(np.isnan(L).sum())}, w


def main():
    out = {"warmup": WARM, "rice": {k: {"mean": v[0], "sd": v[1]} for k, v in RICE.items()}}
    draws = {}
    for v in ("corrected", "earth", "mode8"):
        s, P = chain_summary(v)
        if s:
            out[v], draws[v] = s, P
    for kind, variants in (("earth", [("earth", False)]), ("broad", [("corrected", False), ("mode8", True)])):
        f = D / f"grid_{kind}.json"
        if not f.exists():
            continue
        G = json.loads(f.read_text())
        out[f"grid_{kind}"] = {"nodes": len(G["nodes"]), "failed": G["failed"], "wall_s": G["wall_s"]}
        for v, m8 in variants:
            g, _ = grid_moments(G, m8)
            out[f"grid_{kind}"][v] = g
            if v in out:
                c = out[v]
                cm = c["mean"] + [c["fw"]["mean"]]
                mcse = [c["sd"][k] / np.sqrt(c["diagnostics"].get(key, c["diagnostics"]["fw"])["ess_mean"])
                        for k, key in ((0, "M"), (1, "fc"), (2, "fm"))] + [c["fw"]["mcse_mean"]]
                c["vs_grid"] = {"mean_diff_in_mcse": [(cm[k] - g["mean"][k]) / mcse[k] for k in range(4)],
                                "fw_sd_ratio": c["fw"]["sd"] / g["sd"][3]}
    mapf = D / "map.json"
    if mapf.exists():
        MAP = json.loads(mapf.read_text())
        out["map"] = {k: {"best": K["best"], "spread": K["spread"], "hessian_eigs_1e-4": K["hessian"]["1e-04"]["eigenvalues"],
                          "runs": [{x: r[x] for x in ("start", "success", "nit", "nfev", "wall_s", "M", "fc", "fm", "fw", "logL", "objective",
                                                      "max_rounds", "all_finite")} for r in K["runs"]]}
                      for k, K in MAP["kinds"].items()}
        e = MAP["kinds"]["earth"]["hessian"]["1e-04"]
        if "cov" in e and "earth" in out:
            ch = np.array(out["earth"]["theta2_cov"])
            out["map"]["earth"]["laplace_sd_over_chain_sd"] = (np.sqrt(np.diag(e["cov"])) / np.sqrt(np.diag(ch))).tolist()
        b = MAP["kinds"]["broad-u"]["hessian"]["1e-04"]
        if "cov" in b and "corrected" in out:
            ch = np.array(out["corrected"]["u_cov"])
            out["map"]["broad-u"]["laplace_sd_over_chain_sd_u"] = (np.sqrt(np.diag(b["cov"])) / np.sqrt(np.diag(ch))).tolist()
    (D / "inference.json").write_text(json.dumps(out, indent=1) + "\n")
    for v in ("corrected", "earth", "mode8"):
        if v in out:
            s = out[v]
            print(v, "fw", {k: s["fw"][k] for k in ("mean", "sd", "median", "q16_84")}, "acc", round(s["acceptance"], 3),
                  "Rhat/ESS", {k: (round(d["rhat"], 4), round(d["ess_bulk"])) for k, d in s["diagnostics"].items()})
    if draws:
        figure(out, draws)


def figure(out, draws):
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt

    BLUE, ORANGE, GREEN, INK, INK2, GRID, SURF = "#2a78d6", "#eb6834", "#2f9e6e", "#0b0b0b", "#52514e", "#e4e3df", "#fcfcfb"
    plt.rcParams.update({"font.size": 9, "axes.edgecolor": INK2, "axes.labelcolor": INK, "xtick.color": INK2, "ytick.color": INK2,
                         "axes.spines.top": False, "axes.spines.right": False, "figure.facecolor": SURF, "axes.facecolor": SURF})
    fig, ax = plt.subplots(1, 2, figsize=(10, 4.2))
    cols = {"corrected": BLUE, "earth": GREEN, "mode8": ORANGE}
    names = {"corrected": "broad prior (corrected)", "earth": "Earth-like ratio", "mode8": "Mode 8 as written (broad)"}
    for v, P in draws.items():
        ax[0].hist(P["fw"].ravel() * 100, bins=80, density=True, histtype="step", lw=1.5, color=cols[v], label=names[v])
    for v, (m, s) in RICE.items():
        ax[0].errorbar(m * 100, -0.004 if v == "earth" else -0.008, xerr=s * 100, fmt="o", color=cols[v], ms=4, capsize=3,
                       label=f"Rice et al. 2025 ({'Earth-like' if v == 'earth' else 'broad'})")
    ax[0].set_xlabel("water mass fraction (%)")
    ax[0].set_yticks([])
    ax[0].spines["left"].set_visible(False)
    ax[0].legend(frameon=False, fontsize=7.5)
    ax[0].set_title("Posterior water fraction, TRAPPIST-1 f", loc="left", color=INK, fontsize=9.5)
    if "corrected" in draws:
        P = draws["corrected"]
        ax[1].scatter(P["fc"].ravel()[::6], P["fm"].ravel()[::6], s=2, color=BLUE, alpha=0.2, linewidths=0, rasterized=True)
    if "earth" in draws:
        P = draws["earth"]
        ax[1].scatter(P["fc"].ravel()[::6], P["fm"].ravel()[::6], s=2, color=GREEN, alpha=0.2, linewidths=0, rasterized=True)
    if "map" in out:
        for r in out["map"]["broad-theta"]["runs"]:
            ax[1].plot(r["fc"], r["fm"], "k*", ms=8)
        b = out["map"]["broad-u"]["best"]
        ax[1].plot(b["fc"], b["fm"], marker="D", color=INK, ms=6, ls="none")
    xs = np.linspace(0, 1, 2)
    ax[1].plot(xs, 1 - xs, color=INK2, lw=0.8)
    ax[1].set_xlim(0, 1)
    ax[1].set_ylim(0, 1)
    ax[1].set_xlabel("f_core")
    ax[1].set_ylabel("f_mantle")
    ax[1].set_title("Draws (broad: blue, Earth-like: green); ★ L-BFGS optima of −log L, ◆ mode in u", loc="left", color=INK, fontsize=8.5)
    ax[1].grid(color=GRID, lw=0.6)
    fig.tight_layout()
    fig.savefig(ROOT / "study/results/tierC_stageB_inference.png", dpi=150)


if __name__ == "__main__":
    main()
