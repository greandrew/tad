#!/usr/bin/env python3
"""Analyse the C3 inference runs (study/results/tierC/inference/): chains, grid, MAP.

- chains/<variant>_c<c>.tsv: the first WARM steps of each chain are discarded as warm-up; split-R̂ (rank
  normalised) and bulk/tail ESS after Vehtari et al. (2021, Bayesian Analysis 16:667), written out here with
  numpy (Geyer's initial monotone sequence on the multi-chain autocorrelation); posterior mean, covariance,
  correlation, Monte-Carlo standard errors; acceptance rate, out-of-bounds (corrected) and clamped (Mode 8)
  proposals, failed solves; the chain's mode by a 2-D Gaussian KDE maximised on a fine grid.
- grid.json: quadrature moments and the mode (quadratic refinement of the grid maximum) of both targets:
  corrected p ∝ L, Mode 8's target p ∝ L·N(M; M_obs, σ_M).
- map.json: MAP and the Laplace covariance (inverse CD Hessian of the AD gradient).
Writes inference.json and the figure study/results/tierC_inference.png.
"""
import json
from pathlib import Path

import numpy as np
from scipy.stats import gaussian_kde, norm, rankdata

ROOT = Path(__file__).resolve().parents[3]
D = ROOT / "study/results/tierC/inference"
WARM = 1000
MOBS, SM = 1.039, 0.031


def load(path):
    rows = [l.split("\t") for l in path.read_text().splitlines() if l and not l.startswith("#")]
    head, data = rows[0], np.array(rows[1:], float)
    return {h: data[:, i] for i, h in enumerate(head)}


# ---- convergence diagnostics (Vehtari et al. 2021) ----------------------------------------------
def autocov(x):
    n = len(x)
    f = np.fft.rfft(x - x.mean(), 2 * n)
    return np.fft.irfft(f * np.conj(f))[:n] / n


def ess_raw(ch):
    """ESS of an (m chains × n draws) array (Stan's algorithm)."""
    m, n = ch.shape
    acov = np.array([autocov(c) for c in ch])
    mean_var = acov[:, 0].mean() * n / (n - 1)
    var_plus = mean_var * (n - 1) / n + (ch.mean(1).var(ddof=1) if m > 1 else 0)
    rho = 1 - (mean_var - acov.mean(0)) / var_plus
    rho[0] = 1
    # Geyer: sum pairs while positive, monotone
    t, P = 0, []
    while t + 1 < n:
        p = rho[t] + rho[t + 1]
        if p < 0:
            break
        P.append(p)
        t += 2
    P = np.minimum.accumulate(np.array(P))
    tau = -1 + 2 * P.sum()
    return m * n / max(tau, 1 / np.log10(m * n))


def split(ch):
    n = ch.shape[1] // 2
    return np.vstack([ch[:, :n], ch[:, n:2 * n]])


def rank_norm(ch):
    r = rankdata(ch.ravel()).reshape(ch.shape)
    return norm.ppf((r - 3 / 8) / (ch.size + 1 / 4))


def rhat_basic(ch):
    m, n = ch.shape
    W = ch.var(1, ddof=1).mean()
    B = n * ch.mean(1).var(ddof=1)
    return np.sqrt(((n - 1) / n * W + B / n) / W)


def diagnostics(ch):
    s = split(ch)
    z = rank_norm(s)
    fold = rank_norm(np.abs(s - np.median(s)))
    rhat = max(rhat_basic(z), rhat_basic(fold))
    bulk = ess_raw(z)
    q05, q95 = np.quantile(s, [0.05, 0.95])
    tail = min(ess_raw((s <= q05).astype(float)), ess_raw((s <= q95).astype(float)))
    return {"rhat": float(rhat), "ess_bulk": float(bulk), "ess_tail": float(tail), "ess_mean": float(ess_raw(s))}


# ---- chains ------------------------------------------------------------------------------------
def chain_summary(variant):
    files = sorted((D / "chains").glob(f"{variant}_c*.tsv"))
    cs = [load(f) for f in files]
    n = min(len(c["step"]) for c in cs)
    M = np.array([c["Mass"][WARM:n] for c in cs])
    F = np.array([c["fCore"][WARM:n] for c in cs])
    acc = np.mean([c["accepted"][1:n].mean() for c in cs])
    diag = {"M": diagnostics(M), "fc": diagnostics(F)}
    X = np.vstack([M.ravel(), F.ravel()])
    mean, cov = X.mean(1), np.cov(X)
    sd = np.sqrt(np.diag(cov))
    mcse = [float(sd[0] / np.sqrt(diag["M"]["ess_mean"])), float(sd[1] / np.sqrt(diag["fc"]["ess_mean"]))]
    kde = gaussian_kde(X[:, ::5])
    gm, gf = np.meshgrid(np.linspace(mean[0] - 2 * sd[0], mean[0] + 2 * sd[0], 161), np.linspace(max(1e-4, mean[1] - 2.5 * sd[1]), mean[1] + 2 * sd[1], 161))
    dens = kde(np.vstack([gm.ravel(), gf.ravel()]))
    k = int(dens.argmax())
    walls = [c["wall_s"][n - 1] for c in cs]
    return {"variant": variant, "chains": len(cs), "steps": int(n - 1), "warmup": WARM, "draws": int(M.size),
            "acceptance": float(acc),
            "out_of_bounds": int(sum(c["out_of_bounds"][1:n].sum() for c in cs)),
            "clamped": int(sum(c["clamped"][1:n].sum() for c in cs)),
            "failed_solves": int(sum((c["prop_ok"][1:n] == 0).sum() - c["out_of_bounds"][1:n].sum() for c in cs)),
            "max_rounds": int(max(c["prop_rounds"][1:n].max() for c in cs)),
            "mean": mean.tolist(), "cov": cov.tolist(), "sd": sd.tolist(), "corr": float(cov[0, 1] / (sd[0] * sd[1])), "mcse_mean": mcse,
            "mode_kde": [float(gm.ravel()[k]), float(gf.ravel()[k])], "diagnostics": diag,
            "wall_s_per_chain": [float(w) for w in walls], "s_per_step": float(np.mean(walls) / (n - 1))}, M, F


# ---- grid --------------------------------------------------------------------------------------
def grid_summary(G, mode8):
    M, F, L = np.array(G["M"]), np.array(G["fc"]), np.array(G["logL"], float)
    lp = L + (norm.logpdf(M, MOBS, SM)[:, None] if mode8 else 0)
    lp = np.where(np.isfinite(lp), lp, -np.inf)
    w = np.exp(lp - lp.max())
    w /= w.sum()
    mm, ff = np.meshgrid(M, F, indexing="ij")
    mean = np.array([(w * mm).sum(), (w * ff).sum()])
    cov = np.array([[(w * (mm - mean[0]) ** 2).sum(), (w * (mm - mean[0]) * (ff - mean[1])).sum()],
                    [0, (w * (ff - mean[1]) ** 2).sum()]])
    cov[1, 0] = cov[0, 1]
    i, j = np.unravel_index(lp.argmax(), lp.shape)

    def refine(v, a, b, c):   # vertex of the parabola through three equally spaced values
        den = a - 2 * b + c
        return v if den == 0 else v - 0.5 * (c - a) / den

    dm, df = M[1] - M[0], F[1] - F[0]
    mode = [float(M[i] + dm * (refine(0, lp[i - 1, j], lp[i, j], lp[i + 1, j]))),
            float(F[j] + df * (refine(0, lp[i, j - 1], lp[i, j], lp[i, j + 1])))]
    sd = np.sqrt(np.diag(cov))
    return {"mean": mean.tolist(), "cov": cov.tolist(), "sd": sd.tolist(), "corr": float(cov[0, 1] / (sd[0] * sd[1])), "mode": mode,
            "edge_mass_fc_last_row": float(w[:, -1].sum()), "edge_mass_M": float(w[0].sum() + w[-1].sum())}, w


def hpd_levels(w, qs=(0.68, 0.95)):
    v = np.sort(w.ravel())[::-1]
    c = np.cumsum(v)
    return sorted(float(v[np.searchsorted(c, q)]) for q in qs)


def main():
    out = {"warmup": WARM}
    G = json.loads((D / "grid.json").read_text())
    MAP = json.loads((D / "map.json").read_text())
    out["map"] = {"runs": [{k: r[k] for k in ("start", "success", "nit", "nfev", "njev", "wall_s", "M", "fc", "logL", "grad_theta", "max_rounds", "all_finite")}
                           for r in MAP["runs"]], "optimum": MAP["map"], "spread": MAP["spread"], "hessian": MAP["hessian"]}
    lap = np.array(MAP["hessian"]["1e-04"]["cov"])
    out["laplace"] = {"cov": lap.tolist(), "sd": np.sqrt(np.diag(lap)).tolist(), "corr": float(lap[0, 1] / np.sqrt(lap[0, 0] * lap[1, 1]))}
    out["grid"] = {"nodes": [len(G["M"]), len(G["fc"])], "M_range": [G["M"][0], G["M"][-1]], "fc_range": [G["fc"][0], G["fc"][-1]],
                   "failed": G["failed"], "wall_s": G["wall_s"]}
    gw = {}
    for v, m8 in (("corrected", False), ("mode8", True)):
        out["grid"][v], gw[v] = grid_summary(G, m8)
    draws = {}
    for v in ("corrected", "mode8"):
        s, M, F = chain_summary(v)
        g = out["grid"][v]
        s["vs_grid"] = {"mean_diff_in_mcse": [(s["mean"][k] - g["mean"][k]) / s["mcse_mean"][k] for k in range(2)],
                        "sd_ratio": [s["sd"][k] / g["sd"][k] for k in range(2)], "corr_diff": s["corr"] - g["corr"]}
        out[v] = s
        draws[v] = (M, F)
    opt = MAP["map"]
    out["comparison"] = {
        "map_vs_grid_mode_corrected": [opt["M"] - out["grid"]["corrected"]["mode"][0], opt["fc"] - out["grid"]["corrected"]["mode"][1]],
        "map_vs_chain_kde_mode_corrected": [opt["M"] - out["corrected"]["mode_kde"][0], opt["fc"] - out["corrected"]["mode_kde"][1]],
        "laplace_sd_over_chain_sd": [out["laplace"]["sd"][k] / out["corrected"]["sd"][k] for k in range(2)],
        "laplace_sd_over_grid_sd": [out["laplace"]["sd"][k] / out["grid"]["corrected"]["sd"][k] for k in range(2)],
        "mode8_M_sd_over_sigma_M": out["mode8"]["sd"][0] / SM, "corrected_M_sd_over_sigma_M": out["corrected"]["sd"][0] / SM,
    }
    (D / "inference.json").write_text(json.dumps(out, indent=1) + "\n")
    figure(G, gw, draws, MAP, out)
    print(json.dumps({k: out[k] for k in ("comparison",)}, indent=1))
    for v in ("corrected", "mode8"):
        s = out[v]
        print(v, "mean", s["mean"], "sd", s["sd"], "corr", round(s["corr"], 4), "acc", round(s["acceptance"], 3), "diag", s["diagnostics"],
              "vs grid", s["vs_grid"])


def figure(G, gw, draws, MAP, out):
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt

    BLUE, ORANGE, INK, INK2, GRID, SURF = "#2a78d6", "#eb6834", "#0b0b0b", "#52514e", "#e4e3df", "#fcfcfb"
    plt.rcParams.update({"font.size": 9, "axes.edgecolor": INK2, "axes.labelcolor": INK, "xtick.color": INK2, "ytick.color": INK2,
                         "axes.spines.top": False, "axes.spines.right": False, "figure.facecolor": SURF, "axes.facecolor": SURF})
    fig, ax = plt.subplots(2, 2, figsize=(9.5, 7.4))
    M, F = np.array(G["M"]), np.array(G["fc"])
    opt = MAP["map"]
    for a, v, col, title in ((ax[0, 0], "corrected", BLUE, "Corrected chain: p ∝ L(θ)"), (ax[0, 1], "mode8", ORANGE, "Mode 8 chain: p ∝ L(θ)·N(M; M_obs, σ_M)")):
        Md, Fd = draws[v]
        a.scatter(Md.ravel()[::4], Fd.ravel()[::4], s=2, color=col, alpha=0.18, linewidths=0, rasterized=True)
        a.contour(M, F, gw[v].T, levels=hpd_levels(gw[v]), colors=[INK2], linewidths=1.0, linestyles=["--", "-"])
        if v == "corrected":
            for r in MAP["runs"]:
                p = np.array(r["path"])
                a.plot(p[:, 0], p[:, 1], "-", color=INK, lw=0.8, alpha=0.7)
                a.plot(p[0, 0], p[0, 1], "o", ms=4, mfc=SURF, mec=INK, mew=1)
        a.plot(opt["M"], opt["fc"], marker="*", ms=12, color=INK, mec=SURF, mew=1, ls="none")
        a.annotate("MAP", (opt["M"], opt["fc"]), xytext=(8, -12), textcoords="offset points", color=INK)
        a.set_xlim(0.92, 1.16)
        a.set_ylim(0, 0.47)
        a.set_xlabel("M (M⊕)")
        a.set_ylabel("f_core")
        a.set_title(title, color=INK, loc="left", fontsize=9.5)
        a.grid(color=GRID, lw=0.6)
        a.set_axisbelow(True)
    ax[0, 0].text(0.02, 0.97, "contours: 68 % (dashed), 95 % HPD of the grid posterior\nlines: L-BFGS paths from 4 starts (○)", transform=ax[0, 0].transAxes,
                  va="top", fontsize=7.5, color=INK2)
    # marginals: M and f_core, both chains (histograms) with the grid marginals (lines)
    for a, k, grid_ax, lab in ((ax[1, 0], 0, M, "M (M⊕)"), (ax[1, 1], 1, F, "f_core")):
        for v, col, name in (("corrected", BLUE, "corrected"), ("mode8", ORANGE, "Mode 8")):
            d = draws[v][k].ravel()
            a.hist(d, bins=60, density=True, histtype="step", color=col, lw=1.6, label=f"{name} chain")
            marg = gw[v].sum(axis=1 - k)
            a.plot(grid_ax, marg / (marg.sum() * (grid_ax[1] - grid_ax[0])), color=col, lw=1, ls=":", label=f"{name} grid")
        a.axvline(opt["M"] if k == 0 else opt["fc"], color=INK, lw=0.8)
        a.set_xlabel(lab)
        a.set_yticks([])
        a.spines["left"].set_visible(False)
        a.grid(axis="x", color=GRID, lw=0.6)
        a.set_axisbelow(True)
    ax[1, 0].set_xlim(0.92, 1.16)
    ax[1, 1].set_xlim(0, 0.47)
    ax[1, 0].set_title("Marginal of M (vertical line: MAP)", color=INK, loc="left", fontsize=9.5)
    ax[1, 1].set_title("Marginal of f_core", color=INK, loc="left", fontsize=9.5)
    ax[1, 1].legend(frameon=False, fontsize=8, labelcolor=INK)
    fig.suptitle("Tier C Stage A, TRAPPIST-1 f (M = 1.039 ± 0.031, R = 1.045 ± 0.013), two layers: Metropolis–Hastings vs L-BFGS MAP",
                 color=INK, fontsize=10, x=0.01, ha="left")
    fig.tight_layout()
    fig.savefig(ROOT / "study/results/tierC_inference.png", dpi=150)


if __name__ == "__main__":
    main()
