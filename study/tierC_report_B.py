#!/usr/bin/env python3
"""Tier C Stage B sections of study/results/tierC.md (Session C4), appended by study/tierC_report.py. Reads the Stage B
run records (study/results/runs/C/ for the nine re-derived functions; their Stage A records are in
study/results/stageA/runs/C/), the hidden-test results, study/results/tierC/stageB/ (primal checks, domain checks,
inference, V4) and study/results/perf/C-B*/. Sections render what exists; missing inputs say so.
"""
import json
import re
import statistics
from pathlib import Path

import tierC_report as A

R, PERF = A.R, A.PERF
SB = R / "tierC" / "stageB"
FUNCS = A.STAGEB_FUNCS
BNAMES = ["eos_press_ice", "eos_dP_ice", "eos_density_ice", "eos_dTdm_ice", "hydro_rhs_ice", "rkf45_step_ice", "integrate_layer_water",
          "shot_residual_B"]
POINT_NAMES = ["B1", "B2", "B3", "Ice VI (fw 0.01)", "near fw = 0", "near fc = 0", "near fm = 0"]


def derivations():
    L = ["# Tier C — Stage B (three layers, TRAPPIST-1 f; Session C4)\n",
         "Plan and decisions: `study/tierC_stageB_plan.md` (§12 the Part 2 record); PROTOCOL amendment of 2026-09-30; forward-code audit "
         "`study/auditor/stageB_audit_report.md`.\n",
         "## Stage B derivation runs (`full`, layer 4; level 1 five and two repeats, then one run per function, J1)\n",
         "`STAGE=B study/run_tierC.sh`, leaves first: six functions changed (`eos_press`, `eos_dP`, `eos_density`, `eos_dTdm`, "
         "`integrate_layer`, `shot_residual`) and three stale transitively (`hydro_rhs`, `rkf45_step`, `evolve_step`); hidden tests re-frozen "
         "(sha256 of `SHA256SUMS` 56cd18c4…). Stage A (layers 3/4) alongside for comparison.\n",
         "| function | stage | verified | 1st APPROVE | failed | violations | hidden pass | median min | $ |", "|---|---|---|---|---|---|---|---|---|"]
    tot = {"A": [0, 0, 0.0], "B": [0, 0, 0.0]}
    for n in FUNCS:
        for st, root in (("A", A.STAGEA), ("B", R / "runs" / "C")):
            rs = A.rows(root, n)
            if not rs:
                continue
            recs = [r for r, _ in rs]
            ver = sum(r["final_status"] == "verified" for r in recs)
            first = sum((r.get("reviewer_verdicts") or [""])[0] == "APPROVE" and r.get("writer_attempts") == 1 for r in recs)
            fail = sum(r["final_status"] == "failed" for r in recs)
            viol = sum(r["final_status"] == "blinding_violation" for r in recs)
            hid = [h for _, h in rs if h is not None]
            hp = f"{sum(bool(h.get('hidden_pass')) for h in hid)}/{len(hid)}" if hid else "—"
            med = statistics.median(r["wall_seconds"] for r in recs) / 60
            cost = sum(r["cost_usd"] for r in recs)
            t = tot[st]
            t[0] += len(recs); t[1] += ver; t[2] += cost
            L.append(f"| `{n}` | {st}{' (installed)' if st == 'B' else ''} | {ver}/{len(recs)} | {first}/{len(recs)} | {fail} | {viol} | {hp} | {med:.0f} | {cost:.2f} |")
    L += ["", f"- Stage B: {tot['B'][0]} runs, {tot['B'][1]} verified, ${tot['B'][2]:.2f} (estimate at the checkpoint ≈ $270).",
          f"- Stage A, the same nine functions: {tot['A'][0]} runs, {tot['A'][1]} verified, ${tot['A'][2]:.2f}.", ""]
    return L


def primal():
    L = ["## Stage B primal regression against unmodified MAGRATHEA\n"]
    ck = SB / "checks"
    cmp_ = ck / "compare_b.txt"
    if cmp_.exists():
        L += ["Per function on the ice phases (`study/tierC/stageB/golden_b.cpp` → `compare_b`, rows of unmodified MAGRATHEA at the grid points of "
              "converged three-layer planets and on synthetic grids; the in-repo tests `tests/primal/test_<name>_water.cpp`):\n", "```"]
        L += cmp_.read_text().rstrip("\n").split("\n") + ["```\n"]
    for f, lab in (("equivB_tight_d1.txt", "tight (fit 1e-12, ODE 1e-14)"), ("equivB_loose_d1.txt", "loose (fit 1e-9, ODE 1e-12)")):
        p = ck / f
        if p.exists():
            last = p.read_text().rstrip("\n").split("\n")[-1]
            L.append(f"- Whole model (`check_b equiv`, B1–B3, their 7-point stars, near-face points, f_w = 0), {lab}: {last.lstrip('# ')}")
    fw0 = ck / "fw0_bitwise.txt"
    if fw0.exists():
        L += ["- The two-layer planet (f_m = 1 − f_c): " + " ".join(fw0.read_text().split("\n")).strip()]
    L += ["- Layers crossing Ice VII's 300 K kink differ by up to 144·ode_tol (`checks/layer_rows.txt`); the kink is not located (D3 item 19).", ""]
    return L


def parse_check(path):
    t = Path(path).read_text()
    head = re.search(r"point (.*?) M (\S+) fc (\S+) fm (\S+) \(fw (\S+)\): ok (\d) rounds (\d+) ode_tol (\S+) fit (\S+) R (\S+) logL (\S+)", t)
    fd = {}
    for m in re.finditer(r"fd h=(\S+)\s+\S+ \S+ \S+\s+rel (\S+)", t):
        try:
            fd[m.group(1)] = float(m.group(2))
        except ValueError:
            fd[m.group(1)] = None
    dr = [float(m.group(1)) for m in re.finditer(r"vs \|grad\|·\|du\| (\S+)\)", t)]
    rels = {k: float(m.group(1)) for k, m in (("adj_lam", re.search(r"adj\(-lam\).*?rel (\S+)", t)), ("dual3", re.search(r"grad dual3 .*?rel (\S+)", t)),
                                              ("implicit", re.search(r"grad implicit .*?rel (\S+)", t))) if m}
    fin = re.search(r"grad adj3 .*\(finite (\d)\)", t)
    cnt = re.search(r"counts \(all solves of this point\): (.*)", t)
    return {"name": head.group(1) if head else "?", "fd": fd, "dirs": dr, "rels": rels, "finite": fin and fin.group(1) == "1",
            "counts": cnt.group(1) if cnt else None}


def domain():
    L = ["## Stage B domain level: ∇θ log 𝓛, θ = (M, f_core, f_mantle), from the agents' adjoints\n",
         "`study/tierC/grad/tierC_grad_B.cpp` (the Stage A driver is unchanged): MAGRATHEA's Rloop + hybrids on the extracted three-layer "
         "`shot_residual<double>`, J from three dual tangents, one `shot_residual_adj` call seeded with −λ, `mode8_loglik_adj`; checks at the "
         "tight setting (plan §4b): central differences of the full solve (h relative, stencils kept inside the simplex), 6 random directions "
         "(h = 1e-5), event counts (instrumented build).\n"]
    rows_ = []
    for k in range(7):
        p = SB / "domain" / f"check_p{k}.txt"
        if p.exists():
            rows_.append(parse_check(p))
    if not rows_:
        L += ["Not run yet with the installed adjoints. Before the derivations, the forward-mode route (dual/implicit, no adjoint) was on the "
              "plateau at all seven points (`study/results/tierC/stageB/domain/dual_only_p*.txt`).\n"]
        return L
    L += ["| point | adj(−λ) vs adj3 rows | vs dual3 | vs implicit dual | FD h = 1e-4 | 1e-5 | 1e-6 | 1e-7 | directions (max, of \\|g\\|·\\|Δθ\\|) | adjoints finite | event counts |",
          "|---|---|---|---|---|---|---|---|---|---|---|"]
    for r in rows_:
        f = lambda h: "—" if r["fd"].get(h) is None else f"{r['fd'][h]:.1e}"
        L.append(f"| {r['name']} | {r['rels'].get('adj_lam', float('nan')):.1e} | {r['rels'].get('dual3', float('nan')):.1e} | "
                 f"{r['rels'].get('implicit', float('nan')):.1e} | {f('1e-04')} | {f('1e-05')} | {f('1e-06')} | {f('1e-07')} | "
                 f"{max(r['dirs']):.1e} | {'yes' if r['finite'] else 'NO'} | {r['counts'] or '—'} |")
    L.append("")
    return L


def inference():
    inf = A.jload(SB / "inference" / "inference.json")
    L = ["## Stage B inference: water fraction of TRAPPIST-1 f\n"]
    if not inf:
        return L + ["Not run yet.\n"]
    L += ["Observations as Stage A (M = 1.039 ± 0.031 M⊕, R = 1.045 ± 0.013 R⊕, independent Gaussians), three layers, `water_legacy`, 218 K, "
          "loose tolerances. Chains (`study/tierC/infer/infer_B.cpp`): **corrected** (broad prior, uniform on the open simplex, flat in M, "
          "Hastings term for Mode 8's independence proposal of M, out-of-simplex proposals rejected), **earth** (f_c/(f_c + f_m) = 0.33, "
          "uniform f_w), **mode8** (Mode 8's L = 3 sampler as written: the mass counted twice, out-of-simplex proposals re-drawn). "
          "4 chains × steps, first 1000 discarded; R̂ and ESS after Vehtari et al. (2021).\n",
          "| | corrected (broad) | Earth-like ratio | Mode 8 as written |", "|---|---|---|---|"]
    V = [v for v in ("corrected", "earth", "mode8")]

    def cell(v, fn):
        return fn(inf[v]) if v in inf else "—"
    L.append("| chains × steps | " + " | ".join(cell(v, lambda s: f"{s['chains']} × {s['steps']}") for v in V) + " |")
    L.append("| f_water mean ± sd | " + " | ".join(cell(v, lambda s: f"{100 * s['fw']['mean']:.1f} % ± {100 * s['fw']['sd']:.1f} %") for v in V) + " |")
    L.append("| f_water median (16–84 %) | " + " | ".join(cell(v, lambda s: f"{100 * s['fw']['median']:.1f} % ({100 * s['fw']['q16_84'][0]:.1f}–{100 * s['fw']['q16_84'][1]:.1f} %)") for v in V) + " |")
    L.append("| mean M, f_core, f_mantle | " + " | ".join(cell(v, lambda s: ", ".join(f"{x:.4f}" for x in s["mean"])) for v in V) + " |")
    L.append("| sd M / σ_M | " + " | ".join(cell(v, lambda s: f"{s['M_sd_over_sigma_M']:.3f}") for v in V) + " |")
    L.append("| R̂ max; bulk ESS min | " + " | ".join(cell(v, lambda s: f"{max(d['rhat'] for d in s['diagnostics'].values()):.4f}; "
                                                          f"{min(d['ess_bulk'] for d in s['diagnostics'].values()):.0f}") for v in V) + " |")
    L.append("| acceptance; out of simplex / re-draws; failed solves | " + " | ".join(cell(v, lambda s: f"{s['acceptance']:.3f}; {s['out_of_bounds']} / {s['redraws']}; {s['failed_solves']}") for v in V) + " |")
    L.append("| chain − grid mean (MCSE: M, fc, fm, fw) | " + " | ".join(cell(v, lambda s: ", ".join(f"{x:+.2f}" for x in s["vs_grid"]["mean_diff_in_mcse"]) if "vs_grid" in s else "—") for v in V) + " |")
    L.append("| wall per step | " + " | ".join(cell(v, lambda s: f"{s['s_per_step']:.2f} s") for v in V) + " |")
    L.append("| Rice et al. (2025) | 16.2 % ± 9.9 % | 6.9 % ± 2.0 % | — |")
    L.append("")
    if "corrected" in inf and "fw_refractory_cmf_prior" in inf["corrected"]:
        w = inf["corrected"]["fw_refractory_cmf_prior"]
        L.append(f"Broad chain reweighted to a prior uniform in the refractory core fraction and in f_w (weights ∝ 1/(1 − f_w)): f_w = "
                 f"{100 * w['mean']:.1f} % ± {100 * w['sd']:.1f} %, median {100 * w['median']:.1f} % (16–84 %: {100 * w['q16_84'][0]:.1f}–{100 * w['q16_84'][1]:.1f} %).\n")
    if "map" in inf:
        M = inf["map"]
        L += ["**MAP by L-BFGS** (`map_lbfgs_B.py`, SciPy L-BFGS-B without bounds, gradient `log_likelihood_gradient`):\n",
              "| objective | starts | iterations | optimum (M, f_c, f_m, f_w) | spread (M, f_c, f_m) | log 𝓛 | Hessian eigenvalues (h = 1e-4) |", "|---|---|---|---|---|---|---|"]
        for k, lab in (("earth", "Earth-like: −log 𝓛 in (M, logit f_w)"), ("broad-theta", "broad: −log 𝓛 in log-ratio u (density in θ)"),
                       ("broad-u", "broad: −log 𝓛 − ln(f_c f_m f_w) (density in u)")):
            if k not in M:
                continue
            K = M[k]
            b = K["best"]
            its = ", ".join(str(r["nit"]) for r in K["runs"])
            L.append(f"| {lab} | {len(K['runs'])} | {its} | {b['M']:.5f}, {b['fc']:.5f}, {b['fm']:.5f}, {b['fw']:.5f} | "
                     f"{K['spread']['M']:.1e}, {K['spread']['fc']:.1e}, {K['spread']['fm']:.1e} | {b['logL']:.2e} | "
                     + ", ".join(f"{e:.3g}" for e in K["hessian_eigs_1e-4"]) + " |")
        L.append("")
        if "laplace_sd_over_chain_sd" in M.get("earth", {}):
            L.append(f"Earth-like: Laplace sd / chain sd (M, f_w) = {', '.join(f'{x:.3f}' for x in M['earth']['laplace_sd_over_chain_sd'])}. ")
        if "laplace_sd_over_chain_sd_u" in M.get("broad-u", {}):
            L.append(f"Broad: Laplace sd / chain sd in u = {', '.join(f'{x:.3f}' for x in M['broad-u']['laplace_sd_over_chain_sd_u'])}.\n")
    return L


def performance():
    L = ["## Stage B performance\n"]
    P = A.perf_records("C-B")
    if not P:
        return L + ["Not run yet.\n"]
    gov = next(iter(P.values()))["protocol"]["cpu_governor"]
    L += [f"**Per function** (`study/bench`, installed Stage B adjoints, g++ 13 `-O2`, core 2, governor `{gov}`, median of 20 after 3 warm-ups): "
          "the C3 entries re-timed and the Stage B ones (ice phases; B1's hydrosphere; one three-layer shot at B1/B2).\n",
          "| entry | points | primal / call | adjoint / call | adjoint / primal | C3 (Stage A adjoints) |", "|---|---|---|---|---|---|"]
    C3 = A.perf_records("C")
    for n in A.C3NAMES + BNAMES:
        if n in P:
            h = P[n]["host"]
            old = f"{C3[n]['host']['ratio']:.2f}" if n in C3 else "—"
            L.append(f"| `{n}` | {h['points']} | {A.fmt_ns(h['primal_ns'])} | {A.fmt_ns(h['adjoint_ns'])} | {h['ratio']:.2f} | {old} |")
    L.append("")
    G = {p.stem: A.jload(p) for p in sorted((PERF / "C-B-gradient").glob("*.json"))}
    if G:
        L += ["**Whole gradient** (`infer_B time`, loose, 20 runs after 3 warm-ups, core 2; centred differences = 2·N_p = 6 solves):\n",
              "| point | T_primal | T_grad dual3 (default) | adj3 | centred differences | shot: double / dual / `shot_residual_adj` |", "|---|---|---|---|---|---|"]
        for k, d in G.items():
            L.append(f"| {k} | {A.fmt_s(d['T_primal_s'])} | {A.fmt_s(d['T_grad_dual3_s'])} (**{d['ratio_dual3']:.2f}×**) | {A.fmt_s(d['T_grad_adj3_s'])} "
                     f"({d['ratio_adj3']:.2f}×) | {A.fmt_s(d['T_fd_s'])} ({d['ratio_fd']:.2f}×) | {A.fmt_s(d['shot_double_s'])} / {A.fmt_s(d['shot_dual_s'])} / "
                     f"{A.fmt_s(d['shot_adj_s'])} ({d['shot_adj_over_shot']:.1f}×) |")
        L.append("")
    prof = A.jload(PERF / "C-B-prof" / "shot_residual_adj.json")
    if prof:
        p, a = prof["primal_shot"]["functions"], prof["shot_residual_adj"]["functions"]
        L += ["**Where `shot_residual_adj`'s time goes** (`prof_B`, B1 root; exact counts, instrumented times):\n",
              "| function | calls in a primal shot | primal calls in the adjoint | recompute factor | adjoint calls | exclusive time primal / adjoint path |",
              "|---|---|---|---|---|---|"]
        for n, v in a.items():
            pc = p[n]["primal_calls"]
            L.append(f"| `{n}` | {pc:,} | {v['primal_calls']:,} | {v['primal_calls'] / pc if pc else 0:.1f} | {v['adjoint_calls']:,} | "
                     f"{A.fmt_s(v['primal_excl_s'])} / {A.fmt_s(v['adjoint_excl_s'])} |")
        rec = sum(v["primal_excl_s"] for v in a.values())
        rev = sum(v["adjoint_excl_s"] for v in a.values())
        L += ["", f"Of the adjoint call ({A.fmt_s(prof['shot_residual_adj']['wall_s'])}; primal shot {A.fmt_s(prof['primal_shot']['wall_s'])}): "
              f"{100 * rec / (rec + rev):.0f} % recompute, {100 * rev / (rec + rev):.0f} % reverse sweeps (C3: 56 % / 44 %).\n"]
    memf = PERF / "C-B-memory" / "memory.jsonl"
    if memf.exists():
        mem = [json.loads(l) for l in memf.read_text().splitlines() if l.strip()]
        L += ["**Peak heap** (`memory_B`):\n", "| call | peak heap | allocations | max RSS |", "|---|---|---|---|"]
        for m in mem:
            L.append(f"| {m['mode']} | {m['adjoint_peak_heap_bytes'] / 1e6:.2f} MB | {m['adjoint_allocations']:,} | {m['maxrss_kib_after'] / 1024:.1f} MiB |")
        L.append("")
    return L


def baselines():
    B = {}
    for f in sorted((PERF / "C-B-baselines").glob("*.json")):
        r = json.loads(f.read_text())
        B[(r["function"], r["build"])] = r
    if not B:
        return ["## Stage B baselines\n", "Not run yet.\n"]
    L = ["## Stage B baselines: CoDiPack and Enzyme (`STUDY_PERF_OUT=C-B-baselines`)\n",
         "| entry | build | primal | aad | aad / primal | CoDiPack / aad | CoDiPack tape | Enzyme / aad |", "|---|---|---|---|---|---|---|---|"]
    for n in A.C3NAMES + BNAMES:
        for b in A.BUILDS:
            r = B.get((n, b))
            if not r:
                continue
            d = r["result"]

            def ratio(t):
                if d.get(f"{t}_ns") is None:
                    return "–"
                chk = d.get(f"grad_maxrel_{t}_vs_aad")
                bad = chk is None or chk == "inf" or float(chk) > A.GRAD_TOL
                return f"✗ ({chk})" if bad else f"{d[f'{t}_ns'] / d['aad_ns']:.2f}"
            tape = d.get("codi_tape_used_bytes")
            L.append(f"| `{n}` | {b} | {A.fmt_ns(d['primal_ns'])} | {A.fmt_ns(d['aad_ns'])} | {d['aad_ns'] / d['primal_ns']:.2f} | {ratio('codi')} | "
                     f"{'—' if tape is None else (f'{tape / 1e6:.3g} MB' if tape >= 1e6 else f'{tape / 1e3:.3g} kB')} | {ratio('enzyme')} |")
    L.append("")
    return L


def v4():
    nf, _ = A.v4_parse(SB / "v4_nofmad.txt")
    fm, _ = A.v4_parse(SB / "v4_fmad.txt")
    L = ["## Stage B V4: the ice phases on device\n"]
    if not nf:
        return L + ["Not run yet.\n"]
    L += ["`tests/cuda/test_device_tierC.cu` (built with `-G`, the nvcc 13.0 fault), 16,384 points per case; criterion max(1e-14, 10·d)·c "
          "(amendment of 2026-09-29), gated on `build-cuda-nofmad`.\n",
          "| case | nofmad: dev vs host | d | dev / bound | V2 res. / bound | V3 | default FMA: c | dev / bound |", "|---|---|---|---|---|---|---|---|"]
    for k, r in nf.items():
        f = fm.get(k, {})
        L.append(f"| `{k}` | {r['dev']:.2g} | {r['d']:.2g} | {r['ratio']:.2g} | {r['v2']:.2g} | {'ok' if r['v3bad'] == 0 else 'FAIL'} | "
                 f"{f.get('c', float('nan')):.3g} | {f.get('ratio', float('nan')):.2g} |")
    npass = sum(1 for r in nf.values() if r["over"] == 0 and r["v3bad"] == 0)
    L += ["", f"**Gate (`--fmad=false`): {npass}/{len(nf)} pass.**\n"]
    return L


def sections():
    L = []
    for f in (derivations, primal, domain, inference, performance, baselines, v4):
        L += f()
    extra = SB / "report_extra.md"   # the gate and the judgement calls, written by the session from the evidence above
    if extra.exists():
        L += extra.read_text().rstrip("\n").split("\n") + [""]
    return L
