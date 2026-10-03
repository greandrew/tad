# Session C4 — Tier C Stage B: TRAPPIST-1 f, three layers

Paste the block below as the session's first message. It replaces the short C4 prompt in `study/PAPER_PROMPTS.md`; that file
keeps the paper-level description.

---

> **Precondition.** Stage B starts only after Gate C is closed. Its last item is my review of the eleven C3 judgement calls at
> the end of `study/results/tierC.md`. Ask me whether I have confirmed them. If I have not, stop.
>
> Read `study/HANDOFF.md` first, then:
> - `study/PROTOCOL.md` §13 and the amendments from 2026-09-26 on (the V4 one of 2026-09-29 included);
> - `study/tierC_spec.md`, `study/tierC_assessment.md` §1c, §6 and §8;
> - `study/tierC_brief.md` §5 (Stage B) and §11 (TRAPPIST-1 f);
> - `study/results/tierC.md`.
>
> Branch `Paper_TierC`; start from a clean tree. The frozen layer is layer 4: `.claude/`, DESIGN.md, `include/aad/`,
> `tests/adjoint/verify.hpp`. Do not change it without asking me for an amendment. The installed Stage A adjoints stay installed
> until a Stage B change makes them stale.
>
> **Stage B.**
> - Three layers (core, mantle, hydrosphere), no atmosphere.
> - θ = (M, f_core, f_mantle), with f_water = 1 − f_core − f_mantle. Optimise in an unconstrained parameterisation of the simplex
>   (additive log-ratio or softmax), never by clipping.
> - Follow Rice et al. (2025), as recorded in `study/tierC_assessment.md` §8:
>   - `water_legacy` hydrosphere (analytic EOS: Valencia water, Feistel & Wagner Ice Ih, Bezacier Ice VI/VII, Grande Ice X;
>     Dunaeva boundaries);
>   - `Fe_default` core, `Si_default` mantle;
>   - 218 K surface, no temperature jumps, adiabatic, 100 mbar radius.
>
> ### Part 1 — plan, then stop at a checkpoint (show me before extracting code)
>
> 1. **Configuration.** Establish the configuration closest to the published one, and state every difference from Rice et al.
>    - Their method is Mode 4 on Agol et al. posterior samples; ours is a Gaussian (M, R) likelihood.
>    - MAGRATHEA v2 vs the publication version.
>    - The `Ice_Dummy` II/III/V region, which flags even Rice's median model as status 1. Say whether our nominal points reach it,
>      and what that means for differentiation.
>    - Reproduce Rice's median model (30.7 / 62.4 / 6.9 %, 218 K; assessment: R = 1.0425 R⊕) with unmodified MAGRATHEA before
>      extracting anything.
> 2. **Functions.**
>    - List the new forward functions: the `water_legacy` EOS, their partials, `find_phase_water_legacy`.
>    - List what changes in the existing ones: `shot_residual` for a third layer, `magrathea_find_phase`, `hydro_rhs` and
>      `eos_density` if the phase range widens.
>    - Say which installed adjoints become stale, and so must be re-derived with `/derive-adjoint`, leaves first.
>    - Apply spec D3's extraction rule (the least change; exact phase boundaries; analytic EOS partials, since finite-difference
>      partials were unverifiable in C2).
> 3. **Massless layers.**
>    - f_water → 0: say how the shooting problem and the adjoint behave.
>    - C3 found that f_core = 0 exactly makes the two-layer solve fail (Mode 8's −1e9 path). Say what Stage B does at every
>      face of the simplex. The logit/softmax optimiser never reaches a face, but a sampler proposal and a V1 stencil can.
> 4. **Tolerances and cost.**
>    - Per the assessment, R becomes smooth only at fit 1e-12 / ODE 1e-14, at ≈ 20 s per solve (against 0.7 s in Stage A).
>    - V1 and the finite-difference checks need that smoothness; a sampler and an optimiser may not.
>    - Measure the noise of R and of log 𝓛 at fit 1e-9 / ODE 1e-12 and at the tight setting, then propose one tolerance per use
>      (derivation tests, domain checks, MAP, sampler), with wall-time estimates.
>    - A 4 × 5000-step Metropolis–Hastings chain at 20 s per step is about 28 h per chain. Say whether the chain runs at the
>      looser tolerance, is shortened, or is replaced by a gradient-based sampler (HMC/NUTS on `log_likelihood_gradient`; brief
>      §10 allows it). Estimate its cost.
> 5. **Hidden tests.**
>    - Design them per new or changed function, as in C1: scaled units, default and smallest instantiations, V1 only where
>      iteration counts are stable.
>    - Close C2's recorded coverage gap: include points that reach the non-finite retry paths (`evolve_step` badfunc,
>      `integrate_layer` halving, a stage with non-finite density), in V2/V3 at least.
>    - Check the `dual<double>` derivative against each V1 point, then freeze with SHA256SUMS before the first run.
> 6. **Auditor.** Run the forward-code audit (`study/auditor/`) on the new functions first, but only if I have approved that
>    proposal. Ask me.
> 7. **Run cost.** Estimate the derivation batch cost: C2 cost ≈ $490 for 12 functions over three layers. List the functions,
>    their levels, and the expected composite re-derivations.
>
> ### Part 2 — after my approval
>
> 8. **Extraction and primal regression.**
>    - Extract into `src/forward/tierC/`: AAD markers, `AAD_HD` or `AAD_HOST`, MAGRATHEA's MIT notice; register as `pending`.
>    - Write the primal regression against unmodified MAGRATHEA (bitwise where the operation order is kept), plus the whole
>      Stage B radius at the nominal points.
>    - `python3 tools/check_stale.py` must name exactly the adjoints you predicted.
> 9. **Derivations.**
>    - Run `study/run_tierC.sh` leaves first: `full`, 5 repeats, layer 4, clean tree, side work in a worktree under `~/Downloads`.
>    - Blinding: nothing outside `study/` may name `study/`, the hidden tests or the specification.
>    - Run `study/hidden_verify.py --tier C` on every repeat, restoring committed `.hidden.json` timestamps unless a result is new.
>    - Install the lowest verified repeat of each and commit per level.
> 10. **Domain level.** Extend `log_likelihood_gradient` (a copy under `study/tierC/grad/`, or a Stage B mode; keep the Stage A
>     driver unchanged) to θ = (M, f_core, f_mantle), and validate it as in C2:
>     - primal equivalence with MAGRATHEA;
>     - FD h-sweeps 1e-2 … 1e-10 per parameter;
>     - ≥ 5 random directions;
>     - event counts at every point, including points near each simplex face and in the Ice VI/VII regions.
> 11. **Inference.** Repeat C3's demonstration with the `study/tierC/infer/` tools, generalised to three parameters and using the
>     sampler you proposed.
>     - Two prior settings, as Rice et al.: broad core fraction, and an Earth-like mantle-to-core ratio.
>     - Report MAP by L-BFGS from ≥ 3 starts, curvature vs sampler covariance, ESS and R̂.
>     - Compare the water mass fraction with Rice et al.: 16.2 % ± 9.9 % broad; 6.9 % ± 2.0 % Earth-like ratio. State every
>       difference in assumptions; do not tune toward their numbers.
> 12. **Performance.**
>     - Extend `study/bench/functions_tierC.hpp`, `study/baselines/tierC/` and `study/tierC/run_perf_tierC.sh` to the new
>       functions.
>     - Protocol as C3: core 2, `schedutil`, g++/clang × `-O2`/`-O3`, ratios within a build, gradients checked first.
>     - Measure where `shot_residual_adj`'s time goes with `study/tierC/prof/`: C3 found 56 % recompute of the EOS leaves; a
>       third layer adds leaves, not depth.
>     - Measure peak memory with `prof/memory.cpp`.
>     - C3 caveats:
>       - CoDiPack needs `codi_adapt.hpp` entries for every new forward, and fails on `?:` whose branches are different
>         expressions.
>       - Enzyme cannot differentiate `integrate_layer`.
>       - Device timing stays off while the nvcc fault stands.
> 13. **V4.**
>     - Add the new `AAD_HD` functions to `tests/cuda/test_device_tierC.cu` (built with `-G`; the nvcc 13.0 fault is in
>       `study/tierC/cuda_repro/`).
>     - Criterion: max(1e-14, 10·d)·c, gated on `build-cuda-nofmad`.
>     - If a newer CUDA toolkit is available, re-run the reproducer first and tell me the result.
> 14. **Report and gate.**
>     - Extend `study/tierC_report.py` with Stage B sections and regenerate `study/results/tierC.md`.
>     - Check Stage B item by item against Gate C's criteria (Stage B has no named gate: propose one at the checkpoint).
>     - Record every judgement call for my review. Commit per step; update `study/HANDOFF.md` at the end.
>
> Plan first and show me the plan before running anything that costs money or takes more than an hour.
