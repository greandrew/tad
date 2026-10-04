# aad study handoff — Tiers A–D complete; Session W done (results and methods drafts for review)

2026-10-03 · Andrew Green · branch **`SessionW`** (from `master` at `2e1d92f` = PRs #5, #6 merged, plus the
`handoff-archive-local` fix `6a370ed`; local commits not yet pushed). Session W: `paper/results.md` and `paper/methods.md` are
drafts for the experimenter's review; decisions W-1 … W-8 are done (below); the branch goes to `master` by PR; nothing beyond `results.md` is written to `paper/` until then. Before W:
branch `Paper_TierD`. Read this, then `study/PROTOCOL.md` (§13 and the Amendments from 2026-09-26 on) and
`study/tierC_spec.md` before touching Tier C. Tier D starts from **`study/D_PROMPT.md`** (paste it as the first message).

## Where things stand

| Session | Status | What it produced |
| --- | --- | --- |
| A1–A3 GradBench | done (layer 1) | 7 forwards; 35/35 verified; `study/results/tierA.md` |
| B1–B2 Tier B | done (layer 1) | 6 forwards, hidden tests, 30/30 verified; installed r0 adjoints, bench, baseline matrix; `study/results/tierB.md` |
| B3 Tier B `full` reruns | done | layer 2: 29/30 (1 blinding violation); layer 3: 30/30, hidden 30/30; `study/results/tierB_layers.md` |
| C1 Tier C setup | done | MAGRATHEA assessment, extraction (12 functions, `src/forward/tierC/`), primal regression, hidden tests (frozen `522e54c5…`), spec `study/tierC_spec.md` |
| C2 Tier C derivations | done | all 12 verified and installed (levels 1–6 on layer 3: 44/45; levels 7–9 on layer 4: 15/15); hidden 60/60; end-to-end ∇θ log 𝓛 from the agents' adjoints; `study/results/tierC.md` |
| C3 complete Tier C Stage A | done | corrected Mode 8 chain vs L-BFGS MAP; per-function, whole-gradient and baseline timing; V4 10/10 (amended criterion); Gate C item by item; `study/results/tierC.md` |
| C4 Stage B (TRAPPIST-1 f) | done (Gate C-B closed 2026-10-03; J10 and the re-run of perf steps 5–6 open) | 9 functions re-derived (one run each from level 2), 14/14 verified and hidden-test PASS; domain checks, MAP, grid, V4; Gate C-B draft with J1–J8 approved: `study/results/tierC/stageB/report_extra.md` |
| D1, D2 Tier D (design (e), $62.15) | done, Gate D closed | plan, record, Gate D: `study/tierD_plan.md` (§8–§10); reports `study/results/tierD_maintenance.md`, `study/results/tierD_ablation.md` (`study/tierD_report.py`) |
| **W** | **in progress (checkpoint)** | `study/collect.py` and every tier report regenerated; script fixes only (`tierB_report.py` reads `layer1/`, `tierC_report*.py` text bugs, `tierA_report.py` dirty count); draft `paper/results.md` (RQ1–RQ4, §6 weaknesses, §7 anomalies, §8 judgement calls) |

## Tier D in brief (details: `study/tierD_plan.md`, the two reports, PROTOCOL amendment 2026-10-03)

- **Design (e)** (the experimenter's budget, ≈ $70; designs (a)–(c), $256–2,096, were too expensive): `no-reviewer` derived
  from the 239 `full` runs' transcripts (free); D2 = Tier B × `no-tbr`, `no-rules`, `no-skills`, `bare` × 1 (24 runs) paired
  with Tier B's layer-3 `full`; D1 = maintenance re-derivations of 5 functions × M3, M4, M5, M7 (20 runs), detection for 10
  functions × 11 mutations, dependents check. Variants are a ladder `full → no-reviewer → no-skills → bare` plus `no-tbr`,
  `no-rules`, each one change; their patches edit instructions only (`study/variants/patches/`).
- **RQ4:** writer alone (no reviewer) passes 229/236 `full` runs, 1 false success (layer-3 `integrate_layer` r1); the
  reviewer's other effect was on layer-3 composites, where it rejected adjoints that passed every test of the time and traced
  the layer-3 NaN bug. All 24 ablation runs pass harness and hidden tests, `bare` included: the writers learned the conventions
  from the 35 installed adjoints in the code base (4–16 reads per session). V4 of all 24 passes on both CUDA trees.
- **RQ3:** detection 110/110 as predicted (control M8a/b never flagged; comment/spacing edits inside a region always are — a
  false-positive source of the hash); old adjoints fail 69/70 value-changing mutations (J4: `debye3` M3 is below double
  resolution); maintenance re-derivations 20/20 (headline, hidden V2/V3; 17/20 strict, J7), 19 first-round APPROVE, $1.27 each;
  dependents' old adjoints pass against re-derived callees 40/40 own tests, 35/36 hidden on V2/V3 (J8), and fail with the
  stale callee 10/12 — evidence for the production policy's signature-based staleness rule.
- **Tools:** `study/mutate.py` (+ `study/tierD/mutations.toml`, frozen sha256 `3720cbd6…`), `study/run_tierD1.sh detect|runs`,
  `study/run_tierD2.sh`, `study/tierD/{no_reviewer,dependents_check,device_check,selftest_variants}.py`,
  `study/tierD/v4_variants.sh`, `hidden_verify.py --tier D-maint`; maintenance mode `maint-M<k>`. Mutation branches
  `tierD/mut/*` (runs) and `tierD/detect/*` (detection, from the worktree `~/Downloads/tad-D`) are kept locally; their
  commits, which the records name, are all reachable from the single local branch **`tierD-mutations-archive`** (a chain
  of merges on `Paper_TierD`, one per mutation branch, tree = `Paper_TierD`'s). It stays local: not pushed, not merged
  (experimenter's decision, 2026-10-03); keep it, or the D1 records' commits exist nowhere else.

## Tier C in brief (details: `study/results/tierC.md`, `study/tierC/GRADIENT.md`)

- **Target:** MAGRATHEA (`Huang-CL/Magrathea@4c560f36`, MIT; clone at `~/Downloads/Magrathea`, denied to
  sessions), Stage A: two-layer planet radius and the Mode 8 log-likelihood, θ = (M, f_core). Brief:
  `study/tierC_brief.md` (verbatim); assessment: `study/tierC_assessment.md`.
- **Functions** (dependency levels): `debye3`, `rkf45_hnew`, `mode8_loglik` · `eos_press` · `eos_dP` ·
  `eos_density`, `eos_dTdm` · `hydro_rhs` · `rkf45_step` · `evolve_step` (host-only) · `integrate_layer`
  (host-only) · `shot_residual` (host-only). Installed: the lowest verified repeat of each.
- **Gradient:** `study/tierC/grad/tierC_grad.cpp` — solve with MAGRATHEA's Brent + GSL hybrids on
  `shot_residual<double>`, implicit rule (3×3 Jᵀλ), one `shot_residual_adj` call + `mode8_loglik_adj`. At
  the 18 D6 points: vs central differences 3–7e-7 (plateau h = 1e-4…1e-6), vs dual 1e-14, 90 directions
  6.3e-7; no non-finite path taken; 1.58× a solve (centred differences 4.06×); one `shot_residual_adj` =
  10.3 primal shots.
- **Modifications of MAGRATHEA** (spec D3): exact phase-boundary location; analytic EOS partials;
  non-differentiated step-size controller; templated GSL ports (GPL-3.0-or-later); implicit shooting
  derivative in the driver. Primal vs MAGRATHEA ≤ 1.1e-13 in R.
- **Findings for the paper:** finite-difference partials unverifiable under fixed §9 bounds (5/5 failed);
  §9's fixed bounds reject correct adjoints of a real application (→ layer 3); replay of discarded non-finite
  work poisons adjoints (5 of 7 layer-3 failures, reviewers traced it; → layer 4); the frozen hidden tests
  miss that path; the faithful port's derivative is 1–2 % off at phase boundaries.
- **C3 (no agent runs, no API cost):**
  - *Inference* (`study/tierC/infer/`): Mode 8's sampler copied with the mass double count (Hastings term) and the f_core clamp
    corrected; 4 × 5000 steps per variant, R̂ ≤ 1.0015, bulk ESS ≥ 2700; corrected posterior M = 1.040 ± 0.030,
    f_core = 0.126 ± 0.060; Mode 8's chain has sd(M) = 0.70 σ_M (the double count). L-BFGS in (M, logit f_core) from 4 starts:
    11–15 iterations, 15–21 s, all at the exact fit M = 1.039, f_core = 0.1235; grid mode agrees to 1e-3. Gradient on the FD
    plateau one Laplace sd around the MAP (≤ 9.9e-7).
  - *Performance:* T_grad/T_primal 1.54–1.59 (centred differences 3.9–4.1); one `shot_residual_adj` = 10.4 primal shots, of which
    56 % is recompute (the EOS leaves run 5.6–6.4× as often as in a primal shot) and 44 % reverse sweeps; peak heap 3.55 MB.
    CoDiPack (via adapters) and Enzyme (up to `evolve_step`; it aborts on `integrate_layer`) give aad's gradients exactly; CoDiPack/aad
    1.2–2.7 on leaves, 0.66–0.86 on the core layer, 0.84–1.12 on a shot (tape 442 MB); Enzyme/aad 0.40–0.80.
  - *V4:* 10/10 on both trees after the 2026-09-29 amendment (max(1e-14, 10·d)·c for math functions); nvcc 13.0 at NVVM -O2/-O3
    miscompiles (suspected) the eos_dP-chain kernels when a leaf is in global memory — reproducer `study/tierC/cuda_repro/`; the
    test is built with `-G`, Tier C device timing is off.
- **Cost so far:** Tier C ≈ $490 over layers 2–4 (C3 ran no agents); Tier B reruns ≈ $100.

## Tier C Stage B in brief (C4; details: `study/tierC_stageB_plan.md`, PROTOCOL amendments 2026-09-30 and 2026-10-03)

- **Model:** three layers (Fe core, Si mantle, `water_legacy` hydrosphere), 218 K, θ = (M, f_core, f_mantle), additive
  log-ratio for optimisation. Ice phases are ids 7–11 of the existing EOS functions; `integrate_layer` locates the water
  switches (Dunaeva curve inline); **D1** (forward-code audit): the boundary solve takes at least one Newton step, fraction
  in [−1, 2]. Primal vs MAGRATHEA R ≤ 9.3e-14 (tight).
- **Derivations:** 6 direct + 3 transitive re-derived, `full`, layer 4; `eos_press` 5/5 and `eos_dP` 2/2, then one run
  per function (J1). 14/14 verified, 13 first-round APPROVE, hidden 14/14 (incl. the non-finite retry paths). $55.57.
  `integrate_layer` r0 resumed at the reviewer after a spend-limit cut (J2); level 7's install finished by hand (J3).
- **Domain:** 7 points (B1–B3, Ice VI, near each face) at fit 1e-12 / ODE 1e-14: adjoint = dual = implicit ≤ 7e-15, FD
  plateau 4.6e-10–8.4e-8, 6 directions ≤ 3.6e-7 relative (≤ 6.4e-8 of |g|·|Δθ|), every event count 0.
- **Inference:** Earth-like MAP = exact fit (4/4 starts, f_w 7.36 %); broad: ridge (Hessian eigenvalue −3e-8), unique
  u-mode (4/4 starts, f_w 18.4 %). Grids: f_w 7.70 % ± 2.76 % (Earth-like; Rice 6.9 ± 2.0), 15.3 % ± 8.6 % (broad; Rice
  16.2 ± 9.9). Earth-like chains pass; broad chains 80 × 8000 per sampler on the DL580 (J4): ESS ≥ 2798, corrected f_w 15.4 % vs
  grid 0.70 MCSE, R̂ 1.03 accepted (J9); Mode 8's sampler as written is 6.5 MCSE off its grid target (a finding).
  Chains stored as `.tsv.xz`.
- **V4:** `cuda_test_device_tierC` 17/17 cases (7 ice) on both trees.
- **Harness changes (C4):** the spend-limit notice is a usage limit (exit 6), also mid-session; `derive_run.py
  --resume-writer <r<k>.aborted-<n>.artifacts>`; `run_tierC.sh` takes `STAGE=B`, `REPEATS`; `run_chains_B.sh` takes
  `VARIANTS`, `CHAINS`, `CPUS`.
- **Production policy draft** (write once, gate on the tests; reviewer on escalation; signature-based staleness):
  `study/production/`, installs into `.claude/` only after the study.

## What C4 had to know from C3 (kept for the record)

- **Cost of a Stage B solve.** R is smooth only at fit 1e-12 / ODE 1e-14, at ≈ 20 s per solve (Stage A: 0.7 s at 1e-9 / 1e-12).
  A C3-sized chain (4 × 5000 steps) would take ≈ 28 h per chain. Decide one tolerance per use (derivation tests, domain checks,
  MAP, sampler) at the checkpoint; HMC/NUTS on the AD gradient is allowed.
- **Simplex faces.** f_core = 0 exactly fails the two-layer solve (a massless core; Mode 8's −1e9 path took 13 % of its clamped
  proposals there). Stage B has three faces, including f_water → 0. Parameterise by log-ratio/softmax for optimisation; say what
  samplers and V1 stencils do at the faces.
- **Hidden tests.** Close C2's gap: reach the non-finite retry paths (V2/V3 at least).
- **`water_legacy`** passes through `Ice_Dummy` (II/III/V), which flags even Rice's median model as status 1.
- **Tools.**
  - CoDiPack needs an adapter per new forward in `study/baselines/tierC/codi_adapt.hpp`, and fails on `?:` with two expression
    types.
  - Enzyme cannot differentiate `integrate_layer`.
  - `cuda_test_device_tierC` is built with `-G`; device timing is off while the nvcc fault stands.
  - The C3 tools (`infer/`, `prof/`, `run_perf_tierC.sh`, `functions_tierC.hpp`) take new entries directly.
- **Where adjoint time goes.** 56 % of a `shot_residual_adj` call is recompute of the EOS leaves. A third layer adds leaves and
  steps, not call depth, so expect a similar ratio.

## Layers (each an amendment; Tier D pairs on the latest)

| layer | change | runs on it |
| --- | --- | --- |
| 1 | original DESIGN | Tier A; Tier B (B2) |
| 2 | R5: bounded and host-only loops | Tier B rerun; Tier C levels 1–3 first pass |
| 3 | V1/V2 condition-aware (same-path rounding, `long double` V1 reference, unit-invariant floor); non-differentiated outputs (`scalar_t`, `aad::value`) | Tier B rerun (30/30); Tier C levels 1–6 (installed) |
| 4 | zero seeds push nothing (`adj(y) = e` skips `propagate` when the seed is 0) | Tier C levels 7–9 (installed) |

## Decisions the next session must respect

1. **Model pin:** writer and reviewer `claude-opus-5-5` (`full`).
2. **Frozen layer between tiers,** changed only by amendment (layers 2–4 above). Do not change `.claude/`,
   `DESIGN.md`, `include/aad/`, `tests/adjoint/verify.hpp` without one.
3. **Hidden tests** frozen by `SHA256SUMS` before runs; `study/hidden_verify.py --tier X` on every repeat.
   `hidden_verify` rewrites existing `.hidden.json` timestamps: restore committed ones (`git checkout`)
   unless a new result is intended.
4. **Dependencies leaves first:** `study/run_tierC.sh [start-level]` runs, installs
   (`study/install_repeat.py`), tests and commits level by level; the snapshot strips dependents
   transitively.
5. **Clean tree during batches;** side work in a worktree under `~/Downloads` (denied). Never commit a file a
   running batch appends to.
6. **Blinding:** nothing outside `study/` may name `study/`, hidden tests or the specification (a writer
   followed such a pointer in B3 and C2).
7. **Tier C V4** gates on the `--fmad=false` tree; default-FMA reported. Since 2026-09-29 the bound for functions calling §7 math is
   max(1e-14, 10·d)·c (d the largest host V2 split defect); `cuda_test_device_tierC` is built with `-G` (nvcc 13.0 fault).
8. **Timing:** host baselines on the g++/clang × `-O2`/`-O3` matrix, ratios within one build.
9. **No per-session caps** (turns, budget, wall) since 2026-09-26; `STUDY_STEP_*` set one for smoke tests only.
10. **Credit is limited** (the account hit its monthly spend limit on 2026-09-30): estimate every batch before running
    it and offer smaller designs; a batch stopped by the limit resumes with the same command (exit 6), a cut writer with
    `--resume-writer`.
11. **Python:** the study scripts need Python ≥ 3.11 (`tomllib`); the user's terminal defaults to `/usr/bin/python3`
    3.10 — run them with `PATH=$HOME/anaconda3/bin:$PATH`.
12. **Long CPU jobs** (chains, grids) can go to the HP DL580 (192 threads):
    `ssh -o IdentitiesOnly=yes -i ~/.ssh/id_rsa_hpdl580 andrew-green@192.168.1.177`, work tree `~/tad-chains`
    (`git archive` of the commit + the MAGRATHEA clone). Agent runs stay on this machine.

## How to run things

| Task | Command |
| --- | --- |
| Tier C levels | `study/run_tierC.sh [start-level]` (resumable; commits per level) |
| One batch / run | `study/run_batch.sh <tier> full 5 <file>::<name> ...` · `study/run_derivation.sh <tier> <file>::<name> full <r>` |
| Hidden tests | `study/hidden_verify.py --tier <B|C>` |
| Tier C gradient | `cd study/tierC && make grad`; from `~/Downloads/Magrathea`: `…/build/tierC_grad_counts check <k>` (k = 0…17), `…/build/tierC_grad time <k> 7`; `grad/summarise.py <dir>` |
| Tier C primal / equivalence | `study/tierC/README.md` (`tierC_check equiv|q6`, golden regeneration) |
| Tier C inference | `cd study/tierC && make infer`; `infer/run_chains.sh [steps]`; `infer/map_lbfgs.py [cpu]`; `infer/grid.py cpu…`; `infer/analyse.py`; from `~/Downloads/Magrathea`: `…/build/infer check <M> <fc>` |
| Tier C Stage B | `STAGE=B REPEATS=1 study/run_tierC.sh [level]`; `make -C study/tierC stageB`; from `~/Downloads/Magrathea`: `…/build/tierC_grad_B check <k> tight` (k = 0…6); `infer/map_lbfgs_B.py`, `infer/grid_B.py <earth|broad> cpu…`, `VARIANTS=… CHAINS=… CPUS=… infer/run_chains_B.sh <steps>`, `infer/analyse_B.py`; `study/tierC/run_perf_tierC_B.sh [steps 1–6]` (`MAPS="name M fc fm;…"`) |
| Tier C timing (all, pinned) | `study/tierC/run_perf_tierC.sh [steps 1–5]` (per-function, whole gradient, profile, baselines, repeats); memory `study/tierC/build/tierC_memory <evolve|mantle|core|shot>` |
| nvcc fault reproducer | `study/tierC/cuda_repro/run.sh` |
| Reports | `study/tierC_report.py`, `study/tierB_layers.py`, `study/tierB_report.py`, `study/collect.py` |
| Device tests | `ctest --test-dir build-cuda -R cuda_`, `build-cuda-nofmad` |

## Open issues

**Session W decisions (2026-10-03), all as recommended (W-1 … W-8), done:**
- [x] W-1/J10: Stage B perf step 5 re-run alone on core 2 (18:39–20:27 UTC, records clean, `c8c0b98`); CoDiPack/aad moved
      by a median 0.6 %; `tierC.md` regenerated; J10 resolved in `report_extra.md`.
- [x] W-2: step 6 dropped (one run per function; no report reads `perf/C-B-repeats/`).
- [x] W-3: Tier A on the g++/clang × `-O2`/`-O3` matrix — `study/baselines/tierA/`, `perf/A-baselines/`, section in
      `tierA.md`: CoDiPack/aad 2.56–24.56 (84/84 cells), Enzyme/aad 0.31–1.20; **Enzyme's `gmm_loglik` gradient is wrong**
      in 3 cells (d32 `-O2`, d64 `-O2`/`-O3`; correct at `-O0`; not a driver effect).
- [x] W-4: Tier B V4 logs on both CUDA trees committed (`study/results/tierB/v4/`).
- [x] W-5: nvcc 13.0 fault reported as a limitation (re-checked 2026-10-03); upstream report is the experimenter's to file.
- [x] W-6: `no-reviewer` false success kept at 1/236 with a corrected description (own V1 1.1e-6; the round-1 test is exact,
      checked; the round-1 adjoint passes V2/V3 and the hidden test; `tierD_report.py` prose fixed).
- [x] W-7: `gmm_loglik` r1–r4 and Stage B `integrate_layer` r0 `git_dirty` accepted as anomalies.
- [x] W-8: Stage B gate text names its direction measure (3.6e-7 relative vs 6.4e-8 of |g|·|Δθ|); $55.56 → $55.57.
- [x] Drafts: `paper/results.md` (RQ1–RQ4; §6 weaknesses, §7 anomalies, §8 judgement calls), `paper/methods.md`
      (design, harness, all tiers, references — DOIs to check against publishers; two entries marked "to verify").
- [x] Production material: `study/production/MIGRATING_FROM_CODIPACK.md` (bringing aad and its agents into a CoDiPack
      package; CoDiPack stays the outer tape for now), `codipack_bridge_example.cpp` (tested against CoDiPack 3.1.2),
      `PROJECT_PROMPTS.md` (four session prompts for the target project).
- [x] Blinding: `paper/` stripped from snapshots (PROTOCOL amendment 2026-10-04).
- [ ] **Next:** the experimenter reviews the two drafts and decides what to re-run; then the remaining paper sections.
- [ ] Repository: no licence file yet (needed before aad is vendored anywhere; GSL-derived Tier C code is GPL-3.0-or-later).
- [ ] Housekeeping left to the experimenter: an old stash (`checkpoint: Tier C removed from study docs`); local
      branches `SessionW` and `handoff-archive-local` are merged and can be deleted; keep `tierD-mutations-archive`.

- [x] **Gate C, last item:** the eleven C3 judgement calls confirmed by the experimenter on 2026-09-29; Gate C closed.
- [x] **C4 judgement calls J1–J8** approved by the experimenter on 2026-10-03.
- [x] **Finish C4:** chains analysed, report regenerated, Gate C-B closed 2026-10-03 (J9 approved).
- [ ] **J10** for review, and re-run the Tier C Stage B performance steps 5–6 (CoDiPack/Enzyme matrix, repeat timings)
      on a quiet machine — not while a Tier D batch runs: `study/tierC/run_perf_tierC_B.sh 5 6`, then
      `study/tierC_report.py`.
- [ ] **nvcc 13.0 fault:** report upstream with `study/tierC/cuda_repro/` (or re-test on a newer toolkit); until then Tier C device
      timing is not reported.
- [x] `study/tierB_report.py` reads `layer1/` (records, hidden results, `perf/B-repeats`) and reproduces `tierB.md` (W).
- [ ] **Auditor proposal** (`study/auditor/`): experimenter's three decisions pending (one agent or two,
      placement, evaluation as its own experiment / Tier D variant).
- [x] **Tier D J8** accepted by the experimenter on 2026-10-03; Gate D closed.
- [x] **Merge:** `Paper_TierC` (Gate C-B closed, `c1aaeef`) merged into `Paper_TierD` on 2026-10-03; Session W starts
      from `Paper_TierD`. The worktree `~/Downloads/tad-D` can be
      removed (`git worktree remove`); keep its branches.
- [ ] **Push** `Paper_TierC` and `Paper_TierD` and open pull requests into `master` when you choose.
- [ ] Carried over: R7 reviewer consistency (reported as variance); re-time Tier A on the matrix after Tier D;
      which Tier A `llsq_term` repeat to report; index-only conditions recorded as branches; `schedutil`.
- [ ] Tier B report (`study/results/tierB.md`) still describes layer 1 with the layer-1 installed adjoints;
      layers 2–3 are in `tierB_layers.md`.
