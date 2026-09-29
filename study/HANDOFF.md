# aad study handoff — Tier C derivations done, Tier C completion next

2026-09-29 · Andrew Green · branch `Paper_TierC` of `greandrew/tad` (tracks `origin/Paper_TierC`, local commits
not yet pushed). Read this, then `study/PROTOCOL.md` (§13 and the Amendments from 2026-09-26 on) and
`study/tierC_spec.md` before touching Tier C.

## Where things stand

| Session | Status | What it produced |
| --- | --- | --- |
| A1–A3 GradBench | done (layer 1) | 7 forwards; 35/35 verified; `study/results/tierA.md` |
| B1–B2 Tier B | done (layer 1) | 6 forwards, hidden tests, 30/30 verified; installed r0 adjoints, bench, baseline matrix; `study/results/tierB.md` |
| B3 Tier B `full` reruns | done | layer 2: 29/30 (1 blinding violation); layer 3: 30/30, hidden 30/30; `study/results/tierB_layers.md` |
| C1 Tier C setup | done | MAGRATHEA assessment, extraction (12 functions, `src/forward/tierC/`), primal regression, hidden tests (frozen `522e54c5…`), spec `study/tierC_spec.md` |
| C2 Tier C derivations | done | all 12 verified and installed (levels 1–6 on layer 3: 44/45; levels 7–9 on layer 4: 15/15); hidden 60/60; end-to-end ∇θ log 𝓛 from the agents' adjoints; `study/results/tierC.md` |
| **C3 complete Tier C Stage A** | **next** | MAP vs Mode 8, performance and baselines, V4, Gate C (prompt in `study/PAPER_PROMPTS.md`) |
| C4 Stage B (TRAPPIST-1 f) | open | after Gate C (prompt in `study/PAPER_PROMPTS.md`) |
| D1, D2, W | open | Tier D size: 6 Tier B + 12 Tier C functions |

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
- **Cost so far:** Tier C ≈ $490 over layers 2–4; Tier B reruns ≈ $100.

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
7. **Tier C V4** gates on the `--fmad=false` tree; default-FMA reported.
8. **Timing:** host baselines on the g++/clang × `-O2`/`-O3` matrix, ratios within one build.
9. **No per-session caps** (turns, budget, wall) since 2026-09-26; `STUDY_STEP_*` set one for smoke tests only.

## How to run things

| Task | Command |
| --- | --- |
| Tier C levels | `study/run_tierC.sh [start-level]` (resumable; commits per level) |
| One batch / run | `study/run_batch.sh <tier> full 5 <file>::<name> ...` · `study/run_derivation.sh <tier> <file>::<name> full <r>` |
| Hidden tests | `study/hidden_verify.py --tier <B|C>` |
| Tier C gradient | `cd study/tierC && make grad`; from `~/Downloads/Magrathea`: `…/build/tierC_grad_counts check <k>` (k = 0…17), `…/build/tierC_grad time <k> 7`; `grad/summarise.py <dir>` |
| Tier C primal / equivalence | `study/tierC/README.md` (`tierC_check equiv|q6`, golden regeneration) |
| Reports | `study/tierC_report.py`, `study/tierB_layers.py`, `study/tierB_report.py`, `study/collect.py` |
| Device tests | `ctest --test-dir build-cuda -R cuda_`, `build-cuda-nofmad` |

## Open issues

- [ ] **C3** (next): MAP vs Mode 8; performance and CoDiPack/Enzyme baselines; Tier C V4; Gate C.
- [ ] **C4** Stage B after Gate C.
- [ ] **Auditor proposal** (`study/auditor/`): experimenter's three decisions pending (one agent or two,
      placement, evaluation as its own experiment / Tier D variant).
- [ ] **Push** `Paper_TierC` and open a pull request into `master` when you choose.
- [ ] Carried over: R7 reviewer consistency (reported as variance); re-time Tier A on the matrix after Tier D;
      which Tier A `llsq_term` repeat to report; index-only conditions recorded as branches; `schedutil`.
- [ ] Tier B report (`study/results/tierB.md`) still describes layer 1 with the layer-1 installed adjoints;
      layers 2–3 are in `tierB_layers.md`.
