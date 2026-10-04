# Agent-written tapeless adjoints: guide to the work so far (source for a presentation)

State as of 2026-09-29, branch `Paper_TierC` of `greandrew/tad`, last commit `6916a12`. Author of the work: Andrew Green
(the "experimenter" below). All paths are relative to the repository root.

---

## 0. Instructions for the model that reads this file

- **Purpose.** This file is the only input you need to draft a slide deck on the project. It summarises
  the library, the agentic layer and the evaluation study, and lists every figure, table and data file
  with its location and contents.
- **Numbers.** Quote numbers exactly as given here. Each section names the file the numbers come from; put that
  file in the slide notes. Do not round a ratio in a direction that flatters the result.
- **Ratio direction.** It changes between tables, so every table below states it. "CoDiPack / aad = 2" means
  CoDiPack takes twice as long as aad, so aad is faster. "aad / tool = 0.3" means aad needs 30 % of the tool's
  time, so aad is again faster.
- **Caveats.** §9 lists them. Any slide that makes a claim covered by a caveat must carry that caveat,
  at least in the speaker notes.
- **Figures.** The repository has exactly **one** rendered figure, `study/results/tierC_inference.png`.
  Every other chart must be generated from the data files listed in §11–§12. Never describe a chart as
  "from the paper" or as existing if it does not.
- **Status.** The paper is not written. Tiers E0, A, B and C Stage A are done. Tier C Stage B and Tier D
  (maintenance, ablation) have not started (§10). Present these as results to date, not final results.
- **People.** Refer to the author as "the experimenter" or by name, with they/them pronouns if a
  pronoun is needed.

---

## 1. The project in one paragraph

`aad` is a small C++20/CUDA reverse-mode automatic differentiation (AD) library with **no tape**. Every
derivative ("adjoint") is an ordinary hand-written C++ function that re-runs the forward computation and then
walks it backwards. Writing such adjoints by hand is normally slow, error-prone expert work. The project hands
that work to **two Claude Code agents**: a *writer* derives the adjoint and its test, and an independent,
read-only *reviewer* re-derives it and approves or rejects. Both follow a strict written design (rules R1–R9)
and a four-part numerical verification protocol (V1–V4). A **blinded, pre-registered study** measures whether
this works:

- **Correctness:** does it produce correct adjoints, and how often at the first attempt?
- **Speed:** how fast are those adjoints against established AD tools (CoDiPack, Enzyme, Tapenade, Adept,
  ADOL-C, CppAD, …)?
- **Cost:** what does each adjoint cost?

The test ladder has three tiers:

- **Tier A:** standard benchmarks (GradBench).
- **Tier B:** classic kernels, one per rule.
- **Tier C:** MAGRATHEA, a published astrophysics code for planet interiors. No derivative of it existed before.
  The agents' adjoints give its likelihood gradient, which then drives a Bayesian inference for the exoplanet
  TRAPPIST-1 f.

---

## 2. Headline results (to date)

| | Result | Source |
|---|---|---|
| Agent runs | **227** blinded derivation runs over 4 tiers and library "layers"; **214 verified**, 11 failed, 2 blinding violations; **0 false successes** (the agents never claimed success where the independent harness check failed) | run records under `study/results/**/r<k>.json` |
| Total API cost | **$682.48** list price, 52.4 h wall time, all runs included (superseded layers too) | same |
| Tier A (GradBench) | 35/35 verified, 31/35 approved at the first attempt, $1.30 mean per adjoint | `study/results/tierA.md` |
| Tier B (classic kernels) | 30/30 verified, 30/30 first-attempt, 30/30 pass the experimenter's hidden tests (layer 1); reruns on layers 2 and 3: 29/30 (one blinding violation) and 30/30 | `study/results/tierB.md`, `tierB_layers.md` |
| Tier C (MAGRATHEA) | all 12 extracted functions verified and installed; 60/60 installed repeats pass hidden tests; end-to-end ∇θ log 𝓛 agrees with finite differences to 3–7e-7 (the finite-difference plateau) and with forward-mode duals to 1e-14 | `study/results/tierC.md`, `study/tierC/GRADIENT.md` |
| Speed vs taping tools | aad derivatives faster than CoDiPack in 27 of 28 Tier B cells (1.3–12.6×); faster than every taping tool on GradBench's gmm, ba, ode and llsq | `tierB.md`, `tierA.md` |
| Speed vs Enzyme | Enzyme (compiler-level AD) is level with or faster than aad on most kernels (Enzyme/aad 0.37–1.24). Enzyme gives a **wrong gradient** on the LIBOR kernel and **cannot differentiate** MAGRATHEA's layer integrator | `tierB.md`, `tierC.md` |
| Memory | Tapeless adjoints use little memory: 3.55 MB peak for a whole MAGRATHEA shot against CoDiPack's 442 MB tape (125× less); on GradBench gmm (d = 64, k = 100) 21 MB against 9.3–14.9 GB for taping tools | `tierC.md`, `tierA.md` |
| Science result | Gradient-based MAP (L-BFGS, 11–15 iterations, 15–21 s) reaches the posterior region of MAGRATHEA's own MCMC sampler (Mode 8). The work also found that **Mode 8 counts the mass constraint twice** (its chain's sd(M) is 0.70 σ_M instead of ≈ 1) | `tierC.md`, figure `tierC_inference.png` |
| Gradient cost | objective + gradient = **1.54–1.59×** one likelihood solve (centred differences: 3.9–4.1×) | `tierC.md` |

---

## 3. Background: the library `aad`

**Reverse-mode AD in one sentence.** Reverse mode gives the gradient of a scalar output with respect to all
inputs at a small constant multiple of the function's own cost, by propagating "adjoints" (sensitivities)
backwards through the computation.

**Tapes vs tapeless.**
- **Taping tools** (CoDiPack, Adept, ADOL-C, CppAD) record every operation at run time into a *tape* and replay
  it backwards. They are easy to use but memory-hungry and slow per operation.
- **Source-transformation and compiler tools** (Tapenade, Enzyme) generate derivative code ahead of time.
- **aad** is *tapeless*. Each adjoint is written as C++ source: a forward sweep, then the same statements
  mirrored in reverse. No run-time recording, no heap (except one documented case), runs on GPU.

**Core semantics (DESIGN.md §3).**
- `ad<T>` holds a value `.v` and an adjoint `.a`.
- `y = e` is a forward assignment: it sets the value.
- `adj(y) = e` is the reverse assignment. It reads ȳ, zeroes it, and pushes ∂e/∂xᵢ·ȳ into each input's
  adjoint.
- The forward and reverse sweeps are therefore **textually identical statements** in opposite order. This is
  what makes adjoints mechanically derivable and mechanically reviewable.
- Expression templates keep the forward sweep free of overhead.

**Rules for adjoint bodies (DESIGN.md §5), checked by the reviewer.**

| Rule | Content |
|---|---|
| R1 | SSA: every local assigned once |
| R2 | no aliasing (LHS never on its own RHS) |
| R3 | reverse sweep = mirrored forward sweep, nothing else |
| R4 | branches: record the decision in a `bool`, reverse takes the same branch |
| R5 | loops: reverse the executed iterations; fixed, bounded (cap + recorded count) or host-only (`std::deque`) |
| R6 | in-place array updates snapshot pre-values |
| R7 | constants are plain `T`, never an `ad<T>` with a dead adjoint |
| R8 | never copy an `ad<T>` object (value copies are `+x`) |
| R9 | no device primitives in adjoint bodies; shared GPU leaves via `aad::shared` |

**Verification protocol (DESIGN.md §9), mandatory for every adjoint.**

| Test | Check | Pass criterion |
|---|---|---|
| V1 | finite differences on a `long double` reference | condition-aware since layer 3 |
| V2 | dot-product test ⟨ȳ, ẏ⟩ = ⟨x̄, ẋ⟩ against a forward-mode `dual<T>` | same |
| V3 | contract: seeds consumed, values untouched, accumulation doubles | exact or to 1e-14 |
| V4 | V2 and V3 inside a CUDA kernel | bitwise or rounding-bounded against the host |

**Scale.**
- Library headers: `include/aad/` (≈ 630 lines).
- Registry: 36 registered forward/adjoint pairs, all `verified` (`adjoints.toml`).
- Tests: one test executable per adjoint (`tests/adjoint/`), 5 CUDA device tests (`tests/cuda/`).
- Hardware: AMD Ryzen Threadripper 1920X, NVIDIA RTX 4090.
- Toolchain: g++ 13, clang 19, CUDA 13.0.

**Design decisions** worth a slide are in `docs/decisions.md`. Examples:
- the mode lives on the assignment, not the storage type;
- the reverse sweep never touches values, so aliasing bugs fail loudly;
- GPU uniform-parameter reduction is block-level (0.015 ns/point, against 0.045 per-warp and 1.36 for
  per-thread atomics).

---

## 4. The agentic layer (the system under study)

Lives in `.claude/`:

| Component | Role |
|---|---|
| agent `adjoint-writer` | derives the adjoint from the forward source (SSA list, TBR "to-be-recorded" analysis, reverse sweep), writes its V1–V3 test, registers it at state `review` |
| agent `adjoint-reviewer` | read-only. Re-derives partials and liveness **before** reading the writer's output, checks R1–R9 by inspection, reruns the tests, and returns APPROVE or REJECT with findings |
| skills | `aad-semantics` (reference and canonical forms), `derive-adjoint` (procedure), `verify-adjoint` (protocol and symptom table), `adjoint-registry` (state machine) |
| registry `adjoints.toml` + `tools/check_stale.py` | hashes each forward function's marked source region; a post-edit hook flags stale adjoints, transitively through dependents |

Workflow per function: writer → reviewer, up to 3 rounds. The main agent records APPROVE as `verified`,
REJECT as `failed`. In the study, the **harness then re-runs V1–V3 itself**. "Verified" means that the agents
approved **and** the harness agrees. An agent-claimed success that the harness rejects counts as a
*false success*; none has occurred.

---

## 5. The study design (`study/PROTOCOL.md`, normative, pre-registered 2026-09-24)

**Research questions.**
- **RQ1 Correctness:** pass rate and first-attempt rate.
- **RQ2 Performance:** against hand-written and tool-generated derivatives, on host and GPU.
- **RQ3 Maintainability:** is a stale adjoint detected and re-derived correctly? (Tier D1, not yet run.)
- **RQ4 Ablation:** what do the reviewer, the TBR step, the rules and the skills each contribute? (Tier D2,
  not yet run.)

**Tiers.**

| Tier | Targets | Why |
|---|---|---|
| E0 | `f_example` | harness smoke test; excluded from the paper (its adjoint is printed in DESIGN.md) |
| A — GradBench | 7 forward functions for the gmm, ba, ode and llsq evals (ht and lstm replaced) | comparability with published tools on known problems |
| B — classic kernels | `roe_flux` (Roe flux with entropy fix), `burgers_steps` (upwind Burgers), `lorenz_rk4` (RK4 on Lorenz-63), `stencil_inplace` (Gauss–Seidel in place), `libor_pathwise` (LIBOR market model, Giles & Glasserman-style pathwise Greeks), `piecewise_mix` (selects vs branches, ties) | each rule R1–R8 exercised by design on problems the AD community knows |
| C — MAGRATHEA | 12 functions extracted from MAGRATHEA (Huang, Rice & Steffen 2022; pinned at `Huang-CL/Magrathea@4c560f36`, MIT). EOS → Newton density inversion → hydrostatic ODE right-hand side → adaptive RKF45 → layer integration → shooting residual → Mode 8 log-likelihood | the headline: an existing, published scientific code with **no existing parameter derivative**, so the agents cannot be reproducing derivative code from training data |
| D (planned) | D1 mutation/maintenance study, 10 functions × 8 mutation classes × 3 repeats; D2 ablations (`no-reviewer`, `no-tbr`, `no-rules`, `no-skills`, `bare`) on all 18 Tier B and C functions | RQ3 and RQ4 |

**Protocol essentials.**
- **Repeats.** 5 repeats (r0–r4) per function and variant. The repeats measure the *agent's variability*, so
  tables report spreads, not only means.
- **Models.** Writer and reviewer are both `claude-opus-5-5`, effort `high`, Claude Code 2.1.282.
  - The original pin was Fable 5.1 for the writer.
  - Fable's safeguards refused the reviewer prompt reproducibly, and the account's Fable usage limit refused
    every writer request.
  - Both roles were pinned to Opus 5.5 by amendment on 2026-09-25. Off-pin runs are re-run, never counted.
- **Blinding.**
  - Every run works in a fresh snapshot of the repository with `study/`, the target's adjoint and its
    dependents stripped.
  - Deny rules block the benchmark tools' own derivative code, the MAGRATHEA clone and any paper.
  - A transcript scan flags every attempted access to a denied path. Two violations in 227 runs, both refused
    reads, both recorded.
- **Hidden tests** (Tiers B, C). The experimenter wrote them before the first run and froze them by SHA-256.
  They run on every repeat's adjoint after the run, and no session can see them.
- **Frozen layer and amendments.**
  - `.claude/`, `DESIGN.md`, `include/aad/` and the verifier change only by a dated amendment. Each such change
    defines a new **layer**.
  - Affected tiers are re-run on the new layer. All amendments are logged at the end of PROTOCOL.md.

| Layer | Change | Why (evidence) | Runs on it |
|---|---|---|---|
| 1 | original DESIGN | — | Tier A; Tier B (B2) |
| 2 | R5 allows *bounded* and *host-only* loops | MAGRATHEA's adaptive loops have no compile-time trip count | Tier B rerun; Tier C levels 1–3 first pass |
| 3 | V1/V2 condition-aware (same-path rounding, `long double` FD reference, unit-invariant floor); non-differentiated outputs | fixed bounds rejected correct adjoints of a real application in cgs units through ≈ 1,400 adaptive steps | Tier B rerun (30/30); Tier C levels 1–6 (installed) |
| 4 | zero seeds push nothing (`adj(y)=e` skips when ȳ = 0) | discarded non-finite attempts were replayed with 0·NaN = NaN, which poisoned adjoints (5 of 7 layer-3 failures) | Tier C levels 7–9 (installed) |

**Performance protocol.**
- Median of 20 passes after 3 warm-ups, pinned to core 2.
- CPU governor `schedutil` (no passwordless sudo to set `performance`).
- Host baselines on a g++/clang × `-O2`/`-O3` matrix, with ratios formed within one build.

---

## 6. Timeline

| Dates (2026) | Session | Outcome | Key commits |
|---|---|---|---|
| 09-22 | Session 0 | design spec, agentic layer bootstrapped | `e6ccc71`, `4b518c6` |
| 09-23 | Sessions 1–3 | core type, expression templates, math library, CUDA; 9 development adjoints | `cafa5e4` … `b7f97ac`; PRs #1, #2 |
| 09-24 | E0 | study protocol, harness, blinding self-test | `b224886`, PR #3 |
| 09-24/25 | A1–A3 | GradBench integration, 7 forwards, 35 runs, timings, memory | `681a931` … `4726d9b` |
| 09-25/26 | B1–B2 | 6 Tier B forwards, hidden tests, 30 runs, baselines matrix, V4 | `751fc6e` … `b1161e9`, PR #4 |
| 09-26 | B3 | layer 2 and 3 reruns of Tier B | `fbe06a4`, `91fb486` |
| 09-26 | C1 | MAGRATHEA assessment, extraction of 12 functions, primal regression, hidden tests | `b71af14` … `7e2c1ae` |
| 09-27/29 | C2 | Tier C derivations levels 1–9 on layers 2→3→4; end-to-end gradient | `cb71b5e` … `8fd2077` |
| 09-29 | C3 | inference (MCMC vs L-BFGS MAP), performance, baselines, V4, Gate C | `531d9d3` … `e98f82c` |
| 09-29 | handoff | C4 (Stage B) prompt written; Gate C awaits the experimenter's review of 11 judgement calls | `d9cf366`, `6916a12` |

The whole project, from empty repository to Tier C Stage A, took **8 days**.

---

## 7. Results by tier

### 7.1 Tier E0 — harness smoke test

2 runs of `f_example`, both verified, $1.14. The blinding self-test flags a denied read
(`study/selftest_blinding.sh`). Excluded from the paper.
Data: `study/results/runs/E0/`, `study/results/tables/tierE0.md`.

### 7.2 Tier A — GradBench (`study/results/tierA.md`)

**Setup.**
- 7 functions written from the eval specifications: `gmm_beta`, `gmm_loglik`, `gmm_log_wishart`, `ba_reproj`,
  `ba_weight`, `llsq_term`, `ode_rk4_step`.
- 5 blinded runs each.
- GradBench pinned at `40a3e1a`.
- The adjoints are wired into a GradBench tool `aad` (`bench/gradbench/aad/`). The drivers are the
  experimenter's.

**Correctness.**
- 35/35 verified, 31/35 approved at the first attempt, 0 false successes, 0 blinding violations.
- Worst V1 7.9e-8, worst V2 3.4e-13.
- Every REJECT was a rule violation that the numerical tests cannot detect:
  - 4× R7: a loop accumulator started from an `ad<T>` zero;
  - 1× wrong device-sharing class on the ARGS line.
- Reviewer inconsistency: the same R7 pattern was approved in `gmm_beta` r0 and rejected in r2.

**Cost.**
- $45.58 total, $1.30 mean per adjoint (range $0.52–$3.23).
- Median wall time 1.8–7.1 min per function.

**GradBench derivative time, aad / tool.** Geometric mean over workloads; below 1 means aad is faster.

| Eval | manual | enzyme | tapenade | codipack | adept | adol-c | cppad | ad-hpp |
|---|---|---|---|---|---|---|---|---|
| gmm | 3.36 | 1.23 | 2.52 | 0.36 | 0.09 | 0.15 | 0.02 | 0.33 |
| ba | 0.68 | 0.62 | 0.40 | 0.30 | 0.29 | 0.03 | 0.01 | 0.29 |
| ode | 67.15* | 0.81 | n/a | 0.37 | 0.02 | 0.02 | 0.04 | 0.10 |
| llsq | 1.32 | 2.10 | n/a | 0.34 | 0.04 | 0.17 | 0.01 | 0.40 |

\* GradBench's `manual` ode uses a closed-form derivative, not AD. This is inferred from its timing; its source
was not read, per the blinding rules.

Reading the table:
- aad is faster than all five operator-overloading/taping tools on all four evals.
- Enzyme and Tapenade beat aad on gmm, and Enzyme also on llsq.
- aad's gmm *primal* is 2–3× slower than every baseline's, because the Tier A decomposition recomputes per
  point. That overhead is included in the gmm derivative ratios.

**Peak memory**, largest workload, derivative run, in MB:

| Eval | aad | CoDiPack | Adept | CppAD | ad-hpp | Enzyme |
|---|---|---|---|---|---|---|
| gmm | **21** | 9,343 | 13,727 | 10,720 | 14,920 | 483 |
| ode | 96 | 73 | 7,129 | 28 | 4,736 | 321 |

aad's ode figure is the experimenter's driver storing every step's state, not the adjoint itself.

**Adjoint / primal per call** (`study/bench`, g++ -O2): 1.8–7.4. Across the five repeats most entries differ by
2–7 %, which is measurement noise. Two exceptions:
- `gmm_beta` r2 (the re-derived, R7-clean repeat) is 26 % faster at the smallest size;
- `llsq_term` r0, the repeat installed and timed in GradBench, is 15–18 % slower than its siblings.

### 7.3 Tier B — classic kernels (`study/results/tierB.md`, `study/results/tierB_layers.md`)

**Correctness (layer 1).**
- 30/30 verified, 30/30 first-attempt APPROVE, 30/30 pass the frozen hidden tests, 0 false successes.
- The hidden-test errors are identical across repeats: the five textually different adjoints perform the same
  floating-point operations.

**Gate B.** Every rule R1–R8 was exercised by design. R9 (GPU shared leaves) was also exercised, unplanned:
3 of 5 `roe_flux` writers chose `aad::shared` for the cell states. Both classifications were approved.

**Experimenter findings** (not rule violations):
- **R7 inconsistency:** 7 of 30 adjoints start an `ad<T>` accumulator at `T(0)`, a pattern Tier A reviewers
  rejected 4 of 5 times. It was approved every time in Tier B. Numerically harmless.
- **`stencil_inplace`:** all five writers recorded index-only grid-edge conditions as value branches (four
  `bool` arrays). Correct, but it is the main cost of that adjoint and the reason Enzyme is 2.6× faster on it.
- The remaining findings were TBR-comment format issues.

**Speed against baselines.** Host, 4 builds (g++/clang × -O2/-O3).
- **CoDiPack / aad:** aad is faster in 27 of 28 cells, by 1.3–12.6×. The most on `lorenz_rk4` (6.7–12.6×) and
  `roe_flux` (6.8–8.8×).
- The one exception is g++ -O2 LIBOR at Nmat = 40 (0.71). The cause was measured: g++ -O2 does not inline one
  large `aad::exp` node. -O3 or a higher inline limit halves aad's time, and aad is then 1.43× faster than
  CoDiPack.
- **Enzyme / aad:**

| Kernel | Enzyme / aad | Reading |
|---|---|---|
| `lorenz_rk4` | 1.02–1.05 | level |
| `roe_flux` | 0.90–1.20 | level |
| `stencil_inplace` | 0.37–0.38 | Enzyme faster (recorded edge conditions, above) |
| `piecewise_mix` | 0.74–0.75 | Enzyme faster |
| `burgers_steps`, clang -O3 | 0.60 | Enzyme faster |
| `libor_pathwise` | — | Enzyme's gradient is wrong at -O1 to -O3 (up to 1e-3 relative error on 84 of 87 components); aad agrees with finite differences to ≈ 1e-8 and with CoDiPack exactly |

**Adjoint / primal.**
- Host (g++ -O2): 2.07–5.61.
- GPU: 1.7× for `piecewise_mix` and 2.9× for `roe_flux`, but 8–30× for loop-heavy kernels. Their per-iteration
  storage spills to thread-local memory.

**Spread over repeats.** 1–5 % for 5 of 6 functions. The exception is `stencil_inplace`, whose memory layout
choice changes host time by up to 16 % and device time by 27 %.

**Layers 2 and 3 reruns** (`tierB_layers.md`):
- Layer 2: 29/30 verified. The one failure was a blinding violation: `lorenz_rk4` r4 followed a comment pointer
  to the spec and tried to read it. The read was refused.
- Layer 3: 30/30 verified, 28/30 first-attempt, hidden 30/30.
- Cost per layer: $47.30, $47.74 and $52.83.

**Cost (layer 1).** $47.30 total, $1.58 mean per adjoint.

**V4 (GPU).** All six pass: bitwise with `--fmad=false` for arithmetic-only functions. With FMA contraction,
chaotic Lorenz deviates 3.8e-12. This led to the condition-aware V4 bound (amendment of 2026-09-26).

### 7.4 Tier C — MAGRATHEA, Stage A (`study/results/tierC.md`)

**Target.** Two-layer planet (iron core, silicate mantle), θ = (M, f_core). The outputs are the planet radius
and MAGRATHEA's Mode 8 log-likelihood for TRAPPIST-1 f (M = 1.039 ± 0.031 M⊕, R = 1.045 ± 0.013 R⊕).

**Extraction (C1).**
- 12 registered functions in `src/forward/tierC/`, over 9 dependency levels, from `debye3` up to
  `shot_residual`. Three are host-only (`evolve_step`, `integrate_layer`, `shot_residual`).
- GSL routines were replaced by templated ports of the same algorithms (GPL-3.0-or-later).
- The shooting solve is differentiated by the implicit-function rule in the experimenter's driver.
- The primal matches unmodified MAGRATHEA to R ≤ 1.1e-13 relative over 18 test models.
- Modifications to MAGRATHEA (spec D3):
  - an exact phase-boundary location, because the faithful port's gradient was 1–2 % off at phase boundaries;
  - analytic EOS partials;
  - a non-differentiated step-size controller.

**Derivation runs (C2).**

| Layer | Runs | Verified | Cost | Notes |
|---|---|---|---|---|
| 2 | 25 | 20 | $79.71 | `eos_dP_fd` failed 5/5 |
| 3, installed (levels 1–6) | 45 | 44 | $99.69 | 1 blinding violation |
| 3, levels 7–9 (superseded) | 15 | 9 | $171.15 | 5 of the failures were the NaN-replay problem |
| 4, installed (levels 7–9) | 15 | 15 | $137.34 | |

- Tier C total ≈ **$488**.
- The top composites are expensive: `integrate_layer` $13.75 mean per run, median 68 min; `shot_residual`
  $7.64, median 46 min.
- Hidden tests: 60/60 for the installed layers.

**What the runs found.** These are findings in their own right:
1. **Finite-difference EOS partials cannot be verified under fixed bounds.** `eos_dP_fd` failed 5/5. Every
   reviewer judged the adjoint correct and the bounds unattainable. The fix was analytic partials.
2. **Fixed verification bounds reject correct adjoints of a real application.** cgs magnitudes over ≈ 1,400
   adaptive steps. This led to layer 3.
3. **Replaying discarded non-finite work poisons adjoints (0·NaN).** It caused 5 of 7 layer-3 failures, and the
   *reviewers traced the cause* to an installed dependency. This led to layer 4.
4. **The frozen hidden tests never reach the non-finite retry path**: a coverage gap.

**End-to-end gradient (`study/tierC/GRADIENT.md`, `study/results/tierC_gradient_layer4.txt`).** At 18 points:

| Comparison | Result |
|---|---|
| vs forward-mode duals and implicit-dual routes | 5.6e-15 – 1.1e-14 |
| vs central differences of the full solve | max 6.4–7.3e-7 on the plateau h = 1e-4 … 1e-6 (truncation above, rounding below) |
| 90 directional checks | ≤ 6.3e-7 |

**Inference (C3)** (`study/tierC/infer/`, `study/results/tierC/inference/`, figure `tierC_inference.png`).

The experimenter copied Mode 8's Metropolis–Hastings sampler twice:
- **"mode8"**: as MAGRATHEA ships it.
- **"corrected"**: adds the missing Hastings term for the independence mass proposal, which removes a double
  count of the mass prior, and rejects f_core outside (0, 1) instead of clamping it.

Chains: 4 × 5000 steps each, R̂ ≤ 1.0015, bulk ESS ≥ 2700.

| | corrected chain | Mode 8 chain | 61×61 grid (corrected) | L-BFGS MAP / Laplace |
|---|---|---|---|---|
| mean M, f_core | 1.0399, 0.1265 | 1.0390, 0.1260 | 1.0399, 0.1261 | MAP 1.0390, 0.1235 |
| sd M, f_core | 0.0299, 0.0600 | **0.0217**, 0.0569 | 0.0302, 0.0602 | 0.0310, 0.0657 |
| correlation | 0.537 | 0.441 | 0.535 | 0.569 |

- **L-BFGS** runs in (M, logit f_core), with the gradient from the agents' adjoints. All 4 starts reach the same
  MAP (spread ≤ 1.3e-10) in 11–15 iterations and 15.6–20.6 s. The MAP is the exact fit M = M_obs,
  R = R_obs.
- **Mode 8's double count:** its chain has sd(M) = 0.70 σ_M, where the corrected chain has 0.97 σ_M. Both
  chains match their own grid targets, so the difference is the target, not convergence.
- **Clamp:** Mode 8 sent 13.1 % of proposals to f_core = 0 exactly, where the two-layer solve fails.
- The gradient stays on the finite-difference plateau (≤ 9.9e-7) one Laplace sd away from the MAP.

**Performance (C3).**

- **Whole gradient:** T_grad / T_primal = 1.54–1.59. The all-adjoint route gives 2.04–2.14; centred
  differences 3.90–4.06.
- **One `shot_residual_adj` = 10.3–10.4 primal shots.** The profiler shows where it goes:
  - 56 % is recompute. The tapeless composite form re-runs every callee at each level, so the EOS leaves run
    5.6–6.4× as often as in a primal shot.
  - 44 % is reverse sweeps.
- **Per-function adjoint / primal:** 2.66 (`rkf45_hnew`) to 10.49 (`shot_residual`). `mode8_loglik` shows 22,
  but at 2 ns per call that number is not meaningful.
- **Baselines** (CoDiPack and Enzyme on the same headers). All gradients equal aad's.
  - **CoDiPack / aad:**
    - EOS/ODE leaves 1.56–2.73 (aad faster);
    - `evolve_step` 1.16–1.35;
    - mantle layer 1.44–1.95;
    - **core layer 0.66–0.86 (CoDiPack faster)**;
    - `shot_residual` 0.84–1.12.
    - aad's advantage shrinks up the call tree because of the recompute.
  - **Enzyme / aad:** 0.40–0.80 on leaves (Enzyme fastest wherever it works). Enzyme **aborts** on
    `integrate_layer` (internal assertion, two Enzyme versions), so it has no number for the layer or the shot.
  - **Whole-gradient estimate per tool:** CoDiPack 1.53–1.63× T_primal against aad's 1.59×, which is
    effectively level.
- **Memory:** aad's peak heap is 3.55 MB per shot, against CoDiPack's 442 MB tape.

**V4 on GPU.**
- 10/10 pass for the nine GPU-capable functions (`eos_dP` is tested for two derivatives).
- The pass uses the amended criterion for functions that call device math. Under the old fixed 1e-14 bound,
  4 would fail, because CUDA libm differs from glibc in the last bit.
- A suspected **nvcc 13.0 miscompile** at -O2/-O3 faults some kernels. A reproducer is in
  `study/tierC/cuda_repro/`, the test is built with `-G`, and Tier C GPU timing is not reported.

**Gate C.**
- Every item holds except the last: the experimenter's review of **11 judgement calls**, listed at the end of
  `tierC.md`.
- Examples: chain tolerances, the corrected sampler, the MAP objective, baseline adaptations, the V4 criterion.

---

## 8. Cross-cutting lessons (discussion slides)

1. **The reviewer finds what numerical tests cannot.** Every Tier A REJECT was a rule violation invisible to
   V1–V3. In Tier C, reviewers diagnosed the NaN-replay cause in a dependency they had not written.
2. **Reviewer consistency is imperfect.** The R7 `T(0)`-accumulator pattern was rejected in Tier A and approved
   in Tier B and C. This is reported as variance, not fixed, because the layer is frozen.
3. **Agent variability hardly shows in speed.** Repeats time within 1–5 %. The exceptions come from layout
   choices (`stencil_inplace`) or R7 cleanliness (`gmm_beta`).
4. **Real code breaks idealised verification.** Tier C forced three protocol and library layers:
   - loops without compile-time bounds;
   - condition-aware bounds;
   - zero-seed skip.

   Each is documented with its evidence. The proposed **forward-code auditor** (`study/auditor/`, draft) would
   look for these hazards before any derivation. By the experimenter's count, the hazards cost ≈ $130 in failed
   runs and several redesigns.
5. **Tapeless vs taped trade-off.**
   - Tapeless adjoints win on memory everywhere (orders of magnitude) and on per-operation speed at leaf level.
   - Deep composite call trees pay for recompute, and there a tape catches up (MAGRATHEA core layer).
   - Enzyme is usually fastest, but it failed on correctness (LIBOR) and on robustness (MAGRATHEA integrator).
6. **Science side-effect.** Making MAGRATHEA differentiable exposed a statistical defect in its shipped MCMC
   sampler: a double-counted mass prior.

---

## 9. Caveats and threats to validity (must be stated)

- **Contamination.** Tier A and B problems and their derivatives are public (GradBench, ADBench, textbooks, the
  LIBOR paper). The agents could not read them, but the model may have seen them in training. Tier C exists to
  address this.
- **Model.** Every run so far used `claude-opus-5-5`. The results say nothing about Fable or other models.
- **Hidden tests** are the experimenter's own. The Tier C set misses the non-finite retry path.
- **Timing conditions.**
  - Governor `schedutil`, a single machine.
  - GradBench container runs are not pinned. The GradBench baselines ran before the aad derivation runs, the
    aad timings after them; same machine and settings.
  - Tier A was timed with g++ -O2 only. That is the least favourable build for aad per the Tier B matrix, and a
    re-time is planned.
- **Drivers are the experimenter's.** The GradBench drivers, `log_likelihood_gradient` (implicit rule) and the
  inference code are not agent-written. The agents wrote the adjoints and their tests.
- **Layers changed during the study.** Each change is a dated amendment with evidence, and the affected tiers
  were re-run. Results must name their layer:
  - `summary.csv` and `tables/all.md` show Tier B **layer 3**, while `tierB.md` describes **layer 1**;
  - the Tier C installed adjoints are layer 3 (levels 1–6) and layer 4 (levels 7–9).
- **Blinding incidents.**
  - Two recorded violations, both refused reads: `lorenz_rk4` r4 on layer 2 and `eos_press` r3 on layer 3.
  - One B2 incident: a tooling worktree with the hidden tests existed outside the deny list for about a minute.
    No transcript touched it.
- **Harness fixes in Tier A** (amendments): usage-limit aborts, test-case name fallback, `tool-results`
  exemption. Superseded records are kept.
- **GPU.** Tier A has no device results. Tier C GPU timing is withheld because of the suspected nvcc fault.
- **Gate C is formally open** until the experimenter has reviewed the 11 judgement calls.
- **Known report glitch.** In `study/results/tierC.md` (Baselines → Summary, "Memory" sentence) an unformatted
  placeholder `{shot_tape / 1e6:.0f} MB` stands where the value **442 MB** belongs. The value appears correctly
  in the table above it.

---

## 10. What is next

| Item | Status |
|---|---|
| Gate C | experimenter's review of 11 C3 judgement calls |
| **C4 — Stage B** | TRAPPIST-1 f with three layers (core, mantle, water/ice), θ = (M, f_core, f_mantle), following Rice et al. (2025). New hydrosphere EOS functions and stale adjoints are re-derived. Compare the water mass fraction with Rice et al. (16.2 % ± 9.9 %; 6.9 % ± 2.0 % with an Earth-like mantle-to-core ratio). Solves cost ≈ 20 s at the needed tolerances, so HMC/NUTS on the AD gradient is allowed. Prompt: `study/C4_PROMPT.md` |
| D1 — maintenance | mutation classes M1–M8 (M8 comment-only change = control), stale detection, re-derivation (RQ3) |
| D2 — ablations | 5 variants × 18 functions × 5 repeats (RQ4); estimated at ≈ $1.30+ per run |
| W — assemble | `paper/results.md`, one section per RQ |
| Other | forward-code auditor decision (`study/auditor/`); report the nvcc fault upstream; re-time Tier A on the compiler matrix; push `Paper_TierC` and open a PR |

---

## 11. Map of results: figures, tables, data

### 11.1 Figures (rendered)

| File | Content |
|---|---|
| `study/results/tierC_inference.png` | 2×2 panel. **Top left:** corrected chain samples in (M, f_core), 68 %/95 % grid-posterior contours, 4 L-BFGS paths converging to the MAP (star). **Top right:** Mode 8 chain on its own target (visibly narrower in M). **Bottom:** marginals of M and f_core, chain histograms against grid densities, MAP as a vertical line. Title: "Tier C Stage A, TRAPPIST-1 f … Metropolis–Hastings vs L-BFGS MAP". Generated by `study/tierC/infer/analyse.py` |

No other image files exist.

### 11.2 Reports (Markdown, generated by scripts; the main sources)

| File | Generator | Content |
|---|---|---|
| `study/results/tierA.md` | `study/tierA_report.py` | Tier A setup, Gate A, pass rates, reviewer findings by rule, cost, GradBench ratios (derivative, primal), derivative/primal ratios, peak memory, per-call adjoint cost, repeat spread, caveats |
| `study/results/tierB.md` | `study/tierB_report.py` (prose in `tierB_notes.json`) | Tier B **layer 1**: Gate B rule table, per-function summary, correctness incl. hidden tests, findings by rule plus classified findings, cost, host/device adjoint cost, baseline matrix (CoDiPack, Enzyme), repeat spread, caveats |
| `study/results/layer1/tierB.md` | — | identical copy archived with the layer-1 data |
| `study/results/tierB_layers.md` | `study/tierB_layers.py` | Tier B layer 1 vs 2 vs 3, per function: verified, first-attempt, violations, hidden, time, cost, code-shape statistics (`T(0)` inits, `shared`, bools, lines), findings |
| `study/results/tierC.md` | `study/tierC_report.py` | Tier C runs per layer, findings, end-to-end gradient, MAGRATHEA modifications, inference tables, performance, profiling, memory, baselines, V4, Gate C, 11 judgement calls |
| `study/tierC/GRADIENT.md` | hand-written | method and validation of `log_likelihood_gradient` (implicit rule, dual3 vs adj3 routes, h-sweep, timing) |
| `study/HANDOFF.md` | hand-written | current state, layers table, decisions, commands, open issues (the best one-page status) |

### 11.3 Summary tables (Markdown and LaTeX, from `study/collect.py`)

`study/results/tables/{all,tierA,tierB,tierC,tierE0}.{md,tex}`: one row per (tier, function, variant) with n,
verified %, first-attempt APPROVE %, false success %, attempts, wall time, agent time, cost, tokens, median
V1/V2, findings by rule, blinding violations, errors, off-pin count. Covers the **records of record** only:
Tier B layer 3, and Tier C layer 3 for levels 1–6 plus layer 4 for levels 7–9. The `.tex` files are ready for
the paper.

### 11.4 CSV files

| File | Rows | Columns | Use |
|---|---|---|---|
| `study/results/summary.csv` | 127 runs of record (A 35, B 30, C 60, E0 2) | `tier, function, variant, repeat, final_status, false_success, writer_attempts, reviewer_verdicts, first_verdict, wall_seconds, agent_seconds, cost_usd, input_tokens, input_total_tokens, output_tokens, v1_max_rel_err, v2_max_abs_err, v1_pass, v2_pass, v3_pass, v4_pass, R1…R9, format_findings, other_findings, blinding_violations, model_pinned, model_observed, model_pin_ok, model_fallbacks, claude_code_version, git_commit, start_time, end_time, record, notes` | pass-rate, cost and time charts per function/tier; findings-by-rule heat map |
| `study/results/gradbench/aad_timings.csv` | 118 | `eval, tool, function (objective/jacobian), workload, success, valid, runs, median_ns, min_ns` | aad in GradBench |
| `study/results/gradbench/baselines_timings.csv` | 904 | same columns, 8 tools (manual, enzyme, tapenade, codipack, adept, adol-c, cppad, ad-hpp) | ratio charts against aad per eval and workload |
| `study/results/gradbench/memory_peak.csv` | 193 | `tool, eval, workload, function, exit, peak_kib` | memory chart (log scale) |

### 11.5 JSON / TSV / text data

| Path | Content |
|---|---|
| `study/results/runs/<tier>/<function>/full/r<k>.json` | **run record of record** (schema `study/schema/run.schema.json`): model per session, tokens, cost, verdicts, findings by rule, V1–V3, blinding, per-session steps, notes |
| `…/r<k>.hidden.json` | hidden-test result per repeat (V1–V3 pass and error, `hidden_pass`) |
| `…/r<k>.artifacts/` | the produced adjoint header, test, registry, harness logs, writer/reviewer reports (`sessions/*.report.md`), full transcripts |
| `…/r<k>.superseded-<n>.json` | re-run records (off-pin, harness bug), kept for audit |
| `study/results/layer1/runs/B/`, `layer2/runs/{B,C}/`, `layer3/runs/C/` | the same record structure for earlier layers (30, 55, 15 runs) |
| `study/results/runs/*/batch.log`, `runs/C/level<k>.ctest.log` | batch and per-level test logs |
| `study/results/perf/A/*.json`, `perf/B/*.json`, `perf/C/*.json` | per-function timing: `host.{primal_ns, adjoint_ns, ratio, samples}`, `device.{…}` (Tier B only), protocol, environment |
| `study/results/perf/A-repeats/r<k>/`, `layer1/perf/B-repeats/r<k>/`, `perf/C-repeats/<fn>/` | timing of every repeat (spread) |
| `study/results/perf/B-baselines/*.{gcc,clang}-O{2,3}.json`, `perf/C-baselines/…` | baseline matrix: `result.{primal_ns, aad_ns, codi_ns, enzyme_ns, grad_maxrel_*_vs_aad, codi_tape_used_bytes}` |
| `study/results/perf/C-gradient/{earth,t1f,map}.json` | whole-gradient timing: `T_primal_s, T_grad_dual3_s, T_grad_adj3_s, T_fd_s, ratio_*, shot_*` |
| `study/results/perf/C-prof/shot_residual_adj.json` | per-function call counts and exclusive times, primal shot vs `shot_residual_adj` (recompute breakdown) |
| `study/results/perf/C-memory/aad_host_adjoints.jsonl` | peak heap and allocations for the host-only adjoints |
| `study/results/perf/E0/f_example.json` | E0 timing |
| `study/results/tierC_gradient_layer4.txt` | end-to-end gradient validation printout (h-sweep 1e-2…1e-8, directional, event counts) |
| `study/results/tierC/inference/inference.json` | all inference statistics (MAP, Laplace, grid, both chains' means/sds/corr/R̂/ESS/MCSE/KDE mode, comparison ratios) |
| `study/results/tierC/inference/map.json` | 4 L-BFGS runs with paths, iterations, wall time, Hessian |
| `study/results/tierC/inference/grid.json` | 61×61 grid: `M, fc, logL[][], R[][]` |
| `study/results/tierC/inference/chains/{corrected,mode8}_c{0..3}.tsv` | raw MCMC chains (`step, Mass, fCore, log_likelihood, RPlanet, accepted, prop_*, …, wall_s`) |
| `study/results/tierC/inference/check_*.txt` | gradient checks at and near the MAP |
| `study/results/tierC/v4_{fmad,nofmad}.txt` | V4 GPU test output, both CUDA configurations |
| `study/results/tierB_notes.json` | the experimenter's classification of Tier B reviewer findings and report prose |
| `study/results/gradbench/{aad,baselines}_meta.json` | GradBench run metadata (commit, command, governor) |

### 11.6 Specifications and context documents

| File | Content |
|---|---|
| `DESIGN.md` | normative library semantics (§3 assignment, §5 rules, §9 verification) |
| `docs/decisions.md` | dated decision log of the library design |
| `study/PROTOCOL.md` | study protocol (RQs, tiers, metrics, pins, blinding) plus all dated amendments |
| `study/PAPER_PROMPTS.md` | session-by-session plan for Tiers A–D and W; notes for the methods section |
| `study/tierB_spec.md` | the six Tier B problem specifications and which rule each exercises |
| `study/tierC_brief.md`, `study/tierC_assessment.md`, `study/tierC_spec.md` | MAGRATHEA brief (verbatim), repository assessment (call path, differentiability audit, TRAPPIST-1 f configuration), extraction spec (decomposition D1, modifications D3, tolerances D6, hidden tests) |
| `study/C4_PROMPT.md` | the next session's prompt (Stage B) with C3's lessons |
| `study/auditor/` | draft proposal for a forward-code auditor agent (hazard table with the cost of each hazard in Tier C) |
| `README.md`, `CLAUDE.md`, `PROMPTS.md` | library bootstrap, project facts, development-session prompts and gates |

---

## 12. Suggested charts to generate (none exists yet except §11.1)

| # | Chart | Data | Notes |
|---|---|---|---|
| 1 | Verified and first-attempt rate per function, grouped by tier | `summary.csv` (`final_status`, `first_verdict`, `writer_attempts`) | Tier C: add the per-layer counts from §7.4 |
| 2 | Cost per adjoint (box or dot plot of 5 repeats) per function | `summary.csv` `cost_usd` | shows cost rising with function depth in Tier C ($1.04 `mode8_loglik` → $13.75 `integrate_layer`) |
| 3 | Reviewer findings by rule (heat map function × R1–R9/format/other) | `summary.csv` R-columns | format findings dominate; R7 notable |
| 4 | GradBench derivative-time ratio aad/tool per eval (log axis, 1 = parity) | `aad_timings.csv`, `baselines_timings.csv` (function = jacobian/gradient) | reproduces the §7.2 table; flag `manual` ode as non-AD |
| 5 | Peak memory per tool (log axis) | `memory_peak.csv` | gmm is the striking case |
| 6 | CoDiPack/aad and Enzyme/aad ratios across Tier B and C functions, ordered by call depth | `perf/B-baselines/*`, `perf/C-baselines/*` (`codi_ns/aad_ns`, `enzyme_ns/aad_ns`) | shows aad's advantage shrinking up MAGRATHEA's call tree |
| 7 | Finite-difference h-sweep, a V-shaped error curve | `tierC_gradient_layer4.txt` (h vs max/median error) | plateau 3–7e-7 at h = 1e-4…1e-6 |
| 8 | Where `shot_residual_adj`'s 10× goes: recompute 56 % vs reverse sweeps 44 %; per-function recompute factor | `perf/C-prof/shot_residual_adj.json` or the §7.4 numbers | stacked bar |
| 9 | Gradient cost: primal 1.0, AD gradient 1.54–1.59, all-adjoint 2.04–2.14, centred FD 3.90–4.06 (× T_primal) | `perf/C-gradient/*.json` | bar chart |
| 10 | Layers timeline: what each amendment changed and which runs it caused | §5 layer table | diagram |
| 11 | Pipeline diagram: forward source → writer → reviewer → harness V1–V3 → hidden test → install → registry | §4 | diagram |
| 12 | MAGRATHEA call tree with dependency levels (12 functions) | `study/tierC_spec.md` D1 | diagram |

---

## 13. Suggested deck outline (≈ 20 slides)

1. Title: *Agent-written tapeless adjoints: from benchmarks to a published planet-interior code*
2. Problem: reverse-mode AD; tapes cost memory; tapeless adjoints are fast but laborious by hand
3. The `aad` library: assignment semantics and mirrored sweeps (one code example: the forward statement and
   its `adj()` mirror)
4. Rules R1–R9 and verification V1–V4
5. The agentic layer: writer, reviewer, registry, stale hook (chart 11)
6. Study design: RQs, tiers, 5 repeats, blinding, hidden tests, frozen layers
7. Headline numbers (§2)
8. Tier A: pass rates and cost
9. Tier A: speed against 8 GradBench tools (chart 4) and memory (chart 5)
10. Tier B: every rule exercised; 30/30; what the reviewers and the experimenter found
11. Tier B: baselines matrix (CoDiPack 27/28; Enzyme level or faster, wrong on LIBOR)
12. Tier C: MAGRATHEA and why it matters (no existing derivative); call tree (chart 12)
13. Tier C: derivation runs across layers, and what real code broke (the three findings, chart 10)
14. Tier C: end-to-end gradient validation (chart 7)
15. Tier C: inference, the figure `tierC_inference.png`, Mode 8's double count
16. Tier C: performance, recompute and the tape trade-off (charts 6, 8, 9)
17. GPU (V4) and the nvcc fault
18. Lessons (§8)
19. Caveats (§9)
20. Next: Stage B (TRAPPIST-1 f, water fraction vs Rice et al.), maintenance and ablation studies

---

## 14. Glossary

- **Adjoint** — reverse-mode derivative function `<name>_adj`. Given output sensitivities ȳ, it accumulates
  input sensitivities x̄.
- **Tapeless** — no run-time recording; the adjoint re-executes the forward sweep itself.
- **TBR (to be recorded)** — the analysis of which intermediate values the reverse sweep needs.
- **Seed** — the output adjoint set by the caller before the adjoint call.
- **Layer** — a frozen version of the library, rules and verifier; changed only by a dated amendment.
- **First-attempt APPROVE** — the reviewer approved the writer's first submission.
- **False success** — the agents report verified but the harness's independent V1–V3 fail. The count so far
  is 0.
- **Hidden test** — the experimenter's frozen test, unseen by agents, run on every repeat after the fact.
- **Repeat r0–r4** — five independent blinded derivations of the same function. The installed adjoint is the
  lowest verified repeat.
- **Blinding violation** — a session attempted to read a denied path. The read is refused and the run is
  excluded.
- **GradBench** — a community AD benchmark suite (gmm = Gaussian mixture, ba = bundle adjustment, ode, llsq =
  linear least squares).
- **CoDiPack** — operator-overloading, tape-based C++ AD tool. **Enzyme** — LLVM compiler-level AD.
- **MAGRATHEA** — planet interior structure code (Huang, Rice & Steffen 2022). **Mode 8** — its built-in MCMC
  fit of mass and radius observations.
- **MAP / Laplace** — maximum a posteriori point; Gaussian approximation from the Hessian there.
- **R̂, ESS** — MCMC convergence diagnostics (Vehtari et al. 2021).
- **Implicit-function rule** — differentiating a converged root F(x*, θ) = 0 via Jᵀλ = ∂L/∂x instead of through
  the solver iterations.
- **FMA / `--fmad=false`** — fused multiply-add contraction on the GPU; disabling it makes device arithmetic
  bitwise comparable with the host.
