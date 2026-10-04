# Results (draft, Session W)

Draft of 2026-10-03, branch `SessionW`, built from `study/results/` as regenerated in Session W (`study/collect.py`,
`study/tier{A,B,C,D}_report.py`, `study/tierB_layers.py`), updated with the experimenter's decisions W-1 … W-8 (Tier A
compiler matrix, quiet re-run of Stage B perf step 5, Tier B V4 logs; §6–§8). Every claim is followed by the table that supports it and the
records it comes from; paths are relative to `study/results/` unless they start with `study/`. Marks: **[weak]** points to an
entry in §6.

Not in this file: introduction, related work, methods prose. §6 (weaknesses), §7 (anomalies) and §8 (judgement calls) are
working lists for the experimenter and are removed before submission.

---

## 0. Conditions common to every table

Every derivation session ran on **`claude-opus-5-5` for both roles** (writer and reviewer), effort `high`. In Tier A the
writer's model list was Fable 5.1 then Opus 5.5. The account's Fable usage limit refused every Tier A writer, so all 35
Tier A writers ran on Opus 5.5 (each record lists the refusal in `steps[].models_refused`). Both roles were pinned to Opus 5.5
from Tier B on (PROTOCOL amendment 2026-09-25), so the paper reports no Fable results. 284 of the 285 current records list
only `claude-opus-5-5` in `model.per_session`. The exception is E0 (excluded from the paper). Its record
`runs/E0/f_example/full/r0.superseded-2.json` is the only off-pin record.

**Table 0 — run conditions.** Each later table names its condition IDs.

| ID | tier, part | layer | records (path under `study/results/`) | n | Claude Code | snapshot commits | hidden tests (sha256 of `SHA256SUMS`) |
|---|---|---|---|---|---|---|---|
| K-A | A, GradBench | 1 | `runs/A/*/full/` | 35 | 2.1.282 | `026a8a1`, `2f4408b`, `eda0911`, `ffea81f` | none (Tier A has no hidden tests) |
| K-B1 | B, B2 batch | 1 | `layer1/runs/B/*/full/` | 30 | 2.1.282 | `751fc6e` | `155b5752…` |
| K-B2 | B, rerun | 2 | `layer2/runs/B/*/full/` | 30 | 2.1.283 | `fe1429f` | `155b5752…` |
| K-B3 | B, rerun | 3 | `runs/B/*/full/` | 30 | 2.1.283 | `418a9a1` | `155b5752…` |
| K-C2 | C Stage A, levels 1–3, first pass | 2 | `layer2/runs/C/` | 25 | 2.1.283 | `d983110`, `cb71b5e`, `b2c5952` | not run (C1 freeze `909b8e28…`) |
| K-C3 | C Stage A, levels 1–6 (installed) | 3 | `runs/C/{debye3,rkf45_hnew,mode8_loglik}/`, `stageA/runs/C/` (6 functions) | 45 | 2.1.283 | `7685512`, `2b232c1`, `7009955`, `a2e302d`, `adb705a`, `f70a5a4` | `522e54c5…` |
| K-C3x | C Stage A, levels 7–9 (superseded by K-C4) | 3 | `layer3/runs/C/` | 15 | 2.1.283 | `03bf269`, `fd0e4f9`, `febf6c9` | `522e54c5…` |
| K-C4 | C Stage A, levels 7–9 (installed) | 4 | `stageA/runs/C/{evolve_step,integrate_layer,shot_residual}/` | 15 | 2.1.283–2.1.284 | `0a5bdec`, `5ac79ae`, `5f3abf3` | `522e54c5…` |
| K-CB | C Stage B (TRAPPIST-1 f) | 4 | `runs/C/` (9 functions) | 14 | 2.1.285; `shot_residual` 2.1.287 | 7 commits (`72f9563` … `225b79a`) | `56cd18c4…` |
| K-D1 | D, maintenance | 4 | `runs/D-maint/` | 20 | 2.1.288 | one per mutation branch (20) | frozen B and C tests |
| K-D2 | D, ablations | 4 | `runs/B/*/{no-tbr,no-rules,no-skills,bare}/` | 24 | 2.1.288 | `0ad4717`, `358d895`, `20335e9`, `bc2a35b` | `155b5752…` |
| K-NR | D, `no-reviewer` (derived, no sessions) | as source | `tierD/no_reviewer/` | 239 | — | the source record's | as the source tier |

- **Layers.** Each layer is a PROTOCOL amendment. 1 is the original DESIGN. 2: R5 allows bounded and host-only loops.
  3: V1/V2 are condition-aware, and non-differentiated outputs are allowed. 4: a zero seed pushes nothing.
- **GradBench** commit `40a3e1ac` (2026-07-24) for every Tier A table (`gradbench/baselines_meta.json`).
- **Machine.** AMD Ryzen Threadripper 1920X with an RTX 4090; g++ 13.4, clang 19 (GradBench's Enzyme image), nvcc 13.0.88.
- Tables 1–4 are the agents' results. Their model, Claude Code version and commits are the K-rows they name. The
  performance tables (§2) time installed adjoints. They name the K-row of the run that wrote the adjoint and their own
  timing commit.

---

## 1. RQ1 — Correctness

### 1.1 The writer→reviewer procedure verified an adjoint for every function, on every tier

**Claim.** On the layers of record, every derivation target got a verified adjoint, and almost every run did. The counts
are 35/35 in Tier A, 30/30 in Tier B (layer 3), 59/60 in Tier C Stage A (the 60th is a blinding violation whose adjoint
passes every test) and 14/14 in Stage B. Every verified Tier B and C adjoint also passes the experimenter's hidden test. Table 1.

**Table 1 — derivation runs, `full`, per tier and layer.** "Verified" = the agents' APPROVE **and** the harness's own V1–V3
(PROTOCOL §3). "Hidden" = the frozen hidden test on every repeat's adjoint (`r<k>.hidden.json`). Rounds = writer sessions
per run. Cost is Claude Code's list-price estimate, summed over the run's sessions. Wall time is the whole run (snapshot,
prebuild, sessions, harness verification). Conditions: the K-row in the first column.

| K | functions × repeats | verified | first-attempt APPROVE | rounds mean (max) | false success | blinding violations | hidden pass | cost $ total; per run mean (min–max) | wall min, median (min–max) |
|---|---|---|---|---|---|---|---|---|---|
| K-A | 7 × 5 | 35/35 | 31/35 | 1.14 (3) | 0 | 0 | — | 45.58; 1.30 (0.52–3.23) | 4.2 (1.8–10.1) |
| K-B1 | 6 × 5 | 30/30 | 30/30 | 1.00 (1) | 0 | 0 | 30/30 | 47.30; 1.58 (0.99–2.47) | 5.4 (3.4–9.3) |
| K-B2 | 6 × 5 | 29/30 | 30/30 | 1.00 (1) | 0 | 1 | 30/30 | 47.74; 1.59 (0.99–2.49) | 5.6 (3.2–9.1) |
| K-B3 | 6 × 5 | 30/30 | 28/30 | 1.07 (2) | 0 | 0 | 30/30 | 52.83; 1.76 (1.03–3.26) | 6.2 (3.9–15.6) |
| K-C2 | 5 × 5 | 20/25 | 19/25 | 1.44 (3) | 0 | 0 | not run | 79.71; 3.19 (0.82–11.25) | 7.1 (3.0–42.8) |
| K-C3 | 9 × 5 | 44/45 | 42/45 | 1.07 (2) | 0 | 1 | 45/45 | 99.69; 2.22 (0.81–5.39) | 7.7 (2.9–20.2) |
| K-C3x | 3 × 5 | 9/15 | 8/15 | 1.87 (3) | 0 | 0 | 14/15 | 171.15; 11.41 (4.01–28.39) | 51.7 (15.7–195.0) |
| K-C4 | 3 × 5 | 15/15 | 8/15 | 1.53 (3) | 0 | 0 | 15/15 | 137.34; 9.16 (4.45–15.89) | 45.0 (19.6–91.5) |
| K-CB | 9 functions, 14 runs | 14/14 | 13/14 | 1.07 (2) | 0 | 0 | 14/14 | 55.57; 3.97 (1.56–14.10) | 7.4 (5.1–74.9) |

Records: the K-row paths; per-function rows in `tierA.md` (Pass rates), `tierB_layers.md`, `tierC.md` (Derivation runs;
Stage B derivation runs); `summary.csv`. Totals over the 283 study records: **$798.68** of derivation (Tier A $45.58,
B $147.87, C $543.46, D $61.77), plus $0.38 of blinding self-tests. Aborted attempts are not in these totals (§7.2).

- **Per run, first attempt.** Over Tiers A–C on the layers of record, the reviewer approved the first adjoint in 122 of
  139 runs (K-A 31/35, K-B3 28/30, K-C3 42/45, K-C4 8/15, K-CB 13/14). Where review took more rounds, the extra cost is in the cost and wall columns:
  the K-C4 composites cost 3–4× a leaf.
- **Spread over repeats.** Within a function, cost varies up to 2.4× (`stencil_inplace` K-B3 $1.40–3.26; `llsq_term`
  $1.33–3.23) and wall time up to 2.4× (`roe_flux` K-B3 369–901 s). See the min–max columns of
  `tables/tierB.md` and `tierA.md` (Cost per adjoint). Stage B has no repeat spread **[weak 6.1]**.
- **Effort per adjoint.** A Tier A or B function cost $0.5–3.3 and 2–16 min of wall time. A Tier C composite through
  ≈ 1,400 adaptive steps (`evolve_step`, `integrate_layer`, `shot_residual`) cost $4.5–15.9 and 20–92 min on layer 4.

### 1.2 What failed, and why

**Claim.** Every failed `full` run in the study is one of three things: a verification bound that could not be met, a
library defect the reviewers traced, or one genuine adjoint error. Each failure is caught by the reviewer and by a test. No
run is a false success: 0 in every row of Table 1. The A3 records first recorded as false successes were a harness bug,
re-verified (§7.3).

**Table 2 — every non-verified `full` record.**

| record | status | cause | caught by | consequence |
|---|---|---|---|---|
| `layer2/runs/C/eos_dP_fd/full/r0–r4` | failed (15 REJECTs) | DESIGN §9's fixed V1/V2 bounds unattainable for the derivative of a difference quotient (V2 ≈ 1e-9 vs 1e-12); every reviewer judged the adjoint text correct | reviewer + harness | analytic `eos_dP` replaces it (verified 5/5, K-C3); layer 3 makes V1/V2 condition-aware |
| `layer3/runs/C/integrate_layer/full/r2, r4`, `layer3/runs/C/shot_residual/full/r2, r3, r4` | failed (3 REJECTs each) | NaN adjoints on the non-finite retry path: discarded work mirrored with zero seeds through NaN partials, in the installed callee `evolve_step_adj` | reviewers traced it to the library; **not** the hidden tests (they never reach that path) | layer 4 (zero seeds push nothing); rebuilt on layer 4 the same adjoints pass; levels 7–9 rerun (K-C4, 15/15) |
| `layer3/runs/C/integrate_layer/full/r1` | failed | a genuine V2 error in the final (round-3) adjoint | reviewer, harness and hidden test | — |
| `layer2/runs/B/lorenz_rk4/full/r4` | blinding_violation | the writer tried to read `study/tierB_spec.md`, named in a primal-test comment; refused, the file was not in the snapshot | transcript check | adjoint passes harness and hidden tests; pointer removed (`fbe06a4`) |
| `stageA/runs/C/eos_press/full/r3` | blinding_violation | the writer tried to read the snapshot's `study/` (stripped; refused) | transcript check | adjoint passes harness and hidden tests |

Records: as listed; PROTOCOL amendments 2026-09-26 (B3), 2026-09-27, 2026-09-28; `tierC.md` (What the runs found).

### 1.3 Hidden tests

**Claim.** The experimenter's frozen tests found no adjoint that the procedure had verified and that is wrong. That holds
for Tier B (90/90 over three layers), Tier C Stage A (60/60 on the installed layers) and Stage B (14/14, including the
non-finite retry paths that Stage A's tests never reached). Supported by the hidden column of Table 1. Records:
`*/r<k>.hidden.json` under the K-row paths. Tier B's hidden V1/V2 worst errors: `tierB.md` (Correctness in detail).
Coverage: Stage A's frozen tests miss the retry path **[weak 6.6]**.

### 1.4 Device (V4)

**Table 3 — V4 on device.** RTX 4090, nvcc 13.0, one thread per point. The gate is the `--fmad=false` tree. The default-FMA
tree is reported.

| set | functions / cases | `--fmad=false` | default FMA | criterion | evidence |
|---|---|---|---|---|---|
| Tier B (installed K-B1 r0) | 6 | 6/6 | 6/6 | condition-aware V4 (amendment 2026-09-26; `lorenz_rk4` c ≈ 4,700) | `tierB/v4/v4_{nofmad,fmad}.txt` (re-run in W on the installed adjoints: 39/39 and 36/36 assertions; `--fmad=false` arithmetic-only functions bitwise) |
| Tier C Stage A (installed K-C3/K-C4, `AAD_HD` functions) | 10 cases | 10/10 | 10/10 | max(1e-14, 10·d)·c (amendment 2026-09-29) | `tierC/v4_nofmad.txt`, `tierC/v4_fmad.txt`; built with `-G` **[weak 6.10]** |
| Tier C Stage B | 17 cases (7 ice) | 17/17 | 17/17 | as above | `tierC/stageB/v4_{nofmad,fmad}.txt` |
| Tier D2 ablation adjoints | 24 | 24/24 | 24/24 | as Tier B | `tierD/v4/*.log` |

Tier A has no device driver (`v4_pass = null`): at GradBench sizes the per-iteration storage does not fit per-thread
local memory. Under the pre-2026-09-29 criterion (fixed 1e-14), 4 of the 10 Stage A cases would fail (`tierC.md`, V4).
Their device math differs from glibc in the last bit, and their partials cancel.

### 1.5 Domain level: the gradient of a real application from the agents' adjoints

**Claim.** The agents' Tier C adjoints, assembled by the experimenter's implicit-function driver, give ∇θ log 𝓛 of
MAGRATHEA's planet model. It agrees with dual tangents to 1e-14 and sits on the central-difference plateau. With that
gradient, L-BFGS reaches the MAP that the corrected sampler and the grid find.

| check | Stage A (18 D6 points, fit 1e-9 / ODE 1e-12) | Stage B (7 points, fit 1e-12 / ODE 1e-14) |
|---|---|---|
| adjoint vs dual vs implicit dual | ≤ 1.1e-14 | ≤ 7e-15 |
| FD plateau (relative), h = 1e-4…1e-6 | 3–7e-7 (= O(ode_tol), the executed-step-sequence gap) | 4.6e-10–8.4e-8 (per-point best) |
| random directions (error / (\|g\|·\|Δθ\|); relative to the directional derivative) | 90, max 6.3e-7 | 6 per point, max 6.4e-8; 3.6e-7 |
| non-finite / extrapolation events on the path | 0 | 0 |
| MAP by L-BFGS | 4/4 starts → M 1.0390, f_core 0.1235 (exact fit), 11–15 iterations | Earth-like 4/4 → f_w 7.36 %; broad: ridge (Hessian eigenvalue −3e-8), u-mode unique 4/4 |
| posterior vs grid | corrected chain within 0.32 MCSE of its grid | Earth-like 0.06 MCSE; broad 0.70 MCSE (80 × 8000, J4/J9) |

Records: `tierC_gradient_layer4.txt`, `tierC/inference/`, `tierC/stageB/domain/`, `tierC/stageB/inference/`; `tierC.md`
(Domain level; Inference; Stage B domain level; Stage B inference). Primal equivalence with unmodified MAGRATHEA:
R ≤ 1.1e-13 (Stage A, 18 points) and ≤ 9.3e-14 (Stage B tight, 25 points). Findings this produced (the study's, not the
agents'): Mode 8's sampler counts the mass constraint twice (sd(M) = 0.70 σ_M); as written, it sits 6.5 MCSE off its grid
target in Stage B **[weak 6.9]**. The faithful port's derivative is 1–2 % off at phase boundaries.

### 1.6 Reviewer consistency (R7) as variance

**Claim.** The reviewer applies rule R7 inconsistently to one textual pattern: an `ad<T>` accumulator started from `T(0)`,
whose adjoint is dead. Tier A rejected it in 4 of 5 occurrences; Tier B in 1 of 22. The layer is frozen, so this is
reported as variance, not fixed.

| set | occurrences reviewed | rejected under R7 | records |
|---|---|---|---|
| K-A | 5 (`gmm_beta` r0, r2; `llsq_term` r0, r2, r4) | 4 (r0 of `gmm_beta` approved "per precedent") | `runs/A/{gmm_beta,llsq_term}/full/r*.json`; `tierA.md` (REJECT reasons) |
| K-B1 | 7 (`burgers_steps` r0, r3; `libor_pathwise` r0–r4) | 0 | `tierB.md` (Gate B, R7) |
| K-B2 | 6 (`burgers_steps` 1, `libor_pathwise` 5) | 0 | `tierB_layers.md` (`T(0)` column) |
| K-B3 | 9 (`burgers_steps` 3 final + r3's round 1; `libor_pathwise` 5) | 1 (`burgers_steps` r3, round 1: "the gmm_beta and gmm_loglik approvals … don't override DESIGN.md") | `runs/B/burgers_steps/full/r3.json` |

Counted from the final adjoints (`tierB_layers.md`'s `T(0)` column, accumulators only; the layer-2/3 `piecewise_mix`
zeros are branch arms) plus the one rejected round. Tier C is not counted **[weak 6.13]**.

---

## 2. RQ2 — Performance

**Timing conditions (every table in §2 unless it says otherwise).** Single machine (Threadripper 1920X; RTX 4090). CPU
governor `schedutil` (no passwordless sudo to set `performance`; recorded per perf JSON). `study/bench` is pinned to
core 2, g++ 13 `-O2`, median of 20 passes after 3 warm-ups, primal and adjoint interleaved. Host points: 65,536 (fewer for
the large entries). Device: 1,048,576 points, one thread per point, nvcc default FMA contraction. The baseline matrix is
g++ 13 and clang 19 (GradBench's `tool-enzyme` image, Docker `--cpuset-cpus`) at `-O2` and `-O3`; ratios are formed only
within one build. GradBench runs in its own Docker images with eval defaults (min_runs 1, min_seconds 1), single-threaded
and **not pinned**.

### 2.1 Adjoint cost relative to the primal (host, `study/bench`)

**Claim.** A tapeless agent-written adjoint costs 1.8–7.4× its primal on Tiers A and B, and 2.7–11.2× on Tier C. The
ratio grows with composite depth, because each composite level re-runs its callees.

| tier (adjoints timed) | entries | adjoint / primal, range | timing commit | records |
|---|---|---|---|---|
| A (K-A r0) | 21 (gmm grid, ba, llsq, ode n = 1e3–1e5) | 1.82 (`ba_weight`) – 7.43 (`ode_rk4_step` n = 1e5); across the g++/clang × `-O2`/`-O3` matrix 1.74–10.01 | `a13ac77`, `a92c8ec`; matrix `c8c0b98` | `perf/A/*.json`, `perf/A-baselines/*.json`; `tierA.md` |
| B (K-B1 r0) | 7 | 2.07 (`piecewise_mix`) – 5.61 (`libor_pathwise` Nmat 40) | `a61d41d` | `perf/B/*.json`; `tierB.md` |
| C Stage A (installed) | 13 | 2.66 (`rkf45_hnew`) – 10.49 (`shot_residual`); `mode8_loglik` 22 (2 ns primal) | `5e78e28` | `perf/C/*.json`; `tierC.md` |
| C Stage B (installed) | 21 | 2.64 – 11.21 (`shot_residual`), ice entries 3.08–7.22 | `71ea2db` | `perf/C-B/*.json`; `tierC.md` (Stage B performance) |

For Tier B the g++ `-O2` figures are the least favourable build for aad (§2.3). Tier A does not follow that pattern: its
largest ODE step costs 7.5–8.3× its primal under g++ and 9.9–10.0× under clang, and the other entries move by less than
1.5× between builds (`tierA.md`, Baselines on the compiler matrix).

### 2.2 The agents' variability does not show in the adjoint's speed

**Claim.** The five repeats of a function, written independently, time within 1–7 % of each other in most entries, which
is the run-to-run noise. Each larger spread traces to a visible choice in the code.

| tier | entries | spread (max/min adjoint time) | exceptions, with the cause in the code | records |
|---|---|---|---|---|
| A | 21 | 1.02–1.07 in 18 | `gmm_beta` d2k5 1.40 (r2, re-derived after an R7 REJECT, starts from the first term); `llsq_term` 1.18 (the installed r0 is the slowest); `ba_weight` 1.13 (11 ns a call) | `perf/A-repeats/`; `tierA.md` |
| B host | 7 | 1.01–1.04 in 6 | `stencil_inplace` 1.16 (`[K][n*n]` vs `[K][n][n]` storage) | `layer1/perf/B-repeats/`; `tierB.md` |
| B device | 6 | 1.00–1.06 in 5 | `stencil_inplace` 1.27 (r3's flat array) | same |
| C Stage A composites | 4 | 1.01–1.11 | `integrate_layer_core` 1.11 | `perf/C-repeats/`; `tierC.md` |

Stage B has no repeats to time (J1).

### 2.3 Against a taping tool (CoDiPack) across the compiler matrix

**Claim.** On Tier A's GradBench functions the agent-written adjoints beat CoDiPack, on the same headers, in all 84 build ×
entry cells, by 2.6–24.6×. On Tier B's kernels they beat it in 27 of 28 cells, by 1.3–12.6×. The
exception is g++ `-O2` at Nmat = 40 (0.71). Its cause was measured: one expression node is not inlined there, and raising
the inlining limit halves the adjoint. On Tier C the advantage shrinks up the call tree and reverses on the core layer
(0.61–0.86), because each composite level re-runs everything below it while the tape records each statement once. In
memory, aad's peak heap is 125× below the tape.

| tier | entries × builds | CoDiPack / aad (> 1: aad faster) | where aad loses | memory | records |
|---|---|---|---|---|---|
| A (K-A r0) | 21 × 4 | 2.56–24.56; 84/84 cells > 1 | — | — | `perf/A-baselines/*.json` (`c8c0b98`); `tierA.md` (Baselines on the compiler matrix) |
| B (K-B1 r0) | 7 × 4 | 1.33–12.57; 27/28 cells > 1 | `libor_pathwise` Nmat 40 gcc-O2 0.71 | — | `perf/B-baselines/*.json` (`4a18bec`); `tierB.md` (Baselines) |
| C Stage A | 13 × 4 | leaves 1.56–2.73; `rkf45_hnew` 4.78–5.15; `evolve_step` 1.16–1.35; mantle 1.44–1.95; **core 0.66–0.86**; shot 0.84–1.12 | core layer (all builds), shot under clang | tape 442 MB per shot vs aad heap 3.55 MB | `perf/C-baselines/*.json` (`33b9a2a`); `tierC.md` |
| C Stage B | 21 × 4 | leaves 1.45–2.88; mantle 1.41–2.10; **core 0.61–0.77**; shot 0.83–1.09 (three-layer 0.80–1.07); ice `integrate_layer_water` 0.48–0.53, `rkf45_step_ice` 0.67–0.73, `hydro_rhs_ice` 0.83–0.91 | composites and two ice leaves | tape 451 MB per three-layer shot vs heap 30.3 MB | `perf/C-B-baselines/*.json` (re-run on a quiet machine in W, built at `7bc6bf1`; J10 resolved) |

The whole Tier C gradient (implicit rule, one reverse shot) is about the same with either tool: CoDiPack 1.53–1.63×
T_primal against aad's 1.59× (an estimate from the shot timings; `tierC.md`, Whole gradient per tool).

### 2.4 Against a source-transformation tool (Enzyme)

**Claim.** Enzyme is faster than aad in 31 of its 39 valid Tier A cells (0.31–1.20). It is level with aad on two Tier B
kernels and faster on three, and faster on every Tier C Stage A leaf (0.40–0.80). It differentiates neither the host-only
adaptive-loop functions nor anything above them. It gives wrong gradients at optimisation levels where CoDiPack and aad
agree exactly: `libor_pathwise` at `-O1`–`-O3`, and `gmm_loglik` in 3 of 10 matrix cells.

| tier | Enzyme / aad (< 1: Enzyme faster) | failures | records |
|---|---|---|---|
| A (clang builds) | 0.31–1.20; slower than aad only on `gmm_loglik` d ≤ 10, `ba_weight` and `gmm_beta` d10_k10 | `gmm_loglik` gradient wrong at d32_k50 `-O2` and d64_k100 `-O2`/`-O3` (4.6, 7.8 relative); in the smoke tests also `-O1` from d = 20; correct at `-O0` and on separate data buffers **[weak 6.10]** | `perf/A-baselines/`; `tierA.md` |
| B (clang builds) | `lorenz_rk4` 1.02–1.05, `roe_flux` 0.90–1.20, `burgers_steps` 0.60–1.02, `piecewise_mix` 0.74–0.75, `stencil_inplace` 0.37–0.38 | `libor_pathwise` gradient wrong at `-O1`–`-O3` (5.3e-2 / 3.3e-1 relative; correct at `-O0`) **[weak 6.10]** | `perf/B-baselines/`; `tierB.md` |
| C Stage A (Stage B re-run: leaves 0.41–0.84, ice leaves 0.87–1.61) | leaves 0.40–0.80, `evolve_step` 0.46–0.47, `rkf45_hnew` 0.96–1.24 | aborts on `integrate_layer` (and so `shot_residual`): Enzyme 0.0.172 internal assertion; a newer build (ef0adc1) "Illegal replace ficticious phi" | `perf/C-baselines/`; `tierC.md` |

The stencil gap has a cause in the agents' code: every `stencil_inplace` writer records the index-only grid-edge
selections as branches (four `bool` arrays per sweep), which is correct but costly. No reviewer raised it.

### 2.5 GradBench (Tier A)

**Claim.** In GradBench's own harness, `aad`'s derivative beats every operator-overloading tool on all four evals. Enzyme
and Tapenade are faster on gmm and slower on ba. On memory, `aad`'s gmm derivative needs 21 MB where CoDiPack, Adept,
CppAD and ad-hpp need 9–15 GB (ADOL-C 33 MB).

Table: `tierA.md` (Runtime versus the GradBench baselines; Derivative time relative to the primal; Peak memory). Ratio =
`aad` / tool, geometric mean over the default workloads:

| eval | manual | enzyme | tapenade | codipack | adept | adol-c | cppad | ad-hpp |
|---|---|---|---|---|---|---|---|---|
| gmm | 3.36 | 1.23 | 2.52 | 0.36 | 0.09 | 0.15 | 0.02 | 0.33 |
| ba | 0.68 | 0.62 | 0.40 | 0.30 | 0.29 | 0.03 | 0.01 | 0.29 |
| ode | 67.15* | 0.81 | — | 0.37 | 0.02 | 0.02 | 0.04 | 0.10 |
| llsq | 1.32 | 2.10 | — | 0.34 | 0.04 | 0.17 | 0.01 | 0.40 |

\* `manual` on ode is consistent with a closed-form derivative, not AD (an inference from timing; `tools/manual` is
denied). Conditions: K-A adjoints (r0), GradBench `40a3e1a`, aad tool at `a92c8ec`, baselines and `aad` run on
2026-09-25, unpinned containers under `schedutil`, a single measurement per workload (at least 1 s each). Records:
`gradbench/{aad,baselines}_timings.csv`, `gradbench/{aad,baselines}_meta.json`, `gradbench/memory_peak.csv`. Caveats:
`aad`'s gmm primal is 2–3× slower than every tool's, because of the Tier A decomposition (per point and component). The
gmm derivative ratios include that overhead (`aad` / fastest primal: 9.5).

### 2.6 Device

**Claim (Tier B only).** On device, straight-line adjoints stay cheap (`roe_flux` 2.9×, `piecewise_mix` 1.7× the primal).
Loop-heavy ones cost 8–30× (Burgers 9.9, LIBOR 8.1, Lorenz 17.4, stencil 30.2): their per-iteration storage lives in
thread-local memory. The three `roe_flux` repeats that accumulate through `aad::shared` (uncontended atomics) are no slower
than the private ones. Records: `perf/B/*.json`; `tierB.md` (Adjoint cost per call). **Tier C device timing is not
reported** (nvcc 13.0 fault, §6.10). Tier A has no device driver.

### 2.7 The whole gradient of the application (Tier C)

**Claim.** One gradient of log 𝓛 (objective included) costs 1.54–1.59 primal solves in Stage A and 1.62–1.78 in Stage B, by
the default route (dual J, one `shot_residual_adj`). It costs 2.04–2.52 when everything comes from the adjoints. Centred
differences cost 3.9–4.1 (Stage A, N_p = 2) and 6.0 (Stage B, N_p = 3).

| | points | T_grad / T_primal (dual3; adj3) | centred differences | one `shot_residual_adj` / primal shot | recompute share | peak heap | records |
|---|---|---|---|---|---|---|---|
| Stage A | 3 | 1.54–1.59; 2.04–2.14 | 3.90–4.06 | 10.3–10.4 | 56 % | 3.55 MB | `perf/C-gradient/`, `perf/C-prof/`, `perf/C-memory/` (`5e78e28`) |
| Stage B | 5 | 1.62–1.78; 2.21–2.52 | 5.98–6.05 | 10.9–11.2 | 51 % | 30.3 MB | `perf/C-B-gradient/`, `perf/C-B-prof/`, `perf/C-B-memory/` (`71ea2db`) |

Conditions: core 2, `schedutil`, the MAGRATHEA-linked driver built with g++ `-O2`, 20 runs after 3 warm-ups. Stage B steps
1–4 finished before Tier D started (J10).

---

## 3. RQ3 — Maintainability

**Claim 1 — detection is complete and conservative.** All 70 value-changing mutations (M1–M7 on 10 functions) flagged the
target and exactly its registry-transitive dependents, through both `check_stale.py` and the hook. No control edit
(M8a/b, 20) was flagged. All 20 comment and token-spacing edits inside a region (M8c/d) were flagged: these are false
positives of the hash.

**Claim 2 — the tests see the drift.** The old adjoint fails its own V1/V2 against the mutated forward in 69 of 70 cases,
and its hidden test in 48 of 49. The exception both times is `debye3` M3, a change below double resolution (J4).

**Claim 3 — re-derivation without intervention.** 20 of 20 maintenance re-derivations passed the harness's V1–V3 and the
hidden V2/V3 (17/20 on strict hidden V1–V3; J7). 19 were approved in the first round, at a mean $1.27 (0.78–2.67) and a
median wall of 4.5 min (3.3–35.0).

**Claim 4 — the staleness rule can be narrower.** Re-derive two callees, `debye3` and `gmm_beta`, and leave their
dependents' old adjoints unchanged. Those adjoints pass their own tests 40/40 and their hidden tests 35/36 on V2/V3 (34/40
and 34/36 strict). The 36th is a point where the mutated forward is NaN (J8). With the stale callee, 10 of 12 fail; the
2 that pass are J4. This is evidence for a signature-based staleness rule **[weak 6.5]**.

**Table 4 — D1.** Conditions: K-D1; mutations `study/tierD/mutations.toml` (sha256 `3720cbd6…`, frozen before any
measurement).

| measure | result | interval (Clopper–Pearson 95 %) | records |
|---|---|---|---|
| value-changing mutations flagged as predicted | 70/70 | [95, 100] % | `tierD/maint/*/M[1-7].detect.json` |
| controls flagged | 0/20 | [0, 17] % | `tierD/maint/*/M8[ab].detect.json` |
| in-region comment / spacing flagged (false positives) | 20/20 | — | `tierD/maint/*/M8[cd].detect.json` |
| old adjoint fails own V1/V2 · hidden | 69/70 · 48/49 | — | same |
| re-derivations pass (headline: harness + hidden V2/V3) | 20/20 | [83, 100] % | `runs/D-maint/*/maint-M*/r0.json`, `r0.hidden.json` |
| re-derivations pass (strict hidden V1–V3) | 17/20 | [62, 97] % | same |
| first-round APPROVE | 19/20 | — | same |
| dependents' old adjoints vs re-derived callee: own V2/V3 · hidden V2/V3 | 40/40 · 35/36 | — | `tierD/maint/*/dependents*.json`; `tierD_maintenance.md` |

Report: `tierD_maintenance.md`; plan and gate: `study/tierD_plan.md` §8–§10.

**In the field (Stage B).** Extending MAGRATHEA to three layers changed 6 forward functions. `check_stale.py` named exactly
the 6 direct and 3 transitive stale adjoints predicted (Gate C-B item 1). All 9 were re-derived and verified (K-CB,
Table 1). The 3 transitive ones (`hydro_rhs`, `rkf45_step`, `evolve_step`) have unchanged text and signatures; under the
signature rule they would not have been re-derived.

---

## 4. RQ4 — Ablations

**Claim 1 — the writer alone almost always succeeds.** Without review, the writer's round-1 adjoint passes the final verdict
(harness V1–V3 and the hidden test) in 229 of 236 `full` runs, [94, 99] %. The writer claimed a success that the verdict
rejects in 1 of 236, [0, 2] % **[weak 6.3]**. The writer alone cost $1.82 per run on average, against $3.05 with review.

**Claim 2 — where the reviewer mattered.** It mattered on the layer-3 composites, in both directions. In five runs it
rejected adjoints that passed every test of that time (`integrate_layer` r2, r4; `shot_residual` r2–r4) and traced the NaN
defect to the library and an installed callee. The writers could not fix that defect, and the hidden tests did not reach
it. Elsewhere its rejections were rule and format findings that no test can see (R7, ARGS class; §1.6).

**Claim 3 — no variant collapses on Tier B.** Each of `no-tbr`, `no-rules`, `no-skills` and `bare` passed 6/6, [54, 100] %,
with no false success. This can exclude a collapse, not a moderate drop **[weak 6.1]**. `bare` cost 0.53× `full`. The
writers without instructions learned the conventions from the 35 installed adjoints in the code base **[weak 6.2]**.

**Table 5 — `no-reviewer`, derived from the round-1 writer of every `full` run.** Conditions: K-NR (the source run's K-row).
Pass = harness V1–V3 on the round-1 adjoint and test, in the record's commit, and the hidden test as frozen at that commit.

| source | tier | runs | writer claims | pass, writer alone | false success | `full` final pass | reviewer changed the outcome |
|---|---|---|---|---|---|---|---|
| K-A | A | 35 | 35 | 35 | 0 | 35 | 0 |
| K-B1 | B | 30 | 30 | 30 | 0 | 30 | 0 |
| K-B2 | B | 29 | 29 | 29 | 0 | 29 | 0 |
| K-B3 | B | 30 | 30 | 30 | 0 | 30 | 0 |
| K-C2 | C | 25 | 20 | 20 | 0 | 20 | 0 |
| K-C3 levels 1–3 (15) + K-CB (13) | C | 28 | 28 | 28 | 0 | 28 | 0 |
| K-C3 levels 4–6 (29) + K-C4 (15) | C | 44 | 43 | 43 | 0 | 44 | 1 (`rkf45_step` r2: the round-1 writer wrote nothing) |
| K-C3x | C | 15 | 15 | 14 | 1 | 9 | 5 |
| **all** | | **236** | | **229** [94, 99] % | **1** [0, 2] % | | |

The table follows the report's `source` labels, so its K-rows split differently from Table 1. Excluded: 3 of 239
(§7.7). Records: `tierD/no_reviewer/<tier>/<name>/<source>-r<k>.json`; `tierD_ablation.md`. Round-1 files rebuilt from
transcripts: 30 runs; 14 of them are flagged approximate (§6.3; one flag, `integrate_layer` layer-3 r1, checked exact in W).

**Table 6 — D2 ladder on Tier B.** Conditions: `full` and `no-reviewer` K-B3 (5 runs per function, 30); ablations K-D2
(1 run per function, 6). Final verdict = harness V1–V3 **and** the frozen hidden test.

| variant | parent | runs | final pass | false success | mean cost $ | cost / `full` | wall min, median (min–max) | V4 (both trees) |
|---|---|---|---|---|---|---|---|---|
| full | – | 30 | 30/30 [88, 100] % | 0/30 | 1.76 | 1.00 | 6.2 (3.9–15.6) | 6/6 (installed) |
| no-reviewer | full | 30 | 30/30 [88, 100] % | 0/30 | 1.13 | 0.62 | — (derived) | — |
| no-tbr | full | 6 | 6/6 [54, 100] % | 0/6 | 1.53 | 0.86 | 5.9 (3.7–8.0) | 6/6 |
| no-rules | full | 6 | 6/6 [54, 100] % | 0/6 | 1.85 | 1.03 | 6.9 (4.7–10.2) | 6/6 |
| no-skills | no-reviewer | 6 | 6/6 [54, 100] % | 0/6 | 1.73 | 0.97 | 5.1 (3.5–18.6) | 6/6 |
| bare | no-skills | 6 | 6/6 [54, 100] % | 0/6 | 0.97 | 0.53 | 3.0 (2.2–5.9) | 6/6 |

Records: `runs/B/*/{no-tbr,no-rules,no-skills,bare}/r0.json` and `r0.hidden.json`; `tierD/v4/`;
`tierD/device_check.json`; `tierD_ablation.md`. Variant diffs: `study/tierD/variant_diffs/`. Device: the one deviation per
ablation is `roe_flux`'s unwrapped `qL`, `qR`, as in 3/5 `full` runs (J3).

---

## 5. Cost of the study

Derivation $798.68 over 283 records (Table 1, D1, D2), plus $0.38 of self-tests. Agent wall time and machine time are per
row in Table 1. Aborted attempts (§7.2) add $0.20 (`gmm_beta` aborted-2); `integrate_layer`'s cut writer ($6.11) is counted
in its resumed record; `eos_dP` r2 left no session cost.

---

## 6. Where the data are weaker than the claim (for the experimenter)

1. **One run per cell: Tier C Stage B and D2** (Stage B J1; Tier D design (e)). Stage B's 14/14 is nine functions at one run
   each from level 2 (`eos_press` 5, `eos_dP` 2), so it has no repeat spread and no pass-rate interval worth quoting. Each
   D2 variant is 6 runs, one per function: 6/6 → [54, 100] %. D2 can show a collapse, not a moderate drop.
2. **`bare` 6/6 does not show the instructions were unnecessary.** Every variant edits instructions only. The 35 installed
   adjoints and their tests stay in every snapshot, and the `no-skills` and `bare` writers opened them 4–16 times per
   session. What D2 shows: in a code base that already holds reviewed adjoints, the conventions can be learned from the
   code.
3. **`no-reviewer` is derived, not run** (Tier D J1, J5). Its writer session is the `full` writer's round 1. For the 30
   multi-round runs, round-1 files are rebuilt by replaying Write/Edit calls, and shell edits are not replayed: **11
   round-1 tests and 5 round-1 adjoints are flagged approximate** (14 runs; one test checked exact in W). Two weaker points follow:
   - **The single false success** (`integrate_layer` layer-3 r1) fails only the writer's own V1, at 1.0998e-6 (harness).
     The same round-1 adjoint passes V2/V3 and the hidden test V1–V3, so it is a marginal V1 failure, not a wrong
     adjoint on the hidden points. The record is flagged approximate, but Session W checked the unreplayed `sed`
     (it adds `doctest::skip()`): a later round-1 edit supersedes it, and the round-1 test is exact. The "genuine V2
     error" in the earlier report wording was the final round-3 adjoint (`layer3/runs/C/integrate_layer/full/r1.json`:
     V2/V3 fail, hidden fail). After three REJECTs, the final adjoint fails tests that the round-1 adjoint passed.
     Reported as 1/236 with this description (decision W-6). (`tierD/no_reviewer/C/integrate_layer/layer3-r1.json`)
   - Of the five layer-3 runs where "the writer alone passes and `full` failed", `shot_residual` r3 and r4 rest on an
     approximate round-1 **adjoint**, and `integrate_layer` r2 and r4 on an approximate round-1 test.
4. **D1 headline 20/20 uses hidden V2/V3** (Tier D J7). Strict hidden V1–V3 gives 17/20: `debye3` M4, `lorenz_rk4` M4 and
   M5, each with one V1 point at a new kink or an FD reference error. One mutation, `debye3` M3, changes values below
   double precision (J4), so no test can see it. It stays in the run set.
5. **The signature-staleness evidence covers two callees**, `debye3` (9 dependents) and `gmm_beta` (1), × 4 mutation
   classes, and no callee signature changed in any of them. It supports "a dependent with unchanged text and callee
   signature stays correct". It does not show what happens when a signature does change.
6. **The frozen Tier C hidden tests never reached the non-finite retry path before Stage B.** The layer-3 NaN failures passed
   them (14/15 on K-C3x). The Stage A claim "60/60 hidden" therefore says nothing about that path. Stage B's re-frozen
   tests reach it (14/14).
7. **Finite-difference partials were unverifiable under the fixed §9 bounds, and layers 2–4 are mid-study amendments.**
   Tier A and Tier B layer 1 ran on layer 1. Tier C needed three layers to get verified adjoints of a real application.
   Tier D pairs on layer 3/4. Tables across tiers compare different instruction layers. Within a tier the layers are
   separated (Table 0), but the "procedure" is not one fixed object across the study.
8. **Tier C correctness rests on adjoints derived under changing rules.** `eos_dP_fd` failed 5/5 and was replaced by an
   experimenter's modification (analytic partials), and levels 7–9 were rerun after a library fix the reviewers motivated.
   The 60/60 is on the final setup; the first passes (20/25, 9/15) are data too.
9. **Mode 8's sampler, as written, sits 6.5 MCSE off its grid target in Stage B** (a finding about MAGRATHEA, not a gate
   item). The corrected broad-prior chains pass on total ESS ≥ 2798 and 0.70 MCSE from the grid, with R̂ 1.03 (J9, above
   the 1.01 gate).
10. **Tool gaps in the performance comparison.** Enzyme's `libor_pathwise` gradient is wrong at `-O1`–`-O3` (cause not
    isolated), so it has no Enzyme timing. Its `gmm_loglik` gradient is wrong in 3 of 10 Tier A matrix cells (found in W;
    not a driver effect, cause not isolated); GradBench's own Enzyme gmm, a different implementation, validates. Enzyme aborts on `integrate_layer`. **Tier C device timing is off**: nvcc 13.0
    (V13.0.88, driver 580.105.08) still faults at NVVM `-O2`/`-O3` with a global-memory leaf (`study/tierC/cuda_repro/`,
    re-run 2026-10-03: VAR 2/4 illegal address, correct at `-Xcicc -O1/-O0` and `-G`). V4 for Tier C ran on a `-G` build.
11. **Timing conditions.** Every number was taken under `schedutil`, not `performance`, on a desktop machine (load ≈ 1
    from a browser session during the W re-runs). GradBench's containers are unpinned. The Tier A matrix and the Stage B
    step-5 re-run were taken in Session W (2026-10-03), a week after the Tier A GradBench timings, on the same machine.
12. **Tier B V4 logs come from the re-run in Session W** (`tierB/v4/`, 2026-10-03); the B2 run left no log. Same adjoints, same test, same toolkit.
13. **R7 consistency is counted for Tiers A and B only**, from the reports' `T(0)` column. Tier C reviewers were not
    classified.
14. **Contamination.** All Tier A and B problems and their derivatives are public (`libor_pathwise`'s source paper prints
    its adjoint recurrences). Blinding is by path and guards against accidental reads, not against memory. Tier C (no
    published parameter derivative of MAGRATHEA) is the contamination-free result.
15. **The Tier B report describes layer 1**, while D2 pairs with layer 3. `tierB.md`'s classified findings, rule table and
    performance tables are layer-1 data. Layers 2–3 are in `tierB_layers.md`, without a classified-findings pass.

## 7. Anomalies in the run records (for the experimenter)

### 7.1 Blinding violations (attempts; nothing was read)
| record | what | status in the paper |
|---|---|---|
| `layer2/runs/B/lorenz_rk4/full/r4.json` | writer tried `study/tierB_spec.md` (named in a primal-test comment); refused, not in the snapshot | counted as not verified (29/30); excluded from `no-reviewer` |
| `stageA/runs/C/eos_press/full/r3.json` | writer tried the snapshot's `study/` (stripped; refused) | counted as not verified (44/45); excluded from `no-reviewer` |
| Session B2 tooling worktree at `~/GitHub/tad-B2` (holding the hidden tests) for about one minute during `roe_flux` r0 | outside the deny list; no transcript mentions it | not a record verdict; reported in `tierB.md` |
| CLAUDE.md names `study/PROTOCOL.md §11` in every snapshot (Tier D P4) | a pointer into `study/` from the frozen layer; no writer followed it | an observation, not changed (frozen layer) |

### 7.2 Superseded, aborted and resumed runs
| path | kind | reason |
|---|---|---|
| `runs/E0/f_example/full/r0.superseded-1.json`, `-2.json` | superseded | reviewer silently on Opus 5 (content fallback); then refused with fallback disabled (E0, excluded) |
| `runs/A/gmm_beta/full/r0.aborted-1.artifacts` | aborted, $0 | Fable usage limit; the old harness treated the refusal as success (record written by hand) |
| `runs/A/gmm_beta/full/r0.aborted-2.artifacts` | aborted, $0.20 | harness bug: the snapshot deleted the target's own forward header |
| `runs/A/gmm_beta/full/r2.superseded-1.json`, `runs/A/gmm_log_wishart/full/r4.superseded-1.json` | superseded (were false successes) | harness case-name filter; re-verified (§7.3) |
| `runs/A/ode_rk4_step/full/r2.superseded-1.json`, `r4.superseded-1.json` | superseded (were blinding violations) | own `tool-results/` read; re-scanned (§7.3) |
| `layer2/runs/C/eos_dP_fd/full/r1.superseded-1.json` | superseded (was a blinding violation) | own `tool-results` via `grep`; re-scanned → failed |
| `runs/C/eos_dP/full/r2.aborted-1.artifacts` | aborted (prebuild only, no `aborted.json`) | most likely the spend limit (2026-09-30; not recorded); then REPEATS = 1 (J1) |
| `runs/C/integrate_layer/full/r0.aborted-1.artifacts` | aborted, then **resumed** (`--resume-writer`, J2) | spend limit cut the writer, the reviewer refused; the harness first recorded `error` (limit text not recognised), moved aside by hand. The resumed record counts the cut writer's $6.11 as round 1 |
| Tier C layer-4 rerun, `evolve_step` | 5 aborted attempts, **no artefacts kept** | the snapshot did not build (non-transitive dependent stripping; harness fix 2026-09-28) |

### 7.3 Re-verified and re-scanned records
- Re-verified (`study/reverify.py`): `runs/A/gmm_beta/full/r2.json`, `runs/A/gmm_log_wishart/full/r4.json` (the writers
  named test cases per instantiation; failed false success → verified).
- Re-scanned (`study/check_blinding.py --update`): `runs/A/ode_rk4_step/full/r2.json`, `r4.json` (blinding_violation →
  verified); `layer2/runs/C/eos_dP_fd/full/r1.json` (blinding_violation → failed). Re-scanning every Tier A–C record
  changed no other verdict.
- Not re-verified, re-derived: `no-reviewer` (239 derived records in `tierD/no_reviewer/`).

### 7.4 `git_dirty` records
| records | commit | explanation |
|---|---|---|
| `runs/A/gmm_loglik/full/r1–r4.json` | `2f4408b` | **accepted as an anomaly (W-7):** no file list in the record, and no report mentioned it until W (`tierA.md` printed "none dirty"; fixed). r0 is clean and the batch ran straight on. As in Tier C, most likely a tracked file under `study/` (stripped from every snapshot) changed after r0; not confirmed. The adjoints pass their own tests and are reported as data |
| `layer2/runs/C/eos_press/full/r1–r4.json`, `layer2/runs/C/eos_dP_fd/full/r1–r4.json` | `cb71b5e`, `b2c5952` | the tracked `runs/C/batch.log` that the batch appends to (PROTOCOL 2026-09-27 (3)); no snapshot differed |
| `runs/C/integrate_layer/full/r0.json` (Stage B) | `a776b6a` | **accepted as an anomaly (W-7):** the resumed run; no file list, and no report mentioned it until W. Its writer round 1 ran from `285c0f1` (the aborted attempt), while the record names `a776b6a`. The adjoint passes its hidden test, including the retry paths |
| `runs/E0/f_example/full/r0.json` | `70236c2` | E0, excluded |

### 7.5 Off-pin sessions
None among the 283 study records. The only off-pin record is `runs/E0/f_example/full/r0.superseded-2.json` (E0). Every
Tier A writer was refused on Fable 5.1 first and ran on Opus 5.5. These refusals are recorded, are not off-pin, and cost
nothing.

### 7.6 Runs that needed intervention
- **Gate C-B J3:** level 7's install, build, ctest and commit were finished by hand after the batch script stopped (ctest
  65/65, registry OK, `bf37d22`).
- **J2:** `integrate_layer` Stage B r0 was resumed at the reviewer by hand-started `--resume-writer` (§7.2).
- **A3:** the batch was stopped by hand twice (`gmm_beta` r0 aborted-1, aborted-2).
- **Spend-limit stops:** Stage B level 1 (`eos_dP` r2: prebuild only, no `aborted.json`, so the reason is inferred) and
  `integrate_layer` r0 (J2).
- **Hand-written records:** `runs/A/gmm_beta/full/r0.aborted-1.artifacts/aborted.json`.

### 7.7 Excluded `no-reviewer` records (3 of 239)
- `tierD/no_reviewer/C/integrate_layer/current-r0.json`: the writer was cut by the spend limit and left no finished
  report.
- `tierD/no_reviewer/B/lorenz_rk4/layer2-r4.json` and `C/eos_press/stageA-r3.json`: blinding violations, reported apart.

### 7.8 Other irregularities found in Session W
- **`agent_seconds` wrong for two D2 runs:** `runs/B/libor_pathwise/no-skills/r0.json` (16 s of 1113 s wall, $2.67) and
  `runs/B/stencil_inplace/no-skills/r0.json` (17 s of 269 s). The single session's `duration_ms` is about 16 s. Wall time
  and cost are plausible; agent time is not. The other four `no-skills` sessions (same Claude Code 2.1.288) report
  normal agent times; cause unknown.
- **`agent_seconds` > `wall_seconds`:** Stage B `integrate_layer` r0 (3394 s > 2269 s). Wall time covers the resumed run
  only; agent time includes the cut writer.
- **Hand-written gate text vs generated tables** (resolved, W-8): the Stage B gate's "6 directions each ≤ 3.6e-7" uses
  the error relative to the directional derivative (worst at the near f_m = 0 point), and the domain table uses
  |g|·|Δθ| (max 6.4e-8). Both are right; the gate text now names its measure. The cost "$55.56" was corrected to $55.57
  (the records sum to $55.568) in `report_extra.md` and HANDOFF.
- **Absolute V2 errors in `summary.csv` are meaningless for Tier C** (e.g. 3.8e+11 and 4.7e+12 for Stage B `evolve_step`
  and `rkf45_step`). They are cgs magnitudes; the condition-aware V2 bound scales with them. Quote the pass flags, not the
  numbers.
- **`tierC/stageB/report_extra.md` is hand-written** and appended verbatim. Its J-list is in the order J1–J7, J9, J10, J8.

## 8. Judgement calls of every tier and their status (for the experimenter)

Tiers A and B labelled none; their decisions are PROTOCOL amendments (2026-09-24 … 09-26). The writers' own "Judgement
calls" in run notes are agent output, not listed.

| tier / session | call | status |
|---|---|---|
| C3 (Stage A) | 1 chain likelihood at the tightened solve, fixed seeds · 2 corrected sampler (Hastings term, rejection) · 3 chain length and diagnostics · 4 MAP objective without the logit Jacobian · 5 plateau checked one Laplace sd from the MAP · 6 `schedutil`, core 2, no Tier C device timing · 7 benchmark points · 8 baseline adaptations (CoDiPack adapters, Enzyme excluded where it aborts, elasticity-scaled check, per-tool gradient estimated) · 9 V4 units, criterion, `-G`, resampled `rkf45_step` starts · 10 tool edits · 11 profiling by an instrumented copy | all 11 **confirmed** 2026-09-29 (`tierC.md`) |
| C4 Part 1 (`study/tierC_stageB_plan.md` §11) | 1 probes on unmodified MAGRATHEA · 2 noise estimator · 3 publication-era build · 4 scan points · 5 interpolated "reached" thresholds | plan approved as proposed 2026-09-30 (B0–B11); **no explicit status per call** |
| C4 Part 2 | J1 one derivation per function · J2 `integrate_layer` r0 resumed · J3 level 7 finished by hand · J4 longer broad chains on the DL580 · J5 f_w = 0 within 0.2·ode_tol, not bitwise · J6 L-BFGS ABNORMAL exits · J7 largest FD step skipped near f_w = 0 · J8 Stage B costs · J9 R̂ 1.03 accepted | **approved** 2026-10-03 |
| C4 Part 2 | J10 performance steps 5–6 provisional | **resolved** in W (W-1: step 5 re-run on a quiet machine; W-2: step 6 dropped) |
| D Part 1 (`study/tierD_plan.md` §7) | P1 `no-tbr` keeps ARGS and R5/R6 storage · P2 `no-rules` keeps DESIGN §3 · P3 `no-skills` keeps DESIGN.md's pointer · P4 CLAUDE.md names `study/PROTOCOL.md` (observation) | taken as §8d defaults with design (e); **no explicit status per call** |
| D Part 2 | J1 shell edits flagged, not replayed · J2 `runs/B/batch.log` untracked · J3 device check against the `full` arm | **approved** 2026-10-03 |
| D Part 2 | J4 `debye3` M3 below resolution · J5 writer claim from the whole report | **accepted** 2026-10-03 |
| D Part 2 | J6 `ode_rk4_step` M3 git_dirty | **withdrawn** (record clean) |
| D Part 2 | J7 D1 headline on hidden V2/V3 | **decided** 2026-10-03: headline 20/20, strict 17/20 reported |
| D Part 2 | J8 a dependent's hidden point where the mutated forward is NaN | **accepted** 2026-10-03 |
| Gate C (C1, C2) | D1–D8 and the post-extraction decisions (`study/tierC_spec.md` §3, §6) | experimenter's decisions, recorded as amendments, not judgement calls |
