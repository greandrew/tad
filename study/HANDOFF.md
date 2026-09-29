# aad study handoff after Tier B

2026-09-26 · Andrew Green · living copy (still shows the state after Tier A): https://claude.ai/code/artifact/1b842a9b-69a0-4ef1-96e7-2275e7b03857

## Where things stand

Tiers A and B are finished and Gates A and B are met. All work is on branch `Paper_TierA` of `greandrew/tad`; it is not pushed and has no pull request.

| Session | Status | What it produced |
| --- | --- | --- |
| A1–A3 GradBench | done | 7 forward functions for gmm, ba, ode, llsq; 35/35 runs verified; `study/results/tierA.md` |
| B1 Tier B forwards | done | 6 forwards in `src/forward/tierB/`, primal tests `tests/primal/`, frozen hidden tests `study/hidden_tests/tierB/`, spec `study/tierB_spec.md`, PROTOCOL §12 |
| B2 Tier B runs | done | 30/30 verified, 30/30 first-attempt APPROVE, 30/30 pass the hidden tests; $47; r0 installed; V4; bench; baseline matrix; `study/results/tierB.md` |
| B3 Tier B `full` rerun on layer 2 | done | 29/30 verified, 30/30 first-attempt APPROVE, 30/30 hidden pass, 1 blinding violation (attempted, refused); $47.74; `study/results/tierB_layers.md` |
| C1 Tier C: MAGRATHEA assessment, extraction, hidden tests | done | 12 functions in `src/forward/tierC/` (pending); spec `study/tierC_spec.md`; exact phase boundaries (implicit dR/dθ within 2.5e-7 of finite differences; faithful port 2.1 %/1.0 % off); hidden tests frozen (`909b8e28…`) |
| C2 Tier C runs, domain checks, performance | derivations done | 12 functions verified (levels 1–6 layer 3: 44/45; levels 7–9 layer 4: 15/15); hidden 60/60; ∇ log 𝓛 from the agents' adjoints within 3–7e-7 of finite differences at 18 points, 1.58× a solve; `study/results/tierC.md`. Open: MAP vs Mode 8, baselines, V4, Stage B |
| D1, D2, W | open | |

## Tier A and B results in brief

| | Tier A (GradBench) | Tier B (classic kernels) |
| --- | --- | --- |
| Runs verified | 35/35 | 30/30, and 30/30 pass the experimenter's hidden tests |
| First-attempt APPROVE | 31/35 (REJECTs: R7 dead adjoints ×4, one ARGS class) | 30/30 (findings: TBR-line format only) |
| Cost | $45.58, about 4 min per run | $47, 3–9 min per run |
| vs CoDiPack | aad 2.7–3.3× faster (GradBench, g++ -O2) | aad faster in 27 of 28 matrix cells, 1.3–12.6×; LIBOR Nmat 40 at g++ -O2 is 0.71 (g++ does not inline one `aad::exp` node) |
| vs Enzyme | faster on ba, within 1.7× on gmm, llsq | level on Lorenz and Roe; Enzyme faster on stencil (0.37), piecewise (0.75), Burgers at clang -O3 (0.60); Enzyme's LIBOR gradient wrong in every optimised build |

Findings the paper must discuss: the reviewer approved the `T(0)`-initialised `ad<T>` accumulator in 7/7 Tier B occurrences but rejected it in 4/5 Tier A ones (R7 inconsistency); `roe_flux` writers split 3 shared-scattered / 2 private on the ARGS class, all approved (R9 exercised, unplanned); every `stencil_inplace` adjoint records index-only grid-edge conditions as branches (correct, costly).

## Decisions the next session must respect

Each is recorded as an amendment in `study/PROTOCOL.md`; do not undo one without a new amendment.

1. **Model pin.** The `full` variant pins writer and reviewer to `claude-opus-5-5`; a Fable writer is only ever a separate variant.
2. **Frozen agentic layer.** `.claude/` and DESIGN.md do not change between tiers. Two exceptions so far: V4 under FMA contraction is condition-aware (DESIGN.md §9, 2026-09-26), a device check no derivation session runs; and **layer 2** (2026-09-26): R5 allows bounded loops (run-time count under a cap `NMAX`, recorded in an `int`) and host-only functions (`AAD_HOST`, uncapped loops, `std::deque` storage). Tiers A and B ran on layer 1; Tier B `full` is rerun on layer 2 (layer-1 records in `study/results/layer1/`).
3. **Hidden tests.** Each tier's functions get experimenter-written hidden tests under `study/hidden_tests/tier<X>/`, frozen by `SHA256SUMS` (hash in PROTOCOL) before the first run; `study/hidden_verify.py` runs them on every repeat.
4. **Dependencies.** The harness does not derive dependencies: leaves first, install the lowest verified repeat verbatim, commit, then the composite.
5. **Clean tree; side work under a denied directory.** Never edit tracked files while a batch runs. Side work goes in a git worktree **under `~/Downloads`** (denied); a sibling of the repository is *not* denied (Tier B blinding incident, PROTOCOL amendment of 2026-09-26).
6. **Timing.** Host baselines as the g++/clang × `-O2`/`-O3` matrix, ratios within one build; `study/bench` stays at `-O2` (PROTOCOL §8). Tier A is re-timed across the matrix after Tier D.
7. **Blinding.** GradBench's tool and reference directories and `~/Downloads` are on the deny list.

## How to run things

All commands run from the repository root.

| Task | Command |
| --- | --- |
| One blinded run | `study/run_derivation.sh <tier> <file>::<name> full <r>` |
| A batch, resumable | `study/run_batch.sh <tier> full 5 <file>::<name> ...` (leaves first; skips recorded indices) |
| Hidden tests on every repeat | `study/hidden_verify.py --tier <X>` (checks the frozen hashes first) |
| Re-verify / re-scan a finished run | `study/reverify.py <record.json>` · `study/check_blinding.py [--update] <record.json>` |
| Tables from all records | `python3 study/collect.py` |
| Host and device timing | `study/bench/run_perf.sh <tier> <entry> ...` |
| Time every repeat | `study/bench/run_repeats_tierB.sh 5` (Tier A: `run_repeats.sh`) |
| Baseline matrix | `study/baselines/tierB/run_baselines.sh [entry ...]` (g++ host; clang + Enzyme in GradBench's `tool-enzyme` image) |
| Tier reports | `study/tierA_report.py`, `study/tierB_report.py` (prose in `study/results/tierB_notes.json`) |
| Device tests | `ctest --test-dir build-cuda -R cuda_` and `build-cuda-nofmad` (both trees configured) |

Gotchas: the GradBench CLI needs `cargo` (installed only in a scratchpad so far); `rm -rf` is denied (use `rm -r`); the CPU governor is `schedutil` (no passwordless sudo); `perf` is not permitted (`perf_event_paranoid`); large adjoints keep storage on the stack (`perf_bench` runs on a 1 GiB thread); an adjoint using `aad::shared` needs its `ad` slots in global memory on device (`n_slots` in `study/bench/functions_tierB.hpp`).

## Open issues

- [ ] **Push and review.** `Paper_TierA` is local only; push it and open a pull request into `master`.
- [ ] **R7 reviewer consistency.** `T(0)`-initialised `ad<T>` accumulators: approved 7/7 in Tier B, rejected 4/5 in Tier A. The layer is frozen; the paper reports it as reviewer variance unless the user decides otherwise.
- [ ] **Re-time Tier A across the compiler × optimisation matrix**, after Tier D.
- [ ] **Which Tier A adjoint to report.** The installed `llsq_term` r0 is 15–18 % slower than the other repeats; keep "lowest verified index" or state an alternative.
- [ ] **Index-only conditions recorded as branches** (`stencil_inplace`).
- [ ] **Timing conditions.** `schedutil`, GradBench containers unpinned.
- [ ] **ode checkpointing**, **Fable robustness check**, **permission denials for long tool outputs** — optional.
- [x] V4 tolerance for ill-conditioned functions (condition-aware, DESIGN.md §9) · Enzyme LIBOR bug (no reproducer) · Tier A reviewer consistency (reported as variance).

## Key files

| Path | What it holds |
| --- | --- |
| `study/PROTOCOL.md` | Normative protocol; §11 Tier A, §12 Tier B; Amendments log every change |
| `study/PAPER_PROMPTS.md` | Session prompts |
| `study/results/tierA.md`, `study/results/tierB.md` | Tier write-ups (generated) |
| `study/results/runs/<tier>/<name>/full/r<k>.json` | Run records (`.hidden.json` for Tier B hidden tests; `.artifacts/` holds adjoint, test, sessions) |
| `study/tierB_spec.md`, `study/hidden_tests/tierB/` | Tier B specifications and frozen hidden tests |
| `study/lib/derive_run.py`, `study/lib/studylib.py` | Harness |
| `study/bench/`, `study/baselines/tierB/` | Timing harness (host, device) and baseline matrix |
| `src/forward/{gradbench,tierB}/`, `src/adjoint/`, `adjoints.toml` | Forwards, installed adjoints, registry (13 study functions `verified`) |
| `tests/primal/`, `tests/cuda/test_device_tierB.cu` | Tier B primal tests and V4 |
| `study/denied_paths.txt` | Directories no derivation session may read |
