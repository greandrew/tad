# aad study handoff after Tier B

2026-09-26 · Andrew Green · living copy (still shows the state after Tier A): https://claude.ai/code/artifact/1b842a9b-69a0-4ef1-96e7-2275e7b03857

## Where things stand

Tiers A and B are finished and Gates A and B are met. **Tier C has no example yet**: the next session is a planning session that chooses one (section "Next: choose the Tier C example"). All work is on branch `Paper_TierA` of `greandrew/tad`; it is not pushed and has no pull request.

| Session | Status | What it produced |
| --- | --- | --- |
| A1–A3 GradBench | done | 7 forward functions for gmm, ba, ode, llsq; 35/35 runs verified; `study/results/tierA.md` |
| B1 Tier B forwards | done | 6 forwards in `src/forward/tierB/`, primal tests `tests/primal/`, frozen hidden tests `study/hidden_tests/tierB/`, spec `study/tierB_spec.md`, PROTOCOL §12 |
| B2 Tier B runs | done | 30/30 verified, 30/30 first-attempt APPROVE, 30/30 pass the hidden tests; $47; r0 installed; V4; bench; baseline matrix; `study/results/tierB.md` |
| C0 Tier C planning | **next** | choose the Tier C example, then rewrite the Tier C prompts |
| C1, C2 | open | depend on C0 |
| D1, D2, W | open | D2's size depends on how many Tier C functions there are |

## Tier A and B results in brief

| | Tier A (GradBench) | Tier B (classic kernels) |
| --- | --- | --- |
| Runs verified | 35/35 | 30/30, and 30/30 pass the experimenter's hidden tests |
| First-attempt APPROVE | 31/35 (REJECTs: R7 dead adjoints ×4, one ARGS class) | 30/30 (findings: TBR-line format only) |
| Cost | $45.58, about 4 min per run | $47, 3–9 min per run |
| vs CoDiPack | aad 2.7–3.3× faster (GradBench, g++ -O2) | aad faster in 27 of 28 matrix cells, 1.3–12.6×; LIBOR Nmat 40 at g++ -O2 is 0.71 (g++ does not inline one `aad::exp` node) |
| vs Enzyme | faster on ba, within 1.7× on gmm, llsq | level on Lorenz and Roe; Enzyme faster on stencil (0.37), piecewise (0.75), Burgers at clang -O3 (0.60); Enzyme's LIBOR gradient wrong in every optimised build |

Findings the paper must discuss: the reviewer approved the `T(0)`-initialised `ad<T>` accumulator in 7/7 Tier B occurrences but rejected it in 4/5 Tier A ones (R7 inconsistency); `roe_flux` writers split 3 shared-scattered / 2 private on the ARGS class, all approved (R9 exercised, unplanned); every `stencil_inplace` adjoint records index-only grid-edge conditions as branches (correct, costly).

## Next: choose the Tier C example (planning session)

**What happened.** Tier C was planned on MLAPM and L-Galaxies (C). On 2026-09-26 it was re-scoped to L-Galaxies-AD only (commit `3874742`, PROTOCOL amendment of that date, current text of the Tier C prompts in `study/PAPER_PROMPTS.md`). Later that day the user dropped L-Galaxies-AD as well: it is too complex to do in one go, and it will be published with its own paper, not this one. A pkdgrav3 gravity-kernel proposal (`EvalPP`, `EvalPC`, a composite) was also declined. **The Tier C prompts and that amendment are therefore superseded**; the planning session replaces them.

**What the user wants.** A standard, recognised physics problem — a PDE or fluids code — small enough to be reasonably straightforward. It does not need to be complex astrophysics code or code the user wrote. Do not browse the user's other folders under `~/GitHub` looking for candidates.

**Criteria to apply** (from the discussion; the planning session confirms them):
- **Written fresh from a specification**, as Tier B was, so no adjoint of *this implementation* exists. For a textbook problem the continuous adjoint equations may be published; the paper states that, and the claim is about the discrete adjoint of this code.
- **One small complete application**, not single kernels: a few registered functions composed by a driver, with a scientific objective and its sensitivity. That is what separates C from B, and it adds composite calls and in-place state passed through calls, which Tier B lacked.
- **Finite differences feasible** (away from limiter kinks), so V1–V3 apply as in Tiers A and B and DESIGN.md needs no V1 waiver. The waiver designed for L-Galaxies-AD was not implemented.
- **Device use stated** in each forward's Doxygen block (what one thread computes; shared-scattered and uniform arguments) — already in the C1 prompt.
- **Timing as the compiler × optimisation matrix** (g++ and clang, `-O2` and `-O3`), baselines CoDiPack and Enzyme on the same forward headers, gradients checked before timing.

**Candidates discussed** (none chosen):
1. **2-D shallow-water dam break** (suggested): finite volume, `minmod` reconstruction, Rusanov flux, bathymetry source term, SSP-RK2 step as the composite; small grid (e.g. 8×8), few steps; objective a gauge height, sensitivity to the initial surface and bathymetry.
2. 1-D Euler shock tube (Sod; MUSCL-Hancock with HLLC): very recognisable, but overlaps Tier B's `roe_flux`.
3. 2-D advection–diffusion with implicit ADI steps: smooth and simplest; adds in-place tridiagonal (Thomas) solves, few branches.

**Decisions still attached to Tier C** (carry into the new prompts): in-out arguments through composite calls are unspecified in DESIGN.md §4 and rejected by the reviewer — the example either avoids them or C1 proposes the DESIGN change; the planned R9 test (was `merge_into_central`) needs a new home or an explicit "not planned" (Tier B's `roe_flux` exercised it unplanned); Tier D-ablation's size (currently written as 12 functions, ~300 runs) follows from the number of Tier C functions.

## Decisions the next session must respect

Each is recorded as an amendment in `study/PROTOCOL.md`; do not undo one without a new amendment.

1. **Model pin.** The `full` variant pins writer and reviewer to `claude-opus-5-5`; a Fable writer is only ever a separate variant.
2. **Frozen agentic layer.** `.claude/` and DESIGN.md do not change between tiers. The one exception so far: V4 under FMA contraction is condition-aware (DESIGN.md §9, 2026-09-26), a device check no derivation session runs.
3. **Hidden tests.** Each tier's functions get experimenter-written hidden tests under `study/hidden_tests/tier<X>/`, frozen by `SHA256SUMS` (hash in PROTOCOL) before the first run; `study/hidden_verify.py` runs them on every repeat.
4. **Dependencies.** The harness does not derive dependencies: leaves first, install the lowest verified repeat verbatim, commit, then the composite.
5. **Clean tree; side work under a denied directory.** Never edit tracked files while a batch runs. Side work goes in a git worktree **under `~/Downloads`** (denied); a sibling of the repository is *not* denied (Tier B blinding incident, PROTOCOL amendment of 2026-09-26).
6. **Timing.** Host baselines as the g++/clang × `-O2`/`-O3` matrix, ratios within one build; `study/bench` stays at `-O2` (PROTOCOL §8). Tier A is re-timed across the matrix after Tiers C and D.
7. **Blinding.** GradBench's tool and reference directories, L-Galaxies-AD and the L-Galaxies C sources, and `~/Downloads` are on the deny list.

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

- [ ] **Choose the Tier C example** (next session; see above).
- [ ] **Push and review.** `Paper_TierA` is local only; push it and open a pull request into `master`.
- [ ] **R7 reviewer consistency.** `T(0)`-initialised `ad<T>` accumulators: approved 7/7 in Tier B, rejected 4/5 in Tier A. The layer is frozen; the paper reports it as reviewer variance unless the user decides otherwise.
- [ ] **Re-time Tier A across the compiler × optimisation matrix**, after Tiers C and D.
- [ ] **Which Tier A adjoint to report.** The installed `llsq_term` r0 is 15–18 % slower than the other repeats; keep "lowest verified index" or state an alternative.
- [ ] **Index-only conditions recorded as branches** (`stencil_inplace`); watch for it in Tier C wherever a loop index decides a branch.
- [ ] **Timing conditions.** `schedutil`, GradBench containers unpinned.
- [ ] **ode checkpointing**, **Fable robustness check**, **permission denials for long tool outputs** — optional.
- [x] V4 tolerance for ill-conditioned functions (condition-aware, DESIGN.md §9) · ARGS class needs stated device use (C1 prompt) · Enzyme LIBOR bug (no reproducer) · Tier A reviewer consistency (reported as variance).

## Key files

| Path | What it holds |
| --- | --- |
| `study/PROTOCOL.md` | Normative protocol; §11 Tier A, §12 Tier B; Amendments log every change |
| `study/PAPER_PROMPTS.md` | Session prompts; **Tier C text superseded** pending the planning session |
| `study/results/tierA.md`, `study/results/tierB.md` | Tier write-ups (generated) |
| `study/results/runs/<tier>/<name>/full/r<k>.json` | Run records (`.hidden.json` for Tier B hidden tests; `.artifacts/` holds adjoint, test, sessions) |
| `study/tierB_spec.md`, `study/hidden_tests/tierB/` | Tier B specifications and frozen hidden tests (the pattern for Tier C) |
| `study/lib/derive_run.py`, `study/lib/studylib.py` | Harness |
| `study/bench/`, `study/baselines/tierB/` | Timing harness (host, device) and baseline matrix |
| `src/forward/{gradbench,tierB}/`, `src/adjoint/`, `adjoints.toml` | Forwards, installed adjoints, registry (13 study functions `verified`) |
| `tests/primal/`, `tests/cuda/test_device_tierB.cu` | Tier B primal tests and V4 |
| `study/denied_paths.txt` | Directories no derivation session may read |
