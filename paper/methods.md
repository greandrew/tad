# Methods (draft, Session W)

Draft of 2026-10-03, branch `SessionW`. This section describes the system under study, the experimental harness and each
tier in the detail a reader needs to reproduce or judge the study. The normative sources are `DESIGN.md` (the library and
its verification protocol) and `study/PROTOCOL.md` (research questions, metrics, pins, blinding, the run procedure, and
every amendment). Results and their records are in `paper/results.md`, whose Table 0 gives the run conditions per tier.
References are in brackets, e.g. [Griewank & Walther 2008], and listed at the end.

---

## 1. Study design

We ask whether a language-model agent, given a written procedure, can write *hand-style* adjoints. These are
reverse-mode derivative functions written as source code, with no tape [Griewank & Walther 2008; Naumann 2012], for a
small C++20/CUDA library. We also ask whether the adjoints are correct, fast and maintainable, and which parts of the
procedure matter. The protocol fixed four research questions before any experiment (PROTOCOL §1, 2026-09-24):

| | Question | Primary evidence |
|---|---|---|
| RQ1 | Correctness. Does the writer → reviewer procedure produce adjoints that pass the verification protocol (V1–V3 on host, V4 on device), and how often at the first attempt? | run records: final status, first reviewer verdict, writer rounds, V1–V3 errors; experimenter-written hidden tests |
| RQ2 | Performance. How does an agent-written adjoint compare with the primal, with taping tools (CoDiPack), with source transformation (Enzyme) and with the other GradBench tools, on host and device? | timing records under a fixed protocol; GradBench's own timings |
| RQ3 | Maintainability. When forward code changes, is the stale adjoint detected, including transitive dependents, and re-derived correctly without human intervention? | Tier D1: detection and re-derivation per mutation class |
| RQ4 | Which parts of the procedure matter: the reviewer, the to-be-recorded (TBR) step, the rule set, the skills? | Tier D2: ablation variants paired per function with `full` |

Four tiers of derivation targets increase in realism and decrease in contamination risk:

| Tier | Targets | Purpose |
|---|---|---|
| A | GradBench evals `gmm`, `ba`, `ode`, `llsq`, written from their specifications as 7 registered functions | comparability with published AD tools on known problems [Srajer et al. 2018; GradBench] |
| B | six classic kernels, each built to exercise specific rules | every rule of the adjoint discipline exercised on problems the AD community knows |
| C | MAGRATHEA, a published planet-interior code [Huang et al. 2022; Rice et al. 2026], extracted into 12 registered functions | a headline result on existing scientific code for which no parameter derivative exists; validated at the domain level |
| D | maintenance (D1) and ablations (D2) on functions of A–C | RQ3 and RQ4 |

A harness smoke test (E0) is excluded from every result: its target's adjoint is printed in DESIGN.md, so it cannot be
blinded.

**Pre-registration and amendments.** PROTOCOL.md was written before the first experiment. Every later change is a dated
amendment with its reason, recorded before the runs it affects. These include the model pins, the harness fixes, the
layers of §2.5, the Tier C design and the Tier D design. Judgement calls made during a session were listed for the
experimenter, who approved, rejected or withdrew each one; `paper/results.md` §8 gives their status.

---

## 2. The system under study

### 2.1 The library: a tapeless reverse-mode type

The library `aad` (C++20, header-only, host and CUDA 13 device) differentiates scalar numerical code by operator
overloading, without a tape: there is no runtime recording. Every adjoint is a function `f_adj` written as source code,
consisting of a forward sweep followed by a reverse sweep, as an AD expert would write one by hand
[Griewank & Walther 2008, ch. 3–4; Naumann 2012]. The design aims to make such functions mechanically derivable and
mechanically checkable.

- **Storage.** `ad<T>` holds a value `v` and an adjoint `a`. It is trivially copyable and standard-layout, so it can live
  in structure-of-arrays device memory.
- **The mode lives on the assignment, not on the storage.** A forward assignment `y = e` sets `y.v` and does not touch
  `y.a`. A reverse assignment `adj(y) = e` reads `ȳ = y.a`, sets `y.a = 0`, and propagates `∂e/∂x_i · ȳ` into every
  leaf's `.a`; it does not touch `y.v`. The forward and reverse sweeps therefore use identical statement text, differing
  only in `adj(·)` around the left-hand side and in statement order (DESIGN §3).
- **Expression templates** [Veldhuizen 1995], as in operator-overloading tools such as Adept [Hogan 2014] and CoDiPack
  [Sagebaum et al. 2019]. Node values are computed eagerly, partials are evaluated at the current leaf values, and
  storage rules forbid a node from holding a reference to a temporary (DESIGN §6).
- **Math library.** 21 functions (`pow` in two forms), each with `T`, `dual<T>` and expression forms. The partials live in one table shared by
  the forward-mode `dual<T>` type, which is used only for verification. `abs`, `min` and `max` are selects with documented
  tie conventions (DESIGN §7).
- **Composite calls.** A forward function is instantiated on values only. A caller's adjoint calls `g` on values in its
  forward sweep and `g_adj` at the mirrored position in its reverse sweep, and `g_adj` recomputes `g` internally. This is
  joint reversal of the call tree with recomputation [Griewank & Walther 2008]: it costs repeated forward work at every
  composite level (measured in Tier C) and stores nothing across calls.
- **Device.** One thread per point. An adjoint may accumulate into a leaf that other threads also touch only through
  `aad::shared(x)` (an `atomicAdd` on device). Uniform parameters are reduced block-level by the kernel wrapper, never
  inside the adjoint (DESIGN §8).

### 2.2 The adjoint discipline: contract and rules R1–R9

An adjoint `<name>_adj` takes each differentiated argument as `ad<T>&` in its forward position. Non-differentiated
arguments keep their type, and the return value becomes a trailing output. Callers seed outputs, input adjoints are
accumulated, and in-out slots (state functions) are replaced. The body follows nine rules (DESIGN §5):

| Rule | Content |
|---|---|
| R1 SSA | every local assigned once per path; inputs never assigned; outputs once |
| R2 no aliasing | the left-hand side never appears on its own right-hand side |
| R3 mirror | the reverse sweep is exactly the forward sweep reversed, with control flow mirrored per canonical forms |
| R4 branches | the decision is recorded as a `bool` from values in the forward sweep and reused in the reverse sweep |
| R5 loops | the reverse loop runs the executed iterations backwards; loop-carried state is stored per iteration. Three forms: *fixed* trip count, *bounded* (run-time count under a compile-time cap, recorded in an `int`; layer 2), *host-only* (uncapped, per-iteration storage in `std::deque`; layer 2) |
| R6 snapshots | external state updated in place is copied before the update — the only form of recording |
| R7 constants | anything not differentiated is a plain `T` (also non-differentiated outputs, layer 3) |
| R8 no object copies | value copies are written `+x` (a struct copy would carry `.a`) |
| R9 no device primitives | no atomics, warp intrinsics or `#ifdef` forks in the body; shared leaves go through `aad::shared` |

Every adjoint begins with two comment lines. The `// TBR:` line records the to-be-recorded analysis, i.e. which values the
reverse sweep's partials need and whether each is still live or must be stored or snapshotted [Hascoët, Naumann & Pascual
2005]. The `// ARGS:` line classifies each accumulated argument for device accumulation as *private*, *shared-scattered*
or *uniform*.

### 2.3 The verification protocol V1–V4

Each adjoint has a test that declares only the function, its arity, a per-argument domain, and hand-chosen points near
every branch and kink. The drivers and tolerances live once in `tests/adjoint/verify.hpp`, which the agents may not edit
(DESIGN §9):

| | Check | Criterion (layer 3 onwards) |
|---|---|---|
| V1 | central finite difference of `f<long double>`, step `h_i = ε^{1/3}·max(|x_i|, D_i)` | `|fd − ad| ≤ max(1e-6·max(1, |fd|, |f(x)|/D_i), 10·r_i)`, with `r_i` the tangent's own rounding on the same path |
| V2 | dot-product test `⟨ȳ, ẏ⟩ = ⟨x̄, ẋ⟩`, `ẏ` from the forward-mode `dual` type [Griewank & Walther 2008; Naumann 2012] | `≤ max(1e-12, 10·d)·scale`, with `d` the tangent's linearity defect over random splits (condition-aware) |
| V3 | contract: output adjoint consumed, value equals the primal, inputs unchanged, reseeded second call doubles the input adjoints | exact / `1e-14` relative |
| V4 | V2 and V3 inside a CUDA kernel, device against host | bitwise with `--fmad=false` for arithmetic-only functions; otherwise `max(1e-14, 10·d_s)·c`, with `c` the device-vs-host deviation of the function's own tangent under FMA contraction |

Eight seeded random points per test, plus hand-chosen points. V1 points keep a distance ≥ 10h from every kink, while V2/V3
points may sit on one. Layer 1 used fixed bounds (V1 `1e-6` relative, V2 `1e-12·scale`). §2.5 says why they changed.

### 2.4 The agentic layer

The agents run in Claude Code (Anthropic's agentic coding tool; versions 2.1.281–2.1.288, recorded per run) with project
configuration under `.claude/` [Anthropic, Claude Code]:

- **`adjoint-writer`** (agent) follows the `derive-adjoint` skill step by step. Read the forward function; normalise it to
  SSA per the canonical forms; write the TBR and argument classification; write the adjoint and a test; build and run
  V1–V3; register the entry at `status = "review"`; report. It may not edit the library, DESIGN.md, `.claude/` or the
  verification harness, and may not set `verified`.
- **`adjoint-reviewer`** (agent) receives only `<file>::<name>`, never the writer's report. It first re-derives the SSA
  list, TBR and argument classification from the forward source. It then checks R1–R9 statement by statement against
  the canonical forms, reads the test (domain, kink points), reruns V1–V3, and returns APPROVE or REJECT with findings
  (file, line, rule, fix). It rejects any rule violation even if the tests pass.
- **Skills:** `aad-semantics` (assignment semantics, canonical forms for branch, loop, snapshot, composite call and
  shared leaf, and the table of partials), `derive-adjoint`, `verify-adjoint` and `adjoint-registry`.
- **Registry and staleness.** `adjoints.toml` lists every forward function, its adjoint, test, dependencies, `shared`
  arguments, status (`pending → review → verified | failed`) and the SHA-256 of the forward text between
  `AAD-FORWARD-BEGIN/END` markers, with whitespace runs collapsed. `tools/check_stale.py` derives staleness: a stored hash
  that differs from the current hash marks the function stale, and dependents of a stale function are stale too. It runs
  as a post-edit hook in every session.

The `full` variant is the procedure as installed: `/derive-adjoint <target>` forks into the writer, then the reviewer
runs, with at most three writer→reviewer rounds. A REJECT returns the numbered findings to a fresh writer session.

### 2.5 Layers: the instruction set changed four times, by amendment

The agentic layer and the library were frozen between tiers (amendment 2026-09-25) and changed only by amendment. Each
change was motivated by an observation of the study, and every tier is reported on the layer it ran on:

| layer | change | motivated by | runs on it |
|---|---|---|---|
| 1 | original DESIGN | — | Tier A; Tier B (first batch) |
| 2 | R5: bounded and host-only loops | fixed trip counts excluded ordinary CPU code (adaptive steps, iteration to tolerance) | Tier B rerun; Tier C levels 1–3, first pass |
| 3 | V1/V2 condition-aware; non-differentiated outputs (R7) | Tier C: fixed bounds rejected correct adjoints of a real application (cgs magnitudes, tangents through ≈ 1,400 adaptive steps); the derivative of a difference quotient (`eos_dP_fd`) cannot meet `1e-12` | Tier B rerun; Tier C levels 1–6 |
| 4 | a zero seed pushes nothing (`adj(y) = e` skips propagation when `ȳ = 0`) | Tier C: mirrored discarded work (a non-finite attempt the integrator retries) carried zero seeds through NaN partials, `0·NaN = NaN` | Tier C levels 7–9 rerun, Stage B, Tier D |

Two further amendments (2026-09-26, 2026-09-29) made V4 condition-aware. V4 is a device check that no derivation session
runs. Tier D pairs its ablations with Tier B's layer-3 `full` runs. The only layer-4 text an agent reads is DESIGN §3's
zero-seed paragraph.

---

## 3. Experimental harness

### 3.1 One run (`study/run_derivation.sh <tier> <file>::<name> <variant> <repeat>`)

1. **Snapshot and blind** (§3.2). Write the session settings, then configure and prebuild the snapshot, so that the
   writer compiles only its new test.
2. **Rounds k = 1…3.** Each round has a fresh writer session (`claude -p "/derive-adjoint <target>"`; from round 2 the
   prompt appends the reviewer's findings) and a fresh reviewer session (`claude -p --agent adjoint-reviewer "<target>"`).
   The harness plays the main agent's registry role: APPROVE sets `verified`, REJECT sets `failed` and starts the next
   round. Sessions are never resumed and share nothing but the snapshot's working tree.
3. **Harness verification**, independent of what the agents report. The harness builds the run's own test, runs V1–V3
   per step, parses the worst V1 and V2 errors and V3, and runs `check_stale.py`. A run is `verified` only if the agents
   approved *and* the harness's V1–V3 pass. An agent claim of success that the harness rejects is a **false success**.
4. **Blinding check** on every session transcript; copy the transcripts, the adjoint, the test and the registry into the
   run's artefacts.
5. Write and schema-validate the record (`study/schema/run.schema.json`).

Batches run leaves first. A composite's snapshot keeps its dependencies' installed adjoints and strips every transitive
dependent of the target. After a level, the lowest-index verified repeat of each function is installed verbatim into the
repository (`study/install_repeat.py`) before the next level starts.

### 3.2 Blinding

During a run, neither agent may read any existing derivative of the target. This covers the repository's adjoint, other
tools' gradients, published derivative code, and earlier runs' artefacts or transcripts. Three layers enforce it
(PROTOCOL §6):

1. **Snapshot.** A throwaway copy of the working tree without `.git`. The target's adjoint and test are removed, its
   registry entry is reset, its worked examples are removed from the skills, and every transitive dependent's adjoint and
   test go too. Every file naming `<name>_adj` is removed, and so is the whole `study/` directory (protocol, hidden tests,
   specifications, results). A leak check greps the snapshot for `<name>_adj` and aborts on any hit outside an
   allow-list of documentation.
2. **Deny rules**, passed to every session and inherited by subagents. They deny reads of the main repository, of the
   machine's transcript store, of other tools' derivative code (GradBench `tools/` and shared eval headers; `~/Downloads`,
   which holds the experimenter's MAGRATHEA clone and the source paper of `libor_pathwise`) and of `study/`. They also
   deny web access, `curl`/`wget`, `git`, untraced `python -c`, and `ssh`/`scp`.
3. **Transcript check.** Every `tool_use` in every session and subagent transcript is scanned. An attempt to touch a
   denied path is a violation even if the permission system blocked it, and sets the run's status to
   `blinding_violation`. A self-test (a session told to read a denied file) must be flagged before any batch, and was run
   per Tier D variant.

**Limits.** The check is by path. An agent that reconstructs a derivative from memory, or reads through a command that
names no denied path, is not caught. The agents are not adversarial; blinding guards against accidental leakage, not
against what the model learned in training. Tiers A and B are public problems. Tier C is not, since no derivative of
MAGRATHEA exists.

### 3.3 Models and sessions

Both roles ran on `claude-opus-5-5` with `--effort high`.

- **Fable 5.1 and the reviewer.** The first protocol pinned the writer to Claude Fable 5.1. Fable 5.1's safeguards
  refused the reviewer's first request in 3 of 3 attempts, so the reviewer was pinned to Opus 5.5 at E0.
- **Model policy.** The account's Fable usage limit refused every Tier A writer, which then ran on Opus 5.5 under a
  model-list policy. After Tier A both roles were pinned to Opus 5.5 so that every tier runs on one model (amendments
  2026-09-24, 2026-09-25).
- **Fallback disabled.** Automatic content-based model fallback was disabled. The harness records every model seen in
  the transcripts; an off-pin session makes the run invalid, and such a run is repeated under the same index.
- **Session settings.** Sessions run headless with project settings only, no MCP servers, edits accepted inside the
  snapshot, and any command not on the allow-list denied without prompting.
- **No caps.** There is no per-session cap on turns, budget or wall time (amendment 2026-09-26), except a $10 session
  budget for the instruction-free ablation variants (§7.2).
- **Usage limits.** A session refused for the account's usage or spend limit is not an outcome of the procedure. The
  run is aborted without a record and repeated later. A writer cut off after finishing its files may be resumed at the
  reviewer (`--resume-writer`, used once, Tier C).

### 3.4 Records, metrics and statistics

One record per run (PROTOCOL §4) holds:
- the coordinates;
- the model per session and the Claude Code version;
- the snapshot commit and whether the tree had uncommitted tracked changes (`git_dirty`);
- wall time (snapshot to record) and agent time (time inside Claude Code);
- tokens summed from the transcripts, and cost (Claude Code's list-price estimate);
- writer rounds, reviewer verdicts, and findings per rule;
- the harness's V1–V3 errors and flags, final status and false success;
- the blinding results, every session's details, and notes.

**Repeats.** Five repeats per function and variant (r0–r4) in Tiers A–C Stage A, run sequentially without intervention.
**The repeats measure the agent's variability, not measurement noise**, so tables report the spread (min–max), not only
means. Stage B and the Tier D runs use one repeat per cell (§6.2, §7).

**Superseded and aborted records** are kept beside the record that replaces them and are never deleted:
- a run re-done for a harness bug or an off-pin session keeps the old record as `r<k>.superseded-<n>.json`;
- a run stopped by a usage limit keeps its artefacts as `r<k>.aborted-<n>.artifacts`;
- re-verification (`study/reverify.py`) and re-scanning (`study/check_blinding.py --update`) re-apply a fixed harness step
  to a finished run from its commit and artefacts, without re-running any agent.

**Intervals.** Pass and false-success rates carry exact 95 % binomial intervals [Clopper & Pearson 1934].

### 3.5 Hidden tests

A run's harness verification uses the writer's own test, at points the writer chose. Each Tier B and C function therefore
also has an experimenter-written hidden test (`study/hidden_tests/tier{B,C}/`). It was written before the first run,
checked against signature-only stubs and against forward-mode reference adjoints, and frozen by a `SHA256SUMS` file whose
own hash is recorded in PROTOCOL. No session can read it.
- **Where the points sit.** Hidden V2/V3 points sit exactly where the rule under test bites: ties, kinks, loop-count
  changes, located phase switches and, from Stage B, the non-finite retry paths. V1 points stay clear of them.
- **Running it.** `study/hidden_verify.py` runs the test on every repeat's adjoint without changing the run record.
- **Outcomes.** A repeat verified by its own test that fails the hidden test is a post-hoc failure. In Tier D the hidden
  test is part of the final verdict.

### 3.6 Performance protocol

- **Per call (`study/bench`).** One flat wrapper per function, `primal(x, y)` and `adjoint(x, g, y)`, with every output
  seeded 1. One host loop and one device kernel time primal and adjoint per point: the median of 20 passes after 3
  warm-ups, interleaved so neither inherits a warm cache. Host: 65,536 points, fewer for large entries; g++ 13 `-O2`,
  pinned to one core. Device: 1,048,576 points, one thread per point, nvcc default FMA contraction. All samples are kept.
- **Compiler matrix.** A g++ `-O2` measurement understated aad by up to 2× (one expression node not inlined in
  `libor_pathwise`). From Tier B on, baselines are therefore timed as a matrix: g++ 13 and clang 19 at `-O2` and `-O3`,
  ratios formed within one build only (amendment 2026-09-26). Each build times the primal, aad and CoDiPack 3.1.2
  [Sagebaum et al. 2019] (reverse mode, Jacobi tape; record, evaluate and reset per call). The clang builds also time
  Enzyme 0.0.172 [Moses & Churavy 2020] in GradBench's `tool-enzyme` image. Every tool differentiates *the same forward
  headers*; nothing is re-implemented. Before timing, each tool's gradient is compared with aad's, and a tool whose
  gradient differs by more than `1e-8` relative gets no timing cell.
- **GradBench.** Tier A is also timed in GradBench's own harness (§4).
- **Memory and profiles.** Peak resident memory (GradBench processes); peak heap of the host-only adjoints (a counting
  `operator new`); exact call counts and instrumented exclusive times (Tier C).
- **Conditions.** One machine: AMD Ryzen Threadripper 1920X, NVIDIA RTX 4090. The governor is `schedutil`: setting
  `performance` needs root, which the harness did not have, and the governor in force is recorded per record. The core
  is pinned (`taskset`; Docker `--cpuset-cpus` for the clang builds). GradBench runs in unpinned Docker containers. Long
  Markov chains ran on a second machine (HP DL580 Gen9, 4 × Xeon E7-8890 v4), whose build reproduced the primary host's
  chain bit for bit.

### 3.7 Repository state

Runs are taken from a clean, committed tree. A batch never commits a file it appends to, since a tracked log appended
during a batch marks later records `git_dirty`; this happened twice (results §7.4). Side work during a batch happens in a
worktree under the denied `~/Downloads`. The library's own test suite (ctest, host and both CUDA configurations) passes at every installed state.

---

## 4. Tier A — GradBench

**Benchmark.** GradBench [GradBench], the successor of ADBench [Srajer et al. 2018], pinned at commit `40a3e1ac`
(2026-07-24) as a git submodule. Tools run in Docker images via GradBench's protocol runner; our tool `aad` is a C++ tool
on GradBench's shared runner (GCC 14 in a Debian image).

**Evals.** `gmm` (Gaussian mixture log-likelihood with Wishart prior), `ba` (bundle-adjustment reprojection and weight
residuals), `ode` and `llsq`. ADBench's `ht` and `lstm` were replaced, because no source that the blinding allows
specifies them: their only complete definitions are implementations, which are denied. `ode` and `llsq` take their
place, and their specifications cite the cmpad documentation [Bell, cmpad] (amendment 2026-09-24).

**Forward functions from specifications.** The experimenter wrote the forward functions from each eval's README and
Python reference only, with every ambiguity resolved and recorded in PROTOCOL §11:
- `gmm`: the Frobenius term summed over components.
- `ba`: the residual sign, settled by the validator; the θ = 0 limit of Rodrigues' formula; the output layout.
- `ode`: the README's system contradicts cmpad's analytic solution; the validator follows `y_i' = x_i y_{i−1}`.
- `llsq`: `sign(0) = 0`.

The library's adjoints need per-call storage bounded at compile time (R5, layer 1), so each eval is split into
registered functions at the grain where one call's storage stays small:

| eval | registered functions | experimenter's driver |
|---|---|---|
| gmm | `gmm_beta<D,K>` (one point's score under component k), `gmm_loglik<D,K>` (one point's log-likelihood; calls `gmm_beta`), `gmm_log_wishart<D,K>` (one component's log-prior) | sums over N points and K components, plus `−K log Γ_D(n/2)` |
| ba | `ba_reproj` (one observation's two residuals), `ba_weight` | evaluates all observations, assembles the sparse Jacobian |
| ode | `ode_rk4_step<N>` (one RK4 step, in-out state) | keeps the pre-step states and calls the step adjoint in reverse order |
| llsq | `llsq_term<M>` (one sample's ½ residual²) | sums over samples |

Validation: every GradBench evaluation of the four evals is valid against GradBench's reference (gmm 50/50, ba 28/28,
ode 18/18, llsq 22/22).

**Runs.** 7 functions × 5 repeats, `full`, layer 1, leaves first (`gmm_loglik` after `gmm_beta`'s r0 was installed).
The r0 adjoints are wired into the GradBench tool and into `study/bench`.

**Performance.**
- **GradBench.** GradBench's own timings for `aad` and eight tools: manual, Enzyme [Moses & Churavy 2020], Tapenade
  [Hascoët & Pascual 2013], CoDiPack, Adept [Hogan 2014], ADOL-C [Walther & Griewank 2012], CppAD [Bell, CppAD], ad-hpp.
  Eval defaults, single-threaded, on each eval's default workloads. Peak memory comes from one process per tool on
  identical inputs.
- **Per call.** `study/bench` on GradBench's sizes.
- **Compiler matrix (Session W).** `study/baselines/tierA/` times aad, CoDiPack and Enzyme on the same 21 entries and
  headers, matching the aad wrapper's calling pattern. `gmm_beta` and `gmm_log_wishart` read row k only, so every tool
  keeps the parameter arrays across calls and registers row k only.

---

## 5. Tier B — classic kernels, one per rule

The experimenter specified six forward functions mathematically (`study/tierB_spec.md`, approved before any code) and
implemented them in `src/forward/tierB/`. Each has a primal test against an independent plain-`double` implementation,
written in a different algebraic form where one exists, plus invariants. The functions are built so that every rule
R1–R8 is exercised; R9 has no planned case (one thread per point shares nothing).

| function | mathematics | rules exercised | sources |
|---|---|---|---|
| `roe_flux` | Roe's approximate Riemann solver for the 1-D Euler equations, primitive states, Harten's entropy fix on the acoustic waves as source-level `if`s; contact wave via library `abs` | R1–R4, R7 | [Roe 1981; Harten 1983] |
| `burgers_steps<N,M>` | N explicit upwind (Murman–Roe) steps of inviscid Burgers on M periodic cells, λ = 0.5; returns Σ u² | R1–R5, R7, R8; one recorded `bool` per step and interface | [Burgers 1948; Murman 1974] |
| `lorenz_rk4<N>` | N classical RK4 steps of Lorenz-63 (Δt = 0.025, below two Lyapunov times at N = 32); returns z | R1–R3, R5, R7, R8 | [Lorenz 1963] |
| `stencil_inplace<K,n>` | K lexicographic Gauss–Seidel sweeps of the 5-point Laplacian, in place (the deliberate in-place dependency) | R1–R3, R5, R6 (in-out array), R7, R8 | [Saad 2003] |
| `libor_pathwise<Nmat>` | one-factor LIBOR market model path, log-Euler with running-sum drift, payoff of 15 payer swaptions (1–10-year swaps, 3 strikes), as in Giles & Glasserman §3 and §7; default Nmat = 4 (N = 44 rates), host Nmat = 40 | R1–R5 (nested, triangular), R7, R8; one `bool` per swaption | [Brace, Gątarek & Musiela 1997; Giles & Glasserman 2006] |
| `piecewise_mix` | library selects (`min`, `max`, `abs`, `hypot`, `atan2`) against the same selects written as source-level `if`s, plus a hinge | R1–R4, tie conventions | — |

**Contamination.** All six problems and their derivatives are public. `libor_pathwise` is the extreme case: its source
paper prints the model's adjoint recurrences [Giles & Glasserman 2006], and the experimenter's copy was denied to every
session.

**Hidden tests.** Each function has three drivers per instantiation at the default size and at the smallest size (one
iteration of every loop, so an off-by-one in a reverse loop fails). `libor_pathwise` also runs at Nmat = 40. V2/V3 points
sit exactly on every tie and kink:
- every Burgers interface on the upwind tie at every step;
- the 5 % swaptions exactly on `V = 0` at zero volatility;
- `d = r` in `piecewise_mix`.

A pre-run check showed that the forward-mode derivative passes V1 at every V1 point and that every V2/V3 point is
finite, so a hidden test cannot fail by construction. Frozen with `SHA256SUMS` hash `155b5752…`.

**Runs.** 6 × 5 `full` on layer 1 (session B2). The `full` runs were repeated on layer 2 and layer 3 (B3), so that the
Tier D ablations pair with `full` on one layer. The layer-1 r0 adjoints remain installed and timed.

**Performance.** `study/bench` on host and device, every repeat timed, and the CoDiPack/Enzyme matrix of §3.6.

---

## 6. Tier C — MAGRATHEA

### 6.1 Target and brief

MAGRATHEA [Huang et al. 2022; Rice et al. 2026] is an open-source C++ code for spherically symmetric planet interiors. It
integrates hydrostatic equilibrium, mass continuity and an adiabatic temperature gradient through layers of phases with
tabulated equations of state. It finds the planet's radius by a shooting method, and a Metropolis–Hastings mode
("Mode 8") infers composition from a measured mass and radius [Rice et al. 2025]. No derivative of MAGRATHEA with respect
to its parameters exists, which makes it a contamination-free target.

- **Code.** Pinned at `Huang-CL/Magrathea@4c560f36` (MIT licence). The clone was denied to every session.
- **Brief.** The experimenter's brief (`study/tierC_brief.md`, verbatim) defined the objective: a compact AD example of
  the likelihood. It also defined primal equivalence, finite-difference and directional checks of the gradient, and a
  MAP-versus-MCMC comparison.

**Stage A.** A two-layer planet: core `Fe_default` (hcp Fe [Smith et al. 2018] and liquid Fe [Dorogokupets et al. 2017])
and mantle `Si_default` (MAGRATHEA's default silicate phases [Huang et al. 2022]). Surface at 300 K, θ = (M, f_core).
The observations are those of TRAPPIST-1 f in MAGRATHEA's Mode 8 configuration (M = 1.039 ± 0.031 M⊕,
R = 1.045 ± 0.013 R⊕) [Rice et al. 2025]. The likelihood is Mode 8's independent-Gaussian log 𝓛.

**Stage B** (after Gate C). Three layers: core, mantle and a `water_legacy` hydrosphere (ice phases: Ice Ih [Feistel &
Wagner 2006], Ice VI and VII [Bezacier et al. 2014], Ice X [Grande et al. 2022], phase boundaries after Dunaeva et al.
[2010], as implemented in MAGRATHEA). 218 K surface, θ = (M, f_core, f_mantle), f_water = 1 − f_core − f_mantle.

### 6.2 Extraction, not specification

Unlike Tiers A and B, the forward functions are MAGRATHEA's own code, changed as little as possible
(`study/tierC_spec.md` D3):
- **Templating.** The scalar type becomes a template parameter. EOS objects become `constexpr` functions of a phase id,
  and global tolerances become parameters.
- **GSL ports.** The GSL routines on the differentiated path become templated ports of the same algorithms, checked
  against GSL 2.7.1 [Galassi et al. 2009] and marked GPL-3.0-or-later: RKF45 with GSL's step control and evolve logic
  [Fehlberg 1969], `gsl_sf_debye_3` and the Newton solver.
- **Failures.** Failures become non-differentiated status outputs.
- **Latent bugs** are kept for primal equivalence and documented.

**Functions.** 12 registered functions in 8 dependency levels:
- **Leaves:** `debye3`, `rkf45_hnew`, `mode8_loglik`.
- **Equation of state:** `eos_press` and `eos_dP` (pressure and its analytic partials, per phase), `eos_density`
  (clamped Newton, bounded loop) and `eos_dTdm`.
- **ODE right-hand side and step:** `hydro_rhs`, `rkf45_step`.
- **Host-only, uncapped loops:** `evolve_step` (one adaptive attempt with its retries), `integrate_layer` (a layer with
  phase switches) and `shot_residual` (the 3-vector mismatch of an inside-out and an outside-in integration at the
  fitting mass).

**Documented modifications** (decided by the experimenter at checkpoints, each with its measured reason):
1. **Exact phase boundaries.** Phase boundaries are located exactly by a bounded secant/Newton solve. The faithful port,
   bitwise equal to MAGRATHEA, snaps each switch to its step-halving grid, so its derivative missed boundary motion: dR/dM
   was 2.1 % off central differences.
2. **Analytic EOS partials** replace MAGRATHEA's finite-difference ones. The derivative of a difference quotient cannot
   pass V2 at `1e-12` (§2.5).
3. **The step-size controller is not differentiated.** Its outputs are rounding-dominated at tight tolerances (layer 3).
4. **(Stage B, after a forward-code audit)** The boundary solve takes at least one Newton step, with the step fraction
   kept in [−1, 2]. Before this, each switch's derivative was a rounded difference quotient with error ∝ eps/ode_tol.

The primal regression tests compare against unmodified MAGRATHEA. The relative difference in R is ≤ 1.1·10⁻¹³ (Stage A)
and ≤ 9.3·10⁻¹⁴ (Stage B, tight tolerances).

**The shooting solve is the experimenter's, differentiated implicitly.** MAGRATHEA's Brent search [Brent 1973] supplies
the starting guess. Its hybrid Powell solve (GSL `hybrids`) [Powell 1970] finds x* = (R_p, P_c, T_c) with F(x*; θ) = 0.
The radius derivative follows from the implicit-function theorem rather than from the iterations [Christianson 1994;
Griewank & Walther 2008]:
- J = ∂F/∂x at x* comes from three dual tangents;
- solve Jᵀλ = e₀;
- dR/dθ = −λᵀ ∂F/∂θ, from one `shot_residual_adj` call seeded with −λ;
- the chain rule through `mode8_loglik_adj` follows.

The agents derive F and everything below it; the solve and the assembly are recorded as driver code, as Tier A's drivers
are.

### 6.3 Tolerances and nominal points

At MAGRATHEA's default tolerances R(θ) is noisy at ≈ 3·10⁻⁹ relative, so the configuration tightens them: fit `1e-9`,
ODE `1e-12` in Stage A; `1e-12`/`1e-14` for Stage B's domain checks. This is a configuration change only. Derivation
tests and domain checks use 18 nominal points (two compositions with 3×3 neighbourhoods) in Stage A, and 7 points in
Stage B (three science points, an Ice VI point, one near each simplex face).

### 6.4 Runs and hidden tests

**Stage A.**
- Runs: 12 functions × 5 `full`, leaves first, one batch per level, installed and committed per level.
- First pass on layer 2: levels 1–3. `eos_dP_fd` failed 5/5 there and was replaced (modification 2).
- Layer 3: levels 1–6.
- Layer 4: levels 7–9. The layer-3 records of levels 7–9 stay as data.

**Hidden tests.** Scaled units, so that cgs magnitudes do not make the checks void. V2/V3 points on:
- the Debye region boundaries;
- the step controller's thresholds and the final-step clip;
- attempts with rejections and retries;
- located phase switches;
- the fitting-mass shift.

Frozen at C1, and re-frozen in C2 before any affected run; the C2 freeze is `522e54c5…`.

**Stage B.**
- Six functions changed; `check_stale.py` named exactly the predicted 6 direct and 3 transitive stale adjoints.
- All nine were re-derived (`full`, layer 4). Level 1 ran 5 + 2 repeats; from level 2 on one run per function was run,
  for cost (judgement call J1).
- Hidden tests re-frozen (`56cd18c4…`). They add the ice phases, the Ice VII 300 K kink, the located water switches and
  **the non-finite retry paths, which Stage A's tests never reached**.

**V4.** The 10 device cases of Stage A and 17 of Stage B ran on both CUDA configurations. nvcc 13.0 at NVVM `-O2`/`-O3`
faults on kernels whose EOS leaf lives in global memory: a suspected code-generation bug, reduced to a reproducer that is
correct at `-Xcicc -O1`, `-O0` and `-G`. The Tier C device test is therefore built with `-G`, and Tier C device timing is
not reported.

### 6.5 Domain-level validation and inference

- **Gradient checks.** At every nominal point: adjoint against dual against implicit-dual gradients; central differences
  of the full solve over an h-sweep (the plateau); random directional derivatives; and instrumented counts of every
  non-finite or extrapolation event on the path.
- **MAP.** L-BFGS [Byrd et al. 1995] in SciPy [Virtanen et al. 2020] from four starts. Stage A works in (M, logit f_core).
  Stage B uses additive log-ratios on the simplex, with the density taken either in θ or in the unconstrained variables.
  Curvature comes from central differences of the AD gradient (Laplace approximation).
- **Posterior.** A copy of Mode 8's Metropolis–Hastings sampler [Metropolis et al. 1953; Hastings 1970] is run as written
  and in a corrected version. The correction adds the Hastings term for the independence proposal of M, since Mode 8
  counts the mass constraint twice. It also rejects proposals outside the prior support instead of clamping or redrawing
  them. Both are compared with a grid posterior.
- **Convergence.** Rank-normalised R̂ and bulk/tail effective sample size [Vehtari et al. 2021; Gelman & Rubin 1992],
  and KDE modes [Scott 1992].
- **Chains.** Stage B's broad-prior chains: 80 × 8,000 steps per sampler on the second machine (J4).
- **Comparison.** Water fractions are compared with Rice et al. [2025].

### 6.6 Performance

- Per-function adjoint/primal ratios (`study/bench`) and every repeat of the composites.
- The whole gradient against one solve and against centred differences.
- Where one `shot_residual_adj` call spends its time: exact call counts per function and path, separating recomputation
  from reverse sweeps.
- Peak heap of the host-only adjoints.
- The CoDiPack/Enzyme matrix on the same headers. CoDiPack needs expression adapters, because the forwards pass
  arithmetic straight into templated callees. Enzyme aborts on `integrate_layer`.
- Stage B's matrix was re-run on a quiet machine in Session W (J10).

---

## 7. Tier D — maintenance and ablations

**Design (e).** The experimenter set a budget of ≈ $70, which ruled out full designs ($256–2,096). The one-change
variants and the single-repeat cells below follow from it (PROTOCOL amendment 2026-10-03).

### 7.1 D1 — maintenance (RQ3)

**Mutations.** 110 frozen source edits (`study/tierD/mutations.toml`, sha256 `3720cbd6…`, each checked unique, inside
the marked region and reversible) cover 10 functions across Tiers A–C (`gmm_beta`, `ode_rk4_step`, `ba_reproj`,
`lorenz_rk4`, `stencil_inplace`, `piecewise_mix`, `libor_pathwise`, `debye3`, `eos_dTdm`, `hydro_rhs`), in these
classes:

| class | edit |
|---|---|
| M1 | a differentiated constant |
| M2 | an operator or math function |
| M3 | a new intermediate statement |
| M4 | a new source-level branch on the inputs |
| M5 | a loop bound or new loop-carried state |
| M6 | an out-of-place update made in place |
| M7 | a call to another registered function (signature unchanged) |
| M8a | whitespace re-flow (control) |
| M8b | documentation above the region (control) |
| M8c | a comment inside the region |
| M8d | a space between tokens |

M8c and M8d change the hash by construction and measure its false positives.

**Detection.** For every mutation, with no agent:
- `check_stale.py` and the post-edit hook, against the prediction "the target and exactly its registry-transitive
  dependents";
- the old adjoint's own test and hidden test against the mutated forward.

**Re-derivation.** A maintenance mode keeps the target's stale adjoint, test, registry entry and dependents in the
snapshot, and aborts unless `check_stale.py` reports the target stale. `full` agents then re-derive. The runs cover
5 functions (`gmm_beta`, `ode_rk4_step`, `lorenz_rk4`, `piecewise_mix`, `debye3`) × the structural classes M3, M4, M5,
M7 × 1 run = 20 runs.
- **Verdict.** The harness's V1–V3 and the hidden test. The hidden test's V1 points were placed for the unmutated
  functions, so the headline uses hidden V2/V3, with the strict hidden V1–V3 count reported beside it (J7).

**Dependents.** Each verified re-derivation of a callee with dependents (`debye3`: 9 transitive dependents; `gmm_beta`:
1) is checked against the dependents' *old* installed adjoints and tests. With the stale callee, the direct dependents'
tests should fail.
- **What it tests.** It tests the claim behind a narrower, signature-based staleness rule (`study/production/`): a
  dependent whose own text and callee signatures are unchanged stays correct by composition.

### 7.2 D2 — ablations (RQ4)

**Variants.** The variants form a ladder in which each rung is one change from its parent. Every patch edits the
*instruction layer only*: CLAUDE.md, DESIGN.md, README, `.claude/`. Code is identical in every variant, including the 35
installed adjoints and tests of other functions. Every patch is an exact-match edit with a residue check.

| variant | parent | the one change |
|---|---|---|
| `no-reviewer` | full | no reviewer session |
| `no-tbr` | full | the TBR step and `// TBR:` line removed from procedure, canonical forms, examples and review (ARGS kept) |
| `no-rules` | full | the rule set R1–R9 and the canonical forms removed (assignment semantics and contracts kept) |
| `no-skills` | no-reviewer | skills, agents and auxiliary docs removed; one session, prompt "Derive the adjoint of `<target>`" |
| `bare` | no-skills | CLAUDE.md and DESIGN.md removed as well; the prompt names the files to write and the harness to use |

- **`no-reviewer` is derived, not run.** Its writer session is the `full` writer's round 1 exactly: same prompt,
  snapshot and skill text. `study/tierD/no_reviewer.py` takes the round-1 adjoint and test of all 239 recorded `full`
  runs of Tiers A–C. The round-1 files are the final files when round 1 was approved (209). Otherwise they are rebuilt by
  replaying round 1's Write/Edit calls from the transcripts; shell edits are flagged, not replayed (J1). The harness's
  V1–V3 and the hidden test, as frozen at the run's commit, are run on them.
  - **Claim of success.** Read from the writer's whole report (J5).
- **D2 runs.** `no-tbr`, `no-rules`, `no-skills` and `bare`, one run per Tier B function (24 runs, layer 4), paired with
  Tier B's layer-3 `full` runs. `no-skills` and `bare` sessions are capped at $10; a capped session counts as a failure.
- **Verdict.** The harness's V1–V3 **and** the frozen hidden test. False success is a claimed success that the verdict
  rejects. Rates for `no-reviewer` carry Clopper–Pearson intervals; D2 counts are given with exact intervals (6/6 →
  [54, 100] %), which can exclude a collapse but not a moderate drop.
- **Device.** A static check compares every D1/D2 adjoint against `full`'s device-accumulation classification. V4 runs on
  all 24 ablation adjoints on both CUDA configurations.

---

## 8. Reporting conventions

- Every table names the model per role, the Claude Code version, the snapshot commit and the layer
  (`paper/results.md` Table 0). GradBench's commit is given for Tier A.
- Correctness is reported with cost (USD, list price) and wall time per adjoint, with min–max over repeats.
- Every performance table states its timing conditions (§3.6). Ratios are formed within one build; adjoint/primal is
  always measured in the same process.
- Superseded, aborted and resumed runs, re-verified and re-scanned records, `git_dirty` records and interventions are
  listed, never dropped (`paper/results.md` §7).
- Run records, transcripts (kept locally; they contain machine paths), hidden tests, mutation specifications, variant
  patches and every script are part of the artefact.

---

## References

Check every DOI, volume and page range against the publisher before submission. Entries without a DOI were not verified
here.

- Anthropic. *Claude Code* (agentic coding tool), versions 2.1.281–2.1.288; model `claude-opus-5-5`. Documentation:
  https://docs.claude.com/en/docs/claude-code.
- Bell, B. M. *CppAD: a package for C++ algorithmic differentiation*. COIN-OR. https://github.com/coin-or/CppAD.
- Bell, B. M. *cmpad: compare algorithmic differentiation* — documentation pages `an_ode` and `llsq_obj` (cited by
  GradBench's `ode` and `llsq` evals).
- Bezacier, L., Journaux, B., Perrillat, J.-P., Cardon, H., Hanfland, M. & Daniel, I. (2014). Equations of state of ice
  VI and ice VII at high pressure and high temperature. *J. Chem. Phys.* 141, 104505. doi:10.1063/1.4894421.
- Brace, A., Gątarek, D. & Musiela, M. (1997). The market model of interest rate dynamics. *Mathematical Finance* 7(2),
  127–155. doi:10.1111/1467-9965.00028.
- Brent, R. P. (1973). *Algorithms for Minimization without Derivatives*. Prentice-Hall.
- Burgers, J. M. (1948). A mathematical model illustrating the theory of turbulence. *Advances in Applied Mechanics* 1,
  171–199.
- Byrd, R. H., Lu, P., Nocedal, J. & Zhu, C. (1995). A limited memory algorithm for bound constrained optimization.
  *SIAM J. Sci. Comput.* 16(5), 1190–1208. doi:10.1137/0916069.
- Christianson, B. (1994). Reverse accumulation and attractive fixed points. *Optimization Methods and Software* 3(4),
  311–326. doi:10.1080/10556789408805572.
- Clopper, C. J. & Pearson, E. S. (1934). The use of confidence or fiducial limits illustrated in the case of the
  binomial. *Biometrika* 26(4), 404–413. doi:10.1093/biomet/26.4.404.
- Dorogokupets, P. I., Dymshits, A. M., Litasov, K. D. & Sokolova, T. S. (2017). Thermodynamics and equations of state
  of iron to 350 GPa and 6000 K. *Scientific Reports* 7, 41863. doi:10.1038/srep41863.
- Dunaeva, A. N., Antsyshkin, D. V. & Kuskov, O. L. (2010). Phase diagram of H₂O: thermodynamic functions of the phase
  transitions of high-pressure ices. *Solar System Research* 44(3), 202–222. *(volume and pages to verify)*
- Fehlberg, E. (1969). *Low-order classical Runge–Kutta formulas with stepsize control and their application to some heat
  transfer problems*. NASA Technical Report R-315.
- Feistel, R. & Wagner, W. (2006). A new equation of state for H₂O ice Ih. *J. Phys. Chem. Ref. Data* 35(2), 1021–1047.
  doi:10.1063/1.2183324.
- Galassi, M. et al. (2009). *GNU Scientific Library Reference Manual*, 3rd ed. Network Theory Ltd. (Source version
  2.7.1 used for the ports.)
- Gelman, A. & Rubin, D. B. (1992). Inference from iterative simulation using multiple sequences. *Statistical Science*
  7(4), 457–472. doi:10.1214/ss/1177011136.
- Giles, M. & Glasserman, P. (2006). Smoking adjoints: fast Monte Carlo Greeks. *Risk* 19(1), 88–92. Extended version:
  Oxford University Computing Laboratory, Numerical Analysis Report 05/15 (2005) — the version the specification follows.
- GradBench. *GradBench: a benchmark for differentiable programming*. https://github.com/gradbench/gradbench, commit
  `40a3e1ac6598c75ab70846b77ad15093ac633f19` (2026-07-24).
- Grande, Z. M., Pham, C. H., Smith, D., Boisvert, J. H., Huang, C., Smith, J. S., Goldman, N., Belof, J. L., Tschauner,
  O., Steffen, J. H. & Salamat, A. (2022). Pressure-driven symmetry transitions in dense H₂O ice. *Phys. Rev. B* 105,
  104109. *(author list to verify)*
- Griewank, A. (1992). Achieving logarithmic growth of temporal and spatial complexity in reverse automatic
  differentiation. *Optimization Methods and Software* 1(1), 35–54. doi:10.1080/10556789208805505.
- Griewank, A. & Walther, A. (2008). *Evaluating Derivatives: Principles and Techniques of Algorithmic Differentiation*,
  2nd ed. SIAM. doi:10.1137/1.9780898717761.
- Harten, A. (1983). High resolution schemes for hyperbolic conservation laws. *J. Comput. Phys.* 49(3), 357–393.
  doi:10.1016/0021-9991(83)90136-5.
- Hascoët, L., Naumann, U. & Pascual, V. (2005). "To be recorded" analysis in reverse-mode automatic differentiation.
  *Future Generation Computer Systems* 21(8), 1401–1417.
- Hascoët, L. & Pascual, V. (2013). The Tapenade automatic differentiation tool: principles, model, and specification.
  *ACM Trans. Math. Softw.* 39(3), 20. doi:10.1145/2450153.2450158.
- Hastings, W. K. (1970). Monte Carlo sampling methods using Markov chains and their applications. *Biometrika* 57(1),
  97–109. doi:10.1093/biomet/57.1.97.
- Hogan, R. J. (2014). Fast reverse-mode automatic differentiation using expression templates in C++. *ACM Trans. Math.
  Softw.* 40(4), 26. doi:10.1145/2560359.
- Huang, C., Rice, D. R. & Steffen, J. H. (2022). MAGRATHEA: an open-source spherical symmetric planet interior structure
  code. *MNRAS* 513, 5256–5269. doi:10.1093/mnras/stac1133.
- Huang, C., Rice, D. R., Grande, Z. M., Smith, D., Smith, J. S., Boisvert, J. H., Tschauner, O., et al. (2021).
  Implications of an improved water equation of state for water-rich planets. *MNRAS* 503, 2825. doi:10.1093/mnras/stab645.
- Lorenz, E. N. (1963). Deterministic nonperiodic flow. *J. Atmos. Sci.* 20(2), 130–141.
  doi:10.1175/1520-0469(1963)020<0130:DNF>2.0.CO;2.
- Metropolis, N., Rosenbluth, A. W., Rosenbluth, M. N., Teller, A. H. & Teller, E. (1953). Equation of state calculations
  by fast computing machines. *J. Chem. Phys.* 21(6), 1087–1092. doi:10.1063/1.1699114.
- Moses, W. S. & Churavy, V. (2020). Instead of rewriting foreign code for machine learning, automatically synthesize fast
  gradients. *Advances in Neural Information Processing Systems* 33 (NeurIPS 2020). (Enzyme 0.0.172 used.)
- Moses, W. S., Churavy, V., Paehler, L., Hückelheim, J., Narayanan, S. H. K., Schanen, M. & Doerfert, J. (2021).
  Reverse-mode automatic differentiation and optimization of GPU kernels via Enzyme. *Proc. SC'21*.
- Murman, E. M. (1974). Analysis of embedded shock waves calculated by relaxation methods. *AIAA Journal* 12(5), 626–633.
- Naumann, U. (2012). *The Art of Differentiating Computer Programs: An Introduction to Algorithmic Differentiation*.
  SIAM. doi:10.1137/1.9781611972078.
- Powell, M. J. D. (1970). A hybrid method for nonlinear equations. In P. Rabinowitz (ed.), *Numerical Methods for
  Nonlinear Algebraic Equations*, 87–114. Gordon and Breach.
- Rice, D. R., Huang, C., Steffen, J. H. & Vazan, A. (2025). Uncertainties in the inference of internal structure: the
  case of TRAPPIST-1 f. *ApJ* 986(1), 2. doi:10.3847/1538-4357/add34b.
- Rice, D. R., Huang, C., Royer, R., Daspute, M., Mittal, K., Journaux, B., Steffen, J. H. & Vazan, A. (2026). Magrathea
  v2: a planetary interior modeling platform in C++. *Journal of Open Source Software* 11(125), 10692.
  doi:10.21105/joss.10692. Code: https://github.com/Huang-CL/Magrathea, commit `4c560f36d2734f6b63ae5118d4074e0c255b59f0`.
- Roe, P. L. (1981). Approximate Riemann solvers, parameter vectors, and difference schemes. *J. Comput. Phys.* 43(2),
  357–372. doi:10.1016/0021-9991(81)90128-5.
- Saad, Y. (2003). *Iterative Methods for Sparse Linear Systems*, 2nd ed. SIAM. doi:10.1137/1.9780898718003.
- Sagebaum, M., Albring, T. & Gauger, N. R. (2019). High-performance derivative computations using CoDiPack. *ACM Trans.
  Math. Softw.* 45(4), 38. doi:10.1145/3356900. (Version 3.1.2 used.)
- Scott, D. W. (1992). *Multivariate Density Estimation: Theory, Practice, and Visualization*. Wiley.
- Smith, R. F., Fratanduono, D. E., Braun, D. G., Duffy, T. S., Wicks, J. K., Celliers, P. M., Ali, S. J., Fernandez-
  Pañella, A., Kraus, R. G., Swift, D. C., Collins, G. W. & Eggert, J. H. (2018). Equation of state of iron under core
  conditions of large rocky exoplanets. *Nature Astronomy* 2, 452–458. doi:10.1038/s41550-018-0437-9.
- Srajer, F., Kukelova, Z. & Fitzgibbon, A. (2018). A benchmark of selected algorithmic differentiation tools on some
  problems in computer vision and machine learning. *Optimization Methods and Software* 33(4–6), 889–906.
  doi:10.1080/10556788.2018.1435651. arXiv:1807.10129.
- Vehtari, A., Gelman, A., Simpson, D., Carpenter, B. & Bürkner, P.-C. (2021). Rank-normalization, folding, and
  localization: an improved R̂ for assessing convergence of MCMC. *Bayesian Analysis* 16(2), 667–718.
  doi:10.1214/20-BA1221.
- Veldhuizen, T. (1995). Expression templates. *C++ Report* 7(5), 26–31.
- Virtanen, P. et al. (2020). SciPy 1.0: fundamental algorithms for scientific computing in Python. *Nature Methods* 17,
  261–272. doi:10.1038/s41592-019-0686-2.
- Walther, A. & Griewank, A. (2012). Getting started with ADOL-C. In U. Naumann & O. Schenk (eds.), *Combinatorial
  Scientific Computing*, 181–202. Chapman & Hall/CRC.

Software versions not cited above (recorded per run or per timing record): g++ 13.4, clang 19, nvcc 13.0.88, Docker
29.5.2, doctest (the C++ test framework in `tests/doctest.h`), Python 3.12.
