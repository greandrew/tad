# Paper evaluation prompts — Tiers A–D

Companion to `PROMPTS.md`. Start these only after Gate 3 (CUDA) in `PROMPTS.md` has passed:
the evaluation measures the agentic layer, so the library underneath must already be stable.

`aad` is the placeholder library name throughout; replace it if you renamed the project.

**Status (2026-09-25):** E0 and Tier A are done (`study/results/tierA.md`). Tiers B–D below were
revised after Tier A to match the harness as it now works; `study/HANDOFF.md` summarises the state
and `study/PROTOCOL.md` (Amendments) records every change. This file lives under `study/`, which the
harness strips from every blinded snapshot: keep it there so derivation agents never see the plan.

Each session starts in plan mode for its first prompt. Each tier ends with a gate you check
yourself. Items marked **[check docs]** depend on Claude Code features that change between
releases — confirm them against the current documentation before relying on them.

---

## Session E0 — study protocol and harness (do this first, once)

Everything in Tiers A–D writes into the structure this session creates, so the paper's tables
come from one schema rather than four ad-hoc ones.

> We are turning this repo into the artefact for a paper on agent-written tapeless adjoints.
> Before any experiment, create the evaluation harness. Plan first, then show me the plan.
>
> 1. `study/PROTOCOL.md`: the research questions (RQ1 correctness of agent-derived adjoints;
>    RQ2 performance versus hand-written and tool-generated adjoints; RQ3 maintainability under
>    forward-code change; RQ4 which parts of the agentic layer matter), the four tiers, the
>    metrics below, the pinned model identifier, the number of repeats (5 per function per
>    variant), and the blinding rules.
> 2. `study/schema/run.schema.json`: one record per derivation run with fields: tier, function,
>    variant, repeat, model, git commit, start/end time, wall seconds, input/output tokens,
>    cost, writer attempts, reviewer verdicts (list), rule findings by rule R1–R7, V1 max rel
>    err, V2 max abs err, V3 pass, V4 pass or null, final status, and free-text notes.
> 3. `study/run_derivation.sh <tier> <file>::<name> <variant> <repeat>`: runs one derivation in
>    a fresh, non-interactive Claude Code session so no context leaks between runs **[check docs:
>    headless/print mode, JSON output, model pinning flags]**, invokes /derive-adjoint then
>    adjoint-reviewer, loops writer→reviewer at most 3 times, runs verify-adjoint, and writes
>    `study/results/runs/<tier>/<name>/<variant>/r<repeat>.json` conforming to the schema.
> 4. `study/collect.py`: validates every run record against the schema and emits
>    `study/results/summary.csv` plus per-tier tables in Markdown and LaTeX.
> 5. `study/bench/`: a timing harness that reports, per function, primal time, adjoint time and
>    their ratio (median of 20 runs after 3 warm-ups, fixed CPU frequency where possible, thread
>    pinning), host and device, emitting `study/results/perf/<tier>/<name>.json`.
>
> Blinding: during derivation runs the writer and reviewer must not be able to read any
> existing derivative implementation of the target (reference adjoints, other tools' gradients,
> published derivative code). Implement this with deny rules in a study-specific settings file
> that `run_derivation.sh` activates, and add a check that fails the run if the session
> transcript shows a read of a denied path **[check docs: permission rules and settings
> precedence]**. Record the denied paths in PROTOCOL.md.
>
> Do not run any experiments in this session. Finish by running the harness once on
> f_example with variant `full`, repeat 0, and show me the resulting JSON.

**Gate E0:** one valid run record exists; `collect.py` produces a one-row summary; a deliberate
read of a denied path makes the run fail.

---

## Tier A — standard benchmarks (GradBench)

*Done 2026-09-25. The prompts below are kept as given; `ht` and `lstm` were replaced by `ode` and
`llsq` in A2 because no allowed source specifies them (PROTOCOL.md §11), and A3 ran 35 runs over
seven registered functions.*

Purpose: comparability. Reviewers will expect numbers on known problems against known tools.
Weakness to state in the paper: these problems and their hand-written derivatives are public,
so strong results here are necessary but not sufficient. Tier C carries the contamination-free
claim.

### Session A1 — integrate with GradBench

> Clone GradBench into `third_party/gradbench` (pinned commit, recorded in PROTOCOL.md). Read
> its CONTRIBUTING guide and the structure of one existing C++ tool, but do not read any
> file under `tools/manual/` or any other tool's gradient implementation — add those paths to
> the study deny list now. Create a new GradBench tool `tools/aad/` following the C++ tool
> conventions (one executable per eval, Dockerfile, build via the cpp protocol runner).
> Implement only the `hello` eval first, using our library, and run it through GradBench's own
> validation. Report the exact command and output.

### Session A2 — forward functions from specifications only

> For each of the GradBench evals gmm, ba, ht and lstm, write the forward function into
> `src/forward/gradbench/` from the eval's published specification and input format only —
> the eval's Python reference and data description are allowed, other tools' implementations
> are not. Wrap each in AAD-FORWARD markers, keep it generic in the scalar type, register it as
> `pending`, and check the primal output against GradBench's primal validation. Do not write
> any adjoints. List any eval where the specification was ambiguous and how you resolved it.

### Session A3 — derivation runs

> For each Tier A function, run `study/run_derivation.sh A <file>::<name> full <r>` for
> r = 0..4. Do not intervene between runs. When all 20 runs are complete, wire the verified
> adjoints into `tools/aad/` and run the four evals through GradBench's validation against
> `manual`. Then run `study/bench` on the same problem sizes GradBench uses and run GradBench
> itself for our tool and for `manual` and `enzyme` (and any other available C++ tool with
> reverse mode) on the same machine. Produce `study/results/tierA.md` with: pass rates
> (first attempt / after review), reviewer findings by rule, cost per adjoint, and runtime
> ratios versus each baseline.

**Gate A:** all four evals validate in GradBench; every run record is present; the performance
table has no missing cells without an explanation.

---

## Tier B — classic kernels, one per rule

Purpose: show each rule in DESIGN.md §5 (R1–R9) is exercised and handled, on problems the AD
community knows. These are written from specifications, so no existing implementation needs
blinding beyond the usual deny list.

Working rules carried over from Tier A (PROTOCOL.md §5, §7 and Amendments): both roles run on
`claude-opus-5-5`; run with `study/run_batch.sh` from a clean, committed tree and never edit
tracked files while a batch runs (side work goes in a git worktree); the runner does not derive
dependencies; sizes are template parameters (compile-time trip counts, R5).

*Revised 2026-09-25 after a review of these prompts, before any Tier B code (PROTOCOL.md
Amendments):* the agentic layer (`.claude/`, DESIGN.md) is frozen from Tier A through Tier D; each
function has an experimenter-written **hidden test** that no derivation session can read; R4 is
exercised only by source-level `if`s, since library `abs`/`min`/`max` need no recorded `bool`
(DESIGN.md §7); R9 is exercised in Tier C (`cic_assign`), not here, because with one thread per
point no Tier B argument is shared-scattered.

### Session B1 — forward functions and hidden tests

> Write the following forward functions in `src/forward/tierB/`, each from the mathematical
> specification I give here, with AAD-FORWARD markers, generic in the scalar type, sizes as
> template parameters, registered as `pending`, and with a primal test against an independent
> double-precision reference you also write. Record in PROTOCOL.md which rule(s) each is
> designed to exercise — R1–R3 by all; R2 wherever the natural source overwrites a variable;
> R7 for every constant; R8 for every loop-state initialisation and snapshot (`+x`); R9 by none
> (deferred to Tier C, say why).
>
> Every branch meant to exercise R4 is a source-level `if` on a comparison of values; a library
> `aad::abs`/`min`/`max` call is a select that needs no recorded `bool` (DESIGN.md §7) and does
> not count for R4. Keep per-point adjoint storage small enough for one GPU thread per point
> (aim for ≤ 16 KB of `ad<double>` at the default sizes); larger sizes may be host-only.
>
> 1. `roe_flux` — Roe approximate Riemann solver flux for the 1-D Euler equations with the
>    Harten entropy fix, written as a source-level `if` on `|λ_k| < δ` per wave. Say whether δ
>    is a constant (R7) or depends on the state. Exercises R4.
> 2. `burgers_steps` — N explicit upwind steps of 1-D inviscid Burgers on a periodic grid of
>    M cells, returning a scalar objective (sum of squares of the final state). Fixed N and M
>    as template parameters, fixed dt and dx as R7 constants with a declared input domain that
>    keeps the CFL number below 1. The upwind choice is a source-level `if` on the sign of the
>    interface wave speed — not `max`/`min` — so each step and cell records a `bool` (a branch
>    inside a loop, which the canonical forms do not show). Exercises R5 and R4.
> 3. `lorenz_rk4` — N classical RK4 steps of Lorenz-63 with parameters σ, ρ, β as inputs,
>    fixed dt as an R7 constant, objective the final z. Keep N·dt ≲ 1–2 time units so the
>    gradient stays within reach of V1's central difference (the system is chaotic). Exercises
>    R5 with multi-stage intermediates.
> 4. `stencil_inplace` — K Gauss–Seidel sweeps of a 5-point Laplacian on a small fixed G×G
>    grid, updating the interior in place. Signature: one in-out array `S (&u)[(G-2)*(G-2)]`
>    (interior cells, row-major), boundary values and the right-hand side as pure-input arrays,
>    `void` return — the `_io` drivers (`tests/adjoint/verify.hpp`) handle in-out slots only,
>    not an in-out array plus a return value, and DESIGN.md §4 covers 1-D arrays only. There is
>    no objective inside the function: V2's random seed over the slots is the weighted sum, and
>    the bench seeds fixed weights. Exercises R6 and R2 — the in-place update is deliberate; do
>    not rewrite it out of place.
> 5. `libor_pathwise` — one Monte Carlo path of the LIBOR market model with a portfolio of
>    swaptions, following the setting of Giles & Glasserman's "Smoking adjoints" (2006):
>    inputs initial forward rates and volatilities, output discounted payoff. The Brownian
>    increments, strikes, δ and the time step are R7 constants. Default sizes small enough for
>    one thread per path (for example 20 rates, 10 steps); G&G's 80 rates and 40 steps as a
>    host-only instantiation. Exercises R5, R7 and a long dependency chain. Do not consult any
>    published adjoint code; the paper's mathematics only. If any published code for it is on
>    disk, add its directory to `study/denied_paths.txt` first. The paper prints its own
>    adjoint recurrences, so note in PROTOCOL.md that this function carries more contamination
>    risk than the rest of Tier B.
> 6. `piecewise_mix` — a function combining `min`, `max`, `abs`, `atan2`, and `hypot`, plus
>    source-level `if`s that duplicate some of those selects with the same tie convention
>    (`<=`/`>=` choosing the first argument, as partials.md does), so the recorded-`bool` form
>    and the library select meet at the same ties. Exercises R4 and the tie conventions in
>    partials.md. Test points sit exactly on every kink and tie except the `hypot`/`atan2`
>    origin, where partials.md defines the partial as NaN.
>
> Then write one **hidden test** per function under `study/hidden_tests/tierB/test_<name>.cpp`,
> using `tests/adjoint/verify.hpp` (`AAD_VERIFY_ADJOINT` or `_IO`), with V1–V3 points
> concentrated where the rule under test bites: kinks and ties (V2/V3 exactly on them, V1 at
> ≥ 10h), the first and last loop iteration, the element updated first in the in-place sweep,
> the CFL and N·dt edges of the declared domains. The harness strips `study/` from every
> snapshot, so no writer or reviewer can read these tests; they are fixed before any run and
> are not changed after it (record their sha256 in PROTOCOL.md). They cannot link yet — there
> is no adjoint — so check only that each spec's points evaluate the forward on `double` and
> `dual<double>` (finite values, points inside the declared domain).
>
> Show me the specification you implemented for each, and the hidden test points, before
> writing code. Commit when done, so B2 starts from a clean tree.

### Session B2 — derivation runs

> Run `study/run_batch.sh B full 5 <file>::<name> ...` over the six Tier B functions (30 runs,
> r = 0..4, sequential; it skips indices that already have a record, so the same command
> resumes). Do not intervene between runs and do not edit tracked files while it runs.
>
> Afterwards:
>
> 1. **Hidden tests.** Write `study/hidden_verify.py` on the pattern of `study/reverify.py`:
>    for each record, rebuild the snapshot from the record's commit, put the run's adjoint in
>    place, build the B1 hidden test in place of the writer's test, and record V1–V3 results
>    in a separate file per run (`r<k>.hidden.json`) — the run record itself is not changed.
>    Run it on all 30 repeats. A repeat that is `verified` by its own test but fails the hidden
>    test is a post-hoc failure: report it, do not re-run it.
> 2. **Install** the lowest verified repeat of each function verbatim from its artefacts (as in
>    Tier A), add the hidden test's points to its test, and re-run verify-adjoint. Add V4 device
>    tests for the installed adjoints (`tests/cuda/`), so `v4_pass` is not null for Tier B.
> 3. **Performance.** Add Tier B entries to `study/bench` for host **and** device (one thread
>    per point at the default sizes) and time every repeat's adjoint. Baselines differentiate
>    the *same forward headers*, not re-implementations: Enzyme on `f<double>` (the GradBench
>    Enzyme image, clang 19 + plugin; there is no host plugin) and CoDiPack through the
>    `codi_like` shim in `bench/adjoint_bench.cpp` (add `atan2`, `hypot`, `abs` and whatever
>    else Tier B calls). Only the drivers and the shim go under `study/baselines/tierB/` — the
>    harness strips `study/` from every snapshot, so the Tier D runs on these functions cannot
>    read them — and record that in PROTOCOL.md. Baselines are host-only (Enzyme's device
>    route is not set up here, CoDiPack has no device mode); device results are `aad` primal
>    vs adjoint only, and the table says so.
> 4. **Report.** Produce `study/results/tierB.md` (generated by a script, as
>    `study/tierA_report.py` does) with a table: function × rules exercised × first-attempt
>    pass rate × pass rate on the writer's test × pass rate on the hidden test × most common
>    reviewer finding × runtime ratio versus each baseline (host) × adjoint/primal ratio
>    (host, device), plus the spread over the five repeats.

**Gate B:** each rule R1–R8 is exercised by at least one function, and the table says that R9 is
exercised in Tier C (`cic_assign`) and why not here; for each rule you can point to at least one
reviewer finding or explain why none occurred; every repeat has a hidden-test result.

---

## Tier C — L-Galaxies-AD (contamination-free)

**Superseded (2026-09-26, later the same day): L-Galaxies-AD is dropped as well. The Tier C example is
chosen in a planning session (study/HANDOFF.md, "Next: choose the Tier C example"); the text below is
not in force and will be rewritten.**

*Re-scoped 2026-09-26 (PROTOCOL.md Amendments): MLAPM and the original L-Galaxies C sources are
dropped; every Tier C function is extracted from L-Galaxies-AD.*

Purpose: the headline result. The forward functions come from L-Galaxies-AD
(`~/GitHub/L-Galaxies-AD`, `greandrew/L-Galaxies-AD`), a C++ port of the L-Galaxies semi-analytic
model. Its derivatives come only from tools: CoDiPack taping at run time, and a partial,
not fully implemented Enzyme path (compile-time transformation of LLVM IR for the merger-free
substep chain, the ejecta kernel and the dust kernel). No adjoint *source* of these functions exists, hand-written or generated,
so the agent cannot be reproducing memorised derivative code. State in the paper that the forward
model (L-Galaxies) is public, what L-Galaxies-AD is and whether it is public, and that the agents
cannot read it (deny list): the claim is about the adjoint code, not about differentiability.

**Validation without finite differences.** The recipes are full of knife-edge thresholds (star
formation above a critical mass, caps, merger and stripping conditions), so a central difference
straddles a branch almost everywhere and finite differences are not a meaningful check at the
scale of a galaxy step. Correctness in Tier C is the **tangent–adjoint identity**
⟨ȳ, J·ẋ⟩ = ⟨Jᵀ·ȳ, ẋ⟩: in the harness and hidden tests against `dual<T>` (V2), and at the domain
level against L-Galaxies-AD's own CoDiPack tangent and gradients on small merger trees (where
its tape fits in memory). L-Galaxies-AD's Enzyme path is not used as a reference.

### Session C1 — extract forward functions

> Extract Tier C from L-Galaxies-AD at `~/GitHub/L-Galaxies-AD`; record its commit in PROTOCOL.md
> (as GradBench's was in A1). First check that `L-Galaxies-AD` and the original L-Galaxies C
> sources (`LGalaxies2020_PublicRepository`, its backup copy, `LGalaxies2020_Yates2023`) are in
> `study/denied_paths.txt`: no derivation session may read any of them. You, the experimenter, read
> L-Galaxies-AD to extract the functions.
>
> Three decisions come before any code, and I approve them:
> - **In-out arguments through composite calls.** `galaxy_step` updates galaxy state in place
>   through the recipes; DESIGN.md §4 leaves in-out arguments through a composite call unspecified
>   and the reviewer rejects them. Propose either the DESIGN.md change (with the matching
>   `aad-semantics` update and a test) or a shape of `galaxy_step` that avoids it.
> - **Overlap with development fixtures.** The repository already holds fixtures ported from
>   L-Galaxies-AD (`sf_substeps`, `ring_fractions`, `exponential_tail`, `attenuate`, …). For each
>   Tier C function, say whether it reuses or replaces a fixture; a reused fixture has its worked
>   example stripped by the harness (PROTOCOL.md §2).
> - **V1 at knife edges.** DESIGN.md §9 requires V1 (finite differences) for every adjoint and the
>   harness gates on it, but finite differences are not meaningful across the recipes' thresholds.
>   For each function say whether V1 points can be kept ≥ 10h from every threshold over its
>   domain; for the rest propose the protocol rule (for example: V2 against `dual<T>` and V3 are the
>   correctness criterion, the harness records V1 but does not gate on it). DESIGN.md is part of
>   the frozen agentic layer: any change needs my approval and an amendment.
>
> Then extract the following into `src/forward/tierC/` as self-contained forward functions,
> generic in the scalar type, sizes as template parameters, using aad:: math, with AAD-FORWARD
> markers, registered as `pending`. Preserve L-Galaxies-AD's numerics exactly — no
> simplification, no reformulation — and write a regression test that compares each extracted
> function against L-Galaxies-AD's own implementation on at least 1,000 inputs sampled from real
> galaxy states (dumped from an L-Galaxies-AD run on its own merger trees): bitwise for `double`
> where the operation order is preserved (a CoDiPack build's primal values are the same double
> operations), otherwise the max relative difference and why.
>
> Proposed functions (confirm each against L-Galaxies-AD at the checkpoint; replace one if the
> code does not support it):
> - `cooling_recipe` — the hot-gas cooling rate (`ModelComputeCooling`), including the cooling
>   function's table interpolation (`CoolingFunction`).
> - `star_formation_recipe` — the star formation law with its threshold (`ModelStarFormation`).
> - `sn_feedback_recipe` — supernova reheating and ejection with their caps (`StarFormationUtil`).
> - `reincorporation_recipe` — return of ejected gas to the hot halo (`ModelReincorporation`).
> - `merge_into_central` — a satellite's components added to its central (`ModelDealWithGalaxyMerger`):
>   the central is updated in place (R6); on device, one thread per satellite and several satellites
>   of one halo merge into the same central, so its fields are shared-scattered (R9, `aad::shared`).
> - `galaxy_step` — one substep of one galaxy calling the recipes in model order (composite).
>
> Each forward's Doxygen block states its intended device use: what one thread computes (one
> galaxy, one satellite), and which arguments neighbouring threads share (shared-scattered) or all
> threads share (uniform). Without it the writer's ARGS classification is a guess (Tier B:
> `roe_flux` writers split 3 shared-scattered / 2 private, all approved).
>
> Write a hidden test per function under `study/hidden_tests/tierC/`, as in Tier B: V2/V3 points
> exactly on the thresholds, caps and ties, the smallest instantiation of every loop, V1 only where
> the third decision allows it; frozen (sha256 in PROTOCOL.md) before the first run.
>
> For each function, list: inputs to differentiate, inputs held constant (R7), branches and
> thresholds, loops, in-place updates, calls to other registered functions (dependencies), table
> lookups, and the device use. Table lookups with piecewise-linear interpolation are
> differentiable in the interpolation weights; record that as the convention in partials.md. Show
> me the list and the hidden-test points before extracting code. Commit when done.

### Session C2 — derivation runs and domain check

> The runner does not derive dependencies. Run the leaf functions first with
> `study/run_batch.sh C full 5 ...`. Then install the lowest verified repeat of each dependency of
> `galaxy_step` verbatim from its artefacts (registry entry `verified`), commit, and run
> `galaxy_step` with `study/run_batch.sh` — the procedure used for `gmm_loglik` in Tier A. Do not
> intervene between runs and do not edit tracked files while a batch runs (side work in a git
> worktree under a denied directory). Afterwards run `study/hidden_verify.py` on every repeat.
>
> Domain-level check, **no finite differences**, against CoDiPack on small trees: at ≥ 20 galaxies
> drawn from an L-Galaxies-AD run on small merger trees (small enough for its CoDiPack tape), and
> for every Tier C function at its inputs from those galaxies:
> (1) the tangent–adjoint identity against L-Galaxies-AD — ẏ = J·ẋ from L-Galaxies-AD's CoDiPack
> forward mode (`RealForward`) for random ẋ, x̄ = Jᵀ·ȳ from the installed aad adjoint, and
> |⟨ȳ, ẏ⟩ − ⟨x̄, ẋ⟩| ≤ 1e-12·scale; (2) for `galaxy_step`, the gradient of final stellar mass with
> respect to the star formation efficiency, the SN feedback efficiency and the cooling
> normalisation, compared component by component with L-Galaxies-AD's CoDiPack reverse mode.
> L-Galaxies-AD's Enzyme path is not fully implemented and is not a reference. Name the trees
> used and why they are small enough.
>
> Performance as in Tier B: `study/bench` host and device, every repeat timed, V4 for the
> installed adjoints, and baselines on the same forward headers timed as the matrix (g++ and clang
> at `-O2` and `-O3`, ratios formed within one build): CoDiPack, and Enzyme applied by the study
> to the extracted forward headers (independent of L-Galaxies-AD's own Enzyme path) where it
> differentiates the function correctly (check its gradient against aad's first, as in Tier B).
> Produce `study/results/tierC.md` (generated by a script) with the Tier B columns plus the
> domain-level check, and flag every judgement call the writer or reviewer reported.

**Gate C:** all six functions verified; every repeat passes its hidden test; the tangent–adjoint
identity against L-Galaxies-AD's CoDiPack tangent holds at every sampled galaxy of the small
trees and the `galaxy_step` gradients agree with its CoDiPack reverse mode; judgement calls
reviewed by you.

---

## Tier D — maintenance and ablation

Purpose: RQ3 and RQ4. This is what distinguishes an agentic system from a one-shot code
generator, and what reviewers will probe hardest.

### Session D1 — mutation study (maintenance)

> The harness's snapshot removes the target's adjoint and resets its entry to `pending`, which
> makes every run a fresh derivation. First add a maintenance mode to `run_derivation.sh` (a
> variant or flag, recorded in PROTOCOL.md) that keeps the target's existing adjoint, test and
> registry entry in the snapshot — stale after the mutation — and starts the writer with
> `/derive-adjoint <target>` as a re-derivation; blinding of everything else stays as it is.
> Show me the change before using it.
>
> Then build `study/mutate.py`, which applies a named semantic change to a verified forward
> function on a throwaway branch and commits it, so every run starts from a clean committed
> tree. Implement these mutation classes, each deterministic and reversible:
> (M1) change a constant; (M2) change an operator or math function; (M3) insert a new
> intermediate statement; (M4) add a branch; (M5) change a loop bound or add loop-carried
> state; (M6) turn an out-of-place update into an in-place one; (M7) add a call to another
> registered function (respecting the Tier C decision on in-out arguments through calls);
> (M8) a comment-only or whitespace-only change (control: must NOT be reported stale).
>
> For 10 functions drawn across Tiers A–C and all 8 mutation classes, for 3 repeats each:
> apply the mutation, record whether the PostToolUse hook and check_stale.py flag it
> (and transitive dependents), then run `study/run_derivation.sh D-maint <file>::<name> <maint
> variant> <r>` and record the outcome. Also record whether the *old* adjoint fails V1/V2
> against the mutated forward (it should, except for M8 — this shows the tests would have caught
> drift). Produce `study/results/tierD_maintenance.md`: mutation class × detection rate ×
> false-positive rate × re-derivation pass rate × cost.

### Session D2 — ablations

> Create ablation variants as `study/variants/<variant>.json` files with `snapshot_patch`
> scripts, selectable by `run_derivation.sh`'s `<variant>` argument, each differing from `full`
> in exactly one way (all keep `full`'s model pins, `claude-opus-5-5` for every role):
> - `no-reviewer`: writer only; its self-reported result is final.
> - `no-tbr`: the TBR step removed from derive-adjoint (steps 2–3 merged, no TBR comment block).
> - `no-rules`: DESIGN.md §5 (R1–R9) and every rule summary removed from all skills and agents;
>   only the assignment semantics remain.
> - `no-skills`: no skills at all; CLAUDE.md and DESIGN.md only, single agent.
> - `bare`: a single agent with only the prompt "write the reverse-mode adjoint of this
>   function using the aad library" and access to the headers.
>
> Show me the diff between each variant and `full`, and a cost and time estimate, before running
> anything (at Tier A–B rates: 5 variants × 12 functions × 5 repeats = 300 runs, roughly $400 and
see bingle bingle published here give me a note> more than a day of sequential runs). Then, for all Tier B and Tier C functions, run every
> variant for r = 0..4 with `study/run_batch.sh`, composites after their dependencies. In
> ablation runs, the final verification is always done by the harness with the `full`
> verify-adjoint, independent of what the variant's agents report, so false claims of success
> are counted as failures. Produce `study/results/tierD_ablation.md`: variant × first-attempt
> pass rate × final pass rate × false-success rate (agent claimed verified, harness disagreed) ×
> findings by rule × cost. Include a paired comparison per function against `full`.

**Gate D:** control mutation M8 produces no stale reports; every ablation variant has 5 complete
repeats per function; false-success rates are reported for every variant.

---

## Session W — assemble the results

> Run `study/collect.py` and regenerate every tier report from its script. From the tier result
> files and summary.csv, draft `paper/results.md` with one section per research question, each
> claim followed by the table or figure that supports it and the run records it comes from. Do
> not write the introduction or related work. List every place where the data are weaker than
> the claim I would like to make, and every anomaly in the run records (outliers, runs that
> needed intervention, re-verified or re-scanned records, aborted and superseded runs, blinding
> violations), so I can decide what to rerun before writing.

---

## Notes for the paper's methods section

- Pin and report the model per role (writer, reviewer), the Claude Code version, and the commit
  of this repo and of GradBench for every table. From Tier A on both roles ran on
  `claude-opus-5-5`; report the model-policy amendments of 2026-09-25 and why.
- Report cost and wall time per adjoint alongside correctness; reviewers from the AD community
  will compare with the effort of writing adjoints by hand or setting up a source
  transformation tool.
- Keep all run records and transcripts in the artefact; the blinding check depends on them.
  Superseded and aborted records stay in the artefact with the reason in their notes.
- The five repeats measure the agent's variability, not measurement noise — report the spread,
  not just the mean, for correctness, cost and adjoint runtime.
- State the timing conditions (CPU governor, pinning, container) with every performance table.
