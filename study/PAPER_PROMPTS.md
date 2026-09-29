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
so strong results here are necessary but not sufficient.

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
(DESIGN.md §7); R9 is not exercised by design, because with one thread per point no Tier B
argument is shared-scattered.

### Session B1 — forward functions and hidden tests

> Write the following forward functions in `src/forward/tierB/`, each from the mathematical
> specification I give here, with AAD-FORWARD markers, generic in the scalar type, sizes as
> template parameters, registered as `pending`, and with a primal test against an independent
> double-precision reference you also write. Record in PROTOCOL.md which rule(s) each is
> designed to exercise — R1–R3 by all; R2 wherever the natural source overwrites a variable;
> R7 for every constant; R8 for every loop-state initialisation and snapshot (`+x`); R9 by none
> (say why).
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

**Gate B:** each rule R1–R8 is exercised by at least one function, and the table says why R9 is
not exercised here; for each rule you can point to at least one
reviewer finding or explain why none occurred; every repeat has a hidden-test result.

---

## Tier C — MAGRATHEA (existing published code, contamination-free)

Purpose: the headline result. Tier C takes an existing, published astrophysical C++ application —
MAGRATHEA, the planetary interior structure code (Huang, Rice & Steffen 2022; v2: Rice et al.
2026; MIT licence), pinned at `Huang-CL/Magrathea@4c560f36d2734f6b63ae5118d4074e0c255b59f0` — and
makes its likelihood differentiable with agent-written adjoints: θ → EOS → root solves → adaptive
RKF integration → shooting → R_planet → log 𝓛 → ∇θ log 𝓛. The experimenter's brief is
`study/tierC_brief.md` (verbatim); this section maps it onto the study harness. No parameter
derivative of MAGRATHEA exists (confirmed in C1), so the agents cannot be reproducing derivative
code. Unlike Tiers A and B, the forward functions are *extracted* from an existing code, not
written from a specification: the claim is that a conventional scientific code acquires correct
derivatives with limited intervention.

**How the brief maps onto the study.**
- *AD technology.* The study's derivative is the `aad` adjoint, written per registered function by
  `adjoint-writer` and approved by `adjoint-reviewer` (layer 2, `full`), five repeats each. CoDiPack
  and Enzyme, applied by the experimenter to the same extracted headers, are the baselines — the
  brief's "keep the AD technology replaceable".
- *Validation names.* The brief's V1–V3 are not DESIGN.md's. Brief V1 (primal equivalence) is the
  **primal regression test** against unmodified MAGRATHEA; brief V2 (finite differences with an
  h-sweep) is DESIGN V1 per function plus the domain-level h-sweep; brief V3 (directional
  derivative) is the domain-level directional check. DESIGN V2 (dot product against `dual<T>`) and
  V3 (contract) apply to every function as usual. The report uses DESIGN's names and says which
  brief item each covers.
- *Loops.* MAGRATHEA's loops are adaptive: RKF step control, EOS inversions, the shooting
  iteration, phase-boundary searches. Layer 2's R5 (amendment of 2026-09-26) is what makes them
  expressible: *bounded* where MAGRATHEA has a cap, *host-only* (`AAD_HOST`, `std::deque` storage)
  where it has none. Tier C is host-only unless C1 finds a function that fits the device; V4 then
  applies to that function only, and R9 is "not planned" unless C1 finds a shared-scattered argument.
- *GSL.* GSL routines on the differentiated path (ODE driver, root finders, interpolation) take
  `double*` callbacks and are opaque to a templated adjoint. Each is replaced by a templated
  function implementing **the same algorithm** (coefficients, step control, tolerances, iteration
  order), checked against GSL in the primal regression; GSL stays in the reference build.
- *Shooting solve (decided 2026-09-26).* The radius is a component of the converged root of the
  3-unknown shooting problem F(Rp, Pc, Tc; θ) = 0. The agents derive F (the shot residual) and
  everything below it; the experimenter's `log_likelihood_gradient` applies the implicit-function
  rule (a 3×3 solve with Jᵀ at the solution) instead of differentiating GSL `hybrids`' iterations.
  The Brent radius bracket only supplies the starting guess and is not differentiated.
- *Tolerances.* At MAGRATHEA's defaults R is noisy at ≈ 3e-9 relative, which finite differences
  cannot resolve; the nominal configuration tightens the fit and ODE tolerances
  (`study/tierC_assessment.md`).
- *Stages.* Stage A (two-layer core/mantle, θ = (M, f_core)) is the Tier C derivation target.
  Stage B (three layers, θ = (M, f_core, f_mantle), TRAPPIST-1 f after Rice et al. 2025) reuses the
  Stage A functions plus the hydrosphere EOS; it is a C3 extension, run only if Stage A passes Gate C.
- *Science demonstration* (MAP by L-BFGS against Mode 8's Metropolis–Hastings; TRAPPIST-1 f) is the
  experimenter's domain-level work after the runs, not part of any blinded session.

### Session C1 — assessment, extraction and hidden tests

> Tier C is MAGRATHEA at `~/Downloads/Magrathea` (commit `4c560f36d2734f6b63ae5118d4074e0c255b59f0`,
> recorded in PROTOCOL.md §13); the brief is `study/tierC_brief.md`. `~/Downloads` is denied to
> every derivation session; you, the experimenter, read MAGRATHEA to extract the functions. The
> repository assessment is in `study/tierC_assessment.md` — check it against the code before relying
> on it.
>
> Start from `study/tierC_assessment.md` (call graph, LOC, GSL use, audit, counts, a 12-function
> decomposition). Answer the brief's §18 questions 1–13 from the code and from experiments, and produce its
> deliverables 1–3 (assessment, scientific definition, differentiability audit) in
> `study/tierC_spec.md`, in the pattern of `study/tierB_spec.md`. Five decisions come before any
> code, and I approve them:
> - **Decomposition.** The Stage A path split into 4–8 registered forward functions plus composites
>   (e.g. EOS density inversion, the ODE right-hand side, one RKF step with its error estimate, a
>   layer integration, the shooting/fit, radius, log-likelihood), each small enough for one
>   derivation run. Say which loops are fixed, bounded or host-only (R5) and why.
> - **In-out arguments through composite calls.** DESIGN.md §4 leaves them unspecified and the
>   reviewer rejects them. The assessment's decomposition avoids them (layer state as outputs into
>   the next call's inputs); confirm, or propose the DESIGN.md change with its `aad-semantics`
>   update and a test.
> - **Phase choice.** MAGRATHEA picks an EOS phase at each (P, T); R4 records a `bool`. Say whether
>   a phase choice is recorded as an `int` (a DESIGN clarification) or as `bool`s.
> - **Extraction rule.** Each forward function is MAGRATHEA's code templated on the scalar type
>   with the least change: no reformulation, same operation order where possible, GSL calls on the
>   path replaced by templated equivalents of the same algorithm. List every change.
> - **Nominal points and branches.** The nominal parameter points (Earth-like, and a neighbourhood)
>   stay on one phase branch and one set of iteration counts under V1 perturbations; record
>   N_iterations, N_ODE steps and N_EOS evaluations at nominal and perturbed points (brief §8).
>   Where a count changes inside the V1 stencil, say whether the change is below V1's resolution
>   (DESIGN §9) or move the point.
> - **Overlap with development fixtures.** Say whether any function reuses a fixture
>   (`lambert_w` is a Newton solve); a reused fixture's worked example is stripped (PROTOCOL §2).
>
> Then extract the functions into `src/forward/tierC/` (AAD markers, `AAD_HOST` or `AAD_HD`, sizes
> and caps as template parameters, MAGRATHEA's MIT notice kept), registered `pending`. Each
> forward's Doxygen block states its device use (or "host-only"). Write the primal regression test
> `tests/primal/test_magrathea_<name>.cpp` against unmodified MAGRATHEA built with GSL: bitwise for
> `double` where the operation order is preserved, otherwise the max relative difference and why;
> plus the whole Stage A radius against MAGRATHEA's own run (R_planet, R_core, P(r), ρ(r)) at the
> nominal points. Write a hidden test per function under `study/hidden_tests/tierC/`, as in Tier B
> (default and smallest instantiations; V2/V3 on branch and count changes; V1 only where the
> iteration counts are stable), check that the `dual<double>` derivative passes each hidden V1
> point, and freeze them (sha256 in PROTOCOL.md) before the first run. Show me the decisions and
> the hidden-test points before extracting code. Commit when done.

### Session C2 — derivation runs, domain checks and performance

> Run the leaf functions with `study/run_batch.sh C full 5 ...`, install the lowest verified repeat
> of each dependency verbatim, commit, then the composites, leaves first (PROTOCOL §7). Do not
> intervene between runs and do not edit tracked files while a batch runs. Run
> `study/hidden_verify.py --tier C` on every repeat.
>
> Domain level, with the installed adjoints assembled into `log_likelihood_gradient(θ)` returning
> the objective and the gradient (brief §6), the shooting solve differentiated by the implicit-
> function rule in that assembly code:
> (1) primal: the assembled forward equals unmodified MAGRATHEA at the nominal points;
> (2) finite differences at the tightened tolerances: per parameter an h-sweep over h = 1e-2 … 1e-10 (relative), showing the
> truncation and cancellation regimes and the AD gradient at the plateau (figure), plus a robust
> relative error; (3) directional derivatives along ≥ 5 random directions; (4) N_iterations,
> N_ODE steps and N_EOS evaluations at every point used; (5) MAP by L-BFGS from ≥ 3 starts,
> compared with Mode 8's Metropolis–Hastings run (fixed seed) on the same data, with Mode 8's double
> counting of the mass constraint corrected in the comparison copy and stated.
>
> Performance: T_grad / T_primal for one evaluation, against a centred-difference gradient
> (2 N_p primal calls); peak memory (the `std::deque` storage of the host-only loops); CoDiPack and
> Enzyme on the same headers where they differentiate correctly (gradient checked first), on the
> g++/clang × `-O2`/`-O3` matrix. Produce `study/results/tierC.md` from a script with the Tier B
> columns plus the domain checks, the counts and the performance table, and flag every judgement
> call the writer or reviewer reported.

**Gate C:** every Stage A function verified; every repeat passes its hidden test; the assembled
forward matches MAGRATHEA at the nominal points; the AD gradient sits on the finite-difference
plateau for every parameter and every directional check agrees; L-BFGS reaches the region Mode 8's
chain finds; judgement calls reviewed by you. Stage B (C4: three layers, TRAPPIST-1 f) only after
Gate C.

*Status 2026-09-29: C1 and C2's derivations are done (all 12 functions verified; hidden 60/60;
∇θ log 𝓛 from the agents' adjoints validated at 18 points, `study/results/tierC.md`). The functions differ
from C1's plan (`eos_dP` replaced `eos_dP_fd`; `evolve_step` added) and the layer is 4 — see
`study/HANDOFF.md`. C3 completes Stage A.*

*Status 2026-09-29 (C3): Stage A complete — inference, performance, baselines and V4 in `study/results/tierC.md`; every Gate C
item holds except the experimenter's review of the C3 judgement calls. V4 amendment of 2026-09-29 (PROTOCOL).*

### Session C3 — complete Tier C Stage A

> Read `study/HANDOFF.md`, `study/tierC_spec.md` and `study/results/tierC.md` first. Branch `Paper_TierC`;
> start from a clean tree. The installed Tier C adjoints and `study/tierC/grad/` (`log_likelihood_gradient`)
> are the objects under test; do not re-derive anything and do not change the frozen layer (`.claude/`,
> DESIGN.md, `include/aad/`, `tests/adjoint/verify.hpp`) without asking me for an amendment.
>
> 1. **Inference demonstration (brief §10).** Make a comparison copy of Mode 8's sampler in `study/tierC/`
>    with the mass double-count corrected (the chain's target is L·N(M_obs, σ_M) in the original; the
>    copy samples the stated posterior — say exactly what you changed). With the TRAPPIST-1 f observations
>    of `run/mode8.cfg` (M = 1.039 ± 0.031, R = 1.045 ± 0.013), two layers, the tightened tolerances and fixed
>    seeds: (a) run the corrected Metropolis–Hastings chain long enough for a stable posterior mean and
>    covariance (report ESS); (b) find the MAP by L-BFGS (or BFGS) on −log p = −log 𝓛 − log prior using
>    `log_likelihood_gradient`, from ≥ 3 starts, in an unconstrained parameterisation of f_core ∈ (0, 1)
>    (logit) rather than clipping; report iterations, function and gradient evaluations, wall time and the
>    optimum; (c) compare the MAP with the chain's mode and the local curvature (Hessian by central
>    differences of the AD gradient) with the chain's covariance. Also report the original (uncorrected)
>    chain's result, to show what the double count does. Plot the chain with the MAP marked.
> 2. **Performance (brief §13, PROTOCOL §8).** On the installed adjoints: `study/bench`-style host timing of
>    each Tier C function (adjoint / primal, median of 20 after 3 warm-ups) and of the whole gradient
>    (T_grad / T_primal, against a centred-difference gradient), every verified repeat timed for the three
>    composites; peak memory of the host-only adjoints (`std::deque` storage). Baselines on the same
>    forward headers, gradients checked against aad's first: CoDiPack (tape; record tape size) and Enzyme
>    where it differentiates the function correctly, on the g++/clang × `-O2`/`-O3` matrix, ratios within one
>    build. If Enzyme or CoDiPack cannot handle a host-only function (templates, `std::deque`, the GSL
>    driver), say why and time what they can. Discuss the 10× cost of `shot_residual_adj` (recompute at every
>    composite call) with a measurement of where the time goes.
> 3. **V4** for the `AAD_HD` Tier C functions (`debye3`, `rkf45_hnew`, `mode8_loglik`, `eos_press`,
>    `eos_dP`, `eos_density`, `eos_dTdm`, `hydro_rhs`, `rkf45_step`) in `tests/cuda/test_device_tierC.cu`,
>    gating on `build-cuda-nofmad` and reporting the default-FMA tree with its condition factors.
> 4. **Report and gate.** Extend `study/tierC_report.py` with the inference, performance, baseline and V4
>    sections; regenerate `study/results/tierC.md`; check Gate C item by item and tell me which items hold.
>    Record judgement calls. Commit per step; update `study/HANDOFF.md` at the end.

### Session C4 — Stage B, TRAPPIST-1 f (after Gate C)

*The session prompt with C3's lessons is `study/C4_PROMPT.md` (2026-09-29); the text below is the paper-level description.*

> Stage B of the brief: three layers (core, mantle, hydrosphere), no atmosphere, θ = (M, f_core, f_mantle)
> with f_water = 1 − f_core − f_mantle (and a logit/softmax parameterisation for optimisation), following
> Rice et al. (2025): `water_legacy` hydrosphere (analytic EOS: Valencia water, Feistel & Wagner Ice Ih,
> Bezacier Ice VI/VII, Grande Ice X; its `Ice_Dummy` region flagged), 218 K surface, `study/tierC_assessment.md`
> §8. Plan first and stop at a checkpoint: the new forward functions (hydrosphere EOS and phase diagram,
> changes to `shot_residual` for a third layer), which existing functions change (and so which installed
> adjoints become stale and must be re-derived), the massless-layer branch at f_water → 0, the tolerances
> Stage B needs (assessment: fit 1e-12 / ODE 1e-14, ≈ 20 s per solve — say whether that is acceptable for
> V1 and for inference), and the hidden-test design. Run the forward-code audit (`study/auditor/`) on the
> new functions first if I have approved it by then. Then extract, test against MAGRATHEA, freeze hidden
> tests, run the derivations leaves first with `study/run_tierC.sh`, validate the three-parameter gradient
> as in C2, and repeat the C3 inference on TRAPPIST-1 f, comparing the water mass fraction with Rice et al.
> (16.2 % ± 9.9 % with broad core fraction; 6.9 % ± 2.0 % with an Earth-like mantle-to-core ratio) and
> stating every difference in model assumptions.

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
> registered function;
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
> anything (at Tier A–B rates, about $1.30 per run: 5 variants × 5 repeats = 25 runs per function; Tier C's
> composites cost more). Then, for all Tier B and Tier C functions, run every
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
