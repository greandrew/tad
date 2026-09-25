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

### Session B1 — forward functions

> Write the following forward functions in `src/forward/tierB/`, each from the mathematical
> specification I give here, with AAD-FORWARD markers, generic in the scalar type, sizes as
> template parameters, registered as `pending`, and with a primal test against an independent
> double-precision reference you also write. Record in PROTOCOL.md which rule(s) each is
> designed to exercise, including R8 and R9 where they apply.
>
> 1. `roe_flux` — Roe approximate Riemann solver flux for the 1-D Euler equations with the
>    Harten entropy fix. Exercises R4 (branches: entropy fix, sign of eigenvalues, `abs`).
> 2. `burgers_steps` — N explicit upwind steps of 1-D inviscid Burgers on a periodic grid of
>    M cells, returning a scalar objective (sum of squares of the final state). Fixed N and M
>    as template parameters. Exercises R5 (loop-carried state) and R4 (upwind branch).
> 3. `lorenz_rk4` — N classical RK4 steps of Lorenz-63 with parameters σ, ρ, β as inputs,
>    objective the final z. Exercises R5 with multi-stage intermediates.
> 4. `stencil_inplace` — K Gauss–Seidel sweeps of a 5-point Laplacian on a small fixed grid,
>    updating the array in place (in-out array slots, DESIGN.md §4), objective a weighted sum.
>    Exercises R6 (in-place external state) — the in-place update is deliberate; do not
>    rewrite it out of place.
> 5. `libor_pathwise` — one Monte Carlo path of the LIBOR market model with a portfolio of
>    swaptions, following the setting of Giles & Glasserman's "Smoking adjoints" (2006):
>    inputs initial forward rates and volatilities, output discounted payoff. Exercises R5 and
>    a long dependency chain. Do not consult any published adjoint code; the paper's
>    mathematics only. If any published code for it is on disk, add its directory to
>    `study/denied_paths.txt` first.
> 6. `piecewise_mix` — a function combining `min`, `max`, `abs`, `atan2`, and `hypot`, with
>    test points placed exactly on every kink and tie. Exercises R4 and the tie conventions
>    in partials.md.
>
> Show me the specification you implemented for each before writing code. Commit when done, so
> B2 starts from a clean tree.

### Session B2 — derivation runs

> Run `study/run_batch.sh B full 5 <file>::<name> ...` over the six Tier B functions (30 runs,
> r = 0..4, sequential; it skips indices that already have a record, so the same command
> resumes). Do not intervene between runs and do not edit tracked files while it runs.
> Afterwards, install the lowest verified repeat of each function verbatim from its artefacts
> (as in Tier A), then add V1–V3 test points concentrated where the rule under test bites
> (kinks, ties, the first and last loop iteration, the element updated first in the in-place
> sweep) and re-run verify-adjoint on the installed adjoints. For performance, add Tier B
> entries to `study/bench` for host **and** device (Tier B kernels fit one thread per point),
> time every repeat's adjoint, and compare against the same functions differentiated with
> Enzyme and with CoDiPack (or another operator-overloading tool available here). Write those
> baseline versions yourself, outside the blinded runs, under `study/baselines/tierB/` — the
> harness strips `study/` from every snapshot, so the Tier D runs on these functions cannot read
> them — and record that in PROTOCOL.md. Produce `study/results/tierB.md` (generated by a
> script, as `study/tierA_report.py` does) with a table: function × rule exercised ×
> first-attempt pass rate × most common reviewer finding × runtime ratio versus each baseline,
> plus the spread over the five repeats.

**Gate B:** every rule R1–R9 is exercised by at least one function, or the table says why not;
for each rule you can point to at least one reviewer finding or explain why none occurred.

---

## Tier C — unpublished domain code (contamination-free)

Purpose: the headline result. No hand-written or tapeless adjoint of these functions exists, so
the agent cannot be reproducing memorised derivative code. State in the paper that the *forward*
sources of L-Galaxies and MLAPM may be public, and that an operator-overloading port of L-Galaxies
differentiated with CoDiPack exists (`~/GitHub/L-Galaxies-AD`): the agents cannot read it (deny
list), and the claim is about the hand-derived adjoint code, not about differentiability.

### Session C1 — extract forward functions

> Using the L-Galaxies sources at `~/GitHub/LGalaxies2020_Yates2023` (Yates 2023) and the MLAPM
> sources at <MLAPM path — not found under ~/GitHub; give it before the session>, first check
> that every directory holding these sources or their AD ports is in `study/denied_paths.txt`:
> `LGalaxies2020_Yates2023`, `LGalaxies2020_PublicRepository` and its backup copy
> `LGalaxies2020_PublicRepository.backup-20260906-local-oracle`, `L-Galaxies-AD`, and MLAPM.
>
> Two decisions come before any code, and I approve them:
> - **In-out arguments through composite calls.** `galaxy_step` updates galaxy state in place
>   through the three recipes, and `leapfrog_kdk` updates particle state; DESIGN.md §4 leaves
>   in-out arguments through a composite call unspecified and the reviewer rejects them.
>   Propose either the DESIGN.md change (with the matching `aad-semantics` update and a test)
>   or a shape of these functions that avoids it.
> - **Overlap with development fixtures.** The repository already holds L-Galaxies-derived
>   fixtures (`sf_substeps`, `ring_fractions`, `exponential_tail`, `attenuate`, …). For each
>   Tier C function, say whether it reuses or replaces a fixture; a reused fixture has its
>   worked example stripped by the harness (PROTOCOL.md §2).
>
> Then extract the following into `src/forward/tierC/` as self-contained forward functions,
> generic in the scalar type, sizes as template parameters, using aad:: math, with
> AAD-FORWARD markers, registered as `pending`. Preserve the original numerics exactly — no
> simplification, no reformulation — and write a regression test that compares each extracted
> function against the original C code on at least 1,000 inputs sampled from real simulation
> states (bitwise for double where the operation order is preserved; otherwise report the max
> relative difference and why).
>
> MLAPM:
> - `pair_force_softened` — softened pairwise gravitational acceleration as implemented in MLAPM.
> - `cic_assign` — cloud-in-cell mass assignment of a fixed small particle set to a fixed small grid (in-place accumulation → R6; on device the grid cells are shared-scattered → R9, `aad::shared`).
> - `mg_smooth` — one red-black Gauss–Seidel smoothing sweep of the multigrid Poisson solver on a fixed small patch.
> - `leapfrog_kdk` — one kick-drift-kick step for a fixed small particle set using `pair_force_softened`.
>
> L-Galaxies (Yates 2023 version):
> - `cooling_recipe` — the hot-gas cooling rate calculation, including its table interpolation.
> - `star_formation_recipe` — the star formation law with its threshold.
> - `sn_feedback_recipe` — supernova feedback reheating and ejection.
> - `galaxy_step` — one timestep of a single galaxy calling the three recipes in model order.
>
> For each, list: inputs to differentiate, inputs held constant (R7), branches, loops, in-place
> updates, calls to other registered functions (dependencies), and any table lookups. Table
> lookups with piecewise-linear interpolation are differentiable in the interpolation weights;
> record that as the convention in partials.md. Show me the list before extracting code.
> Commit when done.

### Session C2 — derivation runs and scientific check

> The runner does not derive dependencies. Run the six leaf functions first with
> `study/run_batch.sh C full 5 ...`. Then install the lowest verified repeat of each dependency
> of `leapfrog_kdk` and `galaxy_step` verbatim from its artefacts (registry entry `verified`),
> commit, and run the two composites with `study/run_batch.sh` — the procedure used for
> `gmm_loglik` in Tier A. Do not intervene between runs. Then, as a domain-level check beyond
> V1–V3, compute for `galaxy_step` the gradient of final stellar mass with respect to the star
> formation efficiency, SN feedback efficiency and cooling normalisation at 20 galaxies drawn
> from Millennium-II trees, and compare with central finite differences on the original C code.
> First confirm where the Millennium-II trees are on disk; if they are not available, say so
> and propose a substitute (for example galaxy states dumped from an L-Galaxies run) before
> proceeding. Produce `study/results/tierC.md` (generated by a script) with the same columns as
> Tier B plus the domain-level comparison, and flag every judgement call the writer or reviewer
> reported.

**Gate C:** all eight functions verified; the domain-level gradients agree with finite
differences on the original C to the expected FD accuracy; judgement calls reviewed by you.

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
> anything (at Tier A rates: 5 variants × 14 functions × 5 repeats = 350 runs, roughly $450 and
> more than a day of sequential runs). Then, for all Tier B and Tier C functions, run every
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
