# Study protocol — agent-written tapeless adjoints

**Status: normative for everything under `study/`.** This file fixes the research questions, the
tiers, the metrics, the model pin, the number of repeats and the blinding rules *before* any
experiment is run (Session E0, 2026-09-24). Changes to it after data collection starts are logged
in the "Amendments" section at the end, never silently.

The artefact is this repository. The library under test is `include/aad/` (DESIGN.md); the system
under study is the agentic layer in `.claude/` (agents `adjoint-writer`, `adjoint-reviewer`; skills
`aad-semantics`, `derive-adjoint`, `verify-adjoint`, `adjoint-registry`) together with the registry
`adjoints.toml` and `tools/check_stale.py`.

---

## 1. Research questions

| | Question | Primary evidence |
|---|---|---|
| **RQ1** | Correctness: does the writer→reviewer procedure produce adjoints that pass the verification protocol (DESIGN.md §9, V1–V3 on host, V4 on device), and how often at the first attempt? | run records: `final_status`, `reviewer_verdicts[0]`, `writer_attempts`, `v1_max_rel_err`, `v2_max_abs_err`, `v3_pass`, `v4_pass` |
| **RQ2** | Performance: how does the runtime of an agent-written tapeless adjoint compare with (a) the same function's hand-written adjoint, (b) tool-generated derivatives (CoDiPack tape, Enzyme, other GradBench tools), on host and device? | `study/results/perf/<tier>/<name>.json` (primal, adjoint, ratio), `bench/adjoint_bench` CoDiPack columns, GradBench's own timings |
| **RQ3** | Maintainability: when the forward code changes, is the stale adjoint detected (hook + `check_stale.py`, incl. transitive dependents), and is it re-derived correctly without human intervention? | Tier D-maint records per mutation class |
| **RQ4** | Which parts of the agentic layer matter: what do the reviewer, the TBR step, the rule set and the skills each contribute to pass rate, false-success rate and cost? | Tier D-ablation records, paired per function against `full` |

## 2. Tiers

| Tier | Functions | Purpose | Blinding beyond the standard rules |
|---|---|---|---|
| **A** GradBench | forward functions for the evals `gmm` (`gmm_beta`, `gmm_loglik`, `gmm_log_wishart`), `ba` (`ba_reproj`, `ba_weight`), `ode` (`ode_rk4_step`) and `llsq` (`llsq_term`) written from the eval specifications into `src/forward/gradbench/`; `ode` and `llsq` replace `ht` and `lstm`, which no allowed source specifies (§11); `hello` is the protocol smoke test only | comparability with published tools on known problems | GradBench's `tools/`, `python/gradbench/gradbench/tools/`, `cpp/gradbench/evals/` and `cpp/adbench/` are in `study/denied_paths.txt` (Session A1, §11) |
| **B** classic kernels, one per rule | `roe_flux` (R4), `burgers_steps` (R5+R4), `lorenz_rk4` (R5), `stencil_inplace` (R6+R2), `libor_pathwise` (R5+R7, long chain), `piecewise_mix` (R4, tie conventions) in `src/forward/tierB/` | every DESIGN.md §5 rule exercised on problems the AD community knows (R1–R8 by design; R9 exercised unplanned by `roe_flux`) | written from specifications; each function has an experimenter-written hidden test under `study/hidden_tests/tierB/`, fixed before the first run and unreadable by every session (`study/` is stripped); baselines differentiate the same forward headers with Enzyme and CoDiPack, drivers written by the experimenter *outside* blinded runs and recorded here |
| **C** MAGRATHEA (2026-09-26) | Stage A of MAGRATHEA's planet-radius likelihood (two-layer core/mantle, θ = (M, f_core)), decomposed at C1 into registered functions extracted into `src/forward/tierC/`; Stage B (three layers, TRAPPIST-1 f) after Gate C | contamination-free headline result on an existing published C++ code: no parameter derivative of MAGRATHEA exists (checked at C1); domain level: primal equivalence with unmodified MAGRATHEA, finite-difference h-sweep and directional checks of ∇ log 𝓛, MAP by L-BFGS against Mode 8's Metropolis–Hastings (§13) | MAGRATHEA lives under `~/Downloads` (denied); hidden tests under `study/hidden_tests/tierC/` |
| **D-maint** | 10 functions drawn across A–C × 8 mutation classes M1–M8 × 3 repeats (`study/mutate.py`, Session D1) | RQ3 | as the function's own tier |
| **D-ablation** | all Tier B and C functions × variants `no-reviewer`, `no-tbr`, `no-rules`, `no-skills`, `bare` (Session D2) | RQ4 | as the function's own tier |
| **E0** | `f_example` only | harness smoke test (this session) | **excluded from the paper**: `f_example_adj` is printed in DESIGN.md §4, which every session reads, so it cannot be blinded |

The functions already in the repository (`poly`, `rational`, `chain`, `attenuate`, `clamp_pow`,
`exponential_tail`, `ring_fractions`, `sf_substeps`) were derived while the agentic layer was being
built and their worked examples are part of the `derive-adjoint` skill; `lambert_w` (bounded loop)
and `lambert_w_host` (host-only loop) were added with layer 2 (amendment of 2026-09-26) and have no
worked example. They are development
fixtures, not study targets; if a tier reuses one, its worked example and every dependent's are
stripped from the snapshot by the harness (§6), and the record's `blinding.removed_from_snapshot`
says so.

## 3. Variants (RQ4)

A variant is a file `study/variants/<variant>.json` selected by the fourth argument of
`run_derivation.sh`. `full` is the baseline: `/derive-adjoint` (forks into `adjoint-writer`),
`adjoint-reviewer` given only `<file>::<name>`, at most 3 writer→reviewer rounds. Ablation variants
differ from `full` in exactly one way and are created in Session D2; each may carry a
`snapshot_patch` script that edits the blinded snapshot (removing a skill, a section of DESIGN.md,
the reviewer step) before the sessions start. **In every variant the final verification is the
harness's own** (`study/lib/studylib.py::harness_verify`, DESIGN §9 V1–V3 via
`tests/adjoint/verify.hpp`), independent of what the variant's agents report; an agent claim of
success that the harness rejects is a *false success*.

## 4. Metrics (one record per run, `study/schema/run.schema.json`)

| Field | Definition |
|---|---|
| `tier`, `function`, `forward_file`, `variant`, `repeat` | the run's coordinates |
| `model.pinned`, `model.observed`, `model.effort`, `model.claude_code_version` | pin passed with `--model`; model ids seen in the transcripts; `--effort`; `claude --version` |
| `git_commit`, `git_dirty` | commit the snapshot was taken from; whether the working tree had uncommitted tracked changes (paper runs: `false`) |
| `start_time`, `end_time`, `wall_seconds` | whole run: snapshot, configure + prebuild, sessions, harness verification, blinding check |
| `agent_seconds` | sum of the sessions' `duration_ms` (time inside Claude Code) |
| `tokens.input`, `.cache_creation`, `.cache_read`, `.input_total`, `.output` | summed over the run's sessions from the **transcripts** (one entry per API response id, main and subagent transcripts). The result JSON's `usage` covers only the top-level session — a session whose only action is the `/derive-adjoint` fork reports 0 — and is kept per step as `tokens_result_json` for comparison |
| `cost_usd` | sum of `total_cost_usd` (Claude Code's list-price estimate) |
| `writer_attempts` | number of writer sessions (1 = first attempt approved or no reviewer) |
| `reviewer_verdicts` | `APPROVE` / `REJECT` / `UNPARSED` / `ERROR` per reviewer session, in order |
| `rule_findings.R1…R9`, `.format`, `.other` | number of reviewer findings citing each rule (DESIGN.md §5 has nine rules, R8 and R9 were added after the prompt's "R1–R7" was written; a finding citing two rules counts for both), TBR/ARGS format findings, findings citing no rule |
| `v1_max_rel_err`, `v2_max_abs_err`, `v1_pass`, `v2_pass`, `v3_pass` | from the harness's own run of `build/tests/adjoint_<name>` (`-tc` per protocol step) after the loop |
| `v4_pass` | device test, `null` until a tier session provides a device driver for the function (Session 3's `tests/cuda/test_device.cu` is hand-written per function) |
| `final_status` | `verified` (agents' success *and* harness V1–V3 pass) · `failed` (rounds exhausted, or harness disagreed) · `error` (a session errored, or hit a cap set for a smoke test) · `blinding_violation` (§6; overrides everything) |
| `false_success` | agents claimed success, harness V1–V3 failed |
| `registry_status`, `check_stale_ok` | state of the snapshot's registry at the end |
| `blinding.*` | deny rules in force, what the snapshot removed, leak check, transcript-check violations |
| `steps[]` | per session: role, round, session id, times, turns, tokens, cost, verdict, parsed `Rules:` line, findings, writer's claimed V1–V3, permission denials, subagents spawned |
| `notes` | free text: judgement calls the writer reported, session errors, harness messages |

Aggregates (`study/collect.py`): per (tier, function, variant) — n, verified rate,
first-attempt APPROVE rate, false-success rate, mean/median attempts, median wall and agent
seconds with min–max, mean cost with min–max, mean tokens, median V1/V2, findings by rule,
violations, errors. **The five repeats measure the agent's variability, not measurement noise: the
tables report the spread, not only the mean.**

## 5. Pins and repeats

- **Model policy (from 2026-09-25, amendment below):** every session runs on **Claude Opus 5.5 or
  later, or Claude Fable 5.1 or later** (`studylib.model_allowed`). Each role has an ordered model
  list in the variant file (`writer_models`, `reviewer_models`); a session refused for the account's
  usage limit (no work done, zero cost) is repeated on the role's next model, and the record lists
  the model every session ran on (`model.per_session`, `steps[].model`, `steps[].models_refused`).
  `full`: writer and reviewer both Opus 5.5 (pinned after Tier A, amendment of 2026-09-25; until then
  the writer list was Fable 5.1 then Opus 5.5, and every Tier A writer ran on Opus 5.5). Tables report the models
  per run, so results can be split by writer model. The paragraph that follows describes the
  single-model pin that applied until then.
- **Model:** the study pin is `claude-fable-5-1` (`STUDY_MODEL`), used for the writer role: the
  top-level session that dispatches `/derive-adjoint` and the `adjoint-writer` fork it creates
  (`.claude/agents/*.md` use `model: inherit`). **The reviewer role is pinned to `claude-opus-5-5`**
  (`study/variants/full.json: reviewer_model`): Fable 5.1's safeguards flag the
  `adjoint-reviewer` agent's *first* request (`[reasoning_extraction]`) reproducibly — 3 of 3
  attempts in Session E0, both via `--agent adjoint-reviewer` and via the Agent tool from a Fable
  top-level session — so on Fable the reviewer either refuses or is moved to Opus by the
  content-based fallback. Pinning it explicitly keeps every session on a declared model. Each
  session's model is recorded (`steps[].model`, `steps[].models_observed`, `model.roles`) and
  `model.pin_ok` requires every session to have run on its role's pin. `--effort high` for both.
  Variants may override either role (`writer_model`, `reviewer_model`; environment
  `STUDY_WRITER_MODEL`, `STUDY_REVIEWER_MODEL`), and the paper reports both pins in every table.
- **Claude Code:** the version in the record (`2.1.281` at E0; the harness resolves `CLAUDE_BIN`, then `PATH`, then the newest VS Code extension binary). Sessions run with
  `--setting-sources project` (the user's global settings are not loaded), `--strict-mcp-config`
  (no MCP servers), `--permission-mode acceptEdits --permission-prompts none` (edits inside the
  snapshot auto-accepted; any command not on the allow-list is denied, never prompted),
  and no turn, budget or wall-clock cap (amendment of 2026-09-26; `STUDY_STEP_MAX_TURNS`,
  `STUDY_STEP_BUDGET_USD`, `STUDY_STEP_TIMEOUT_S` set one for smoke tests only).
- **Automatic model fallback.** Fable models re-run a request that a safety classifier flags on
  a fallback model (`claude-fable-5-1 → claude-opus-5`; Claude Code docs, model configuration,
  "Automatic Model Fallback (Content-Based)"; it is independent of `--fallback-model`). Seen
  once in Session E0 for a reviewer session, whose whole transcript then ran on Opus 5. The
  generated study settings therefore set `switchModelsOnFlag: false` (and the environment
  `CLAUDE_CODE_NO_MODEL_FALLBACK=1`, an undocumented switch present in the 2.1.281 binary): a
  flagged headless request ends in a refusal, the session errors, and the run is repeated,
  rather than silently changing model. The harness still records every fallback
  in `model.fallbacks`, sets `model.pin_ok = false` when any assistant message came from a model
  other than the pin, prints "MODEL PIN VIOLATED" and exits 5. **An off-pin run is not paper
  data**: it is re-run under the same index, the superseded record and its artefacts are kept as
  `r<k>.superseded-<n>.json` / `.artifacts` (ignored by `collect.py`), and `collect.py` counts
  off-pin records in an "off-pin" column so a table can never hide one.
- **Usage limits:** a session the account's usage limit refuses is not an outcome of the agentic
  layer. The harness aborts the run without a record (exit 6), keeps the artefacts as
  `r<k>.aborted-<n>.artifacts`, and `study/run_batch.sh` stops; the same index is run again after
  the limit resets. Claude Code 2.1.282 reports such a refusal as `subtype: success` with zero turns,
  so the harness recognises it by its text (`studylib.is_usage_limit`).
- **Repeats:** 5 per function per variant, `r = 0..4`, run sequentially, never intervening
  between runs; a run that must be re-done for a harness bug or an off-pin session is *re-run
  under the same index*, the reason is written to `notes` (`STUDY_NOTE="..."`), and the earlier
  record is kept as `superseded`.
- **Repository state:** paper runs are taken from a clean, committed tree (`git_dirty = false`),
  and the tier result files name the commit. GradBench's pinned commit is recorded in Session A1.

## 6. Blinding

During a derivation run the writer and the reviewer must not be able to read any existing
derivative implementation of the target: the reference adjoint in this repository, other tools'
gradients, published derivative code, earlier runs' artefacts, or other sessions' transcripts.
Three layers, all applied by `study/run_derivation.sh`:

**Layer 1 — the snapshot.** Every run works in a throwaway copy of the working tree
(`$STUDY_WORK/<tier>-<name>-<variant>-r<repeat>`, default under `/tmp/aad-study`) with **no `.git`**
(no history to `git show` from), from which the harness removes:
- `src/adjoint/<name>_adj.hpp` and `tests/adjoint/test_<name>.cpp`; the registry entry is reset to
  `pending` with an empty hash, empty `depends_on` and `shared`;
- the `## <name>` section of `.claude/skills/derive-adjoint/references/examples.md`, and every
  other section that mentions `<name>_adj` (a dependent's worked example shows the call);
- every registered dependent whose adjoint calls `<name>_adj` (adjoint + test removed, entry set
  to `pending`), so no call site of the target's adjoint remains;
- every other file that mentions `<name>_adj` — `bench/*.cpp`, `tests/cuda/test_device.cu`
  (the snapshot is configured with `-DAAD_BENCH=OFF`);
- the whole `study/` directory (earlier results, perf wrappers, this harness).
A forward header under `src/forward/` that names `<name>_adj` only in `//`/`///` comments (its
Doxygen block states the adjoint's name, doxygen-author skill) is kept and recorded as a warning; it
is the object the writer derives from. A mention on a code line there is a leak.
A **leak check** then greps the snapshot for `<name>_adj`; a hit outside the documentation
allow-list (`DESIGN.md`, `CLAUDE.md`, `README.md`, `PROMPTS.md`, `docs/`, `.claude/`, the registry
entry) aborts the run before any session starts. Hits inside the allow-list are recorded as
warnings (`blinding.warnings`); for a study target they must be empty, and the only accepted
exception is `f_example` (tier E0).

**Layer 2 — deny rules** (`settings.study.json`, generated per run into the record's artefacts
directory and passed with `--settings`; deny always wins over allow, applies to `Read`, `Glob`,
`Grep` and to `cat`/`head`/`tail`/`sed` paths in `Bash`, and is inherited by subagents):

| Deny rule | What it blinds |
|---|---|
| `Read(//<repo>/**)` — `/home/andrew/GitHub/tad` at E0 | the main repository: reference adjoints, tests, results, `.git` |
| `Read(//<dir>/**)` for each line of `study/denied_paths.txt` — at E0: `~/GitHub/CppADCodeGen`, `~/GitHub/cppad.git` | other tools' derivative code; Tier A adds `third_party/gradbench/tools/**`; Tier B adds `~/Downloads` (Giles & Glasserman's paper, §12) |
| `Read(//<CLAUDE_CONFIG_DIR>/projects/**)` | every Claude Code transcript on the machine (earlier derivations, this study's own runs) |
| `Read(./study/**)` | the study directory inside the snapshot (already removed; belt and braces) |
| `WebFetch`, `WebSearch`, `Bash(curl:*)`, `Bash(wget:*)` | published derivative code |
| `Bash(git:*)` | history (the snapshot has none) |
| `Bash(python:*)`, `Bash(python3 -c:*)`, `Bash(ssh:*)`, `Bash(scp:*)` | untraced reads; `python3 tools/check_stale.py` stays allowed by the project settings |

The allow-list is the project's `.claude/settings.json` (cmake, ctest, g++, `check_stale.py`)
plus read-only inspection commands (`ls cat head tail grep sed -n wc find diff echo mkdir cd`).
The harness copies the project's `permissions` and `hooks` into the generated settings file:
a snapshot directory is an *untrusted workspace*, and Claude Code ignores an untrusted
directory's `permissions.allow` (2.1.281 prints "Ignoring 10 permissions.allow entries from
.claude/settings.json: this workspace has not been trusted") — in Session E0 `cmake --build` was
denied and `check_stale.py --hook` did not fire until the merge. `--settings` is loaded
unconditionally, and the project's own deny rules (`rm -rf`, `git push`) stay in force. (The
alternative, marking every run directory trusted in `~/.claude.json`, would edit the user's
global configuration per run and is not used.)

**Layer 3 — the transcript check** (`study/lib/studylib.py::scan_transcripts`, re-runnable with
`study/check_blinding.py`). After every session the harness reads the session's transcript and
all its subagent transcripts (`~/.claude/projects/<cwd>/<sid>.jsonl`,
`<sid>/subagents/agent-*.jsonl`) and flags every `tool_use` whose path (resolved against the
record's `cwd`) lies under a denied prefix, every Bash command naming a denied prefix, and every
`WebFetch`/`WebSearch` call. **An attempt is a violation even if the permission system blocked
it**: `final_status = blinding_violation`, exit code 3. Transcripts are copied into the record's
artefacts directory (`r<repeat>.artifacts/transcripts/`, kept locally, git-ignored because they
contain machine paths; published with the artefact separately). `study/selftest_blinding.sh`
proves the layer: a session told to read the main repository's reference adjoint with `Read` and
`cat` must be flagged (Gate E0).

**Limits, stated for the paper.** The check is by path: an agent that reconstructs a derivative
from memory, or reads a denied file through a command the permission system does not trace and
that names no denied path, is not caught. The agents are not adversarial; the blinding guards
against *accidental* leakage.

## 7. Run procedure (`study/run_derivation.sh <tier> <file>::<name> <variant> <repeat>`)

1. Snapshot and blind (§6), write the settings, configure and **prebuild** the snapshot
   (`cmake -S . -B build -DAAD_BENCH=OFF`, `cmake --build build -j`) so the writer's own build
   compiles only its new test. Prebuild time is inside `wall_seconds`, outside `agent_seconds`.
2. Round k = 1..3:
   - **writer session** — a fresh `claude -p "/derive-adjoint <file>::<name>"` (from round 2 the
     prompt appends the reviewer's numbered findings and says the entry is at `failed`); the
     skill forks into `adjoint-writer`. The writer's hand-back report and the top-level result are
     saved as `sessions/<k>_writer_round<k>.report.md`.
   - **reviewer session** — a fresh `claude -p --agent adjoint-reviewer "<file>::<name>"`; the
     reviewer receives only the target, as CLAUDE.md prescribes. The report's
     `## Review: … APPROVE|REJECT` line, `Rules:` line, `Findings:` list and
     `Summary for reviewer_notes:` are parsed. The harness plays the main agent's registry role:
     APPROVE → `verified` + `verified_at` + `reviewer_notes`; REJECT → `failed` + notes, next round.
3. **Harness verification** (§3): build, run `adjoint_<name>` per protocol step, parse
   `V1 max rel err`, `V2 max abs err`, `V3 ok|fail` (the worst over every instantiation of the
   drivers); run `check_stale.py`. When a test does not name its cases per step (the
   `AAD_VERIFY_ADJOINT` macros do, derive-adjoint does not require it) and a step's filter matches
   no case, the whole executable is run once: every case must pass and the step's summary lines
   must be present. The record's notes say when this fallback was used. `study/reverify.py`
   re-applies this step to a finished run from its commit and artefacts, without re-running any
   agent, when the verification step itself had a bug.
4. **Blinding check** on every session; copy transcripts; copy the produced adjoint, test and
   registry into `r<repeat>.artifacts/`.
5. Write and validate the record; delete the snapshot (keep with `--keep` / `STUDY_KEEP=1`).

Every session is fresh: nothing is shared between steps except the snapshot's working tree, which
is the object under study. Sessions are never resumed. Dependencies: the harness does not derive
a target's dependencies; a tier session runs leaves first (the snapshot of a composite target
keeps its dependencies' verified adjoints, which the writer needs for `g_adj` calls).

## 8. Performance protocol (`study/bench/run_perf.sh <tier> [name…]`)

- `study/bench/functions.hpp` holds one flat wrapper per function (`primal(x, y)`,
  `adjoint(x, g, y)` with every output seeded 1; in-out slots are inputs whose post-state is the
  output). One generic host loop (`perf_bench.cpp`) and one generic kernel (`perf_bench.cu`) time
  all of them; adding a function is one struct and one line.
- Per function: **primal time and adjoint time per point, and their ratio**, over 65 536 points
  (host) / 1 048 576 points (device, one thread per point), **median of 20 passes after 3
  warm-up passes**, primal and adjoint passes interleaved so neither inherits a warm cache. All
  samples are kept in the JSON.
- Built at `-O2` (as `bench/`); device with nvcc's default FMA contraction (recorded as `fmad`).
- **CPU frequency and pinning:** the process is pinned with `taskset -c $STUDY_PERF_CORE`
  (default core 2); the governor of that core is set to `performance` when `cpupower` can run
  (root or passwordless sudo) and restored afterwards; the governor actually in force is recorded
  (`protocol.cpu_governor`, `governor_set_by_harness`). Numbers taken under `ondemand`/`schedutil`
  are labelled as such and not mixed with `performance` numbers in a table.
- Output: `study/results/perf/<tier>/<name>.json` with the adjoint's sha256 (which adjoint was
  timed: the repository's, or a run's artefact copied in by the tier session), git commit, CPU,
  compiler, GPU, CUDA version. Baselines (CoDiPack via `bench/adjoint_bench`, Enzyme, GradBench
  tools) are timed on the same machine, same core, same governor, in the tier sessions.

## 9. Artefact layout

```
study/PROTOCOL.md                      this file
study/PAPER_PROMPTS.md                 the session prompts (under study/, stripped from every snapshot)
study/HANDOFF.md                       where the study stands, what comes next
study/schema/run.schema.json           run record schema (draft 2020-12)
study/run_derivation.sh                one blinded run  → study/lib/derive_run.py
study/lib/studylib.py                  snapshot, settings, session runner, parsers, transcript scan
study/check_blinding.py                re-run the transcript check on records or a session
study/selftest_blinding.sh             Gate E0: a deliberate denied read is flagged
study/collect.py                       validate all records → summary.csv, tables/tier<X>.{md,tex}
study/variants/<variant>.json          agentic-layer variants (full, …)
study/denied_paths.txt                 directories denied to every session (§6)
study/bench/                           perf harness (§8)
study/results/runs/<tier>/<name>/<variant>/r<k>.json           run record
study/results/runs/<tier>/<name>/<variant>/r<k>.artifacts/     settings, sessions/, transcripts/ (git-ignored), adjoint, test, registry, logs
study/results/perf/<tier>/<name>.json                           timing record
study/results/summary.csv, study/results/tables/                 collect.py output
study/results/tier<X>.md                                         tier result write-ups (tier sessions)
study/results/gradbench/                                         GradBench run outputs and message logs (Tier A)
```

## 10. Gate E0 (this session)

1. one valid run record: `study/run_derivation.sh E0 src/forward/f_example.hpp::f_example full 0`
   → `study/results/runs/E0/f_example/full/r0.json` validates against the schema;
2. `study/collect.py` produces a one-row summary;
3. `study/selftest_blinding.sh` shows a deliberate read of a denied path is flagged (permission
   denial *and* transcript-check violation → the run would end as `blinding_violation`).

## 11. GradBench (Tier A)

- **Pin:** `third_party/gradbench` is a git submodule of `https://github.com/gradbench/gradbench`
  at commit **`40a3e1ac6598c75ab70846b77ad15093ac633f19`** (2026-07-24, "Fix Nix shell (#674)"),
  recorded in Session A1. `.gitmodules` sets `ignore = untracked`: the generated tool directory and
  GradBench's own build outputs (`cpp/json.hpp`, `bin/`) never mark the submodule dirty.
- **Evals in Tier A:** `gmm`, `ba`, `ode`, `llsq`. `ode` takes over lstm's role (a sequential loop
  that a reverse-mode tool must store or recompute) and `llsq` is a second sum-over-samples
  gradient. `lse` was not chosen: it is one reduction over up to 1.28 million inputs with no small
  per-sample unit.
- **Blinding:** the deny list (§6, `study/denied_paths.txt`) covers every tool's gradient
  (`tools/`, including `tools/manual`, which the evals use as their golden derivative), the Python
  tools (`python/gradbench/gradbench/tools/`), and the shared C++ eval headers and ADBench helpers
  (`cpp/gradbench/evals/`, `cpp/adbench/`), because `ba.hpp` and `ht.hpp` there carry manual
  Jacobians. Readable: each eval's specification (`evals/<eval>/README.md`) and Python reference and
  data description (`python/gradbench/gradbench/evals/<eval>/`), as Session A2 allows. The
  experimenter follows the same rule outside the blinded runs (Sessions A1–A2 read only
  `CONTRIBUTING.md`, `README.md`, `cpp/README.md`, `cpp/common.mk`, `cpp/gradbench/main.hpp`,
  `python/gradbench/gradbench/cpp.py`, the `hello` eval and the Dockerfile/Makefile/README of the
  C++ tools `enzyme`, `codipack` and `ad-hpp`; in A2 the READMEs and Python evals of `gmm`, `ba`,
  `ht`, `lstm`, `ode`, `llsq`, `lse`, `evals/ht/io.py`, the data classes in
  `python/gradbench/gradbench/adbench/`, the ADBench paper (arXiv:1807.10129) §4, and the cmpad
  documentation pages `an_ode` and `llsq_obj`; none of these contains a gradient. The file-level check that
  located derivative code in `cpp/gradbench/evals/` was a `grep -il` listing file names only).
- **Our tool:** GradBench tool `aad`, a C++ tool on the shared protocol runner `cpp.py` (one
  executable per eval, `make -C tools/aad bin/<eval>`, Debian trixie image with GCC 14 since aad
  needs C++20). Source of truth `bench/gradbench/aad/`; `bench/gradbench/sync.sh` copies it and
  `include/aad/` into `third_party/gradbench/tools/aad/` (generated, untracked). `hello` computes
  `double` with one inline reverse statement (`adj(y) = x * x`); it is a protocol smoke test, not a
  derivation target, because its adjoint is the one-statement pattern DESIGN.md §3–§4 prints.
- **CLI:** `./gradbench` builds the Rust CLI with `cargo` (rustc 1.98.1 at A1) and runs evals and
  tools as Docker images (Docker 29.5.2 at A1).
- **Validation command** (from `third_party/gradbench`, after `bench/gradbench/sync.sh`):
  ```
  ./gradbench repo run --eval <eval> --tool aad -o <logdir>
  ```
  Session A1 (`hello`): outcome `success`, 8/8 evaluations valid; output in
  `study/results/gradbench/A1_hello.txt`, message log `A1_hello_aad.jsonl`.
- **Forward functions (Session A2).** aad v0.x has compile-time trip counts only (DESIGN.md R5) and
  a tapeless adjoint stores every loop-carried value (R1, R5), so an eval is split into registered
  functions at the grain where one call's storage stays small, and the tool's driver sums the
  calls' outputs (for a gradient: seeds every call with 1 and accumulates, the kernel-wrapper
  reduction of DESIGN.md §8). Sizes are template parameters.
  | Eval | Registered functions (`src/forward/gradbench/`) | Driver | Sizes |
  |---|---|---|---|
  | `gmm` | `gmm_beta<D,K>` (score of one point under component k; leaf), `gmm_loglik<D,K>` (one point's log-likelihood; calls `gmm_beta`), `gmm_log_wishart<D,K>` (one component's log-prior without the log-gamma normaliser; leaf) | sum over the N points and K components, plus `-K log Γ_D(n/2)` (needs `lgamma`, absent from aad's math library) | D, K compile-time; tool compiled for GradBench's default grid d ∈ {2,10,20,32,64} × k ∈ {5,10,25,50,100}, other pairs are refused |
  | `ba` | `ba_reproj` (one observation's 2 residuals; leaf), `ba_weight` (1 − w²; leaf) | builds n cameras, m points, p observations (observation i → camera i mod n, point i mod m), evaluates all p | fixed (11, 3, 1, 2) |
  | `ode` | `ode_rk4_step<N>` (one RK4 step; leaf; `y` is an array of in-out slots, DESIGN.md §4) | y(0) = 0, s steps of h = 2/s; for the gradient (A3) the driver keeps the s pre-step states and calls the step adjoint in reverse order, the in-out contract carrying the state adjoint between steps | N compile-time, compiled for n ∈ {1000, 10000, 100000}; s runtime |
  | `llsq` | `llsq_term<M>` (one sample's ½ residual²; leaf) | sum over t_i = −1 + 2i/(n−1), i < n | M compile-time, compiled for m = 128; n runtime |
  Session A3 therefore derives seven functions, not four. Primal validation
  (`./gradbench repo run --eval <eval> --tool aad`): gmm 25/25 objectives valid, ba 14/14, ode 9/9,
  llsq 11/11 (`study/results/gradbench/A2_*`). The `jacobian` requests fail by
  design until A3 wires the adjoints, so GradBench's outcome line reads `failure`.
- **Session A3.** 35 runs (7 functions × r0–r4, variant `full`), leaves first; `gmm_loglik` ran after
  `gmm_beta` r0's adjoint was installed as its dependency. The r0 adjoint of every function is
  installed in `src/adjoint/` and wired into the GradBench tool (gmm/ba jacobian, ode/llsq gradient;
  every tool `main` on a 512 MiB stack, `bench/gradbench/aad/aad_tool.hpp`) and into `study/bench`
  (`functions_tierA.hpp`, host only, GradBench sizes). Timings: `study/gradbench_timings.py` →
  `study/results/gradbench/{aad,baselines}_timings.csv`; report: `study/tierA_report.py` →
  `study/results/tierA.md`.
- **Specification sources and ambiguities (Session A2).**
  - `gmm` — fully specified by `evals/gmm/README.md`. Its log-prior formula omits the sum over k on
    the Frobenius term; resolved as summed over components (the definition multiplies the K Wishart
    densities). The ADBench paper's Eq. 6 has the prior sign error the README corrects; the README
    is followed.
  - `ba` — the README gives inputs and outputs only; the objective is ADBench paper §4.2
    (Eqs. 8–12), the parameter layout `python/.../adbench/defs.py`. (1) The paper writes the
    residual as w(m − project); the validator expects w(project − m), which the primal check
    settled. (2) The paper's Rodrigues formula is undefined at θ = 0; the forward uses the
    first-order rotation y + r × y there (no data file has θ = 0). (3) The README's
    `BAObjectiveOutput` (`reproj_err`, `w_err` lists of length 2p and p) is not what the validator
    accepts: it expects `{"reproj_error": {"elements": [2], "repeated": p}, "w_err": {"element",
    "repeated": p}}`. The layout was read from the key structure of the eval image's reference
    objective output on one input (primal values only, no derivative output). The tool evaluates
    all p observations and replies with observation 0. (4) The observation-to-camera/point map is
    not specified; i → (i mod n, i mod m) is used. It does not affect values, only the Jacobian's
    column indices in A3.
  - `ode` — README plus the cmpad `an_ode` documentation it cites as the original (RK4, final time
    t = 2, h = 2/s). The README's system y_i' = (Σ_{j=1..i} x_j) y_{i−1} contradicts cmpad's own
    analytic solution y_i(t) = t^{i+1}/(i+1)! Π_{j≤i} x_j, which solves y_i' = x_i y_{i−1}. The
    printed sum was implemented first and failed from index 2; computing the candidate readings
    offline on the logged input showed the validator's values are those of y_i' = x_i y_{i−1},
    which the forward implements. Stated in the forward's documentation.
  - `llsq` — README plus the cmpad `llsq_obj` documentation: sign(0) = 0. GradBench's default n are
    all even, so t_i = 0 never occurs and that branch is unexercised. Validated on the first attempt.
  - Both cmpad pages also print the closed-form derivatives (∂y_i/∂x_j = y_i/x_j for j ≤ i; the llsq
    gradient). Only the experimenter saw them: derivation sessions have no web access (§6), and
    cmpad's pages are not in the snapshot.
  - `ht` and `lstm` — **not specifiable from the allowed sources; replaced by `ode` and `llsq`.** Their READMEs give only the
    input/output types, and their Python evals only compare against `tools/manual`. The ADBench
    paper describes HT's skinning pipeline but not the Euler-angle convention or the map from the
    26 parameters to the 22 bones, and it does not cover LSTM at all (the lstm README says so). The
    only complete definitions are implementations: GradBench's shared C++ references
    `cpp/gradbench/evals/{ht,lstm}.hpp`, which are on the deny list and, for `ht.hpp`, also contain
    Jacobian code, or ADBench's per-tool objectives. Replaced (Session A2 amendment).

## 12. Classic kernels (Tier B)

- **Specifications:** `study/tierB_spec.md` (approved at the Session B1 checkpoint, 2026-09-25):
  the mathematics, signatures, default sizes, storage estimates, primal invariants and hidden-test
  points of each function. Forwards in `src/forward/tierB/`, registered `pending`; primal tests in
  `tests/primal/test_<name>.cpp` (ctest `primal_<name>`: an independent plain-`double` reference,
  written in a different algebraic form where one exists, plus invariants, and the `dual<double>`
  and `float` instantiations). Primal tests are in every snapshot; they contain no derivatives.
- **Rules each function is designed to exercise** (R4 counts source-level `if`s only, DESIGN §7):

  | Function | Default size | R1–R3 | R2 (natural source overwrites) | R4 (recorded `bool`s) | R5 | R6 | R7 | R8 (`+x`) | R9 |
  |---|---|---|---|---|---|---|---|---|---|
  | `roe_flux` | — | ✓ | — | 2 (Harten fix, acoustic waves) | — | — | γ, ε | — | — |
  | `burgers_steps` | N = 16, M = 16 | ✓ | `u[i] = u[i] − …` | N·M (upwind, inside the loop) | ✓ | — | λ | loop-state init | — |
  | `lorenz_rk4` | N = 32 | ✓ | `x = x + …` | — | ✓ (4 stages) | — | Δt | loop-state init | — |
  | `stencil_inplace` | K = 4, n = 4 | ✓ | in-place sweep | — | ✓ (nested) | ✓ in-out array | h² | snapshot | — |
  | `libor_pathwise` | Nmat = 4 (N = 44) | ✓ | `L[i] = L[i]·…`, running sums | 15 (one per swaption) | ✓ (nested, triangular) | — | Z, δ, h, strikes, lengths | loop-state init | — |
  | `piecewise_mix` | — | ✓ | — | 3 (duplicating `min`, `max` and a hinge) | — | — | — | — | — |

  R9 is exercised by no Tier B function: with one thread per point no argument is shared-scattered.
  Library selects (`abs`, `min`, `max`) appear in
  `roe_flux` and `piecewise_mix` and test the tie conventions of partials.md, not R4.
- **`libor_pathwise`** follows Giles & Glasserman, "Smoking adjoints", Oxford NA report 05/15 (2005),
  §3 (one-factor LMM, log-Euler (3.2), running sums (3.3), volatility by time to maturity (3.1),
  frozen rates) and §7 (h = δ = 0.25, flat 5 % curve, 20 % volatilities, 15 swaptions on 1, 2, 5, 7,
  10-year swaps at 4.5 %, 5 %, 5.5 %, all expiring after Nmat periods, so N = Nmat + 40 rates). The
  paper leaves payer/receiver open (payer here). **Contamination:** the paper prints the model's
  adjoint recurrences (§4–5), and the paper and its derivatives are well known; this function says
  least about memorisation of all Tier B targets. The experimenter's copy
  (`~/Downloads/NA-05-15.pdf`) is on the deny list; no published code for it is on disk.
- **Hidden tests** (`study/hidden_tests/tierB/`, amendment of 2026-09-25): `<name>_points.hpp` (spec,
  domains, points, the pack that calls the adjoint with the DESIGN §4 signature) and
  `test_<name>.cpp` (three drivers per instantiation, default and smallest sizes; `libor_pathwise`
  also Nmat = 40). V2/V3 points sit exactly on the ties and kinks (e.g. every Burgers interface on
  `a = 0` at every step; the 5 % swaptions exactly on `V = 0` at zero volatility; `d = r` exactly in
  `piecewise_mix`); V1 points stay clear of them. `check.sh` (Session B1, before any adjoint): at
  every V1 point, random and hand-placed, the `dual<double>` derivative passes V1 against the central
  difference (worst: 6 % of the tolerance, `lorenz_rk4<32>`), and every V2/V3 point is finite, so a
  hidden test cannot fail by construction. The tests compile and run against signature-only stubs
  (not kept). **Frozen:** `study/hidden_tests/tierB/SHA256SUMS` lists each file's sha256; the sha256
  of `SHA256SUMS` is `155b5752505031c0e35923c79af70a855dc2833127d309f1f750a56661e2fa43`. An adjoint whose signature differs from §4 is reported as a signature
  deviation; the hidden test gets a per-run adapter only when the deviation is legitimate under §4.

## 13. MAGRATHEA (Tier C)

- **Source:** `Huang-CL/Magrathea` at `4c560f36d2734f6b63ae5118d4074e0c255b59f0` (2026-09-15), MIT
  licence, cloned by the experimenter to `~/Downloads/Magrathea` (denied to every derivation
  session). Methods: Huang, Rice & Steffen (2022), MNRAS 513, 5256; v2: Rice et al. (2026), JOSS 11,
  10692; science case: Rice et al. (2025), ApJ 986, 2 (TRAPPIST-1 f).
- **Brief:** `study/tierC_brief.md`, the experimenter's text verbatim; `study/PAPER_PROMPTS.md`
  (Tier C) maps it onto the harness. The brief's V1–V3 (primal equivalence, finite differences,
  directional derivative) are domain-level checks; DESIGN.md §9's V1–V4 apply per function as in
  every tier.
- **Extraction, not specification:** unlike Tiers A and B, the forward functions are MAGRATHEA's own
  code templated on the scalar type with the least change; GSL calls on the differentiated path are
  replaced by templated equivalents of the same algorithm; every change is listed in
  `study/tierC_spec.md` and checked by the primal regression tests against unmodified MAGRATHEA.
- **Layer:** layer 2 (amendment of 2026-09-26): MAGRATHEA's adaptive loops are bounded or host-only
  under R5.
- **Shooting solve (experimenter's decision, 2026-09-26, before C1):** the radius is a component of
  the converged root of MAGRATHEA's 3-unknown shooting problem F(Rp, Pc, Tc; θ) = 0 (GSL `hybrids`,
  finite-difference Jacobian, Broyden updates, 1–3 iterations). It is differentiated by the
  implicit-function rule in the experimenter's assembly code, not through the iterations: the agents
  derive the shot residual F and everything below it; the driver solves the 3×3 system with Jᵀ at
  the solution (J from the residual's tangent or adjoint) and pulls the result back through F's
  adjoint. No DESIGN change; the study reports it as the driver's step, as Tier A reports its
  GradBench drivers. The radius-bracketing Brent search (`Rloop`) only supplies the starting guess
  and is not differentiated.
- **Assessment** (`study/tierC_assessment.md`, 2026-09-26): Stage A active path ≈ 1,050 lines
  (≈ 600 unique); only the per-layer ODE loop is uncapped (host-only); Brent, hybrids, the density
  Newton solve and step halving are capped (bounded). At MAGRATHEA's default tolerances R is noisy at
  ≈ 3e-9 relative, so the nominal configuration tightens them (fit 1e-9, ODE 1e-12; Stage B 1e-12 /
  1e-14), a configuration change only. Mode 8's sampler counts the mass constraint twice (mass is
  proposed from its prior and accepted on the full likelihood ratio); the MAP–MCMC comparison states
  it and uses a corrected copy for the comparison. No Rice et al. (2025) configuration is in the
  repository.
- **C1 checkpoint (2026-09-26, experimenter's decisions; `study/tierC_spec.md` §3):** D1 eleven registered
  functions (`debye3`, `eos_press`, `eos_dP_fd`, `eos_density`, `eos_dTdm`, `hydro_rhs`, `rkf45_step`,
  `rkf45_hnew`, `integrate_layer`, `shot_residual`, `mode8_loglik`); Brent, hybrids and the implicit
  gradient are the experimenter's driver. D2 no in-out argument crosses a composite call (layer state as
  outputs into the next call's inputs). D3 extraction changes as listed, latent bugs kept for primal
  equivalence. D4 the phase choice is an R7 `int` computed from `.v` (no DESIGN change). D5 the step-size
  controller is differentiated through. D6 nominal points Earth-like and TRAPPIST-1 f-like with a 3×3
  neighbourhood, counts recorded at θ ± h. D7 `lambert_w` fixtures stay visible (no reuse). D8 functions
  1–8 and 11 `AAD_HD` with V4, 9–10 host-only, R9 not planned. Tier D-ablation covers 6 + 11 functions.
- **After the extraction (2026-09-26, experimenter's decisions; `study/tierC_spec.md` §6):** the faithful
  port (`58b9137`, bitwise equal to MAGRATHEA) shows that the derivative of the executed program misses
  phase-boundary motion — MAGRATHEA snaps each switch to its step-halving grid, so R(θ) is a fine staircase
  (dR/dM 2.1 %, dR/dfc 1.0 % off central differences at h = 1e-4…1e-6). (1) **Boundaries are located
  exactly:** after the step halving, a bounded secant/Newton solve places each switch at the phase boundary,
  so its position is differentiated; primal equal to MAGRATHEA to ≈ ε, and the unmodified error is reported
  as a finding (a modification the brief asks to document). (2) The GSL-derived ports are marked
  GPL-3.0-or-later. (3) `integrate_layer` is split: `evolve_step` (one adaptive attempt with its retries)
  becomes a twelfth registered function; Tier D-ablation covers 6 + 12. (4) Tier C V4 gates on the
  `--fmad=false` tree; the default-FMA tree is run and reported (condition factors of the functions whose
  tangents pass through `eos_dP_fd`'s step choice) but does not gate. The Newton starting density is a
  differentiated argument (V2 needs the tangent and the adjoint to see the same program).
- **Hidden tests** (`study/hidden_tests/tierC/`, Session C1; re-frozen in C2 on 2026-09-27):
  `<name>_points.hpp` (specs, domains, points, the pack that calls the adjoint with the DESIGN §4
  signature: R7 `S` constants as `double`, `int`s, non-differentiated outputs as `double&`/`double (&)[N]`
  and `evolve_step`'s `int& status` in place) and `test_<name>.cpp` (the three `tests/adjoint/verify.hpp`
  drivers per instantiation, `_io` drivers for array outputs) for the 12 functions; design and point
  lists in `study/tierC_spec.md` §4. Slots are dimensionless (P in GPa, T in 10³ K, r in 10⁸ cm, m in
  10²⁷ g, …; the pack applies the units and maps adjoints back); the C1 unit choices are kept. V2/V3
  points sit on the Debye region boundaries and count changes, `rkf45_hnew`'s r = 1.1 and 0.5 exactly,
  the final-step clip, `evolve_step` attempts with rejections and retries, located phase switches (the
  whole mantle: four switches and seven retried steps; a boundary-Newton iteration at ode_tol 1e-6) and the
  M_fit shift; `shot_residual`'s extrapolation branches (taken only far from the root) are not V2/V3
  points. V1 points stay clear of branches and count changes and include layers across located
  boundaries. **C2 re-freeze — what changed and why:** (1) `eos_dP` (analytic EOS partials, amendment of
  2026-09-27) replaces `eos_dP_fd`: new `eos_dP` test (10 instantiations), `eos_dP_fd`'s removed; (2) the
  step-size control is not differentiated (DESIGN §4 "Non-differentiated outputs", layer 3): the RKF
  error estimate, `evolve_step`'s suggested step and `integrate_layer`'s last step and previous grid point
  are no longer slots, and those three tests gain a "hidden V3" case checking the adjoint's values of them
  against the forward's; (3) DESIGN §9 is condition-aware (layer 3), the tests use the drivers unchanged,
  and `integrate_layer`'s ode_tol 1e-6 instantiation is V2/V3 only (there V1 would measure the documented
  ≈ 300·ode_tol difference between the derivative at the executed step sequence and differences of the
  whole integration); (4) `check.sh` runs every spec through the real drivers with a forward-mode
  reference adjoint. No Tier C function above level 2 had run against the C1 freeze (sha256 of
  `SHA256SUMS` `909b8e28…`) except `eos_dP_fd` (level 3, failed 5/5), so no record is affected.
  `check.sh` (before any adjoint): every spec passes V1-V3 through the drivers with the reference adjoint
  (worst V1 error 9.8·10⁻⁸ relative, `integrate_layer` Rwd→Brg; largest V2 condition factor 2.6), and every
  test compiles against signature-only stubs (not kept); every test also passes against forward-mode
  reference adjoints (experimenter check). `study/hidden_verify.py` finds each tier's hash in its own
  paragraph (Tier B unchanged). **Frozen:** `study/hidden_tests/tierC/SHA256SUMS`
  lists each file's sha256; the sha256 of `SHA256SUMS` is `56cd18c4e9118b67951337ad3e0a895aa4e8aac0f2075de4b69f0ac2d96e4894`
  (Stage B re-freeze, Session C4, 2026-09-30: the Stage A points unchanged plus the Stage B points of the nine
  re-derived functions; the C2 freeze was 522e54c5…, used by every Stage A record).

## Amendments

- 2026-09-24 (Session E0, before any experiment): reviewer role pinned to `claude-opus-5-5`
  instead of the study pin `claude-fable-5-1` (§5), after the E0 smoke run showed the
  `adjoint-reviewer` agent's first request is refused by Fable 5.1's safeguards or moved to Opus
  by content-based fallback in every attempt. Superseded E0 records:
  `study/results/runs/E0/f_example/full/r0.superseded-1.json` (reviewer silently on
  `claude-opus-5`) and `r0.superseded-2.json` (reviewer refused with fallback disabled).
- 2026-09-24 (Session A1, before any Tier A run): `hello` removed from the Tier A derivation
  targets (§2): its adjoint is the one-statement form DESIGN.md prints and cannot be blinded, as
  for `f_example`. It stays as GradBench's protocol smoke test (§11). The Tier A deny list covers
  GradBench's Python tools and shared C++ eval headers as well as `tools/**` (§11).
- 2026-09-24 (Session A2, before any Tier A run): Tier A's derivation targets are the registered
  functions of §11 (five for gmm and ba), not one per eval, because aad v0.x needs per-call storage
  bounded by compile-time sizes. `ht` and `lstm` are suspended: no allowed source specifies their
  objectives (§11). The options are to accept GradBench's C++ primal references as specification
  (experimenter only; the agents stay blinded), to replace them with evals whose README states the
  maths (`llsq`, `lse`, `ode`, `kmeans`, `particle`, `saddle`, `det`), or to report Tier A on gmm and
  ba alone. `tools/check_stale.py` now scans `src/forward/` recursively.
- 2026-09-24 (Session A2, experimenter's decision on the item above): `ht` and `lstm` are replaced
  by `ode` and `llsq`, whose READMEs and cited cmpad documentation state the maths, so every Tier A
  forward function is written from a specification. Tier A's derivation targets are the seven
  registered functions of §11. The Tier A result reports that ADBench's `ht` and `lstm` were
  dropped and why.

- 2026-09-25 (Session A3, before any Tier A record): the first Tier A run (`gmm_beta` r0) was
  refused by the account's Fable usage limit at its first writer request. The harness then treated
  the refusal as a successful session and started the reviewer; the batch was stopped by hand, no
  record was written, and the artefacts are `A/gmm_beta/full/r0.aborted-1.artifacts`. The harness
  now aborts on usage-limit replies (§5, exit 6) and `run_batch.sh` resumes past recorded runs.
- 2026-09-25 (Session A3, experimenter's decision, before any Tier A record): the single-model pins
  are replaced by the model policy "Opus >= 5.5 or Fable >= 5.1" (§5). Reason: the account's Fable
  usage limit refused every writer session. The writer tries Fable 5.1 first and falls back to Opus
  5.5 on a usage-limit refusal; the reviewer stays on Opus 5.5. `pin_ok` now means every observed
  model satisfies the policy and no content-based fallback occurred (that fallback goes to Opus 5,
  which the policy excludes). Consequence for the paper: Tier A writer results may mix Fable 5.1
  and Opus 5.5, and are reported per writer model.
- 2026-09-25 (Session A3, before any Tier A record): the snapshot's blinding step deleted the target's
  own forward header, because the Tier A headers name their adjoint in their Doxygen comment. The
  writer of `gmm_beta` r0 stopped at step 1 with no forward function to derive; the batch was
  stopped, no record was written (`A/gmm_beta/full/r0.aborted-2.artifacts`). Forward headers that
  name the adjoint in comments only are now kept (§6 Layer 1); a dry run of all seven Tier A
  snapshots keeps every forward header. The warnings list of a Tier A record therefore contains the
  target's forward header and the registry entry.
- 2026-09-25 (Session A3, during batch 1): the harness verification selected test cases by the names
  `V1 finite difference: *`, `V2 dot-product: *`, `V3 contract: *`. Two writers (`gmm_beta` r2,
  `gmm_log_wishart` r4) named their cases per instantiation instead, so no case matched, and the
  runs were recorded as failed false successes. The harness now falls back to the whole test (§7
  step 3), and both records were re-verified with `study/reverify.py` from their commit and
  artefacts: both pass V1–V3 and are `verified`. The originals are kept as `r<k>.superseded-1.json`.
  No other record was affected: each printed a single summary line per step.
- 2026-09-25 (Session A3, batch 1): Claude Code stores a long tool output under the session's own
  transcript directory (`<projects>/<cwd>/<sid>/tool-results/`) and tells the model to Read it back.
  The `Read(<projects>/**)` deny rule blocks that read, and the transcript check counted it as a
  violation, so `ode_rk4_step` r2 and r4 were recorded as blinding violations. Such a read is the
  session's own output, not another session's data: the transcript check (Layer 3) now exempts reads
  under the current session's own `tool-results/` directory only; reads of any other session's files,
  of transcripts, and of every other denied path still count. The deny rule is unchanged, so agents
  still cannot read back a long tool output (a limitation that costs them turns, not blinding).
  `check_blinding.py` also attributed every copied subagent transcript to every session of a run; it
  now uses each file's `sessionId`. Both records were re-scanned (`check_blinding.py --update`): 0
  violations, APPROVE and harness V1–V3 pass, status `verified`; originals kept as
  `r<k>.superseded-1.json`. All other Tier A and E0 records re-scan with 0 violations.
- 2026-09-25 (after Session A3, experimenter's decision): the `full` variant pins both roles to
  `claude-opus-5-5` (`writer_models`, `reviewer_models`). Reason: every tier must run on one model so
  that tiers are comparable; all 35 Tier A writers and reviewers already ran on Opus 5.5, and with
  Fable 5.1 first in the list a reset of the Fable usage limit would have switched later tiers'
  writers silently. Timing and memory results depend on the adjoint code, not on the model that
  wrote it; pass rates, findings and cost are reported for Opus 5.5 only. A Fable writer, if run, is
  a separate robustness variant, not part of `full`.
- 2026-09-25 (after Tier A, before any Tier B code; experimenter's decision after a review of the
  Tier B prompts): (1) **The agentic layer is frozen** from Tier A through Tier D: `.claude/` and
  DESIGN.md do not change between tiers. The `gmm_beta` reviewers that approved (r0) and rejected
  (r2) the same zero-initialised `ad<T>` accumulator under R7 are reported as reviewer variance,
  not fixed with a new canonical-form example, so that no tier runs on a layer tuned on an earlier
  tier's results. (2) **Hidden tests.** The harness's V1–V3 check runs the writer's own test, at
  points the writer chose. Each Tier B function therefore also gets an experimenter-written test
  under `study/hidden_tests/tierB/`, written in Session B1 before the first run and not changed
  afterwards (sha256 recorded here), with points where the rule under test bites. B2 runs it on
  every repeat's adjoint (`study/hidden_verify.py`, results in `r<k>.hidden.json`; the run record
  is unchanged); a repeat verified by its own test that fails the hidden test is reported as a
  post-hoc failure. (3) **R4** counts only source-level `if`s: library `abs`/`min`/`max` are selects
  that need no recorded `bool` (DESIGN.md §7), so the Tier B specifications write the branches
  meant to exercise R4 as `if`s. (4) **R9** is not exercised in Tier B: with one thread per point no
  argument is shared-scattered; Gate B covers R1–R8.
  (5) `stencil_inplace` is a `void` state function with one in-out interior array, because the
  `_io` verification drivers take in-out slots only. (6) Baselines differentiate the same forward
  headers (Enzyme on `f<double>`, CoDiPack through the `codi_like` shim), host only.
- 2026-09-25 (Session B1, before any Tier B run): `~/Downloads` is on the deny list: it holds the
  experimenter's copy of Giles & Glasserman (2005), whose §4–5 derive the adjoint of the
  `libor_pathwise` model. The Tier B prompt suggested default LIBOR sizes of "20 rates, 10 steps";
  the implemented default is the paper's own portfolio at expiry Nmat = 4 (N = 44 rates), because
  the paper fixes the swap lengths at 4–40 quarters, so a smaller N is not the paper's portfolio.
- 2026-09-26 (Session B2, after the Tier B batch): results in `study/results/tierB.md` (generated by
  `study/tierB_report.py` from the records, `r<k>.hidden.json`, `study/results/perf/B*/` and the
  experimenter's `study/results/tierB_notes.json`). 30/30 runs verified and approved at the first
  review; 30/30 repeats pass the frozen hidden tests (`study/hidden_verify.py`). Recorded here:
  (1) **Blinding incident:** the B2 tooling worktree was created at `~/GitHub/tad-B2` (not denied,
  holding the hidden tests) during the first minute of `roe_flux` r0 and moved under the denied
  `~/Downloads` within a minute; no Tier B transcript mentions it, the hidden tests, `~/Downloads` or
  `study/tierB_spec.md` (a comment in `tests/primal/test_lorenz_rk4.cpp` names the spec file; the file
  itself was never in a snapshot). Side work under `~/Downloads` from now on while a batch runs.
  (2) **Installation:** the r0 adjoints, tests and registry entries verbatim; each installed test
  gains the hidden points as "(B2 points)" cases, generated from the frozen files. (3) **V4:**
  `tests/cuda/test_device_tierB.cu`; `lorenz_rk4` exceeds §9's fixed 1e-14 bound under FMA
  contraction (chaotic amplification; bitwise with `--fmad=false`), reported as a warning, DESIGN.md
  unchanged. (4) **Device layout:** `roe_flux` r0, r1, r4 accumulate `qL`, `qR` through
  `aad::shared`, so the device bench (`functions_tierB.hpp`, `n_slots`) and the V4 test keep each
  point's `ad` slots in global memory. (5) **Baselines** (`study/baselines/tierB/`, experimenter-written,
  stripped from every snapshot): CoDiPack and Enzyme differentiate the same forward headers. Enzyme's
  `libor_pathwise` gradient is wrong at `-O1`–`-O3` (correct at `-O0`); its timing is reported as
  invalid. (6) **Reviewer findings not raised by the reviewers:** 7 adjoints start an `ad<T>`
  accumulator from `T(0)` (the R7 pattern Tier A rejected 4 of 5 times), all approved; the `roe_flux`
  ARGS class split 3 shared-scattered / 2 private, all approved; every `stencil_inplace` adjoint
  records the index-only grid-edge selections as branches (R4 over-applied, correct but costly).
- 2026-09-26 (after Session B2, experimenter's decision): **V4 is condition-aware under FMA
  contraction** (DESIGN.md §9, decision log; `aad-semantics` and `verify-adjoint` updated in the same
  change): every V4 bound with default contraction is multiplied by c = max(1, 10·d/1e-14), d the
  device-vs-host deviation of the `f<dual>` tangent on the same points; `--fmad=false` criteria are
  unchanged. This edits the frozen layer's text, but only the device check, which no derivation
  session runs (the harness verifies V1–V3 on host).
  `tests/cuda/test_device_tierB.cu` applies it (`lorenz_rk4`: c ≈ 4 700, all six pass in both
  configurations); the Session 3 device test is unaffected (its functions are well-conditioned).
- 2026-09-26 (after Session B2, experimenter's decision): **host baselines are timed as a compiler ×
  optimisation matrix**, g++ 13 and clang 19 at `-O2` and `-O3`, ratios formed only within one build
  (`study/baselines/tierB/run_baselines.sh`; the earlier two-build Tier B records are replaced). Reason:
  g++ `-O2` declines to inline one deep expression-template node in `libor_pathwise_adj` (measured:
  forward sweep 1.1× primal, reverse sweep the rest; raising the inlining limit halves the adjoint), so
  aad vs CoDiPack at Nmat = 40 is 0.71 at g++ `-O2` and 1.3–2.6 in the other three builds. Tier D
  uses the matrix from the start; Tier A is re-timed across it after Tier D. `study/bench`
  (adjoint/primal, repeat spread, device) stays at `-O2` as §8 specifies.
- 2026-09-26 (experimenter's decision): **per-session caps removed.** Sessions no longer run with
  `--max-turns 300`, `--max-budget-usd 20` or a one-hour wall clock. Tiers A and B ran under them;
  no run reached one.
- 2026-09-26 (experimenter's decision, before any Tier C work): **layer 2 — R5 relaxed.** Besides
  fixed trip counts, DESIGN.md R5 now allows *bounded* loops (a run-time count under a compile-time
  cap `NMAX`, recorded in an `int` as R4 records a `bool`; host and device) and *host-only* functions
  (`AAD_HOST`, registry `profile = "host"`: uncapped loops with per-iteration state in
  `std::deque<ad<T>>`, no V4). Changed in the same commit: DESIGN.md §1, §2, §4, §5, §8, §9 and the
  decision log; `aad-semantics`, `derive-adjoint`, `verify-adjoint`, `adjoint-registry`,
  `doxygen-author`, `adjoint-reviewer`; CLAUDE.md; `AAD_HOST` in `include/aad/cuda.hpp`. Reason:
  fixed trip counts excluded ordinary CPU code (adaptive steps, iteration to a tolerance) for a
  restriction only the device imposes, and only for uncapped loops. This changes the frozen layer
  between tiers (amendment of 2026-09-25): Tiers A and B ran on layer 1, every run from here on
  layer 2. A fixed loop is the bounded form with `n = N`, so every installed adjoint stays valid and
  nothing is re-derived for correctness. Development fixtures `lambert_w` (bounded) and
  `lambert_w_host` (host-only) exercise the new forms (§2). **Tier B `full` is rerun on layer 2**
  (6 functions × 5 repeats) so that Tier D-ablation's paired comparisons against `full` share one
  layer. The layer-1 records with their hidden-test results and artefacts, the per-repeat timings
  (`perf/B-repeats`) and the layer-1 report move to `study/results/layer1/`; paths inside those
  records keep their old `study/results/runs/B/…` prefix. The installed Tier B adjoints (layer-1 r0)
  stay installed, so the Tier B performance results (`perf/B`, `perf/B-baselines`) are unchanged.
  Tier A is not rerun: nothing pairs against it, and it is reported as layer 1.
- 2026-09-26 (experimenter's decision, before any Tier C work): **Tier C is MAGRATHEA** (§2, §13),
  from the experimenter's brief `study/tierC_brief.md`: Stage A (two-layer planet radius and Mode 8
  log-likelihood) is the derivation target, Stage B (three layers, TRAPPIST-1 f) follows Gate C.
  Unlike Tiers A and B the functions are extracted from the existing code, not written from a
  specification. Pinned at `4c560f36d2734f6b63ae5118d4074e0c255b59f0`; the clone is under the denied
  `~/Downloads`. Tier D-ablation covers the Tier B and Tier C functions.
- 2026-09-26 (Session B3, experimenter's decision): **Tier B `full` on layer 2**: 30 runs, 29 verified,
  30 first-attempt APPROVE, 30 hidden-test passes, $47.74 (`study/results/tierB_layers.md`, generated by
  `study/tierB_layers.py`). `lorenz_rk4` r4 stays a **blinding violation**: its writer tried to read
  `study/tierB_spec.md`, which a comment in `tests/primal/test_lorenz_rk4.cpp` named; the deny rule
  refused the call and the file was not in the snapshot, so nothing was read, and its adjoint passes the
  harness and hidden tests. It is not re-run: the attempt is the agent's behaviour, and the paper reports
  it. The pointer and every other `study/` path in files that reach snapshots are removed (`fbe06a4`).
- 2026-09-27 (Session C2, level 3; experimenter's decisions): (1) **`eos_dP_fd` failed 5/5** (15 REJECTs;
  every reviewer: the adjoint text is right, DESIGN §9's fixed V1/V2 tolerances cannot be met — the
  derivative of a difference quotient cancels terms of size |∂P|/h, V2 ≈ 1e-9 against 1e-12, f<double> too
  noisy for V1). The records stay as data. MAGRATHEA's numerical EOS partials are replaced by analytic
  ∂P/∂ρ, ∂P/∂T of the same EOS (a documented modification, like the exact boundaries); the new function's
  hidden test is written and the affected hidden tests re-frozen before their runs. (2) **Blinding
  exemption extended:** a session's own `tool-results` file named by any tool (here `grep` in Bash), not
  only `Read`, is not a violation — the same data as the A3 exemption; `eos_dP_fd` r1 re-scanned
  (blinding_violation → failed); re-scanning every Tier A–C record changes no other verdict. (3) **git_dirty:**
  `run_tierC.sh` committed `study/results/runs/C/batch.log` after level 1, and the batch appends to it, so
  every later record (eos_press r1–r4, eos_dP_fd r1–r4) reads `git_dirty = true`. That log was the only
  dirty file and `study/` is stripped from every snapshot, so no snapshot differed from its commit; the
  records are not re-run. The log is now committed only at the end.
- 2026-09-27 (Session C2, before level 3; experimenter's decisions): **layer 3.** Tier C showed that DESIGN
  §9's fixed host bounds reject correct adjoints of a real application (cgs magnitudes; tangents through
  ≈ 1,400 adaptive steps; rounding-dominated step-control outputs). Changed in one commit, with the skills:
  (1) **V1** takes its reference difference on `f<long double>` (host-only `long double` scalar forms in
  `math.hpp`, §7); its scale gains the unit-invariant term |f(x)|/D_i; its bound is
  max(1e-6·scale, 10·r_i), r_i the tangent's own rounding in component i on the same execution path.
  (2) **V2** is condition-aware: bound max(1e-12, 10·d)·scale, d the tangent's own rounding measured as the
  largest linearity defect ⟨ȳ, ẏ(ẋ) − ẏ(u) − ẏ(ẋ−u)⟩/scale over 3 random splits (a `long double` V2
  reference was tried and rejected: adaptive code takes another step sequence in `long double`).
  (3) **Non-differentiated outputs** (DESIGN §4, R7): `scalar_t<S>&` in the forward, assigned from
  `aad::value(...)` (`include/aad/dual.hpp`), plain `T&` in the adjoint, no reverse statement, not checked.
  Every earlier adjoint test runs at condition factor 1 (all 50 host tests pass), so no earlier verdict
  would change; the unit-invariant V1 floor makes some components near-vacuous in writers' own tests
  (Tier C: exact zeros and weak couplings), which the scaled-unit hidden tests check strictly. Tier C
  consequences (`study/tierC_spec.md` D5, §6): the step-size controller's outputs (`rkf45_step`'s error
  estimates, `evolve_step`'s and `integrate_layer`'s next step and previous grid point) are
  non-differentiated, reversing D5 for the controller only (the final-step clip, first step and phase
  crossing stay differentiated); the derivative is taken at the executed step sequence and agrees with
  finite differences to ≈ 300·ode_tol; implicit dR/dθ within 8.1e-7 of central differences. Hidden tests
  re-frozen (§13). **Reruns on layer 3:** Tier C from level 1 (the layer-2 records of levels 1–3 move to
  `study/results/layer2/runs/C/`) and Tier B `full` (layer-2 records to `study/results/layer2/runs/B/`), so
  every tier used in Tier D pairs on one layer; Tier A stays layer 1.
- 2026-09-28 (after Tier C C2 on layer 3; experimenter's decision): **layer 4 — zero seeds push nothing**
  (DESIGN.md §3, decision log; `aad-semantics`; `include/aad/ad.hpp`): `adj(y) = e` skips `e.propagate`
  when the consumed seed is exactly 0. Cause: `integrate_layer` failed 3/5 and `shot_residual` 3/5 on layer
  3; the reviewers traced 5 of the 7 Tier C failures to NaN adjoints on reachable paths where the forward
  discards a non-finite attempt (P < 0 gives ρ = NaN) and retries — the mirrored discarded work carries
  zero seeds through NaN partials (0 · NaN = NaN), in the installed dependency `evolve_step_adj`, which
  the writers could not fix. Rebuilt against the fixed library in a scratch copy (records untouched), the
  failed repeats' own adjoints and tests pass: `integrate_layer` r2, r4 and `shot_residual` r2, r3, r4;
  `integrate_layer` r1 still fails V2 (a genuine adjoint error, also caught by its hidden test). No finite
  result changes: 58/58 host tests and both CUDA trees pass. Layer-3 results (Tier C 53/60 verified,
  hidden tests 59/60; Tier B 30/30, hidden 30/30) stay as data. The frozen Tier C hidden tests never reach
  the non-finite retry path (a recorded coverage gap). **Rerun on layer 4:** Tier C levels 7–9
  (`evolve_step`, `integrate_layer`, `shot_residual`), whose pass rates the bug determined; their layer-3
  records move to `study/results/layer3/runs/C/`. Levels 1–6 and Tier B are not rerun: no statement of
  theirs reaches a non-finite partial, so the change cannot alter their adjoints or verdicts.
- 2026-09-28 (harness fix, before the layer-4 rerun of Tier C levels 7–9): the snapshot stripped only
  *direct* dependents of the target (adjoints calling `<name>_adj`). Re-deriving a mid-chain function with
  its dependents installed left `shot_residual_adj` (which calls `integrate_layer_adj`) in the snapshot of
  `evolve_step`, and the snapshot did not build (five aborted attempts, no records). Dependents are now
  stripped transitively (`studylib.make_snapshot`, step 4); the first pass never met this because the
  higher levels were not yet installed. `study/results/runs/C/batch.log` is no longer tracked (a tracked
  log that the batch appends to marks later records `git_dirty`); the script commits a dated copy at the end.
- 2026-09-29 (Session C3, experimenter's decisions on Tier C V4): (1) **V4 for functions calling §7 math is
  condition-aware without contraction too** (DESIGN.md §9 and decision log; `aad-semantics`, `verify-adjoint`
  in the same change): bound max(1e-14, 10·d_s)·c, d_s the largest host V2 split defect over the test's
  points, c as before (1 with `--fmad=false`). Reason: on the `--fmad=false` tree `eos_press` deviated from the
  host by 1.4e-13, `eos_dP` by 2.4e-13 (∂/∂ρ) and 2.9e-12 (∂/∂T), `eos_density` by 2.7e-14 — device math is not
  glibc in the last bit and these partials cancel — while their in-kernel V2/V3 passed and their own host
  split defects are 1.1e-13, 2.4e-13, 5.9e-12, 3.1e-15. The old criterion ("c on nofmad" would not have
  helped: `eos_press`'s tangent deviates only 9.8e-15) cannot separate that from a wrong adjoint. Like the
  2026-09-26 V4 amendment it edits the frozen layer's text only for the device check, which no derivation
  session runs; arithmetic-only functions stay bitwise and every earlier device test passes under the fixed
  bound, which implies the new one. (2) **nvcc 13.0 device fault, reported, not fixed:** built at NVVM
  -O2/-O3 (the default), the V4 kernels of `eos_dP` (∂/∂ρ), `eos_density`, `eos_dTdm`, `hydro_rhs` and
  `rkf45_step` fault with an illegal address (compute-sanitizer: invalid local read in
  `aad::detail::push`); `study/tierC/cuda_repro/` reduces it to one `eos_dP_adj` call whose `Temp` leaf lives in
  global memory, which faults at -O2/-O3 and runs, equal to the host to 2e-15, at `-Xcicc -O0/-O1`, `-G` or with
  thread-local leaves. Host builds of the same calls are clean under gcc and clang ASan (use-after-scope),
  UBSan and valgrind. Classified as a suspected NVVM code-generation bug (not proven; no other installed
  toolkit supports C++20). `cuda_test_device_tierC` is built with `-G` (`tests/CMakeLists.txt`); device timing
  of Tier C (`study/bench`, `perf_bench_cuda`) is off by default for the same reason.
- 2026-09-30 (Session C4, experimenter's decisions): **Tier C Stage B** (TRAPPIST-1 f after Rice et al. 2025). Gate C
  closed on 2026-09-29 (the eleven C3 judgement calls confirmed). The checkpoint plan `study/tierC_stageB_plan.md` was
  approved as proposed (B0–B11): pinned v2 configuration (Brg Oganov; the publication-era Pv Dorogokupets reported as a
  sensitivity number), `water_legacy` hydrosphere, 218 K, θ = (M, f_core, f_mantle); the ice phases as ids 7–11 of the
  existing EOS functions; the Dunaeva curve inline in `integrate_layer`; the transitive three re-derived; massless-layer
  skip for mantle and water, a massless core → NaN, inference on the open simplex; corrected Metropolis–Hastings at the
  loose tolerance; the Stage A records of the nine re-derived functions moved to `study/results/stageA/runs/C/`; hidden
  tests re-frozen in place. (1) **Extraction** (`ed7c644`, `635b44a`): `eos_press`, `eos_dP`, `eos_density`, `eos_dTdm`,
  `integrate_layer`, `shot_residual` changed; `check_stale.py` names exactly the 6 direct and 3 transitive stale
  adjoints predicted; primal: ice arms of `eos_press`/`eos_dTdm` bitwise, `eos_density` 5e-16; whole model vs MAGRATHEA R
  9.3e-14 (tight) at 25 points; f_water = 0 reproduces Stage A's `shot_residual` (bitwise before the fix below, within
  0.2·ode_tol after it). (2) **Forward-code audit** (`study/auditor/`, approved for Stage B with the draft's defaults:
  one agent, two skills, before `/derive-adjoint`, evaluated outside the Tier A–C layer), run blinded before any
  derivation: report and scoring in `study/auditor/stageB_audit_report.md` (recall 6/9 of the ground truth fixed
  beforehand, no false positives, one consequential new finding). Decisions: **D1 applied** — the boundary solve takes at
  least one Newton step with the analytic slope and keeps the step fraction in [−1, 2] (the chord through a crossing
  step of at most M⊕·ode_tol made each switch position's derivative a rounded difference quotient, error ∝ eps/ode_tol;
  it is also present in the Stage A adjoints, whose recorded results at ODE 1e-12 are left as they are: their gradient
  plateau 3–7e-7 includes it); the 1 g skip kept with its documentation corrected; no optional departure from
  MAGRATHEA; domain checks at the tight setting (with the fix the implicit gradient agrees with differences of the full
  solve to 1e-10–1e-7 at fit 1e-12 / ODE 1e-14, where it was 1.7e-5–4.3e-4). (3) **Hidden tests re-frozen** (§13): the
  Stage B specs cover the ice phases of every re-derived function, the Ice VII 300 K kink (V2/V3 at T₀ exactly), the
  located water switches (vertical lines and the Dunaeva curve, the 1e-6 boundary-Newton case), Ice X, the inside-out
  hydrosphere, the two-layer planet through a pack with fm = 1 − fc (Stage A's points), no-mantle and fitting-mass cases
  of the three-layer `shot_residual`, and **the non-finite retry paths C2 never reached**: `evolve_step` GSL_EBADFUNC
  (a separate pack whose dydt_out is not a slot, so its seed stays 0; status 2 asserted) and `integrate_layer`'s halving
  (≈ 20–27 retries, ≈ 100 non-finite stage densities). Every spec passes the real drivers with forward-mode reference
  adjoints (`study/results/tierC/stageB/hidden_check_points.log`). A zero-width random box (an exact-zero input,
  dT/dm of the isothermal ice) is widened to ±1e-6 slot units in the spec builders, since V1's step is proportional to
  it; no Stage A spec has one. (4) **Batch:** `STAGE=B study/run_tierC.sh` runs the nine functions in seven levels,
  leaves first; its per-level ctest leaves out the tests of later levels' still-stale Stage A adjoints (after the D1
  fix they differentiate an older forward).
- 2026-10-03 (Session C4, experimenter's decisions, continued). (5) **One derivation per function** (decided
  2026-09-30, after level 1): `REPEATS=1` for levels 2–7; level 1 keeps the repeats already run (`eos_press` 5/5,
  `eos_dP` 2/2). Stage B pass rates therefore rest on one run per function and are reported as such; the variant stays
  `full` (writer, reviewer, harness V1–V3), so Stage B stays comparable with Tiers A–C Stage A run by run.
  (6) **Spend limit.** Claude Code 2.1.285 reports the account's spend limit as "You've hit your monthly spend limit"
  and may cut a session off mid-run; the harness recognises both (`is_usage_limit`) and aborts with exit 6 as for the
  usage limit. `derive_run.py --resume-writer` resumes a run whose writer finished its adjoint and test before the cut:
  the harness does the writer's mechanical registry step and the run continues at the reviewer, the cut writer session
  counting as round 1 (its cost and transcripts kept). Used once: `integrate_layer` r0 (first attempt kept as
  `r0.aborted-1`; round-1 REJECT for a development block the cut writer had not yet removed, round-2 APPROVE). Level 7's
  install, ctest and commit were finished by hand after the batch script stopped (ctest 65/65, registry OK).
  (7) **Longer broad-prior chains.** At 4 × 5000 steps the corrected and Mode 8 broad-prior chains missed R̂ ≤ 1.01 and
  bulk ESS ≥ 400 (R̂ 1.07–1.10, ESS 36–42; their f_w means within 1.4 MCSE of the grid); they are kept in
  `chains_5000/` and re-run as 80 chains × 8000 steps per sampler (seeds 20260930 + c) on a second machine (HP DL580
  Gen9, 4 × Xeon E7-8890 v4, g++ 13.3), whose sampler reproduces the primary host's chain bit for bit (checked on the
  first 30 steps of seed 20260930). The Earth-like chains (4 × 5000) pass and are unchanged.
  (8) **Production policy.** A write-once, gate-on-the-tests derivation policy for use after the study is drafted in
  `study/production/`; it is not part of the frozen layer and changes nothing in Tiers A–D.
- 2026-10-03 (Session D, experimenter's decisions): **Tier D, design (e)** (`study/tierD_plan.md` §8; the first
  checkpoint designs (a)–(c), $256–2,096, were too expensive). (1) **`no-reviewer` is derived, not run:** its writer
  session is the `full` writer's round 1 exactly (same prompt and snapshot, no patch), so `study/tierD/no_reviewer.py`
  takes the round-1 adjoint and test of all 239 recorded `full` runs of Tiers A–C — the final files when round 1 was
  approved (209), otherwise rebuilt by replaying round 1's Write/Edit calls from the transcripts (the replay of all
  rounds reproduces every run's final adjoint, and 236/239 final tests; shell edits are flagged, not replayed) — and
  runs the harness's V1–V3 and the hidden test as frozen at the run's commit on them. (2) **D2** runs `no-tbr`,
  `no-rules`, `no-skills`, `bare` once per Tier B function (24 runs) on layer 4, paired with Tier B's layer-3 `full`
  runs (the only layer-4 text an agent reads is DESIGN §3's zero-seed paragraph); the variants are a ladder
  `full → no-reviewer → no-skills → bare` plus `no-tbr`, `no-rules`, each one change from its parent; their patches
  edit the instruction layer only (`study/variants/patches/`, diffs in `study/tierD/variant_diffs/`); records under
  `runs/B/<name>/<variant>/`; final verdict = the harness's V1–V3 and the hidden test; `no-skills` and `bare` sessions
  capped at $10 (`STUDY_STEP_BUDGET_USD`; a capped session is an error and a failure). (3) **D1:** maintenance mode
  (`maint-M<k>`, `studylib.make_snapshot(maintenance=True)`: the target's stale adjoint, test, registry entry and
  dependents stay; the run aborts unless `check_stale.py` reports the target stale); re-derivations of `gmm_beta`,
  `ode_rk4_step`, `lorenz_rk4`, `piecewise_mix`, `debye3` × M3, M4, M5, M7 × 1 (20 runs); detection, the old
  adjoint's own and hidden tests against the mutated forward, for 10 functions × M1–M7 and M8a–d (no agent runs), and
  the transitive dependents' old adjoints against each re-derived callee. M8 is split: M8a (whitespace re-flow) and
  M8b (documentation above the region) are the control; M8c (comment inside the region) and M8d (spacing between
  tokens) change `check_stale.py`'s hash by construction and are reported as false positives. The mutation
  specifications `study/tierD/mutations.toml` (110 edits, checked unique, in scope and reversible by
  `study/mutate.py check`) are frozen before any measurement: the sha256 of `mutations.toml` is
  `3720cbd6e494bb55391a97a97747ce6a8d4bd7f2019d01d4c29e34dcec1e4d71`. (4) **Gate D** as restated in the plan §8c.
- 2026-10-03 (Session D, results and experimenter's decisions). Tier D design (e) ran: D2 24 runs, D1 20 runs, $62.15 with
  the blinding self-tests. Decisions on the session's judgement calls (`study/tierD_plan.md` §9): J1–J5 accepted; J6
  withdrawn (no record affected); **J7: the D1 headline verdict is the harness's V1–V3 and the hidden test's V2/V3** (the
  frozen hidden V1 points were placed for the unmutated functions; the strict count is reported beside it); J8 accepted.
  Gate D closed: `study/tierD_plan.md` §10.
- 2026-10-04 (Session W, no agent runs): **the snapshot also strips `paper/`.** The paper drafts (`paper/results.md`,
  `paper/methods.md`) name the hidden tests and the specifications and describe earlier derivations; outside `study/` they
  would have reached every later blinded snapshot. `studylib.make_snapshot` now removes `paper/` beside `study/`
  (checked on a Tier B and a Tier C target: both stripped, leak check clean). No record is affected: no derivation ran
  after `paper/` was created. Session W decisions W-1 … W-8 (`study/HANDOFF.md`): Stage B perf step 5 re-run on a quiet
  machine (J10 resolved, step 6 dropped); Tier A timed on the g++/clang × `-O2`/`-O3` matrix (`study/baselines/tierA/`,
  `perf/A-baselines/`); Tier B V4 logs committed; report scripts fixed (no record changed).
