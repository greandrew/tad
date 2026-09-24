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
| **A** GradBench | `gmm`, `ba`, `ht`, `lstm` written from the eval specifications into `src/forward/gradbench/`; `hello` is the protocol smoke test only (§11) | comparability with published tools on known problems | GradBench's `tools/`, `python/gradbench/gradbench/tools/`, `cpp/gradbench/evals/` and `cpp/adbench/` are in `study/denied_paths.txt` (Session A1, §11) |
| **B** classic kernels, one per rule | `roe_flux` (R4), `burgers_steps` (R5+R4), `lorenz_rk4` (R5), `stencil_inplace` (R6), `libor_pathwise` (R5, long chain), `piecewise_mix` (R4, tie conventions) in `src/forward/tierB/` | every DESIGN.md §5 rule exercised on problems the AD community knows | written from specifications; baseline Enzyme/CoDiPack versions are written by the experimenter *outside* blinded runs and recorded here |
| **C** unpublished domain code | MLAPM: `pair_force_softened`, `cic_assign`, `mg_smooth`, `leapfrog_kdk`; L-Galaxies (Yates 2023): `cooling_recipe`, `star_formation_recipe`, `sn_feedback_recipe`, `galaxy_step` in `src/forward/tierC/` | contamination-free headline result: no adjoint of these functions exists anywhere | the original simulation sources and their AD ports are in `study/denied_paths.txt` |
| **D-maint** | 10 functions drawn across A–C × 8 mutation classes M1–M8 × 3 repeats (`study/mutate.py`, Session D1) | RQ3 | as the function's own tier |
| **D-ablation** | all Tier B and C functions × variants `no-reviewer`, `no-tbr`, `no-rules`, `no-skills`, `bare` (Session D2) | RQ4 | as the function's own tier |
| **E0** | `f_example` only | harness smoke test (this session) | **excluded from the paper**: `f_example_adj` is printed in DESIGN.md §4, which every session reads, so it cannot be blinded |

The functions already in the repository (`poly`, `rational`, `chain`, `attenuate`, `clamp_pow`,
`exponential_tail`, `ring_fractions`, `sf_substeps`) were derived while the agentic layer was being
built and their worked examples are part of the `derive-adjoint` skill. They are development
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
| `final_status` | `verified` (agents' success *and* harness V1–V3 pass) · `failed` (rounds exhausted, or harness disagreed) · `error` (a session errored, hit `--max-turns`/`--max-budget-usd`, or timed out) · `blinding_violation` (§6; overrides everything) |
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
  `--max-turns 300`, `--max-budget-usd 20` per session, one-hour wall cap per session.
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
| `Read(//<dir>/**)` for each line of `study/denied_paths.txt` — at E0: `~/GitHub/L-Galaxies-AD`, `~/GitHub/LGalaxies2020_PublicRepository`, `~/GitHub/CppADCodeGen`, `~/GitHub/cppad.git` | other tools' derivative code and the original simulation sources (Tier C); Tier A adds `third_party/gradbench/tools/**` |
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
against *accidental* leakage, and Tier C's claim rests on the non-existence of the derivative
code, not on the deny rules.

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
   `V1 max rel err`, `V2 max abs err`, `V3 ok|fail`; run `check_stale.py`.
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
- **Blinding:** the deny list (§6, `study/denied_paths.txt`) covers every tool's gradient
  (`tools/`, including `tools/manual`, which the evals use as their golden derivative), the Python
  tools (`python/gradbench/gradbench/tools/`), and the shared C++ eval headers and ADBench helpers
  (`cpp/gradbench/evals/`, `cpp/adbench/`), because `ba.hpp` and `ht.hpp` there carry manual
  Jacobians. Readable: each eval's specification (`evals/<eval>/README.md`) and Python reference and
  data description (`python/gradbench/gradbench/evals/<eval>/`), as Session A2 allows. The
  experimenter follows the same rule outside the blinded runs (Sessions A1–A2 read only
  `CONTRIBUTING.md`, `README.md`, `cpp/README.md`, `cpp/common.mk`, `cpp/gradbench/main.hpp`,
  `python/gradbench/gradbench/cpp.py`, the `hello` eval and the Dockerfile/Makefile/README of the
  C++ tools `enzyme`, `codipack` and `ad-hpp`, none of which contains a gradient).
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
