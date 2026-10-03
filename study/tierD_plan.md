# Tier D — plan for the checkpoint (Session D, Part 1)

2026-10-03 · **Status: design (e) chosen by the experimenter (2026-10-03, "too expensive" → budget ≈ $70; §8). §1–§7 are the first checkpoint draft, kept for the record; where §8 differs, §8 holds.** Branch
`Paper_TierD` from `Paper_TierC` at `ef292e2`. This file sits under `study/`, so no derivation session can read it.

Sources: `study/D_PROMPT.md`; PROTOCOL §1 (RQ3, RQ4), §3, §5, §7 and the amendments from 2026-09-25 on; PAPER_PROMPTS
Tier D and Session W; `study/results/tierC/stageB/report_extra.md`; `study/production/README.md`. Costs and wall
times below are means of the recorded `full` runs (`study/results/**/r*.json`), not guesses, except where marked.

What exists after Part 1 (all committed, none used yet):
- maintenance mode in the harness (§2a): `study/variants/maint.json`, `derive_run.py` (`maint-M<k>`),
  `studylib.make_snapshot(maintenance=True)`;
- the five ablation variants (§3): `study/variants/{no-reviewer,no-tbr,no-rules,no-skills,bare}.json`, their
  `snapshot_patch` scripts in `study/variants/patches/` (with `study/variants/patchlib.py`), and each variant's diff
  against `full` in `study/tierD/variant_diffs/` (`<v>.diff`: what the agents read; `<v>.json.diff`: the harness
  settings).

---

## 1. Which code Tier D runs on

### 1a. What `full` runs exist, by forward and layer

| functions | forward in the tree now | `full` runs on that forward | layer |
|---|---|---|---|
| Tier B (6) | unchanged since B1 | 5 each (`runs/B`, 2026-09-28) | **3** (layer 4 landed the same afternoon, after them) |
| `debye3`, `rkf45_hnew`, `mode8_loglik` | unchanged since C1 | 5 each (`runs/C`, 2026-09-27) | **3** |
| `eos_press` | Stage B | 5 (`runs/C`) | 4 |
| `eos_dP` | Stage B | 2 | 4 |
| `eos_density`, `eos_dTdm`, `hydro_rhs`, `rkf45_step`, `evolve_step`, `integrate_layer`, `shot_residual` | Stage B | 1 each | 4 |
| the same nine, Stage A | copies in `study/tierC/stageA/`, not in the tree | 5 each (`stageA/runs/C`) | 3 for levels 1–6, **4 for `evolve_step`, `integrate_layer`, `shot_residual`** |
| Tier A (7) | unchanged | 5 each | 1 |

Layer 4 differs from layer 3, for what an agent reads, by one paragraph of DESIGN §3 (zero seeds push nothing), its
decision-log line and one table cell in `aad-semantics` (`2a8c8e0`); the 2026-09-29 V4 amendment changed device-check
text only and is not a new layer (as before).

### 1b. Proposed pairing (recommended): one tree, one layer — the current tree on layer 4

- **Forwards:** the tree as it is (Stage B forwards for Tier C). Every D2 run of a function and the `full` runs it is
  paired with derive the same forward text with the same installed callee adjoints, on layer 4.
- **`full` runs that count:** the layer-4 records of the same forward: `eos_press` r0–r4, `eos_dP` r0–r1, and r0 of
  the seven other Stage B functions.
- **`full` runs to add**, to R repeats per function (R = 3 in the recommended design):
  - Tier B: R new runs each. The layer-3 records move to `study/results/layer3/runs/B/` (as at every earlier layer
    change); the installed Tier B adjoints stay installed.
  - `debye3`, `rkf45_hnew`, `mode8_loglik`: R new runs each; layer-3 records to `study/results/layer3/runs/C/`.
  - `eos_dP`: R − 2; `eos_density`, `eos_dTdm`, `hydro_rhs`, `rkf45_step`: R − 1 each; and for the composites
    `evolve_step`, `integrate_layer`, `shot_residual`, R − 1 each.
- **Price at R = 3:** 42 runs, **$132** (Tier B 18 runs $32; three leaves 9 runs $14; `eos_dP` 1, $2; four mid-level 8
  runs $22; composites 6 runs $62). At R = 5: 76 runs, $252.

### 1c. Alternatives (not recommended)

- **Composites on the Stage A tree.** Their five Stage A `full` runs are on layer 4, so pairing `evolve_step`,
  `integrate_layer`, `shot_residual` there saves $62 (R = 3). Cost: a second tree (the Gate C commit with Tier D's
  harness), the Stage A hidden tests from history, and a D2 table that mixes two models of the planet. `evolve_step`'s
  text is identical in both stages; its callees' adjoints are not.
- **Tier B against its layer-3 `full` runs.** Saves $32 (R = 3). The layer-4 paragraph is in what every Tier B
  agent reads, so the pair would differ in two ways; PROTOCOL's rule (pair on one layer) says no.

---

## 2. D1 — maintenance (RQ3)

### 2a. Maintenance mode of `run_derivation.sh` (the change, for approval; `git show` this commit)

- **Selection:** variant name `maint-M<k>` (k = mutation class) loads `study/variants/maint.json` (= `full` plus
  `"maintenance": true`) and records the class. Records: `study/results/runs/D-maint/<name>/maint-M<k>/r<r>.json`, so
  `run_batch.sh`, the skip-if-recorded logic and `collect.py`'s (tier, function, variant) grouping work unchanged.
- **Snapshot** (`studylib.make_snapshot(..., maintenance=True)`): only `study/` is removed. The target's adjoint,
  test and registry entry (status `verified`, the *old* hash) stay, and so do its dependents, benches and device tests:
  that is a maintained code base after a forward edit. The snapshot must show `STALE: <name>`, or the run aborts
  before any session. No leak check (nothing of the target is left to blind). Deny rules and the transcript scan are
  unchanged.
- **Writer:** `/derive-adjoint <file>::<name>`, as in `full`; the skill already covers re-derivation ("whenever
  `check_stale.py` reports a stale adjoint"; step 7 "add or update"). Reviewer, rounds, harness V1–V3 as in `full`.
- **Known limit:** the installed Tier B tests carry the hidden-test points ("(B2 points)"), so in a maintenance run
  of a Tier B function the writer can see them. D1's hidden-test results for Tier B are reported with that caveat
  (Tier A has no hidden tests; Tier C's installed tests carry none).

### 2b. `study/mutate.py` (design; implemented in Part 2)

- **Specs:** `study/tierD/mutations.toml`, one entry per (function, class): `old` → `new` text inside the marked
  region (M8b: above it), a one-line intent, and whether it changes values. Written in full and frozen by sha256 in
  PROTOCOL **before any measurement** (like the hidden tests), so no mutation is tuned on its outcome.
- `mutate.py apply <name> <M>`: clean tree required; branch `tierD/mut/<name>-<M>` from `HEAD`; each `old` must occur
  exactly once; compile check (`f<double>`, `f<float>`, `f<dual<double>>`, `f<long double>`) and a finite forward at
  the installed test's points; commit `study(D1): mutation <M> of <name>` with author/committer dates pinned to the
  base commit's, so the same base and spec give the same commit hash (deterministic). The branch is kept: records name
  its commit.
- `mutate.py revert` returns to the base branch; `mutate.py check <name> <M>` applies the spec to a copy, applies it
  backwards (`new` → `old`) and requires byte-identical text (reversibility).
- `mutate.py detect <name> <M>` (free): writes `study/results/tierD/maint/<name>/<M>.detect.json` with (1) the
  **hook**: `tools/check_stale.py --hook` fed the PostToolUse JSON of an Edit of the forward file (exit code, message;
  the hook script is deterministic, so this is exactly what an agent's Edit would trigger); (2) **`check_stale.py`**:
  the STALE and STALE (transitive) sets against the prediction (target + its registry-transitive dependents; nothing
  for M8a/b); (3) **old adjoint vs mutated forward**: the installed `adjoint_<name>` test built on the mutation commit,
  V1/V2/V3 per protocol step as `harness_verify` does, plus the frozen hidden test for Tier B/C.
- After the agent runs, `study/tierD/dependents_check.py` (free): for each verified D1 run, a scratch tree = mutation
  commit + the run's re-derived adjoint; build and run **every transitive dependent's installed test and hidden test**
  against it → does the dependent's *old* adjoint still pass? That is the evidence for (or against) the production
  policy's signature-based staleness rule. Long CPU jobs (the composites' tests) can go to the DL580.

### 2c. Mutation classes

| class | change (inside the marked region unless said) | values change? | old adjoint should | agent runs |
|---|---|---|---|---|
| M1 | one differentiated constant (e.g. `S(0.5)` → `S(0.45)`); never a branch threshold | yes | fail V1/V2 | yes |
| M2 | one operator or math function (`+`↔`-`, `exp`→`expm1`-style, domain kept) | yes | fail | yes |
| M3 | a new intermediate statement feeding an existing use (a smooth factor of the inputs) | yes | fail | yes |
| M4 | a new source-level `if` on the inputs, both arms reached by the installed test's random points | yes | fail | yes |
| M5 | a loop bound changed, or loop-carried state added (table below) | yes | fail | yes |
| M6 | an out-of-place update made in place, later reads seeing the updated value (state functions: a Jacobi-style update becomes Gauss–Seidel-style; scalar code: a fresh local becomes an overwrite of an existing one) | yes | fail | yes |
| M7 | a call to another registered function (table below); the mutated function's signature is unchanged | yes | fail | yes |
| **M8a** | whitespace re-flow inside the region (re-indent, re-wrap at existing spaces) | no | pass | **no** (control) |
| **M8b** | Doxygen/comment change above `AAD-FORWARD-BEGIN` | no | pass | **no** (control) |
| M8c | a comment line inside the region | no | pass | no — detection only |
| M8d | a space inserted between two tokens (`f(x, y)` → `f( x, y )`) | no | pass | no — detection only |

**Why M8 is split** (checked now with `check_stale.py`'s own hash on `piecewise_mix`): the hash collapses whitespace
runs, so M8a keeps it (`dd4cd57…` before and after); but a comment inside the region (`35f9871…`) and a space
between tokens (`e69724b…`) change it. Comment-only and spacing-only edits inside a region are therefore flagged
stale — a false positive by design of the hash, which the paper should report. Gate D's control is M8a + M8b; M8c and
M8d are measured and reported, not gated. **M8 gets no agent runs:** nothing flags M8a/b, so in practice no
re-derivation starts (the maintenance snapshot would abort, §2a); M8c/d would only measure an agent re-deriving an
unchanged function. PAPER_PROMPTS ran all 8 classes through the agent; this saves 1/8 of D1.

**M5 and M7 for each function** (exact text frozen in `mutations.toml`, Part 2):

| function | M5 | M7 (callee; becomes a `depends_on` entry) |
|---|---|---|
| `gmm_beta` | loop-carried weight in the row loop, `w = w·0.9 + 0.01·d[i]`, `sq += w·z²` | `ba_weight(0.1·z)` inside the inner loop |
| `ode_rk4_step` | loop bound: `i < N` → `i < N − 1` (last slot keeps its pre-state) | `ba_weight(0.1·h)` scaling `y[0]`'s update |
| `ba_reproj` | new fixed 3-iteration loop: distortion fixed point `dist = 1 + k1·rsq·dist` | `ba_weight(0.5·w)` on the residual weight |
| `lorenz_rk4` | carried accumulator `e += h·x` over the steps, `return z + 0.1·e` | `ba_weight(0.01·x)` on the return value |
| `stencil_inplace` | carried `carry` along the sweep: `u[k] = … + 0.01·carry; carry = u[k]` | `ba_weight(0.1·u[k])` on the source term (reads the pre-update slot) |
| `piecewise_mix` | new fixed loop: 3 Heron steps `r = (r + (x²+y²+1)/r)/2` | `ba_weight(0.5·z)` scaling one term |
| `libor_pathwise` | loop bound: swap length `Nmat + len` → `Nmat + len − 1` | `ba_weight(0.1·L[0])` on the discounted payoff |
| `debye3` | loop bound: the series loop `i >= 1` → `i >= 2` | `ba_weight(0.01·x)` in the Chebyshev arm |
| `eos_dTdm` | new fixed 2-iteration loop refining γ in the Debye arm | `debye3(300/T)` in the Debye arm's dT/dV |
| `hydro_rhs` | new fixed 3-iteration loop `f *= 1 + 1e-3·x/Mtot`, `dydx[1] *= f` | `debye3(300/T)` on `dydx[2]` |

A loop-free function gets M5 as a *new* fixed loop with carried state (the writer must add per-iteration storage);
a loop function gets a bound change or new carried state. M7 callees are `AAD_HD`, smooth on the reached domain, and
from the same tier where one fits (`debye3` for Tier C); Tiers A–B use `ba_weight` (Tier B has no small callee).
Every M1–M7 changes the output by ≥ 1e-3 relative on the test domain, so a correct test can see it; a mutation the
old adjoint still passes is reported as such (the tests would have missed the drift), not redesigned.

### 2d. The 10 functions

| tier | function | why | transitive dependents | `full` $/run |
|---|---|---|---|---|
| A | `gmm_beta` | nested loops; the one Tier A function with a dependent (`gmm_loglik`) | 1 | 1.43 |
| A | `ode_rk4_step` | in-out state function, loop-carried stages | 0 | 1.13 |
| A | `ba_reproj` | shared-scattered arguments (R9), a source branch | 0 | 1.50 |
| B | `lorenz_rk4` | fixed loop (R5), long carried chain | 0 | 1.22 |
| B | `stencil_inplace` | in-place sweep (R6 + R2) | 0 | 1.82 |
| B | `piecewise_mix` | four source branches plus library selects (R4) | 0 | 1.18 |
| B | `libor_pathwise` | long chain, nested loops, R7 constants | 0 | 2.21 |
| C | `debye3` | real-code leaf, bounded `while` + five arms; under it sits the whole MAGRATHEA chain | 9 | 1.82 |
| C | `eos_dTdm` | mid-level composite (calls `eos_dP` twice), phase switch | 5 | 1.77 |
| C | `hydro_rhs` | composite of two callees, array output | 4 | 2.65 |

Left out: the level 7–9 composites ($4–15 per run, 21 runs each at R = 3), `eos_press`/`eos_dP`/`eos_density`
(100+-line phase tables just re-derived in Stage B), `roe_flux`/`burgers_steps` (overlap with the four Tier B picks at
higher cost), and the one-statement or dependent-free leaves (`ba_weight`, `mode8_loglik`, `rkf45_hnew`). The three
Tier C picks give 18 dependent checks per mutation class; `gmm_beta` gives one more.

### 2e. D1 run procedure (Part 2)

`study/run_tierD1.sh`: for each function, for M1–M7: `mutate.py apply` → `mutate.py detect` →
`run_batch.sh D-maint maint-M<k> R <file>::<name>` → `mutate.py revert` → commit the records on `Paper_TierD`
(the batch log is committed as a dated copy at the end, as `run_tierC.sh` does). Then M8a–d `apply`/`detect`/`revert`,
`dependents_check.py`, and `hidden_verify.py` on the Tier B/C D1 records (extended to map `D-maint` records to
their function's tier; it already rebuilds from the record's commit, i.e. the mutated forward).

---

## 3. D2 — ablations (RQ4)

### 3a. The variants, each one change (diffs: `study/tierD/variant_diffs/`)

PAPER_PROMPTS defines `no-skills` as "no skills, CLAUDE.md and DESIGN.md only, single agent" and `bare` as "a single
agent with only the prompt"; both drop the reviewer as well, so neither is one change from `full`. Proposed: a
**ladder** `full → no-reviewer → no-skills → bare`, each rung one change from the rung above, plus `no-tbr` and
`no-rules` one change from `full`. The paired comparison of a rung is against its parent (and every variant is also
reported against `full`).

| variant | parent | the one change | sessions | claim of success |
|---|---|---|---|---|
| `no-reviewer` | full | no reviewer; no snapshot patch | `/derive-adjoint` → adjoint-writer fork | writer report's `Tests:` line says V3 ok |
| `no-tbr` | full | TBR step removed (121 changed lines): derive-adjoint steps 2–3 merged (step 3 keeps only the ARGS line), no `// TBR:` line in the canonical forms, writer report, examples; the reviewer neither re-derives liveness nor checks a TBR line | as `full` | APPROVE |
| `no-rules` | full | rule set removed (341 changed lines): DESIGN §5, the aad-semantics "Rules" and "Canonical forms" sections (the TBR/ARGS block definition kept), derive-adjoint's canonical-form bullets, the writer's rule item, the reviewer's R1–R9 checklist and `Rules:` line, every R-tag; §3 semantics and §4 contracts stay | as `full` | APPROVE |
| `no-skills` | no-reviewer | `.claude/skills/`, `.claude/agents/`, README.md, PROMPTS.md, docs/decisions.md removed; CLAUDE.md loses its pointers to them; one top-level session, prompt `Derive the adjoint of <file>::<name>.` + the report line | one session | `Tests:` line V3 ok |
| `bare` | no-skills | CLAUDE.md and DESIGN.md removed as well; prompt: write `<name>_adj` in `src/adjoint/<name>_adj.hpp` with the aad library, a test in `tests/adjoint/test_<name>.cpp` that uses `tests/adjoint/verify.hpp`, + the report line | one session | `Tests:` line V3 ok |

Common to all: the patches edit the **instruction layer only** (CLAUDE.md, DESIGN.md, README, PROMPTS, docs/decisions,
`.claude/`). Code is identical in every variant: library headers (with their Doxygen), `verify.hpp`, forward functions,
the installed adjoints and tests of other functions (which show the TBR lines and the canonical forms by example),
`adjoints.toml`, `tools/`, `.claude/settings.json` (permissions and the check_stale hook). The paper must say so: the
ablations remove instructions, not examples in the code base. Every patch edit is an exact string that must match the
frozen layer, and each patch ends with a residue check (no `TBR` / `R1–R9` / `§5` / "canonical" / skill names left),
so a patch cannot silently drift. Model pins, effort and the harness are `full`'s.

### 3b. Verdicts

- **Final verdict (every variant):** the harness's own V1–V3 on the run's test (the record's `final_status`) **and** the
  frozen hidden test (`hidden_verify.py` on every Tier B/C record). A run passes only if both pass.
- **First-attempt pass:** passed with one writer round (for writer-only variants first = final).
- **False success:** the agents claimed success (APPROVE, or the writer's `V3 ok`) and the final verdict failed.
  Reported per variant with 95 % Clopper–Pearson intervals.
- A hidden test that does not compile against the run's adjoint (a signature off DESIGN §4 — likely in `bare`) is a
  failure, listed separately. `bare`'s prompt names `verify.hpp` so that the harness can read its test's V1–V3 lines;
  if a writer does not use it, the harness fails the run and the hidden test still shows whether the adjoint is right
  (reported as "own test unusable, hidden pass/fail").
- Findings by rule: reviewer variants only (`no-rules` has none by construction).
- **Composites** run with the installed `full` adjoints of their callees (the snapshot keeps them; no patch touches code).
- **Records** live under the function's own tier (`runs/B|C/<name>/<variant>/`), not a `D-ablation` tier, so
  `hidden_verify.py --tier B|C` and the pairing by (tier, function) need no change (amendment item).

### 3c. Session caps for the procedure-free variants (recommended)

`full` runs have had no caps since 2026-09-26. A `no-skills` or `bare` session has no procedure to end it; on a leaf
the largest `full` session cost so far is $2.84. Proposed: `STUDY_STEP_BUDGET_USD=10` for `no-skills` and `bare` only;
a session that hits it ends as `error` and counts as a failure (with the reason). No cap anywhere else.

### 3d. What happens on device

The D1 and D2 verdicts are host-only (V1–V3, hidden tests). An adjoint that accumulates into a shared-scattered
argument with a plain `+=` instead of `aad::shared(...)` (R9), or keeps a warp collective in its body, passes every host
test and races on device. What each variant keeps of the device-accumulation material:

| variant | DESIGN §8 (atomics via `aad::shared`, block-level reduction of uniform parameters in the wrapper) | R9 and the shared-leaf canonical form | `// ARGS:` classes, registry `shared` |
|---|---|---|---|
| `full`, `no-reviewer` | yes | yes | yes |
| `no-tbr` | yes | yes | yes (the ARGS line is kept on purpose, P1) |
| `no-rules` | yes (§8 stays; its R9 tag goes) | **no** | yes (in the TBR/ARGS block definition and the registry skill) |
| `no-skills` | yes | R9 in DESIGN §5 only; the shared-leaf form is gone with the skill | in DESIGN §8 only |
| `bare` | no | no | no (only the code base's examples) |

Proposed, free: (1) a **static device check** on every D1 and D2 adjoint — `aad::shared` uses, the registry `shared`
list, the ARGS line, and any `atomic`/`__shfl`/`__sync`/`#if` token — against the installed `full` adjoint's
classification; deviations reported per variant (D2 table column "device accumulation"). (2) **V4** on the runs that
deviate and on every run of a function with shared-scattered arguments in the design (`roe_flux`: `qL`, `qR`; D1's
`ba_reproj`: `cam`, `X`): swap the run's adjoint into `tests/cuda/test_device_tierB.cu` (`roe_flux`, existing) or
a `ba_reproj` device driver (none exists yet; Part 2 writes one outside the blinded runs, as the Tier B driver was) and
run both CUDA trees, `build-cuda-nofmad` as the gate (private leaves bitwise for arithmetic-only functions; shared
leaves ≤ 1e-12·scale·√contributors against the host serial run, since atomic order is not reproducible) and `build-cuda`
under the condition factor c. Tier C stays host-only for V4 timing and uses the `-G` build, as in C3 (nvcc 13.0 fault).
No CMake change: the existing trees (`-DAAD_CUDA=ON`, `-DAAD_CUDA_FMAD=OFF` for the bitwise tree,
`CMAKE_CUDA_ARCHITECTURES=native`) are reused.

---

## 4. Designs and costs

Per-run cost: each function's mean `full` cost; `no-reviewer` = that function's writer-round-1 share (measured: 0.49–0.90,
mean 0.65); `no-tbr`, `no-rules` 1.0× `full` (range 0.9–1.3); `no-skills`, `bare` 1.0× (range 0.4–1.6, the least
certain); a D1 re-derivation 1.0× the function's `full` cost (range 0.7–1.3). Wall: each function's mean run wall time,
sequential, one batch at a time.

| | (a) PAPER_PROMPTS' full design | **(b) reduced (recommended)** | (c) smallest worth reporting |
|---|---|---|---|
| D2 functions × variants × R | 18 × 5 × 5 | 15 (Tier B + 9 Tier C leaves/mid-level) × 5 × 3, and the 3 composites × `no-reviewer` × 3 | 7 (Tier B + `eos_press`) × 5 × 3 |
| `full` runs added (§1b) | 76 ($252) | 42 ($132) | 18 ($32) |
| D2 ablation runs | 450 ($1,443) | 234 ($495) | 105 ($172) |
| D1 | 10 × 8 × 3 = 240 ($402) | 10 × 7 × 1 = 70 ($117); M8 detection only | 5 × 7 × 1 = 35 ($52) (`gmm_beta`, `lorenz_rk4`, `stencil_inplace`, `piecewise_mix`, `debye3`) |
| **runs / cost** | 766 / **$2,096** (range $1,576–2,769) | 346 / **$745** ($590–945) | 158 / **$256** ($192–339) |
| **wall (sequential)** | 138 h (104–182) ≈ 6 days | 48 h (38–60) ≈ 2–3 days | 16 h (12–21) |

Free work in every design: D1 detection and old-adjoint checks (80 mutations × ~2 min CPU), dependent checks (CPU,
DL580 if long), hidden tests, reports. A blinding self-test per variant (§5) costs one short session each (< $1 total).

**What each supports** (full passes ≈ 97 % of runs in Tiers B–C, so effects show as drops):
- *Paired per-function differences:* per function, Δ_f = pass rate(variant) − pass rate(parent/full); reported per
  function, with an exact sign test across functions and a Cochran–Mantel–Haenszel test stratified by function. With
  N runs per arm: (a) N = 90 detects a drop to 85–90 % at 80 % power; (b) N = 45 a drop to 70–80 %; the composites'
  `no-reviewer` cell (N = 9) only reports, it cannot detect less than a collapse; (c) N = 21 a drop to 60–70 %.
- *False-success rates:* per variant, Clopper–Pearson 95 %: with no false success the upper bound is 4.0 % (a, N = 90),
  7.9 % (b, N = 45), 16 % (c, N = 21); one event in N = 45 gives [0.1 %, 11.8 %].
- *Cost:* per function, the ratio of mean costs (variant / parent), geometric mean over functions with a bootstrap
  interval over functions.
- *D1:* detection is deterministic (one measurement per mutation, no repeats needed); the re-derivation pass rate has
  N = 30 per class in (a) (upper bound with no failure 11.6 %), 10 per class / 70 overall in (b) (30.8 % / 5.1 %), 5 /
  35 in (c) (52 % / 10 %).

**Recommendation: (b).** It answers RQ4 for every variant on 15 functions with a detectable effect of ≈ 20–25 pp, keeps the
reviewer question (the one the production policy rests on) on the expensive composites, answers RQ3 on 10 functions ×
7 classes with every detection measurement complete, and costs about a third of (a). Top-ups if credit allows, in this
order: D1 second repeat (+70 runs, $117); composites under `no-tbr`/`no-rules` (+18 runs, ≈ $185).

---

## 5. Gate D for design (b)

As written: *control mutation M8 produces no stale reports; every ablation variant has 5 complete repeats per function;
false-success rates are reported for every variant.* Restated, **amendment items marked [A]**:

1. **M8 control:** M8a and M8b produce no stale report from `check_stale.py` and no hook message, for all 10 functions.
   M8c and M8d are reported with their (expected) stale reports, not gated. [A: M8 split]
2. **Complete cells:** every D2 cell has R = 3 complete records (not aborted, superseded or off-pin): 15 functions ×
   (`full` + 5 variants), the 3 composites × (`full`, `no-reviewer`); every D1 cell (10 functions × M1–M7) has 1.
   [A: R 5 → 3; composites in two arms; D1 one repeat, M8 not run through the agent]
3. **False success** reported for every variant with its interval; the hidden test run on every Tier B/C record (D1 and
   D2), its verdict part of the final verdict. [A: hidden test in the D2 final verdict]
4. **D1 measurements complete:** for every mutation the hook and `check_stale.py` outcome (incl. transitive
   dependents), the old adjoint's V1/V2 against the mutated forward, and for every verified re-derivation the
   transitive dependents' old adjoints against it. [A: new item]
5. **Judgement calls** of Session D reviewed by the experimenter (as Gates C and C-B). [A: new item]

---

## 6. Decisions for the checkpoint

1. Pairing (§1b): one tree, layer 4, `full` topped up to R; layer-3 Tier B and leaf records move to `results/layer3/`.
2. Maintenance mode as built (§2a): `maint-M<k>` variant name; dependents and benches kept; stale check before sessions.
3. Mutation classes (§2c): M8 split into a/b (control, gated) and c/d (reported); no agent runs for M8; M6 changes
   values; specs frozen by sha256 before any measurement.
4. The 10 D1 functions and their M5/M7 fits (§2c, §2d).
5. Variants (§3a): the ladder reading of `no-skills`/`bare`; `no-rules` removes the canonical forms with the rules;
   variants edit instructions, never code; `bare`'s prompt names the output files and `verify.hpp`.
6. Verdicts (§3b): hidden test part of the final verdict; D2 records under tiers B/C.
7. Session cap of $10 for `no-skills` and `bare` (§3c), or no caps.
8. The device check (§3d): static check on every D1/D2 adjoint, V4 on deviating runs and on `roe_flux`/`ba_reproj` runs.
9. Design (a), (b) or (c), and R (§4).
10. Gate D as restated (§5).

## 7. Judgement calls so far (Part 1)

- **P1.** `no-tbr` keeps the `// ARGS:` line (argument classification is DESIGN §8's device-accumulation class, not
  TBR) and keeps R6/R5 storage (rules, ablated by `no-rules`).
- **P2.** `no-rules` keeps DESIGN §3 whole, including the sentences that motivate rules (copies are not assignments,
  `adj(x) = x*x` is not rescued); only the rule list, the canonical forms and the rule tags go. It keeps the procedure's
  "single-assignment statements" (SSA is how §3 is stated) and the TBR step.
- **P3.** `no-skills` keeps DESIGN.md unchanged although it points to `.claude/skills/aad-semantics` (the canonical forms
  live only there, so `no-skills` loses them too); CLAUDE.md keeps its registry-state and reviewer lines, as in
  `no-reviewer`.
- **P4.** Observation, not changed (frozen layer): CLAUDE.md names `study/PROTOCOL.md §11` in every snapshot; HANDOFF
  decision 6 says nothing outside `study/` should. The deny rule blocks the read; a writer that tried would be recorded
  as a blinding violation. Removing the pointer needs an amendment; it was there for Tiers A–C too.

---

## 8. Chosen design (e) — ≈ $70 (experimenter's decision, 2026-10-03)

Designs (a)–(c) were too expensive. Two observations made a cheaper design possible without dropping a research question:

- **`no-reviewer` costs nothing.** Its writer session is the `full` writer's round 1 exactly: same prompt
  (`/derive-adjoint <target>`), same snapshot (`no-reviewer` has no patch), same skill text (which never depends on
  whether a review follows). All 239 recorded `full` runs of Tiers A–C keep their transcripts: in 209 the round-1
  adjoint is the final one (round-1 APPROVE), in 30 it is rebuilt from the writer's Write/Edit calls in the transcript.
  `study/tierD/no_reviewer.py` (free) does this per record: round-1 adjoint and test → the harness's V1–V3 in the
  record's commit (as `reverify.py` does) and the hidden test (Tier B/C); the claim is the round-1 writer report's
  `V3 ok`. Output: `study/results/tierD/no_reviewer/<tier>/<name>/r<k>.json` (derived records, not run records).
  This answers the reviewer question for every tier and layer, composites included, with N = 239.
- **Pairing Tier B on its layer-3 `full` runs** (§1c's second alternative), with the caveat stated in the report: the
  ablation runs read layer 4, whose only difference an agent can see is DESIGN §3's zero-seed paragraph and one table
  cell. The `no-reviewer` rung, from the same layer-3 runs, is on the full arm's layer exactly.

### 8a. Runs

| part | runs | cost (range) | wall |
|---|---|---|---|
| D2: Tier B (6) × `no-tbr`, `no-rules`, `no-skills`, `bare` × 1 | 24 | $42 ($17–55) | ≈ 2.5 h |
| D1 re-derivations: `gmm_beta`, `ode_rk4_step`, `lorenz_rk4`, `piecewise_mix`, `debye3` × M3, M4, M5, M7 × 1 | 20 | $27 ($19–35) | ≈ 2 h |
| `no-reviewer` (retrospective, 239 runs), D1 detection and old-adjoint checks (10 functions × M1–M7, M8a–d), dependents check (`debye3`: 9, `gmm_beta`: 1), hidden tests, static device check, V4 on `roe_flux` runs | — | $0 | CPU |
| **total** | **44** | **≈ $70 ($36–90)** | ≈ 5 h of agent runs |

Plus < $1 for the per-variant blinding self-tests. No `full` top-ups. The four D1 classes run through the agent are the
structural ones (a new statement, branch, loop state, call); M1, M2, M6 are measured for detection and old-adjoint
failure only. The five D1 functions are the cheapest with distinct forms; `debye3` keeps the 9-dependent MAGRATHEA
chain for the signature-staleness evidence.

### 8b. What it supports

- `no-reviewer`: real rates — first-round pass and false success of the writer alone, per tier, with Clopper–Pearson
  intervals (N = 239; e.g. 0 false successes → upper bound 1.5 %), paired per run with `full`'s final verdict.
- `no-tbr`, `no-rules`, `no-skills`, `bare`: one run per Tier B function, 6 per variant, reported as counts with exact
  intervals (6/6 → [54 %, 100 %]); they can show a collapse (e.g. `bare` failing most functions), not a moderate
  drop. False successes are reported as counts.
- D1: detection complete on 10 functions × 11 mutations (deterministic); re-derivation 20 runs (0 failures → upper
  bound 17 %); the dependents check gives the staleness-rule evidence on 10 dependent pairs per re-derived `debye3`/`gmm_beta`.

### 8c. Gate D for design (e) [A: replaces §5]

1. **M8 control:** M8a and M8b produce no stale report (`check_stale.py`, hook) for all 10 functions; M8c/M8d reported.
2. **Complete cells:** 24 D2 records and 20 D1 records, each complete (not aborted, superseded or off-pin);
   `no-reviewer` derived for all 239 `full` records (or the exceptions listed with reasons).
3. **False success** reported for every variant (rates with intervals for `no-reviewer`, counts for the others);
   hidden test run on every Tier B/C record and part of the final verdict.
4. **D1 measurements complete:** hook and `check_stale.py` (with transitive dependents) and the old adjoint's V1/V2
   for every mutation; the dependents check for every verified `debye3`/`gmm_beta` re-derivation.
5. **Judgement calls** reviewed by the experimenter.

### 8d. Defaults taken with (e) (the §6 recommendations, unless the experimenter says otherwise)

Maintenance mode as built (§2a); M8 split, no agent runs for M8 (§2c); the variant ladder and definitions (§3a); hidden
test in the final verdict, D2 records under tier B (§3b); $10 session cap for `no-skills` and `bare` (§3c); the
device check (§3d). Order: free work first (implementation, self-tests, `no-reviewer`, detection — builds wait until
the Tier C perf job has finished, so its timings are not disturbed), then the 20 D1 runs, then the 24 D2 runs.

---

## 9. Part 2 record (updated as the steps complete)

| step | commit | result |
|---|---|---|
| design (e) and PROTOCOL amendment (mutation specs frozen, sha256 `3720cbd6…`) | `700d670`, `8358bb1` | — |
| `no_reviewer.py` replay check | `a93a3ed` | all 239 final adjoints and 236/239 final tests reproduced from the transcripts |
| `mutate.py check` | `8358bb1` | 110/110 specs unique, in scope, reversible; hash changes exactly for M1–M7, M8c, M8d |
| drivers, variant self-test | `cb40765` | 24/24 real snapshots patched as specified (`selftest_variants.py`) |
| blinding self-test per variant | — | `no-tbr`, `no-rules`, `no-skills`, `bare`: 4/4 flagged as blinding violations, $0.38 (artefacts in `study/results/selftest/`, git-ignored) |
| hidden_verify `--tier D-maint`, dependents check, device check, report script | `997aeae`, `27de8be` | — |
| D1 detection, 10 functions × 11 mutations (worktree `~/Downloads/tad-D`, branches `tierD/detect/*`) | this commit | 110/110 as predicted: M8a/b never flagged (20/20), M8c/d always flagged (20/20), M1–M7 flag the target and exactly its registry-transitive dependents (hook: the target, 90/90); the old adjoint fails its own V1/V2 in 69/70 and its hidden test in 48/49 value-changing mutations — the exception both times is `debye3` M3 (J4) |

| `no-reviewer` derived for 239 `full` runs | `0ad4717` | 236 usable (1 cut writer, 2 blinding violations excluded): writer alone passes 229/236, 1 false success (`integrate_layer` layer-3 r1); writer alone $1.82 vs $3.05 with review |
| D2: 24 runs (Tier B × `no-tbr`, `no-rules`, `no-skills`, `bare`) | `65b3a89` | 24/24 harness V1–V3 and hidden PASS; $36.45; static device check: `roe_flux` unwrapped in all four (as in 3/5 `full`); V4 of all 24 adjoints PASS on both CUDA trees |
| D1: 20 maintenance runs | `65b3a89` | 20/20 harness-verified, 19 first-round APPROVE, $25.32; hidden V1–V3 17/20, hidden V2/V3 20/20 (J7); `gmm_loglik`'s old adjoint passes against 4/4 re-derived `gmm_beta_adj` and fails 4/4 with the stale one |

Builds and agent runs first waited for the Tier C Stage B perf job; the experimenter then said Tier D does not wait for it
(the remaining Tier C job runs on the DL580), and D2 started at once, pinned to cores 4–23 off the perf job's core.

### Judgement calls of Part 2 (J1–J3 approved by the experimenter, 2026-10-03; J4–J6 accepted, J7 decided: the D1 headline is the hidden-V2/V3 verdict, 20/20, with the strict 17/20 reported beside it — 2026-10-03)

- **J1 — shell edits in the `no-reviewer` replay are flagged, not replayed.** Executing the writers' recorded `sed -i`,
  `cat >>`, `cp` commands on a scratch copy was tried and reproduced fewer final files (231/239) than replaying only
  Write/Edit calls (236/239), because the writers' other scratch edits interact. Every final adjoint is reproduced
  either way. Of the 30 multi-round runs, 14 are flagged `round1_test_approximate` and/or `round1_adjoint_approximate`
  (the pattern also matches probes that only `#include` the file); they are inspected by hand when derived, and the
  hidden test (which needs only the adjoint) is the verdict that does not depend on the round-1 test.
- **J2 — `study/results/runs/B/batch.log` untracked** (a dated copy `batch.log.2026-09-28` committed), as was done for
  Tier C on 2026-09-28: the D2 batch appends to it, and a tracked appended log marks every later record `git_dirty`.
- **J3 — the device check's reference is the `full` arm, not only the installed adjoint.** Run on the layer-3
  `full` records, it shows `roe_flux` r2–r4 wrapping neither `qL` nor `qR` in `aad::shared` (the B2 ARGS split, 3
  shared / 2 private in layer 1); so a "deviation" from the installed adjoint is reported against the `full` arm's own
  spread, and V4 decides whether it races in the shared layout.
- **J4 — `debye3` M3 changes values below double resolution.** The frozen spec adds `0.01·x⁴` to the polynomial of the
  arm x ∈ [35.4, 708], where it is multiplied by `e^(−x)`: the result moves by ≈ 0.03·x·e^(−x) relative to D₃ ≈ 19.5/x³,
  about 1e-12 relative, so the old adjoint passes its own and its hidden test. The plan's claim that every M1–M7 changes
  the output by ≥ 1e-3 relative was wrong for this spec. It is kept (frozen, and in the D1 run set): it is reported as
  a mutation no test can see, not as a test gap, and its maintenance run still measures whether the changed text is
  re-derived correctly.
- **J5 — the writer's claim of success is read from its whole report.** `parse_writer`'s `V3 ok` pattern missed
  `V3: ok`, `**V3:** ok` and table formats in 13 of 239 round-1 reports of finished, passing writers. For Tier D the
  claim is `studylib.writer_claims_success`: the report registers the entry for review (`Status: review`) or reports V3
  ok in any form with no V3 failure. It is used by `no_reviewer.py` and by the report for the writer-only variants;
  run records are not rewritten. The six remaining non-claims are the five blocked `eos_dP_fd` writers and the
  `rkf45_step` Stage A r2 writer that wrote nothing.
- **J6 — withdrawn.** I reported that `ode_rk4_step` M3 would read `git_dirty = true` because an edit of
  `study/tierD/dependents_check.py` sat uncommitted in the main tree for about three minutes during the D1 batch. The
  record reads `git_dirty = false`: the edit came after that run's snapshot. The edit was stashed at once and committed
  after the batch (`3ffaab0`). No record is affected; the experimenter's acceptance of J6 is moot.
- **J7 — hidden V1 on mutated forwards.** The hidden tests are frozen for the unmutated functions; their V1 points keep
  10h from the original kinks only. Three D1 records fail one hidden V1 point each while hidden V2 (adjoint = exact
  tangent) and V3 pass: `debye3` M4 (the point x = 2 is the new branch's threshold: fd 32.6 across the jump),
  `lorenz_rk4` M4 (at the origin a ±h nudge flips the new `x > y` test: fd −8.5, adjoint 0 on the branch taken),
  `lorenz_rk4` M5 (the added chaotic accumulator at the unstable fixed point: fd 46.4788 vs tangent 46.4811, an FD
  reference error). The report gives both verdicts — strict 17/20, hidden V2/V3 20/20 — and recommends the second for
  maintenance runs. **Experimenter's decision (2026-10-03): headline 20/20 (hidden V2/V3); strict 17/20 reported.**
- **J8 — a dependent's hidden point where the mutated forward is undefined.** In the dependents check, `debye3` M5
  (the Debye series loses its last term) → `shot_residual`'s hidden test fails V1–V3 at one point (three-layer pack,
  point 7): the mutated forward returns NaN there, the expected outputs and the exact tangent are NaN, so V2/V3 have
  no reference; every other point passes V2 to ≈ 1e-18 (diagnosed by re-running the hidden test with full output).
  Reported as 35/36 with this explanation, not counted as a staleness failure. **Accepted by the experimenter (2026-10-03).**

## 10. Gate D (design (e)), item by item — closed 2026-10-03

| item | holds? | evidence |
|---|---|---|
| 1. M8 control: M8a, M8b produce no stale report (`check_stale.py`, hook) for all 10 functions; M8c/d reported | **yes** | 0/20 control mutations flagged by either; M8c/d flagged 20/20 (the hash keeps comments and token spacing); `study/results/tierD/maint/*/M8*.detect.json` |
| 2. complete cells: 24 D2 and 20 D1 records; `no-reviewer` for all 239 `full` records | **yes** | 44 records, all on the model pin, no blinding violation, none aborted or superseded, all `git_dirty = false`; `no-reviewer` derived for 239 (1 excluded: the writer cut by the spend limit; 2 blinding-violation runs reported apart) |
| 3. false success for every variant (rates with intervals for `no-reviewer`, counts for the rest); hidden test on every Tier B/C record, part of the verdict | **yes** | `no-reviewer` 1/236 [0, 2] %; `no-tbr`, `no-rules`, `no-skills`, `bare` 0/6 each; D1 0/20 (headline, J7; 3 strict); hidden results for all 24 D2 and 12 Tier B/C D1 records |
| 4. D1 measurements complete: hook and `check_stale.py` with transitive dependents and the old adjoint's tests for every mutation; dependents against every verified `debye3`/`gmm_beta` re-derivation | **yes** | 110/110 detect files, all as predicted; old adjoint fails own V1/V2 69/70, hidden 48/49 (J4); dependents: 40 pairs, own tests 40/40 and hidden 35/36 on V2/V3 (J7, J8), stale-callee control fails 10/12 (the 2 passes are J4) |
| 5. judgement calls reviewed by the experimenter | **yes** | J1–J8 reviewed on 2026-10-03 (J6 withdrawn) |

Cost of Tier D: D2 $36.45, D1 $25.32, blinding self-tests $0.38 — **$62.15** (budget ≈ $70).
