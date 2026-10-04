# Bringing aad and its agents into a CoDiPack-based CMake package

**Goal:** replace CoDiPack with agent-written tapeless adjoints over time, **with CoDiPack staying in place for now**.
In the current phase every aad adjoint plugs into the existing CoDiPack tape as an external function. The application's
gradient path never breaks, and CoDiPack's own gradient serves as the oracle for each new adjoint. Removing CoDiPack is a
later, separate step (§9), taken only where the conditions there hold.

Evidence quoted here comes from this repository's study: `paper/results.md`, `study/results/`. The policy for agent use
outside the study is `study/production/README.md`.

---

## 1. What changes and what does not

| | CoDiPack today | aad after migration |
|---|---|---|
| how a derivative is made | operator overloading records a tape at run time; one reverse sweep evaluates it | one hand-style adjoint function `<name>_adj` per registered function, written by an agent, compiled like ordinary code; no tape |
| who writes derivative code | nobody: the tape does it | the `adjoint-writer` agent, gated by tests (§6) |
| memory | the tape: Tier C three-layer shot 451 MB | per-call stack storage, plus a `std::deque` in host-only adjoints: 30 MB for the same shot |
| speed against CoDiPack (same headers, g++/clang × `-O2`/`-O3`) | — | leaves and mid-level kernels faster: CoDiPack/aad 2.6–25× (Tier A, 84/84 cells), 1.3–12.6× (Tier B, 27/28), 1.5–2.9× (Tier C leaves). **Deep composites slower**: Tier C core layer 0.61–0.77, a whole shot 0.80–1.09 |
| device (CUDA) | no | yes: `AAD_HD` adjoints run per thread; shared leaves through atomics |
| needs from the code | an active type in place of `double` | forward functions templated on the scalar type, using `aad::` math, with bounded or host-only loops (§4) |

**Why deep composites lose.** aad's composite adjoint recomputes every callee's forward sweep at each level of the call
tree, with no stored tape. In Tier C, 51–56 % of a shot's adjoint time is recomputation. This is the main reason to keep
CoDiPack at the top of deep call trees until §9's conditions hold.

**CoDiPack features aad does not provide:** higher-order derivatives, vector mode, tape-level helpers (Jacobian and
Hessian drivers, preaccumulation, linear-system and checkpointing helpers), MPI/OpenMP integration (MeDiPack, OpDiLib)
and differentiation of arbitrary dynamic code without refactoring. Code that relies on any of these keeps CoDiPack.

---

## 2. Prerequisites

- **Compiler.** C++20 for every translation unit that includes `aad/` headers (GCC ≥ 13, Clang ≥ 17). A C++17 package can
  confine aad to a few bridge `.cpp` files (§5).
- **CUDA (optional).** CUDA ≥ 13, `--expt-relaxed-constexpr`, architecture ≥ 60. nvcc 13.0 has a suspected
  code-generation fault with global-memory leaves at NVVM `-O2/-O3` (`study/tierC/cuda_repro/`). Test device code on
  your toolkit.
- **Python ≥ 3.11** for `tools/check_stale.py` (`tomllib`).
- **Claude Code** ≥ 2.1.282 (skills with `context: fork` and `agent:` are used). Model: `claude-opus-5-5` at
  `--effort high`, both roles, as in the study. Fable 5.1's safeguards refused the reviewer prompt in every attempt.
- **Licence.** This repository has no licence file yet: settle that before vendoring. Do **not** copy
  `src/forward/tierC/` or the GSL-derived ports (GPL-3.0-or-later) into a package with an incompatible licence.

---

## 3. Layout and CMake

### 3.1 Where things go

Keep aad's relative layout under one directory of the package, e.g. `ad/`, so that every path the agents and tools know
keeps its shape:

```
<package>/
  third_party/aad/include/aad/        vendored headers (pinned commit, as your other third-party dependencies)
  third_party/aad/tests/doctest.h     only if the package does not already provide doctest
  ad/
    DESIGN.md                         copied; §1–§9 normative for the agents
    adjoints.toml                     the registry
    tools/check_stale.py              copied, patched (§7.3)
    src/forward/                      forward functions with AAD-FORWARD markers (or registry paths into your tree, §7.3)
    src/adjoint/                      <name>_adj.hpp — written by agents only
    tests/adjoint/verify.hpp          the V1–V3 drivers and tolerances, copied unchanged
    tests/adjoint/test_<name>.cpp     one per adjoint, written by the agent
    tests/oracle/                     CoDiPack cross-checks (§6.2)
    bridge/                           CoDiPack external-function bridges (§5)
  .claude/                            your framework, with aad's agents and skills merged in (§7)
```

### 3.2 CMake

**Do not `add_subdirectory()` this repository's root `CMakeLists.txt`.** It is written as a top-level project:
- it adds `-Wall -Wextra -Werror` as `INTERFACE` options of `aad::aad`, which would propagate to every target that links
  it;
- it calls `include(CTest)` and builds its own tests;
- it defines targets named `doctest` and `docs`, which may clash with yours.

Define the targets in the package instead:

```cmake
# --- aad (header-only), vendored at third_party/aad ------------------------------------------
add_library(aad INTERFACE)
add_library(aad::aad ALIAS aad)
target_include_directories(aad INTERFACE
  ${PROJECT_SOURCE_DIR}/third_party/aad/include      # <aad/aad.hpp>
  ${PROJECT_SOURCE_DIR}/ad)                          # "src/forward/…", "src/adjoint/…"
target_compile_features(aad INTERFACE cxx_std_20)

option(PKG_AD_TESTS "Build the adjoint tests (V1–V3) and the CoDiPack oracle checks" ON)
if(PKG_AD_TESTS AND BUILD_TESTING)
  if(NOT TARGET doctest)       # reuse yours if the package already has one
    add_library(pkg_doctest INTERFACE)
    target_include_directories(pkg_doctest INTERFACE ${PROJECT_SOURCE_DIR}/third_party/aad/tests)
    set(PKG_DOCTEST pkg_doctest)
  else()
    set(PKG_DOCTEST doctest)
  endif()
  # One executable per adjoint, registered automatically: the writer never edits CMake.
  file(GLOB PKG_ADJOINT_TESTS CONFIGURE_DEPENDS ${PROJECT_SOURCE_DIR}/ad/tests/adjoint/test_*.cpp)
  foreach(src ${PKG_ADJOINT_TESTS})
    get_filename_component(stem ${src} NAME_WE)
    string(REGEX REPLACE "^test_" "" name ${stem})
    add_executable(adjoint_${name} ${src})
    target_include_directories(adjoint_${name} PRIVATE ${PROJECT_SOURCE_DIR}/ad/tests/adjoint)   # verify.hpp
    target_link_libraries(adjoint_${name} PRIVATE aad::aad ${PKG_DOCTEST} <your library target if forwards need it>)
    target_compile_options(adjoint_${name} PRIVATE -Wall -Wextra -Werror)   # the agents' standard, on their files only
    add_test(NAME adjoint_${name} COMMAND adjoint_${name})
  endforeach()
endif()
```

- **CoDiPack** stays wired exactly as it is now (`find_package`, `FetchContent` or vendored). The bridges (§5) link both
  CoDiPack and `aad::aad`.
- **CUDA.** Mirror this repository's settings: `AAD_HAVE_CUDA=1`, `AAD_CUDA_FMAD` 0/1, `--expt-relaxed-constexpr`,
  optionally `--fmad=false` for a bitwise test configuration.
- **Two toolchain details.** `verify.hpp` includes `"doctest.h"`, so the doctest header must be on the adjoint tests'
  include path. The `-Werror` on adjoint tests is the standard the agents were tested under; keep it on their files
  only.

---

## 4. Making a function derivable

The agents derive from a **forward function** with these properties (DESIGN.md §4; the Tier C extraction in
`study/tierC_spec.md` D3 is a worked example on real code):

1. **Generic in the scalar type.** `template <class S> AAD_HD S f(S x, …)`. It must compile for `double`, `aad::dual<double>`
   (verification) and, during migration, `codi::RealReverse`. Code written against a `typedef codi::RealReverse Real`
   becomes a template; that is the main edit.
2. **Math through `aad::`.** Use `aad::exp`, `aad::sqrt`, … (21 functions, DESIGN §7). For CoDiPack types, a shim
   routes them to CoDiPack: `study/baselines/tier{A,B,C}/codi_shim.hpp`, one line per function. A missing math function
   is a library change, not something an agent adds.
3. **Markers.** Wrap the body in `// AAD-FORWARD-BEGIN <name>` … `// AAD-FORWARD-END <name>`. Only that text is hashed
   for staleness. Documentation goes above the BEGIN marker; inside, even comments change the hash (a false positive
   measured in Tier D: 20/20).
4. **Loops.** Loops have a compile-time trip count, a run-time count under a compile-time cap (*bounded*), or the
   function is `AAD_HOST` (*host-only*: uncapped loops, `std::deque` storage in the adjoint, no device).
5. **No hidden state.** No globals, allocation, exceptions or `thread_local` in `AAD_HD` code. Configuration becomes
   parameters. Constants are literals or `constexpr` scalars, never namespace-scope arrays (device).
6. **Not differentiated** values are plain `T` (R7): indices, phase ids, tolerances. Values computed but not
   differentiated (an integrator's error estimate or suggested step, a status) are `aad::scalar_t<S>&` outputs assigned
   from `aad::value(...)`.
   On CoDiPack types, `scalar_t<S>` falls back to `S`. The shim must therefore also provide
   `aad::value(const C& x) { return x.getValue(); }`, as `study/baselines/tierC/codi_shim.hpp` does. Optionally
   specialise `aad::scalar_of<codi::RealReverse>` to `double` so that such outputs stay passive.
7. **Composites call registered functions by name.** They pass materialised values. On CoDiPack, an expression passed
   straight into a templated callee deduces `S` as an expression type; materialise it, or add an adapter
   (`study/baselines/tierC/codi_adapt.hpp`). A `?:` with two expression types needs both arms cast to `S`.
8. **Iterative solves at the top** (Newton, shooting, fixed points) are differentiated by the implicit-function rule in
   a driver, not through their iterations (Tier C: one adjoint call and a 3×3 solve). The agents derive the residual and
   everything below it.

**What the study learned on real code (Tier C), each worth checking before deriving:**
- **Finite-difference partials** inside the code (derivatives of difference quotients) are unverifiable at double
  precision. Replace them with analytic partials.
- **Events snapped to a grid** (phase switches located by step halving) make the derivative miss the event's motion
  (2 % in R). Locate events exactly with a differentiated solve.
- **Discarded work.** A forward that discards non-finite attempts and retries produced NaN adjoints until the library
  skipped zero seeds (layer 4, in the vendored headers). Make sure tests reach such paths.
- **Tolerances.** Tighten solver and ODE tolerances until the primal is smooth at the scale of a finite-difference
  check, or the checks measure noise.
- **Audit before deriving.** Run the forward-code auditor on code ported from elsewhere (`study/auditor/`, report only).
  In Stage B it found a derivative defect before any adjoint was written.

---

## 5. The bridge: an aad adjoint inside the CoDiPack tape

CoDiPack's `codi::ExternalFunctionHelper` records a function's inputs and outputs on the tape and calls a user reverse
function during `tape.evaluate()`. The reverse function receives the inputs' values and the outputs' adjoints. It must
**set** `x_b` (the helper adds `x_b` into the tape's adjoints and resets the outputs' adjoints itself). That matches
aad's contract: inputs start at `.a = 0`, outputs are seeded, the seed is consumed and input adjoints accumulate. The
function below is compiled and tested against CoDiPack 3.1.2: `study/production/codipack_bridge_example.cpp`, whose
gradients equal the analytic ones to the last digit.

```cpp
#include <codi.hpp>
#include <aad/aad.hpp>
#include "src/forward/f_example.hpp"
#include "src/adjoint/f_example_adj.hpp"

using Real = codi::RealReverse;   // the package's existing active type

namespace {
void f_example_primal(const double* x, size_t, double* y, size_t, codi::ExternalFunctionUserData*) {
    y[0] = f_example<double>(x[0], x[1]);
}
void f_example_reverse(const double* x, double* x_b, size_t, const double*, const double* y_b, size_t,
                       codi::ExternalFunctionUserData*) {
    aad::ad<double> x1(x[0]), x2(x[1]), y;   // .a = 0 on construction
    y.a = y_b[0];                             // seed the output
    f_example_adj(x1, x2, y);                 // tapeless forward + reverse sweep
    x_b[0] = x1.a;                            // set, not accumulate
    x_b[1] = x2.a;
}
}  // namespace

Real f_example_codi(const Real& x1, const Real& x2) {
    codi::ExternalFunctionHelper<Real> eh;
    eh.addInput(x1);
    eh.addInput(x2);
    Real y;
    eh.addOutput(y);
    eh.disableOutputPrimalStore();            // the aad adjoint recomputes its forward sweep
    eh.callPrimalFunc(f_example_primal);
    eh.addToTape(f_example_reverse);
    return y;
}
```

**Replacing a call.** Where the package called `f(a, b)` on `Real`, it now calls `f_example_codi(a, b)`. The tape
records one external function instead of every statement inside `f`.
- **Array arguments and in-out slots.** Flatten them into `addInput`/`addOutput` in signature order.
- **In-out slots** (state functions). The aad adjoint *replaces* the slot's adjoint with the pre-state adjoint (DESIGN
  §4), so the bridge registers the pre-state as an input and the post-state as an output.
- **Non-differentiated arguments** (indices, phase ids, tolerances) go through `ExternalFunctionUserData` or a capturing
  wrapper, never as tape inputs.

**Rules for bridges:**
- **Who writes them.** A bridge is ordinary package code. Write it by hand or with your own agents — not the
  `adjoint-writer`, whose remit is `src/adjoint/`. It is reviewed like any glue code, and it is tested by §6.2's oracle
  check.
- **Where to bridge.** At the **largest registered function whose subtree is fully derived**, not at every leaf. Each
  external function costs a recompute of its subtree in the reverse sweep, which is cheap at the leaves and grows with
  depth (§1). Leave the deep top of the call tree on CoDiPack's tape for now.
- **Vector mode and threads.** In vector mode the helper calls the reverse function once per direction. The
  thread-safe variant of the helper is a template parameter; use it if the package runs the external function inside
  OpenMP regions.
- **Device.** A bridged function on device is outside CoDiPack's reach. Device kernels call the aad adjoints directly,
  with their own seeding and reduction (DESIGN §8).

---

## 6. Verification: what gates an adjoint

### 6.1 V1–V3, on the agent's own test

Every adjoint has `ad/tests/adjoint/test_<name>.cpp` using the drivers in `verify.hpp` unchanged:
- **V1:** central finite differences on `f<long double>`.
- **V2:** the dot-product test against the forward-mode `dual<double>`, condition-aware.
- **V3:** the calling contract.

The agent writes the test, and CTest runs it as `adjoint_<name>`. Tolerances live only in `verify.hpp`; agents may not
edit it.

### 6.2 The CoDiPack oracle (as long as CoDiPack is in place)

The study had no second AD tool on every function. You do: for each derived function, add
`ad/tests/oracle/oracle_<name>.cpp`, which instantiates the **same forward header** on `codi::RealReverse` (through the
shim), tapes it, and compares the gradient with the aad adjoint at the test's points. The study's baselines did exactly
this and found CoDiPack and aad equal to printed precision on every Tier A–C function: max relative difference 0, with
scale `max(1, |g_aad|)` (`study/baselines/tier*/baseline_bench.cpp`).
- **Bound and scaling.** Use `1e-8` relative. For cgs-like magnitudes, elasticity-scale the comparison:
  `|g_i − g_codi,i|·|x_i| / max_j |g_aad,j·x_j|`. Unscaled `max(1, |g|)` is void at large magnitudes (Tier C).
- **Who writes it.** Write oracle tests by hand or with your own agents, outside the `adjoint-writer`'s remit, so they
  stay an independent check. They are the production form of the study's hidden tests (`study/production/README.md`).
- **End to end.** For each bridged entry point, also compare the application's whole gradient, taped with and without
  the bridge, on the package's own regression cases.

### 6.3 Acceptance tests and domain checks

The writer's own test chooses its points, and in Tier C writers' tests were near-vacuous at cgs magnitudes. Each
function or subsystem therefore also gets a project-owned acceptance test:
- scaled units;
- points on every branch, tie and located event;
- the non-finite retry paths, if any;
- for the top of a call tree, the domain-level check: adjoint vs dual tangent vs central differences on the plateau,
  random directions, and event counts.

---

## 7. Merging the agentic layer into the package's own

### 7.1 What to copy

| from this repository | to | notes |
|---|---|---|
| `.claude/skills/aad-semantics/` (incl. `references/partials.md`) | `.claude/skills/aad-semantics/` | unchanged: assignment semantics, canonical forms, partials |
| `.claude/skills/verify-adjoint/` | same | unchanged |
| `study/production/skills/derive-adjoint/` | `.claude/skills/derive-adjoint/` | the production version: write once, gate on the tests, no review hand-off |
| `study/production/skills/adjoint-registry/` | `.claude/skills/adjoint-registry/` | production version: `review` only on escalation |
| `study/production/agents/adjoint-writer.md` | `.claude/agents/adjoint-writer.md` | may set `verified` after the gate passes |
| `.claude/agents/adjoint-reviewer.md` | `.claude/agents/adjoint-reviewer.md` | kept for escalations |
| `study/auditor/agents/forward-auditor.md`, `study/auditor/skills/*` | `.claude/…` | recommended before deriving ported code; report-only |
| `.claude/skills/derive-adjoint/references/examples.md` | with derive-adjoint | worked examples; the writers learn from them |

**Not copied:** `study/`, the study's forward functions and adjoints (except as examples), `doxygen-author` and
`documentation-engineer` unless you want them.

**Name clashes.** If your framework already has a `reviewer`, a `derive-*` skill or similar names, prefix the copies
(`aad-adjoint-writer`, …). Then update every cross-reference: the agents' `skills:` frontmatter, `derive-adjoint`'s
`agent:` line, and the CLAUDE.md lines in §7.4.

### 7.2 Paths the instructions name

The agents' instructions refer to repository-relative paths: `DESIGN.md` (≈ 30 mentions), `src/forward` (21),
`src/adjoint` (20), `tools/check_stale.py` (15), `include/aad` (13), `adjoints.toml` (12), `tests/adjoint` (11). With
the §3.1 layout under `ad/`, rewrite them once with a script and check that no unprefixed path remains:

```
shopt -s globstar   # for the ** patterns below
sed -i -E 's#(^|[^/A-Za-z_])(DESIGN\.md|adjoints\.toml|tools/check_stale\.py|src/forward|src/adjoint|tests/adjoint)#\1ad/\2#g' \
    .claude/skills/{aad-semantics,derive-adjoint,verify-adjoint,adjoint-registry}/**/*.md .claude/agents/adjoint-*.md
sed -i 's#include/aad#third_party/aad/include/aad#g' <same files>
grep -rnE '(^|[^/])(src/forward|src/adjoint|tests/adjoint|adjoints\.toml)' .claude/   # must print nothing unprefixed
```

Do the same in the copied `ad/DESIGN.md` (§4 and §10 name paths) and in `verify-adjoint`'s build commands, which name
`build/` and the `adjoint_<name>` CTest names (unchanged under §3.2).

### 7.3 `check_stale.py`: two small patches

1. **Root.** It takes its root from `CLAUDE_PROJECT_DIR`, which is the package root, not `ad/`. Change the root line to
   prefer an explicit variable:
   `ROOT = Path(os.environ.get("AAD_ROOT") or Path(__file__).resolve().parent.parent)`.
2. **Forward functions outside `ad/src/forward/`.** If forward functions stay where they are in the package's tree, the
   registry's `forward` paths may point there (any path relative to `ROOT`; use `../src/...`). However, the scan for
   *unregistered* marked functions and the hook's "new function" message only look under `src/forward/`. Make the
   scanned directories a list at the top of `adjoints.toml` (e.g. `forward_dirs = ["src/forward", "../src/physics"]`)
   and loop over it in both places.

The production policy's **signature-based** staleness rule — a dependent is stale only if its own text or a callee's
adjoint signature changed — is not implemented yet (`study/production/README.md`). Until it is, `check_stale.py` marks
every transitive dependent stale, and the oracle tests (§6.2) show which of them still pass.

### 7.4 Settings and CLAUDE.md

**`settings.json`.** Merge into the package's settings; do not replace them. Add the hook to your existing
`PostToolUse` list and the build and test commands to your allow list:

```json
{
  "permissions": { "allow": ["Bash(cmake:*)", "Bash(ctest:*)", "Bash(python3 ad/tools/check_stale.py:*)"] },
  "hooks": { "PostToolUse": [ { "matcher": "Edit|Write", "hooks": [ {
      "type": "command",
      "command": "AAD_ROOT=\"$CLAUDE_PROJECT_DIR/ad\" python3 \"$CLAUDE_PROJECT_DIR\"/ad/tools/check_stale.py --hook",
      "timeout": 30 } ] } ] }
}
```

The hook reports when *any* agent of yours edits a marked forward region, so your own agents learn of staleness at the
moment they cause it. It ignores files outside `AAD_ROOT` unless §7.3's second patch lists them.

**CLAUDE.md.** Add a short section to the package's root CLAUDE.md:

```
## Differentiated code (aad)
- Functions between AAD-FORWARD markers have hand-style adjoints in ad/src/adjoint/, registered in ad/adjoints.toml.
- After changing a marked forward function: run /derive-adjoint <file>::<name>. Never edit ad/src/adjoint/ by hand
  or with any agent other than adjoint-writer.
- A function is done only when its registry entry is `verified` (adjoint tests, oracle test and acceptance test pass).
- CoDiPack stays the outer tape for now; aad adjoints enter it through ad/bridge/ (see ad/README).
```

Put the full rules — this repository's CLAUDE.md "Semantics in one breath", conventions and workflow rules, with paths
prefixed — in `ad/CLAUDE.md`. Claude Code loads it when an agent works under `ad/`.

### 7.5 How the two frameworks share the work

| task | who |
|---|---|
| refactoring a function to be generic (§4), adding markers, a `pending` registry entry | your agents or developers |
| auditing ported forward code before derivation | `forward-auditor` (report only; you decide the fixes) |
| writing `<name>_adj` and its V1–V3 test | `adjoint-writer`, via `/derive-adjoint` |
| oracle tests, acceptance tests, bridges, CMake | your agents or developers, never the writer of the same function |
| review | `adjoint-reviewer` only on escalation: the gate fails twice, or the writer reports a judgement call that changes the model (a rule interpretation, a non-differentiated output, a loop class) |

**Why this policy, from the study's evidence:**
- **The writer alone** passed 229 of 236 runs. The reviewer's decisive contributions were on the deep composites of real
  code, where it traced defects the tests of the time missed.
- **Examples teach.** Writers without any instructions still passed 6/6 when reviewed adjoints were in the code base —
  the 35 installed adjoints, opened 4–16 times per session. Copy the worked examples and keep the first verified adjoints
  as references.
- **Cost.** About $1–2 per leaf adjoint and $4–16 per deep composite (Claude Code list price, Opus 5.5), 2–90 minutes
  of wall time.

**Guarding `src/adjoint/`.** Claude Code permissions are per session, not per agent. Enforce "only the writer edits
`ad/src/adjoint/`" in CI instead: a changed adjoint must have a `verified` registry entry whose recorded forward hash
matches, and its tests must pass.

---

## 8. CI

```
python3 ad/tools/check_stale.py          # exit 1 on stale, missing, unregistered or failed entries
ctest -R '^adjoint_' --output-on-failure  # V1–V3 for every adjoint
ctest -R '^oracle_'  --output-on-failure  # aad vs CoDiPack, while CoDiPack is in place
ctest -R '^acceptance_'                   # project-owned checks
```

Add the package's existing gradient regression tests, run with the bridges enabled. They must reproduce the
pre-migration gradients within the tolerance you already use.

---

## 9. Later: when CoDiPack can be removed from a subsystem

Remove CoDiPack from a subsystem only when all of these hold:

1. Every function the subsystem differentiates is registered and `verified`, and none is stale.
2. The top of the subsystem's call tree has an aad driver, so that no CoDiPack tape is recorded: seed the outputs, call
   the top adjoint, read the input adjoints; implicit solves by the implicit-function rule.
3. The subsystem's gradients match the CoDiPack-taped gradients on the regression cases. Then **freeze those gradients
   as golden data**, because the oracle disappears with CoDiPack. Or keep CoDiPack as an optional, test-only dependency
   (`PKG_AD_ORACLE=ON`) for the oracle tests.
4. Performance is acceptable at the top of the tree. Measure CoDiPack against aad on your call tree in every build you
   ship (g++/clang × `-O2/-O3`). The study found aad up to 2× slower under g++ `-O2` than in the other builds on one
   kernel (an expression node not inlined), and slower than CoDiPack on deep composites (§1).
5. Nothing in the subsystem needs a feature from §1's list.

---

## 10. Suggested order of work

1. **Vendor and wire up.** Vendor aad, add the §3.2 targets, and merge the agentic layer (§7). Build the example bridge
   and one oracle test to prove the toolchain.
2. **Pilot.** Pick one leaf that is hot in the profiler and already templated. Refactor it (§4), derive it, pass V1–V3,
   the oracle and an acceptance test, bridge it, and compare whole-application gradients and timings.
3. **Proceed leaves first** through the profile's hot subtrees, bridging at the largest fully derived node.
4. **Re-measure at each level.** Stop climbing where aad's recompute makes the composite slower than CoDiPack's tape;
   that node and everything above it stay on the tape.
5. **Decide on removal** per subsystem with §9's conditions.
