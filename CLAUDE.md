# AAD — tapeless adjoint AD library (C++20 / CUDA 13)

Read `DESIGN.md` before changing anything under `include/`, `src/`, or `tests/`. It is normative.

## What this repo is
- `include/aad/`: the number type `ad<T>`, assignment proxies `ref<T,Mode>` (`ad.hpp`), expression nodes (`expr.hpp`, operators in `ops.hpp`), math library (`math.hpp`).
- `src/forward/`: forward functions, generic in scalar type, each wrapped in `// AAD-FORWARD-BEGIN <name>` … `END` markers.
- `src/adjoint/`: hand-written adjoints `<name>_adj`. Never edit these by hand outside the `derive-adjoint` workflow.
- `adjoints.toml`: registry mapping every forward function to its adjoint, test, and forward-source hash.
- `.claude/`: agents (`adjoint-writer`, `adjoint-reviewer`, `documentation-engineer`), skills (`aad-semantics`, `derive-adjoint`, `verify-adjoint`, `adjoint-registry`, `doxygen-author`).
- `third_party/gradbench`: GradBench submodule (pinned, study/PROTOCOL.md §11); our tool's source is `bench/gradbench/aad/`,
  copied in by `bench/gradbench/sync.sh`. Its `tools/`, `python/.../tools/`, `cpp/gradbench/evals/`, `cpp/adbench/` are other
  tools' derivatives: never read them (study deny list).
- `docs/Doxyfile.in`: Doxygen template for the `docs` target (`include/`, `src/forward/`, DESIGN.md as main page).

## Semantics in one breath
`y = e` assigns value right-to-left and leaves `y.a` alone. `adj(y) = e` reads `y.a`, zeros it,
and pushes `∂e/∂x_i · ȳ` into each leaf's `.a` left-to-right; it leaves `y.v` alone. Adjoint bodies are
SSA, alias-free, never copy an `ad<T>` object (value copies are `+x`, R8), contain no device
primitives (shared leaves go through `aad::shared`, R9), and the reverse sweep is the forward sweep
mirrored per the canonical forms (DESIGN.md §3–§5, `.claude/skills/aad-semantics`).

## Build and test
- Configure: `cmake -S . -B build -DCMAKE_BUILD_TYPE=Release` (add `-DAAD_CUDA=ON -DCMAKE_CUDA_COMPILER=/usr/local/cuda-13.0/bin/nvcc` for the device tests; a second tree with `-DAAD_CUDA_FMAD=OFF` is the bitwise configuration)
- Build: `cmake --build build -j`
- All tests: `ctest --test-dir build --output-on-failure`
- One adjoint: `ctest --test-dir build -R adjoint_<name>`
- Device tests (both CUDA trees): `ctest --test-dir <tree> -R cuda_ -V`
- Forward overhead bench (Gate 2 ratio): `ctest --test-dir build -R bench_forward -V`
- Derivative cost bench (plain / dual / f_adj, CoDiPack columns with `-DAAD_CODIPACK_DIR=<codipack include>`):
  `ctest --test-dir build -R bench_adjoint -V`
- Registry check: `python3 tools/check_stale.py`
- API docs: `cmake --build build --target docs` → `build/docs/html/index.html`, warnings in `build/doxygen-warnings.txt` (target exists only if CMake found Doxygen)

## Conventions
- C++20, `-Wall -Wextra -Werror`, headers only under `include/`, `AAD_HD` on every function except
  host-only ones (`AAD_HOST`, DESIGN.md R5).
- No allocation, virtuals, exceptions, `thread_local`, or globals in `include/` or `src/`; the one
  exception is a host-only adjoint's `std::deque` loop storage (R5).
- Math via `aad::sin(...)` etc., never bare `std::` in forward or adjoint functions.
- Tests use doctest (`tests/doctest.h`), one executable per adjoint, registered with ctest as `adjoint_<name>`.
- Commits: `feat(core)`, `feat(math)`, `adj(<name>)`, `test(<name>)`, `fix`, `docs`, `agents`.

## Workflow rules
- Any new or changed forward function → run `/derive-adjoint <path>::<name>`; never hand-edit `src/adjoint/`.
- Registry states: writer leaves an entry at `review`; hand the reviewer only `<file>::<name>`;
  on APPROVE the main agent sets `verified` + `verified_at` + `reviewer_notes`, on REJECT `failed`.
  An adjoint is done only at `verified`.
- `tools/check_stale.py` runs as a hook after edits; if it reports stale adjoints, re-derive them before continuing other work.
- When DESIGN.md changes, update `.claude/skills/aad-semantics` in the same change.
- Doxygen follows `.claude/skills/doxygen-author`: `///` blocks, a bare `/// @file` per header, forward-function
  docs above `// AAD-FORWARD-BEGIN` (never inside — it changes the hash), nothing in `src/adjoint/`.
