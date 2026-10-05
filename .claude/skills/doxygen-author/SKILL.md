---
name: doxygen-author
description: Author or review Doxygen comments for the aad library's own C++ — ad<T>, ref<T,Mode>, adj(), dual<T>, expression nodes, aad:: math, aad::shared, and the forward functions in src/forward/. Use when adding or changing a public declaration under include/aad/ or src/forward/, when asked to document, comment or explain an API in the source, or to fix Doxygen warnings. Documents contracts (value/adjoint effects, aliasing, domain, host/device) without changing code. Not for src/adjoint/ (derive-adjoint owns those files), tests, doctest.h, or generated output.
---

# Doxygen author

## Purpose

Document observable contracts accurately without changing executable behaviour — and without
changing a forward function's registry hash.

## Before writing

- Read `DESIGN.md` (normative) and load `aad-semantics`. A comment that disagrees with DESIGN.md
  is a bug in the comment; if DESIGN.md looks wrong, stop and report it, do not "fix" it in prose.
- Read the declaration, its definition, its call sites, and the tests that exercise it
  (`tests/test_core.cpp`, `tests/test_math.cpp`, `tests/adjoint/test_<name>.cpp`, `tests/cuda/`).
  Claims must be backed by one of DESIGN.md, the implementation, or a test.

## Where comments may go

| Path | Rule |
|---|---|
| `include/aad/*.hpp` | Document every public type, function, concept and operator family. |
| `src/forward/*.hpp` | Doc block goes **above** `// AAD-FORWARD-BEGIN <name>`, never inside the marked region. |
| `src/adjoint/*.hpp` | **Do not edit.** Adjoints change only through `/derive-adjoint`. Report gaps instead. |
| `tests/`, `bench/`, `tests/doctest.h`, `build*/` | Out of scope. |

The marked region is what `tools/check_stale.py` hashes. Any character added between the BEGIN
and END markers — including a comment — marks the adjoint stale and forces a re-derivation.
Doxygen attaches a `///` block that sits directly above the BEGIN marker line to the function
below it (the intervening `//` marker is an ordinary comment). After editing a forward file, run
`python3 tools/check_stale.py`; it must report nothing that was not already reported before.

## Style

- `///` line comments with `@` commands, matching the repo's `//` density. No `/** */` banners.
- The first sentence is the brief; stop it with a full stop. Detail follows after a `///` blank line.
- Every header needs a file block, because the forward functions live in the global namespace and
  Doxygen silently drops global functions whose file is undocumented (no output, no warning).
  Replace the first-line `// path — purpose` header with a bare `@file` (no filename argument — a
  misspelt one silently suppresses every warning for that file):
  ```cpp
  #pragma once
  /// @file
  /// @brief exp/log/sqrt chain (Session 2 test function). Registry hashes the marked region only.

  #include <aad/aad.hpp>
  ```
  Leave a blank line after it: consecutive `///` lines merge, so a file block that runs into a
  declaration's block becomes one comment.
- Document `namespace aad` once, in `include/aad/aad.hpp`.
- Explain the contract and the why, not the name: "`y.a` is read, zeroed, and pushed into the
  leaves" beats "assigns the adjoint".
- Point to the normative section instead of restating it: `@see DESIGN.md §3`. Restate only what a
  caller needs at the declaration.
- Maths in `@f$ … @f$` (MathJax is on; no LaTeX install needed). Plain Unicode (`∂`, `ȳ`) is fine
  in prose, as elsewhere in the repo.
- Macro-generated families (`AAD_BINARY_EXPR`, `AAD_UNARY_EXPR`, `AAD_SCALAR_UNARY`, …): Doxygen
  does not expand them. Document the family once in a comment on the macro or in a `@name`
  group next to the invocations. Do not restructure the macros to please Doxygen.

## What to document (as relevant)

1. `@tparam` for every template parameter, `@param` for every argument, using the exact names;
   `@param[in,out]` for in-out references (DESIGN.md §4). `@return` for non-void results.
   No `@throws` — the library has no exceptions; state preconditions with `@pre` and note that
   they are `AAD_ASSERT`-checked on host only when that is true.
2. **Value/adjoint effects.** Which of `.v` and `.a` are read and written; whether adjoints
   accumulate (`+=`) or are replaced; what is zeroed. This is the contract most easily misstated —
   check it against §3 and the implementation line by line.
3. **Aliasing and lifetimes.** Expression nodes hold references to `ad<T>` leaves: say what must
   outlive what, and which expressions are unnameable by design (§6).
4. **Host/device.** Everything is `AAD_HD`; say so only where behaviour differs under
   `__CUDA_ARCH__` (e.g. `aad::shared` accumulates with `atomicAdd` on device, R9; §8 math
   precision differences).
5. **Domain and kinks** for math functions and forward functions: the valid input domain, points
   where the partial is undefined or chosen by convention (`abs` at 0, `min`/`max` ties). Take
   these from `aad-semantics/references/partials.md` and the forward source comments.
6. **Forward functions:** what it computes (with a formula when short), argument roles and
   domains, units if any, and that the adjoint is `<name>_adj` with signature per DESIGN.md §4.
   Do not describe the adjoint's internals.

## Decision rules

- Avoid promises stronger than DESIGN.md, the implementation and the tests support. "Bitwise
  identical on device" holds only where §9 says it does.
- Do not document v0.x-deferred features (aggregate/struct state through composite calls, …) as available.
  A host-only (`AAD_HOST`) forward says so in its block: it never runs on device.
- Architectural rationale belongs in `DESIGN.md` / `docs/decisions.md`, not in long comments.
- Never change executable code to accommodate prose. If a signature change would make the
  documentation clearer, report it instead.

## Quality gates

- `cmake --build build --target docs` runs; `build/doxygen-warnings.txt` has no warnings for the
  declarations you touched. (The target exists only if CMake found Doxygen at configure time.)
  `expr.hpp` "Found ';' while parsing initializer list" is Doxygen 1.9 misparsing the node
  constructors, not a documentation defect; leave it. `DESIGN.md:33` "link request to 'operator='"
  (DESIGN.md is the main page) clears once `ad<T>::operator=` is documented.
- `python3 tools/check_stale.py` reports no new stale entries.
- `cmake --build build -j && ctest --test-dir build` still passes (comments only — this should be
  trivially true; if it is not, something other than a comment changed).
- Every `@param`/`@tparam` name matches the signature; every behavioural claim has a source.

## Deliverables

- Focused source documentation.
- Verification performed (docs target, check_stale, tests) and the warning count before/after
  for the touched files.
- Unresolved contract questions, and any DESIGN.md or adjoint-file gaps found (reported, not fixed).
