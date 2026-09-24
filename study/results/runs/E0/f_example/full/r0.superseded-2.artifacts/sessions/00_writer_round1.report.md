Registry is clean (no STALE, no transitive dependents — `f_example` has no dependents), the entry is at `review` with the hash recorded. Nothing was committed.

## f_example_adj
Files:
- written `/tmp/aad-study/E0-f_example-full-r0/src/adjoint/f_example_adj.hpp`
- written `/tmp/aad-study/E0-f_example-full-r0/tests/adjoint/test_f_example.cpp`
- changed `/tmp/aad-study/E0-f_example-full-r0/adjoints.toml` (f_example: `status = "review"`, `forward_sha256 = d8bdf693…ad67` via `check_stale.py --update`)

SSA:
1. `aad::ad<T> t = x1 * x2;`
2. `out = aad::sin(t) + x1;`

Reverse sweep is the exact mirror: `adj(out) = aad::sin(t) + x1;` then `adj(t) = x1 * x2;`.

TBR: `t (stmt 1) live` — assigned once, never modified, so `cos(t)` in the partial of stmt 2 is evaluated at the correct value; stmt 1's partials need only the inputs `x1`, `x2` (never assigned, R1). No external state, no loops, no snapshots.

Args: x1: private, x2: private

Depends on: none (no composite calls; `shared = []`)

Tests: V1 max rel err 8.63648e-11 (12 points) | V2 max abs err 5.55112e-17 | V3 ok — `ctest -R adjoint_f_example`: 3/3 test cases passed. `python3 tools/check_stale.py`: registry OK, no STALE (transitive) dependents.

Status: review

Judgement calls: none. The function is smooth with no domain constraints, so the test domain is `[-2, 2]^2` with hand points at `(0, 0)`, the `sin` extremum `x1·x2 = π/2` (where `∂/∂x2 = 0`), and two mixed-sign points; no kink-distance constraint applies. I reconfigured the existing `build` tree once (`cmake -S . -B build`) so the test glob picked up the new file — no CMake files were changed.