The on-disk registry change is the hash written by `--update` (expected). `check_stale.py` reports `registry OK` — no STALE (transitive) dependents, nothing depends on `f_example`.

## f_example_adj
Files:
- written `/tmp/aad-study/E0-f_example-full-r0/src/adjoint/f_example_adj.hpp`
- written `/tmp/aad-study/E0-f_example-full-r0/tests/adjoint/test_f_example.cpp`
- changed `/tmp/aad-study/E0-f_example-full-r0/adjoints.toml` (entry `f_example`: `status = "review"`, `forward_sha256 = d8bdf693b494811c7d758f62398f00f1e851371a02e94904ed81fcd593c8ad67` via `--update`)

SSA:
1. `t = x1 * x2`
2. `y = aad::sin(t) + x1`

TBR: `t (stmt 1) live` — stmt 2's partial (`cos t`, partials.md, no branch/tie convention) reads the SSA local `t`, which is unmodified at its reverse position; stmt 1's partials read only the inputs `x1`, `x2` (never assigned, R1). No external state, loops, branches, or snapshots. Registry hash of the forward marked region recorded.

Args: x1: private, x2: private

Depends on: none (no calls to registered functions; `shared = []`)

Tests: V1 max rel err 8.63648e-11 (12 points: 8 seeded random in [-2,2]^2 plus hand points at the origin, at x1*x2 = pi/2 where cos vanishes, at x1 = 0 with x2 = 1.5, and a mixed-sign product) | V2 max abs err 5.55112e-17 | V3 ok. Full ctest `adjoint_f_example`: 3/3 test cases passed. `python3 tools/check_stale.py`: registry OK, no stale dependents.

Status: review

Judgement calls: none. The body is the DESIGN.md §4 worked example verbatim, with the normative `// TBR:` / `// ARGS:` block and `aad::ad<T>` qualification matching the other adjoints in `src/adjoint/`. Not committed; `verified` not set.