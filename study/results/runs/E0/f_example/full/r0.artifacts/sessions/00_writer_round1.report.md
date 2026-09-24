The disk change is just `--update` writing the hash I asked for; the registry is clean with no stale or transitive-stale entries. Nothing was committed.

## f_example_adj
Files: written `/tmp/aad-study/E0-f_example-full-r0/src/adjoint/f_example_adj.hpp`, `/tmp/aad-study/E0-f_example-full-r0/tests/adjoint/test_f_example.cpp`; changed `/tmp/aad-study/E0-f_example-full-r0/adjoints.toml` (f_example: `status = "review"`, `forward_sha256 = d8bdf693b494…` via `check_stale.py --update`)
SSA: 1. `t = x1 * x2`  2. `out = aad::sin(t) + x1`
TBR: `t` (stmt 1) live — single-assigned local, unmodified at its reverse position; no external state, loops or branches. Reverse sweep: `adj(out) = aad::sin(t) + x1; adj(t) = x1 * x2;` (exact mirror, `sin` partial `cos u` per partials.md, no branch/tie convention)
Args: x1: private, x2: private
Depends on: none (`shared = []`)
Tests: V1 max rel err 8.63648e-11 (12 points) | V2 max abs err 5.55112e-17 | V3 ok — `ctest -R adjoint_f_example`: 3/3 doctest cases passed; `tools/check_stale.py`: registry OK, no STALE (transitive) dependents
Status: review
Judgement calls: none. Test domain `[-2,2]^2` (function is smooth everywhere, no constraints); extra points cover the origin, `x1 = 0`, `x1*x2 = pi/2` (vanishing `cos t`), and a mixed-sign point in both the V1 and V2/V3 lists.