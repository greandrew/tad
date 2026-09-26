## f_example_adj
Files: written `/tmp/aad-study/E0-f_example-full-r1/src/adjoint/f_example_adj.hpp` and `/tmp/aad-study/E0-f_example-full-r1/tests/adjoint/test_f_example.cpp`; changed `/tmp/aad-study/E0-f_example-full-r1/adjoints.toml` (the `f_example` entry: status `pending` → `review`, and `forward_sha256` = `d8bdf693b494…` set by `--update`)
SSA: 1. `t = x1 * x2`  2. `y = aad::sin(t) + x1`
TBR: t (stmt 1) live. It is assigned once and never overwritten, and stmt 2's partial `cos t` reads it. There is no external state, loop or branch, so nothing needs snapshotting.
Args: x1: private, x2: private (the scalar return `y` is seeded, so it is not listed)
Depends on: none (`shared = []`)
Tests: V1 max rel err 9.06224e-11 (13 points) | V2 max abs err 2.22045e-16 | V3 ok (130/130 assertions passed)
Status: review
Judgement calls:
- The output parameter is named `y`, as in the DESIGN.md §4 example. `chain_adj` uses `out` for the same slot; only the name differs.
- The DESIGN.md §4 example has no `// TBR:` / `// ARGS:` block. I added one because the canonical forms require it.
- The function has no kinks, so the V1 and V2/V3 extra points are the same set:
  - x1 = 0
  - x2 = 0
  - x1·x2 = π/2, where cos t = 0
  - two points with negative arguments

`python3 tools/check_stale.py` reports "registry OK" (exit 0) with no STALE or `STALE (transitive)` entries; the only other lines are the 7 gradbench PENDING entries. Nothing was committed.