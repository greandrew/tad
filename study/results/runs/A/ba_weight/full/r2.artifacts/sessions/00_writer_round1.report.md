## ba_weight_adj
Files: written `/tmp/aad-study/A-ba_weight-full-r2/src/adjoint/ba_weight_adj.hpp` and `/tmp/aad-study/A-ba_weight-full-r2/tests/adjoint/test_ba_weight.cpp`; changed `/tmp/aad-study/A-ba_weight-full-r2/adjoints.toml` (`ba_weight` entry: status `pending` → `review`; hash `c850bfaadf5e…` recorded by `check_stale.py --update ba_weight`)
SSA: 1. `out = T(1) - w * w;`
TBR: none. There are no locals and no external state. `w` is an input (R1), so it stays live. `w * w` has the same leaf on the RHS twice, which gives `2w·ȳ` in total. That is not an R2 alias, because the LHS is `out`.
Args: w: private (one observation's own weight, its SoA element; `out` is the scalar return output, so it is not listed)
Depends on: none
Tests: V1 max rel err 4.8691e-12 (12 points) | V2 max abs err 5.55112e-17 | V3 ok. All 3 test cases passed (84 of 84 assertions). `check_stale.py` says `registry OK`. There are no STALE (transitive) dependents; it only lists the other gradbench functions as `PENDING:`.
Status: review
Judgement calls: none. There are no branches, loops, calls, or in-place updates. The test domain is [-2, 2] with no kinks. The extra V1/V2/V3 points are w = 0, 1, -1 and 1.9.

Nothing was committed.