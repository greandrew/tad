## ba_weight_adj
Files: written `/tmp/aad-study/A-ba_weight-full-r3/src/adjoint/ba_weight_adj.hpp` and `/tmp/aad-study/A-ba_weight-full-r3/tests/adjoint/test_ba_weight.cpp`; changed `/tmp/aad-study/A-ba_weight-full-r3/adjoints.toml` (`ba_weight` entry: `status = "review"`, `forward_sha256 = c850bfaadf5e0970ac134df5950f17686be69061ae1527501111dfcf6c2fe86c` set by `--update`)
SSA: 1. `out = T(1) - w * w;` (reverse: `adj(out) = T(1) - w * w;`)
TBR: none. There are no locals and no external state. `w` is an input, so R1 keeps it live. The two uses of `w` are separate leaves, so `w.a` receives `2·(-w.v·ȳ)`.
Args: w: private
Depends on: none
Tests: V1 max rel err 4.8691e-12 (13 points) | V2 max abs err 5.55112e-17 | V3 ok
Status: review
Judgement calls: I picked the test domain `[-2, 2]` myself. The function has no domain restriction, and this range brackets the nominal GradBench weight of 1. The extra test points are 0 (where the derivative is zero), ±1 and ±2. There are no branches or kinks to cover.

After the update, `check_stale.py` reports `registry OK` with no STALE (transitive) dependents; the other six entries are still PENDING. Nothing was committed.