## ba_weight_adj
Files: written `/tmp/aad-study/A-ba_weight-full-r0/src/adjoint/ba_weight_adj.hpp` and `/tmp/aad-study/A-ba_weight-full-r0/tests/adjoint/test_ba_weight.cpp`; changed `/tmp/aad-study/A-ba_weight-full-r0/adjoints.toml` (the `ba_weight` entry: `status = "review"`, forward hash recorded with `--update`)
SSA: 1. `out = T(1) - w * w;`
TBR: none. There is one statement, and its partial `-2w` needs only the input `w`, which is never assigned (R1). There are no locals, no external state, no loops and no branches.
Args: w: private (each observation has its own weight, owned by its thread)
Depends on: none
Tests: V1 max rel err 4.8691e-12 (11 points) | V2 max abs err 5.55112e-17 | V3 ok
Status: review
Judgement calls: none. The function has no kinks or domain limits. The test uses w in [-2, 2] plus extra points w = 0 (where the derivative is zero), w = 1 (GradBench's usual weight) and w = -1.5. There are no index parameters, so no aliasing case is needed.

After the update, `python3 tools/check_stale.py` prints `registry OK` and exits 0. It reports no `STALE (transitive)` dependents. The only other lines are `PENDING:` for gmm_beta, gmm_loglik, gmm_log_wishart, ba_reproj, ode_rk4_step and llsq_term, which is expected. Nothing was committed.