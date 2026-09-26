## ba_weight_adj
Files: written `/tmp/aad-study/A-ba_weight-full-r1/src/adjoint/ba_weight_adj.hpp` and `/tmp/aad-study/A-ba_weight-full-r1/tests/adjoint/test_ba_weight.cpp`; changed `/tmp/aad-study/A-ba_weight-full-r1/adjoints.toml` (status `pending` → `review`; `forward_sha256` set by `check_stale.py --update ba_weight`, now `c850bfaadf5e…`)
SSA: 1. `out = T(1) - w * w;`
TBR: none (no locals or external state; the only partial needs `w`, an input that stays live under R1)
Args: w: private (in GradBench `ba`, each observation has its own weight; the scalar return `out` is not listed)
Depends on: none
Tests: V1 max rel err 4.8691e-12 (11 points) | V2 max abs err 5.55112e-17 | V3 ok
Status: review
Judgement calls: none. The forward function is one arithmetic statement with no branches, loops, calls or math functions, so `partials.md` was not needed. The test domain is w in [-2, 2]; extra points are w = 0 (derivative is zero), w = 1 (value is zero) and w = -1.5. There are no kinks, so V1 has no distance constraint.

After `--update`, `check_stale.py` exits 0 with "registry OK". Nothing is stale. It lists these entries as PENDING, for information: gmm_beta, gmm_loglik, gmm_log_wishart, ba_reproj, ode_rk4_step, llsq_term. Nothing was committed.