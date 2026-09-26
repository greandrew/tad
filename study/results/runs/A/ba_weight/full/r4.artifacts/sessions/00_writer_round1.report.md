```
## ba_weight_adj
Files: /tmp/aad-study/A-ba_weight-full-r4/src/adjoint/ba_weight_adj.hpp (new),
       /tmp/aad-study/A-ba_weight-full-r4/tests/adjoint/test_ba_weight.cpp (new),
       /tmp/aad-study/A-ba_weight-full-r4/adjoints.toml (ba_weight entry: status pending -> review, forward_sha256 set via --update)
SSA: 1. out = T(1) - w * w
TBR: none (no locals, no external state; the only statement's partial, -2w, reads the input w, which is never assigned under R1)
Args: w: private
Depends on: none
Tests: V1 max rel err 4.8691e-12 (13 points) | V2 max abs err 5.55112e-17 | V3 ok
Status: review
Judgement calls: none
```

Notes:
- The forward is a single polynomial return with no branches, loops, math calls or in-place updates. The literal `S(1)` becomes `T(1)` (R7). The reverse sweep is the same statement text inside `adj(out) = ...`.
- Test domain is w in [-2, 2], since there are no domain constraints or kinks. Besides the 8 random points, the hand-chosen points are w = 0 (where the gradient is zero), w = ±1 (where the value is zero) and the two ends of the domain. They are used for both V1 and V2/V3.
- `python3 tools/check_stale.py` reports `registry OK`, with no STALE (transitive) dependents. The only other lines are the existing PENDING entries: gmm_beta, gmm_loglik, gmm_log_wishart, ba_reproj, ode_rk4_step, llsq_term.
- Nothing was committed, and `verified` / `verified_at` were not set.