## llsq_term_adj
Files: `/tmp/aad-study/A-llsq_term-full-r4/src/adjoint/llsq_term_adj.hpp` (changed: only the `// TBR:` and `// ARGS:` lines; the body is unchanged), `/tmp/aad-study/A-llsq_term-full-r4/adjoints.toml` (entry changed). `/tmp/aad-study/A-llsq_term-full-r4/tests/adjoint/test_llsq_term.cpp` was not changed: it already covers all three sign arms, the grid ends t = ±1, M=4 and M=1, and zero-residual points, and there is no kink in x.
SSA:
1. `b1 = (t > T(0))` (bool, R4)
2. `b2 = (t < T(0))` (bool, R4)
3. `s = b1 ? T(1) : (b2 ? T(-1) : T(0))` (plain T, R7)
4. `r[0] = s; p[0] = T(1)`
5. for j = 0..M-1: `r[j+1] = r[j] - x[j]*p[j]; p[j+1] = p[j]*t` (R5; p is plain T)
6. `out = T(0.5)*r[M]*r[M]`

Reverse: 6, then 5 for j = M-1..0 (the r statement only), then 4 (`adj(r[0]) = s`).
TBR: `// TBR: b1 (stmt 1) forward only; b2 (stmt 2) forward only; s (stmt 3) live; r[j] stored per iteration (R5); p[j] stored per iteration (R5)`. There is no external state and no snapshots. `b1`/`b2` only pick `s` in the forward sweep, so they are no longer called live (reviewer finding 2).
Args: `x: uniform`. One coefficient vector is read by every t_i term of the GradBench sum (forward doc lines 11–12, DESIGN §8). It accumulates thread-privately in the body and the kernel wrapper reduces it. `t` is R7 data and `out` is the scalar return, so neither is listed. `shared = []` (reviewer finding 1).
Depends on: none
Tests: V1 max rel err 7.33081e-11 (worst case, M=4 t=0.35; all 7 specs ≤ 7.4e-11) | V2 max abs err 4.44089e-16 (worst case, M=4 t=-1) | V3 ok (all 7 specs). ctest `adjoint_llsq_term`: Passed.
Status: review
Judgement calls:
- I cleared `reviewer_notes` (it held the previous REJECT text) along with setting `status = "review"`, so the entry doesn't carry an outdated verdict. The main agent writes that field on the next verdict. `verified_at` is still empty.
- Registry: `check_stale.py --update llsq_term` left the hash as it was (c799aa45…, the forward is unchanged). A plain `check_stale.py` run reports `registry OK` with exit 0, and there are no STALE (transitive) dependents. The only PENDING entries are unrelated: gmm_beta, gmm_loglik, gmm_log_wishart, ba_reproj, ba_weight, ode_rk4_step.
- Not committed.