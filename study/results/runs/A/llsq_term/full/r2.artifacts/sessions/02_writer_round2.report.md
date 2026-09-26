## llsq_term_adj
Files: rewrote `/tmp/aad-study/A-llsq_term-full-r2/src/adjoint/llsq_term_adj.hpp`. Changed `/tmp/aad-study/A-llsq_term-full-r2/adjoints.toml` (status `failed` → `review`, hash recorded with `--update`). Left `/tmp/aad-study/A-llsq_term-full-r2/tests/adjoint/test_llsq_term.cpp` unchanged because the adjoint signature did not change.
SSA:
1. `const bool b1 = (t > T(0));`
2. `const bool b2 = (t < T(0));`
3. `T s;` set to `T(1)` if b1, else `T(-1)` if b2, else `T(0)` (plain T)
4. `p[0] = T(1);` (plain T)
5. `r[0] = s - x[0] * p[0];` (first iteration peeled, finding 1)
6. for j = 1..M-1: 6a `p[j] = p[j - 1] * t;` (plain T), 6b `r[j] = r[j - 1] - x[j] * p[j];`
7. `out = T(0.5) * r[M - 1] * r[M - 1];`

Reverse sweep: `adj(out)` (7); then `adj(r[j])` (6b) for j = M-1 … 1; then `adj(r[0]) = s - x[0] * p[0];` (5).
TBR: `b1, b2 (stmts 1-2) forward only (R4, no ad statement in the arms); s (stmt 3) plain T constant; p[j] plain T stored per iteration (R5); r[j] stored per iteration (R5)`. This is the wording the reviewer suggested (finding 2), with "1-2" written in ASCII.
Args: x: uniform
Depends on: none
Tests: V1 max rel err 4.39557e-11 (worst case t=-1; the others are 2.7e-11, 3.6e-11, 2.3e-12, 2.2e-11) | V2 max abs err 1.77636e-15 (t=-1; the others ≤ 2.2e-16) | V3 ok in all 5 t cases. doctest: 880 of 880 assertions passed. `check_stale.py` reports "registry OK" with no STALE (transitive) entries (only PENDING: gmm_beta, gmm_loglik, gmm_log_wishart, ba_reproj, ba_weight, ode_rk4_step).
Status: review
Judgement calls:
- `p` is now `T p[M]`, not `p[M+1]`. The forward's last `p = p * t` produces t^M, which nothing reads. It is plain T, so dropping it has no effect on the derivative. `p[j]` is computed in the same loop as `r[j]`, just before the statement that reads it.
- `reviewer_notes` still holds the old REJECT text. The registry skill says the main agent sets that field when the reviewer gives a verdict, so I did not edit it.
- The `s` branch still records `b2` without a condition and assigns `s` in three arms (`else { s = T(0); }`), not the forward's "start at `S(0)`, then overwrite". This way `s` is assigned exactly once on every path. The reviewer did not object to this in the previous round.