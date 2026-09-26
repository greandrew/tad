## llsq_term_adj
Files: `/tmp/aad-study/A-llsq_term-full-r4/src/adjoint/llsq_term_adj.hpp` (rewritten); `/tmp/aad-study/A-llsq_term-full-r4/adjoints.toml` (status changed from `failed` to `review`, and `--update` run, which left the hash at `c799aa45…` because the forward function did not change). `/tmp/aad-study/A-llsq_term-full-r4/tests/adjoint/test_llsq_term.cpp` is unchanged: as the reviewer said, its specs already cover the peeled form, including M=1.
SSA:
1. `const bool b1 = (t > T(0));`
2. `const bool b2 = (t < T(0));`
3. `T s` = `T(1)` / `T(-1)` / `T(0)`, chosen by b1, b2 (plain T, R7)
4. `p[0] = T(1);` (plain T)
5. `r[0] = s - x[0] * p[0];` (first iteration peeled, so `r` never holds the constant `s`)
6. for j = 1..M-1: (6a) `p[j] = p[j - 1] * t;` (plain T), (6b) `r[j] = r[j - 1] - x[j] * p[j];`
7. `out = T(0.5) * r[M - 1] * r[M - 1];`

Reverse sweep: first `adj(out)`, then `adj(r[j])` for j = M-1 down to 1, then `adj(r[0]) = s - x[0] * p[0];`. The plain statements (b1, b2, s, p) have no adjoints, so they have no mirror.
TBR: `b1 (stmt 1) forward only; b2 (stmt 2) forward only; s (stmt 3) live; p[j] stored per iteration (R5); r[j] stored per iteration (R5)`. There is no external state and nothing needs a snapshot. `r` and `p` are now size M (previously M+1).
Args: x: uniform (`t` is R7 data; `out` is the seeded scalar return output and is not listed)
Depends on: none
Tests: V1 max rel err 7.33e-11 (worst case M=4 t=0.35; all 7 specs pass) | V2 max abs err 4.44e-16 (worst case M=4 t=-1) | V3 ok (all 7 specs)
Status: review
Judgement calls:
- I shrank `p` to M elements and compute `p[j]` at the top of iteration j. The forward function computes it at the bottom of the iteration, and its last power t^M is never used. Only the order of plain-T statements changes; no differentiated statement moves.
- I left `reviewer_notes` holding the previous REJECT text, because that field belongs to the main agent. It may want to clear it now that the entry is back at `review`.
- `check_stale.py` exits 0 ("registry OK"). It reports no STALE (transitive) dependents, only the existing PENDING entries: gmm_beta, gmm_loglik, gmm_log_wishart, ba_reproj, ba_weight, ode_rk4_step.

Nothing was committed.