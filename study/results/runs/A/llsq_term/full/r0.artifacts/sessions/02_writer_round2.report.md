I re-derived `llsq_term_adj` to fix both reviewer findings, and the entry is back at `status = "review"`. V1, V2 and V3 all pass, and nothing was committed.

## llsq_term_adj
Files: `/tmp/aad-study/A-llsq_term-full-r0/src/adjoint/llsq_term_adj.hpp` (rewritten), `/tmp/aad-study/A-llsq_term-full-r0/adjoints.toml` (`status` changed from `failed` to `review`, hash refreshed with `--update llsq_term`). `/tmp/aad-study/A-llsq_term-full-r0/tests/adjoint/test_llsq_term.cpp` is unchanged: it already covers M = 5 and M = 1 (where only the peeled first step runs) and t < 0, t = 0, t > 0 and t = ±1.
SSA:
1. `b1 = (t > T(0))` (bool)
2. `b2 = (t < T(0))` (bool)
3. `s = b1 ? T(1) : b2 ? T(-1) : T(0)` (plain T, R4 arms)
4. `p[0] = T(1)`; `p[j] = p[j-1]*t` for j = 1..M-1 (plain T, R5/R7)
5. `r[0] = s - x[0]*p[0]` (first iteration peeled out of the loop)
6. `r[j] = r[j-1] - x[j]*p[j]` for j = 1..M-1
7. `out = T(0.5)*r[M-1]*r[M-1]`

The reverse sweep is 7, then 6 run backwards over j = M-1..1, then 5.
TBR: `// TBR: s (stmt 3) plain T, live; p[j] plain T stored per iteration (R5, R7); r[j] stored per iteration (R5)`. `b1` and `b2` are no longer listed because no reverse statement reads them (finding 2).
Args: x: uniform (`// ARGS: x uniform`). t is R7 data; out is the return output, so it is not listed.
Depends on: none
Tests: V1 max rel err 6.05e-11 (worst case M=5, t=-1) | V2 max abs err 8.88e-16 (M=5, t=±1) | V3 ok (all 8 cases)
Status: review
Judgement calls:
- **Array sizes:** I shortened `p` to `p[M]`, which the reviewer allowed. The forward's final `p = p*t` computes t^M, which nothing uses, so it is not stored. `r` is now `r[M]`. The peeled form needs M ≥ 1, and the forward already requires that because `x[M]` is ill-formed for M = 0.
- **Sweep layout:** `p` is filled in its own plain-`T` loop ahead of the `r` chain, so the reverse loop mirrors the `r` loop line for line. Plain-`T` statements have no adjoint and are not mirrored.
- **Branch style:** I kept the sign branch as `if (b1) … else if (b2) … else …`. It sets a plain `T` only, so it has no reverse mirror. The reviewer found no problem with this in the previous round.
- **Old reviewer note:** I left `reviewer_notes` holding the previous REJECT text, because that field belongs to the main agent.
- **Registry check:** `python3 tools/check_stale.py` gives "registry OK", exit 0, and no `STALE (transitive)` dependents. It lists 6 other functions as PENDING, which is informational only.