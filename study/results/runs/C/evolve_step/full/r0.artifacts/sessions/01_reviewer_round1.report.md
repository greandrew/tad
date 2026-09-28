## Review: evolve_step_adj — APPROVE

**Independent SSA/TBR agree:** yes. My SSA matches the writer's. It has `g0` and `dt`. The recorded bools are `b0` (reuse), `b1` (finite r) and `bA` (badfunc at the start). The attempt loop is host-only with `std::deque` storage for `hs`, `hc`, `gs`, `y1`, `d1`, `tn`, `e` and `hn`. The per-iteration recorded bools are `fs`, `good`, `rej` and `retry`, and `n` is recorded. `y`, `dydt_out`, `t` and `out` are each written once at the exit that selects them. Nothing is overwritten, so no R6 snapshots are needed. All arguments are private and `shared = []`, which is correct for a host-only function. `eps_rel`, `h_next` and `status` are R7. The body uses only `+`/`-` on differentiated values, and `abs` appears only on plain controller values, so no partials.md kink applies. The signature matches DESIGN.md §4 in order and types.

**Rules:** R1 ok · R2 ok · R3 ok · R4 ok · R5 ok (host-only) · R6 n/a · R7 ok · R8 ok · R9 ok

- **R1:** `r` and `k1` are assigned only when `b0` is true. They are read only behind short-circuits on `b0` or `b1`. Loop slots that are emplaced but never assigned are never read.
- **R3:** the reverse sweep mirrors the forward text exactly. It reverses the `bA` arms, the `good[n-1]` arms and the exits. The loop runs `n-1 … 0` with no exit test. `rkf45_step_adj` sits at the mirrored position and is followed by the `hc` mirror, then come the `gs[0]` mirror, `hydro_rhs_adj` (or the copy of `k1`), `dt` and `g0`.
- **R7:** `hs[i+1] = T(hn[i])` is the counterpart of the forward's `S(hn)`. Its mirror uses `adj(y) = T` (`ad.hpp:65`), which consumes the seed and passes nothing on.
- **R8:** every grep hit is a plain `T`/`int` or a value copy from a plain-`T` array.
- **R9:** no atomics, `__shfl`, `__sync` or `#if` tokens, and no `aad::shared`.

**Tests (run by me, `ctest -R adjoint_evolve_step`):** passed, 23528 of 23528 assertions, 14 cases (7 paths × dir ±1).
- **V1:** max relative error 3.3e-9 (Fo final start). The badfunc-start case has error 0.
- **V2:** max absolute error 8.9e-15 (PPv final reuse out), condition factor 1.
- **V3:** ok for all 14 cases.
- `check_stale.py` reports the registry as OK.
- The test includes the shared `verify.hpp` and sets no tolerance of its own. The input domains keep far from the clip kink: 2e26 vs 2e25 unclipped, and 1.4e25 vs 2e25 final. Both margins are much larger than 10·h_FD (about 1.5e23).
- Paths covered: reuse 0 and 1, unclipped and final steps, retry (V2/V3 only), GSL failure, and badfunc at the start. Keeping retries out of V1 is justified because the retried step is deliberately not differentiated. No index parameters exist, so no aliasing case is needed.

**Findings:**
1. `src/adjoint/evolve_step_adj.hpp:42`, TBR format (not a rejection): the `// TBR:` line has prose beyond the `;`-separated items. Examples are "values recomputed identically by hydro_rhs_adj, k1[j] adjoint collected from every attempt before hydro_rhs_adj or its copy consumes it", "recomputed identically by rkf45_step_adj" and "rewritten identically by rkf45_step_adj". **Fix:** shorten each item to the canonical form, e.g. `r, k1[j] (stmt 5) live; …; hs[i], hc[i], gs[i + 1], y1[i][j], d1[i][j], tn[i] stored per iteration (R5); e[i][j], hn[i] plain-T per-iteration storage (R7); …`, and move the explanations into the file header comment. The ARGS line is correct.
2. Coverage notes (no fix needed):
   - The badfunc exit inside the loop is not tested. `dydt_out` is NaN on that path, so there is nothing to compare, and its differentiated statements are the same as the tested badfunc-start arm.
   - The `dt < 0 && hs < dt` clip arm cannot be reached under the documented precondition `h > 0`.
   - I did not check myself that the retry hand points really take n ≥ 2 (that would need a probe outside the test). The retry case passes V2 and V3.

**Summary for reviewer_notes:** Independent SSA/TBR agree; R1–R5, R7–R9 ok (R6 n/a); the host-only attempt loop (deque storage, recorded n, fs/good/rej/retry) mirrors the forward's reject/retry/failure/badfunc exits, and retried steps are T(hn) constants. V1/V2/V3 pass across 14 cases (reuse 0/1, clipped and unclipped, retry, failure, badfunc start, dir ±1). Format finding: the TBR line carries prose beyond its items.