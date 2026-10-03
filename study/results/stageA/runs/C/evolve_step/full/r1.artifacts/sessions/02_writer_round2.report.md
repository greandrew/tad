## evolve_step_adj

The adjoint is re-derived and fixes the reviewer's R1 finding. V1, V2 and V3 pass on all 8 cases, and the registry entry is back at `status = "review"`.

Files: changed `/tmp/aad-study/C-evolve_step-full-r1/src/adjoint/evolve_step_adj.hpp` and `/tmp/aad-study/C-evolve_step-full-r1/tests/adjoint/test_evolve_step.cpp`; updated `/tmp/aad-study/C-evolve_step-full-r1/adjoints.toml` (`failed` → `review`, `reviewer_notes` cleared, hash refreshed with `--update`; it is unchanged, `4b0ef4ce3a1b…`, because the forward did not change).

SSA:
1–3 `ok`, `failure`, `badfunc` are constexpr R7 constants.
4 `g0 = +rho_guess`
5 `dt = t1 - t0`
6 `y0_v[k] = y0[k].v` (R7 value view)
7 `const b_rhs = (reuse == 0)`
8 if `b_rhs`: `r = hydro_rhs(t0.v, y0_v, Mtot.v, g0.v, dir, phase, k1r_v)` and `k1[k] = k1r_v[k]`; otherwise `k1[k] = +dydt_in[k]`
9 `const b_rf = (b_rhs && finite(r.v))`
10 if `b_rf`: `g1 = +r`, otherwise `g1 = +g0`
11 `const b_bad0 = (b_rhs && !(finite(r.v) && finite(k1[0].v) && finite(k1[1].v) && (dir > 0 || finite(k1[2].v))))`
12 if `!b_bad0`: `k1_v[k] = k1[k].v`, `hs[0] = +h`, `gl[0] = +g1`, then the host-only loop over i (statements 13–21):
  13 `bc[i]` records the clip
  14 `hc[i] = bc[i] ? +dt : +hs[i]`
  15 `gl[i+1] = rkf45_step(...)`, which also fills `y1[i][k]`, `d1[i][k]` and `e[i]`
  16 `bad[i]` records a non-finite attempt
  if `!bad[i]`:
    17 `tn[i] = bc[i] ? +t1 : t0 + hc[i]`
    18 `hn[i] = rkf45_hnew(...)` (plain value)
    19 `rj[i] = hn[i] < hc[i].v`
    20 `rt[i]` records the retry decision
    21 if `rt[i]`: `hs[i+1] = hn[i]`
  The loop exits with `n = i + 1` when `bad[i] || !rt[i]`.
22 `const b_bad = (!b_bad0 && bad[n-1])`
23 `const b_fail = (!b_bad0 && !b_bad && rj[n-1])`
24 one output block per exit (`b_bad0` / `b_bad` / `b_fail` / accepted), in which `y`, `dydt_out`, `t`, `out`, `h_next` and `status` are each assigned once.

The reverse sweep mirrors this: the exit block, then the `!b_bad0` loop block (n−1 … 0, then `adj(gl[0])` and `adj(hs[0])`), then `adj(g1)` on `b_rf`, then `hydro_rhs_adj` or `adj(k1[k])` on `b_rhs`, then `adj(dt)` and `adj(g0)`.

TBR: `g0`, `dt`, `r`, `k1[k]` and `g1` are live. `b_rhs`, `b_rf`, `b_bad0`, `b_bad` and `b_fail` are each a `const bool` recorded once (R4). `hs`, `gl`, `hc`, `y1`, `d1` and `tn` are stored per iteration in `std::deque` (R5). `bc`, `bad`, `rj` and `rt` are recorded per iteration. `e` and `hn` are non-differentiated and stored per iteration. `n` is recorded (R5). The `*_v` arrays are R7 value views used in the forward sweep only.

Args: t0: private, y0: private, h: private, t1: private, dydt_in: private, rho_guess: private, Mtot: private, y: private, dydt_out: private, t: private.

Depends on: hydro_rhs, rkf45_step, rkf45_hnew.

Tests: V1 max rel err 6.0049e-09 (worst, reuse1 Fo clip out; the other cases range from 3.9e-10 to 4.4e-09) | V2 max abs err 2.84217e-14 (worst, reuse1 Fo clip out; condition factor 1 on every case) | V3 ok on all 8 cases. doctest ran 4 test cases and 13332 assertions, all passing. `check_stale.py` reports "registry OK" with no STALE (transitive) dependents; it lists `integrate_layer` and `shot_residual` as PENDING (informational only).

Status: review

Judgement calls:
1. **How the bools became single-assignment.** I made all three `const`, as the reviewer suggested first. Doing that meant reshaping the code, though the maths is unchanged:
   - `b_rf = (b_rhs && finite(r.v))` now follows the `hydro_rhs` block. The two g1 cases are merged into one branch, `if (b_rf) g1 = +r; else g1 = +g0;`. This is exact, because when `b_rhs` is false the result is `g0` either way. It departs from the reviewer's wording ("g1 arms under if (b_rhs)").
   - To give `b_bad` and `b_fail` function scope, the old `if (b_bad0) {...} else { loop; exits }` block became `if (!b_bad0) { loop }`, then the two consts, then a four-way exit chain.
   - As a result the reverse sweep changed in structure, not in maths: it is now the exit chain, then an `if (!b_bad0)` reverse-loop block, then `adj(g1)` on `b_rf`, then `hydro_rhs_adj` or `adj(k1[k])` on `b_rhs`. The reviewer had expected no reverse-sweep change.
2. **New primal-only test.** Following coverage note 2, I added a test case `primal: evolve_step_adj forward sweep on the in-loop non-finite exit`, with reuse = 1 and dP/dm = −1e-10, run for both directions. It requires status 2 and checks that the adjoint's forward sweep gives exactly the same y, t, h_next, density and NaN-aware dydt_out as `evolve_step<double>`, including y = y0, t = t0 and h_next = h. It restates no tolerance. This goes beyond the test contents that derive-adjoint step 5 lists.
3. **Clip arm dt < 0 is still untested.** It is outside the documented domain.
4. **Harness is unmodified.** I did not edit `tests/adjoint/verify.hpp` (dated Sep 27 10:32), but I have not checked it against a reference either.