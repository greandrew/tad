## evolve_step_adj
Files:
- written: `/tmp/aad-study/C-evolve_step-full-r0/src/adjoint/evolve_step_adj.hpp`
- written: `/tmp/aad-study/C-evolve_step-full-r0/tests/adjoint/test_evolve_step.cpp`
- changed: `/tmp/aad-study/C-evolve_step-full-r0/adjoints.toml` (evolve_step entry: `depends_on`, `status = "review"`, hash set by `--update`)

SSA:
1. `g0 = +rho_guess`
2. `dt = t1 - t0`
3. `y0_v[j] = y0[j].v` (R7 view)
4. `b0 = (reuse == 0)`
5. b0 arm: `r = hydro_rhs(t0.v, y0_v, Mtot.v, g0.v, dir, phase, rhs_v); k1[j] = rhs_v[j]`; else arm: `k1[j] = +dydt_in[j]`
6. `b1 = b0 && finite(r.v)`
7. b1 arm: `gs[0] = +r`; else arm: `gs[0] = +g0`
8. `bA = b0 && !(finite r, k1[0], k1[1], (dir>0 || k1[2]))`
9. bA arm (badfunc at the start): `y[j] = +y0[j]; dydt_out[j] = +dydt_in[j]; t = +t0; h_next = h.v; status = 2; out = +gs[0]`. The else arm is statements 10–15.
10. `k1_v[j] = k1[j].v` (R7 view)
11. `hs[0] = +h`
12. Host-only loop over attempts i, with `n` recorded:
    - a: `fs[i]` = the clip test
    - b: fs arm: `hc[i] = +dt`; else arm: `hc[i] = +hs[i]`
    - c: `gs[i+1] = rkf45_step(t0.v, hc[i].v, y0_v, k1_v, Mtot.v, gs[i].v, dir, phase, y1_v, e[i], d1_v); y1[i][j] = y1_v[j]; d1[i][j] = d1_v[j]`
    - d: `good[i]` = the finiteness test
    - e: good arm: fs arm `tn[i] = +t1`, else arm `tn[i] = t0 + hc[i]`; then `hn[i] = rkf45_hnew(...)` on values; `rej[i] = hn[i] < hv`; `retry[i]`; retry arm: `hs[i+1] = T(hn[i])`
    - f: `if (!good[i] || !retry[i]) { n = i + 1; break; }`
13. `dydt_out[j] = +d1[n-1][j]`
14. good[n-1] arm: `y[j] = +y1[n-1][j]; t = +tn[n-1]`, and `h_next`/`status` set by `rej[n-1]`; else arm: `y[j] = +y0[j]; t = +t0; h_next = h.v; status = 2`
15. `out = +gs[n]`

The reverse sweep is this list mirrored. `hydro_rhs_adj` and `rkf45_step_adj` sit at the mirrored call positions, and the reverse loop runs `n-1 … 0` with no exit test.

TBR:
- `g0`, `dt`, `r` and `gs[0]` are live.
- `k1[j]` is assigned once. Its adjoint collects every attempt's `rkf45_step_adj` contribution before `hydro_rhs_adj` (or the mirror of its copy) consumes it.
- `hs`, `hc`, `gs`, `y1`, `d1` and `tn` are stored per iteration in `std::deque` (`y1` and `d1` as `std::deque<ad<T>[3]>`).
- `e` and `hn` are plain-T per-iteration storage.
- `fs`, `good`, `rej` and `retry` are recorded per iteration; `b0`, `b1` and `bA` are recorded once; `n` is recorded.
- The value views are forward-sweep only.
- No external state is updated in place, so there are no snapshots.

Args: t0: private, y0: private, h: private, t1: private, dydt_in: private, rho_guess: private, Mtot: private, y: private, dydt_out: private, t: private

Depends on: hydro_rhs, rkf45_step, rkf45_hnew

Tests: V1 max rel err 3.27e-9 | V2 max abs err 8.88e-15 (condition factor 1 in every case) | V3 ok in all 14 cases
- The worst values are from "2 Fo final start out" (V1) and "6 PPv final reuse out" (V2).
- ctest: 3/3 test cases, 23528/23528 assertions passed.
- The 14 cases are 7 kinds × both directions:
  - accepted at the first attempt, with a reused or a computed start derivative;
  - a final step clipped to t1 − t0, with a reused or a computed start derivative;
  - rejections and retries. These are V2/V3 hand points only, including one that is clipped and then retried at least twice;
  - GSL failure (status 1), which double, dual and the long-double reference all take at the first attempt;
  - badfunc when the start derivative is not finite.
- I confirmed every case's path with a temporary probe that printed each point's status and accepted step. The probe is removed.
- `check_stale.py` says "registry OK". No `STALE (transitive)` entries; integrate_layer and shot_residual are still PENDING.

Status: review

Judgement calls:
1. **Mid-loop exits.** The forward leaves the loop in the middle of an iteration (badfunc before `tn`; retry/accept/failure after `hn`). I wrote these as per-iteration recorded branches `good[i]` and `retry[i]`, with a single exit test at the end of the loop body, so it keeps the canonical bounded/host-only loop shape. The reverse mirrors them as `if (good[i]) { if (retry[i]) {…} … }`.
2. **Nested branch flattened.** `if (reuse == 0) { …; if (finite(r)) g = r; … }` became the recorded pair `b0` and `b1 = b0 && finite(r.v)`.
3. **Outputs written once per exit.** The forward writes `y`, `dydt_out` and `t` several times (initial copies, then an overwrite of `dydt_out` in every attempt). I treated these as SSA versions: each slot is written exactly once, at the exit that selects that version.
4. **Arrays per iteration.** Per-iteration array slots use `std::deque<aad::ad<T>[3]>` and `std::deque<T[3]>`, because `rkf45_step_adj` needs `ad<T>(&)[3]` and `T(&)[3]` arguments. This compiles cleanly under `-Wall -Wextra -Werror`, but there is no precedent for it (`lambert_w_host` only uses `std::deque<ad<T>>`).
5. **`e[i]` rewritten.** In the reverse sweep, `rkf45_step_adj` rewrites `e[i]` with the same recomputed values. I kept the canonical rule of passing the same arguments in the same order rather than a scratch array.
6. **`rkf45_hnew` in `depends_on`.** It is called on values only and gets no `_adj` call. I listed it anyway, following step 1's "every call to a registered function".
7. **Coverage limits.**
   - Retried attempts are V2/V3 only. A retried step is not differentiated, but the finite-difference reference would see d(hn)/dx.
   - The badfunc exit inside the loop is untested: it leaves NaN in `dydt_out`, so V1–V3 can't compare anything. Its differentiated statements are the same as the start-badfunc arm and the accepted-attempt loop mirror, which are tested.