## evolve_step_adj
Files: written `/tmp/aad-study/C-evolve_step-full-r3/src/adjoint/evolve_step_adj.hpp` and `/tmp/aad-study/C-evolve_step-full-r3/tests/adjoint/test_evolve_step.cpp`. Changed the `evolve_step` entry in `/tmp/aad-study/C-evolve_step-full-r3/adjoints.toml` (status `review`, `depends_on`, hash set by `--update`).

SSA:
1. `g0 = +rho_guess`
2. `dt = t1 - t0`
3. `b1 = (reuse == 0)`
4. if `b1`: `r = hydro_rhs(values)`, then `k1[j] = kr_v[j]`; else `k1[j] = +dydt_in[j]`
5. `b2 = b1 && finite(r.v)`; `g1 = b2 ? +r : +g0` (both arms written out)
6. `b3` = the start badfunc test
7. if `!b3`: `gl[0] = +g1`
8. `hs[0] = +h`
9. loop step i (host-only): `fs[i]` = clip test; `hc[i] = fs[i] ? +dt : +hs[i]`
10. `gl[i+1] = rkf45_step(values …, y1[i], e[i], d1[i])`
11. `bf[i]` = the step's badfunc test; if `!bf[i]`: `tn[i] = fs[i] ? +t1 : t0 + hc[i]`, and `hn[i] = rkf45_hnew(values)` (plain T)
12. `rt[i]` = retry test; if `rt[i]`: `hs[i+1] = T(hn[i])`; if `!rt[i]`: `n = i+1`, break
13. `b4 = b3 || bf[n-1]`; `b5` = failure test (plain, not differentiated)
14. `y[j] = b4 ? +y0[j] : +y1[n-1][j]`
15. `dydt_out[j] = b3 ? +dydt_in[j] : +d1[n-1][j]`
16. `t = b4 ? +t0 : +tn[n-1]`
17. `h_next` and `status` from values, no reverse statement
18. `out = b3 ? +g1 : +gl[n]`

The reverse sweep is this list mirrored: `rkf45_step_adj` at statement 10 and `hydro_rhs_adj` at statement 4.

TBR: g0, dt, g1, r and k1[j] stay live. gl[i], hs[i], hc[i], tn[i], y1[i][j] and d1[i][j] are stored per step in `std::deque`, and n is recorded (R5). fs[i], bf[i] and rt[i] are recorded per step, and b1–b5 once (R4). e[i][j] and hn[i] are plain-T control values stored per step (R7). The plain-T value views are used in the forward sweep only. No external state is updated in place, so there is no snapshot.

Args: t0: private, y0: private, h: private, t1: private, dydt_in: private, rho_guess: private, Mtot: private, y: private, dydt_out: private, t: private. reuse, eps_rel, dir and phase are R7. h_next and status are not differentiated.

Depends on: hydro_rhs, rkf45_step, rkf45_hnew.

Tests: V1 max rel err 4.0e-9 (worst: C clip 5 Brg in; 30 cases) | V2 max abs err 7.1e-14 (worst: C clip 6 PPv out; condition factor 1 in all 50 cases) | V3 ok (50/50). ctest `adjoint_evolve_step` passed: 58550 of 58550 checks. `check_stale.py`: registry OK, no STALE (transitive) dependents; integrate_layer and shot_residual are still PENDING.

Status: review

Judgement calls:
1. **Output slots written several times.** The forward writes `y`, `dydt_out` and `t` more than once (initial copies, a `dydt_out` copy per try, the final writes). In SSA each gets one assignment per path, choosing on `b3`/`b4`, which drops the earlier writes that never reach the return.
2. **Retry step as an `ad<T>`.** I stored the retried step as `ad<T>` in `hs[i+1] = T(hn[i])`, with mirror `adj(hs[i+1]) = T(hn[i])`. That copies the forward's `hs = S(hn)` exactly. A reviewer could read R7 as requiring a plain T there, since that value never carries a derivative. The alternative needs an extra `i == 0` branch the forward doesn't have.
3. **Storage for per-step arrays.** Per-step arrays are stored as `std::deque<ad<T>[3]>` and `std::deque<T[3]>`, so `rkf45_step_adj` can take `ad<T>(&)[3]`. This compiles under C++20/g++.
4. **`rkf45_hnew` in `depends_on`.** It is called on values only and has no `_adj` call. I listed it because the forward calls it, following the existing `integrate_layer` entry.
5. **Retry cases run V2/V3 only (D retry, E clip + retry).** The step-size control is not differentiated by design (DESIGN §4). After a rejection the retried step is a constant, so a finite difference would pick up the control's response that the adjoint leaves out. V1 runs only on accept (A, B) and clip (C) cases, where every test is far from its threshold.
6. **Paths not covered by V1–V3.**
   - The badfunc exits: the callees' reverse steps compute 0·∞ or NaN partials, so the adjoint comes out NaN. This is the same limit `test_rkf45_step` documents.
   - The failure exit: its differentiated statements are the accept path's.
7. **Fe liquid test domain.** Fe liquid's random `rho_guess` range starts at 3.5, the same as Brg in `test_eos_density`. One random point with a guess of 0.77 at P = 3.5e12 did not converge. The default start `rho_guess = -1` is covered by hand V1 points in A, B and C.