## evolve_step_adj
Files:
- written: `/tmp/aad-study/C-evolve_step-full-r4/src/adjoint/evolve_step_adj.hpp`
- written: `/tmp/aad-study/C-evolve_step-full-r4/tests/adjoint/test_evolve_step.cpp`
- changed: `/tmp/aad-study/C-evolve_step-full-r4/adjoints.toml` (entry `evolve_step`)

SSA:
1. `g0 = +rho_guess`
2. `dt = t1 - t0`
3. `b0 = (reuse == 0)`, recorded
4. [b0] `r = hydro_rhs(t0.v, y0_v, Mtot.v, g0.v, dir, phase, ks_v)`, then `k1[j] = ks_v[j]`
5. [b0] `fr = finite(r.v)`, recorded; then `gl[0] = +r` if fr, else `+g0`
6. [b0] `bad0 = !(finite r, k1[0], k1[1], (dir>0 || k1[2]))`, recorded
7. [!b0] `k1[j] = +dydt_in[j]`
8. [!b0] `gl[0] = +g0`
9. [bad0] exit A: `y[j] = +y0[j]`, `dydt_out[j] = +dydt_in[j]`, `t = +t0`, `out = +gl[0]`; `h_next = h.v`, `status = 2`
10. `hs[0] = +h`
11. loop i: `bf[i]` = clip predicate on .v, recorded
12. `hc[i] = +dt` if bf[i], else `+hs[i]`
13. `gl[i+1] = rkf45_step(t0.v, hc[i].v, y0_v, k1_v, Mtot.v, gl[i].v, dir, phase, y1_v, e[i], d1_v)`, then `y1[i][j]` and `d1[i][j]` from the views
14. `bad[i]`, recorded; if set, `n = i+1` and break
15. `tn[i] = +t1` if bf[i], else `t0 + hc[i]`
16. `hn[i] = rkf45_hnew(hv, yv, e[i], eps_rel)` (R7)
17. `rt[i]`, recorded; if not set, `n = i+1` and break
18. `hs[i+1] = hn[i]` (a constant)
19. [bad[n-1]] exit B: `y = +y0`, `dydt_out = +d1[n-1]`, `t = +t0`, `out = +gl[n]`
20. [else] exit C/D: `y = +y1[n-1]`, `dydt_out = +d1[n-1]`, `t = +tn[n-1]`, `out = +gl[n]`; `h_next` and `status` from `fl = hn < hv` (R7)

The reverse sweep mirrors this under the same recorded bools. `rkf45_step` becomes `rkf45_step_adj` and `hydro_rhs` becomes `hydro_rhs_adj`. There are no hand-written pushes.

TBR:
- All locals are single-assignment, so they stay live.
- Per-iteration state is kept in `std::deque` storage (R5, host-only form): `hs`, `hc`, `gl`, `y1[i][3]`, `d1[i][3]` and `tn` are ad values; `e[i][3]` and `hn[i]` are plain T (R7).
- `bf`, `bad` and `rt` are recorded per iteration, `b0`, `fr` and `bad0` once, and `n` is recorded.
- No external state is updated in place, so nothing needs a snapshot.

Args: t0: private, y0: private, h: private, t1: private, dydt_in: private, rho_guess: private, Mtot: private, y: private, dydt_out: private, t: private. reuse, eps_rel, dir and phase are R7 (not accumulated); h_next and status are non-differentiated outputs.

Depends on: hydro_rhs, rkf45_step, rkf45_hnew

Tests: V1 max rel err 7.2e-09 (worst case `final in`; others 0 to 8.0e-10, over 16 cases) | V2 max abs err 1.42e-14 (`final out`, condition factor 1 in all 20 cases) | V3 ok (all 20 cases)
- The ctest `adjoint_evolve_step` has 26,616 assertions and passes. The whole adjoint suite also passes (34/34).
- `check_stale.py --update evolve_step` recorded hash `4b0ef4ce…`. `check_stale.py` then reports "registry OK" with no STALE (transitive) entries; `integrate_layer` and `shot_residual` remain PENDING.

Status: review

Judgement calls:
1. **Outputs written once.** The forward writes `y`, `dydt_out` and `t` several times and never reads them, so I treated them as pure output slots. Each is assigned once, at the exit of its path (A, B, or C/D). Failure and accept differ only in `h_next` and `status`, so they share the differentiated statements.
2. **Loop exits.** The loop exits in two places, the finiteness test (`bad[i]`) and the retry test (`rt[i]`). The reverse loop covers the partial last iteration with `if (!bad[i]) { if (rt[i]) {…} … }` rather than the canonical single exit test at the end.
3. **Array storage in deques.** The per-iteration 3-element arrays are stored as `std::deque<aad::ad<T>[3]>` and `std::deque<T[3]>`. The canonical form shows only `std::deque<ad<T>>`, but `rkf45_step_adj` needs `ad<T>(&)[3]` arguments. This compiles on g++ 13 with `-Werror`.
4. **`rkf45_hnew` in `depends_on`.** It is called only on values, so there is no `rkf45_hnew_adj` call. I listed it anyway under the rule "every call to a registered function".
5. **`t` on the ARGS line.** `t` is a scalar output parameter, not the trailing return, so I listed it on the ARGS line.
6. **V1 is skipped on full-size retry paths.** The forward declares the retried step `S(hn)` not differentiated, but the long-double finite difference differentiates through it; the first run showed V1 errors up to 0.44 on such paths. The "reset retry" and "final retry" cases therefore run V2/V3 only, via a documented `v1 = false` flag in the test. The retry and failure cases keep V1, because their last step is ≤ 6e-10·h and the control's effect is below V1 resolution.
7. **Other test choices.**
   - The `reuse`/`final` cases use eps_rel = 1e-2, so that a random, inconsistent `dydt_in` is accepted on the first attempt.
   - Exit B (a non-finite attempt) is not tested, because it leaves NaN in `dydt_out` and V1–V3 have nothing to compare.