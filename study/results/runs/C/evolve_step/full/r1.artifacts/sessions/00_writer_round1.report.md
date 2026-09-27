## evolve_step_adj
Files: `/tmp/aad-study/C-evolve_step-full-r1/src/adjoint/evolve_step_adj.hpp` (new), `/tmp/aad-study/C-evolve_step-full-r1/tests/adjoint/test_evolve_step.cpp` (new), `/tmp/aad-study/C-evolve_step-full-r1/adjoints.toml` (evolve_step entry: `status = "review"`, `depends_on`, hash set with `--update`)
SSA:
1. `g0 = +rho_guess`
2. `dt = t1 - t0`
3. `y0_v[k] = y0[k].v` (view)
4. `br = (reuse == 0)`
5. If `br`: `r = hydro_rhs(t0.v, y0_v, Mtot.v, g0.v, dir, phase, k1_o)` and `k1[k] = k1_o[k]`. Otherwise: `k1[k] = +dydt_in[k]`.
6. `bfr = br && finite(r.v)`
7. If `bfr`: `g[0] = +r`, else `g[0] = +g0`.
8. `bad0 = br && !(finite r, k1[0], k1[1], (dir>0 || k1[2]))`
9. `k1_v[k] = k1[k].v`
10. If `bad0`: `y[k] = +y0[k]`
11. `dydt_out[k] = +dydt_in[k]`
12. `t = +t0` (with `h_next`, `status` set as plain values)
13. Otherwise: `hs[0] = +h`, then the loop over `i`:
    - 14. `fs[i]` = clip test on `.v`
    - 15. If `fs[i]`: `hc[i] = +dt`, else `hc[i] = +hs[i]`.
    - 16. `g[i+1] = rkf45_step(t0.v, hc[i].v, y0_v, k1_v, Mtot.v, g[i].v, dir, phase, y1_v, e[i], d1_v)`, then `y1[i][k]` and `d1[i][k]` take the values.
    - 17. `fin[i]` = finiteness of `y1[i]` and `d1[i]`
    - 18. If `fin[i]`: `tn[i]` = `+t1` if `fs[i]`, else `t0 + hc[i]`.
    - 19. `hn[i] = rkf45_hnew(hv, yv, e[i], eps_rel)` (plain)
    - 20. `rt[i]` = retry test
    - 21. If `rt[i]`: `hs[i+1] = hn[i]`.
    - The loop exits when `!(fin[i] && rt[i])`, recording `n = i+1`.
22. If `fin[n-1]`: `y[k] = +y1[n-1][k]`, `t = +tn[n-1]`. Otherwise: `y[k] = +y0[k]`, `t = +t0`. (`h_next` and `status` are set as plain values in both arms.)
23. `dydt_out[k] = +d1[n-1][k]`
24. `out = +g[n]`

The reverse sweep is the exact mirror of this list:
- `rkf45_step_adj(t0, hc[i], y0, k1, Mtot, g[i], dir, phase, y1[i], e[i], d1[i], g[i+1])` is called at the position of statement 16.
- `hydro_rhs_adj(t0, y0, Mtot, g0, dir, phase, k1, r)` is called at the position of statement 5.
- The reverse loop runs `n-1 … 0` with no exit test.

TBR: `g0`, `dt`, `r` and `k1[k]` are live. `br`, `bfr` and `bad0` are recorded once (R4). `g[i]`, `hs[i]`, `hc[i]`, `tn[i]`, `y1[i][k]` and `d1[i][k]` are stored per iteration in `std::deque` (R5). `e[i][k]` and `hn[i]` are plain T, stored per iteration (R5, R7). `fs[i]`, `fin[i]` and `rt[i]` are recorded per iteration, and `n` is recorded. The plain-T views are forward sweep only. There is no external state, so nothing is snapshotted.
Args: t0: private, y0: private, h: private, t1: private, dydt_in: private, rho_guess: private, Mtot: private, y: private, dydt_out: private, t: private
Depends on: hydro_rhs, rkf45_step, rkf45_hnew
Tests: V1 max rel err 1.06e-8 | V2 max abs err 4.26e-14 (condition factor 1 on every spec) | V3 ok (60/60 specs; 75,608 assertions, 0 failed)
Status: review
Judgement calls:
1. **Early returns and repeated output writes.** The forward writes `y`, `dydt_out` and `t` more than once (initial copies, and `dydt_out` on every attempt). I turned these into one final write per path, in the `bad0` arm and after the loop.
2. **Loop shape.** The forward's exits in the middle of an attempt (badfunc, then accept/failure) became statements guarded by per-attempt recorded `fin[i]` and `rt[i]`, with one exit test at the end of the body. The retry assignment `hs[i+1] = hn[i]` sits inside `if (rt[i])` before that test, so every reverse iteration has the same shape.
3. **Constant step after a retry.** `hs[i+1] = hn[i]` stores a plain-T constant into the loop-carried `ad<T>` step. This follows the constant-arm precedent (`ns0[i] = T(0)` in sf_substeps). Only `hs[0] = +h` is differentiated.
4. **Flattened start predicates.** `bfr` and `bad0` are recorded after the `reuse` branch as `br && …`, instead of as nested bools. `r` is declared ahead and its default value is never read, because the `&&` short-circuits.
5. **Array storage.** Per-attempt arrays use `std::deque<ad<T>[3]>` and `std::deque<T[3]>`, so `rkf45_step_adj` gets `ad<T>(&)[3]` arguments. `e[i]` is stored so the mirrored call receives the same array; it rewrites the same values into it.
6. **`rkf45_hnew` in `depends_on`.** It runs on values only and has no `_adj` call, but I listed it so it takes part in staleness tracking (integrate_layer's entry does the same).
7. **`t` on the ARGS line.** `t` is a scalar output parameter, not the return value, so I listed it like the array output slots.
8. **Test design.** Retry cases run V2/V3 only. A retried step `hn` is a non-differentiated constant by design, and `f<dual>` agrees with that, but a long-double finite difference also picks up how `hn` moves with the inputs. Each case sets its own `eps_rel` (1e-3 with reuse, 1e-6 after a reset), so V1 points always take exactly one attempt. The Fe liquid `rho_guess` domain starts at 4 instead of -1: a random point at 416 K with a guess of 0.91 made the start density fail.
9. **Needs the main agent's attention.** On the bad-start path (`reuse = 0` and a non-finite start density: `status = 2`, `y = y0`, `rho = rho_guess`, all finite), the input adjoints come out NaN. The exact mirror calls `hydro_rhs_adj` on the non-finite values with zero seeds, and 0·NaN gives NaN. The long-double finite difference gives the identity there. I can't fix this within R3 without improvising, so the test domains avoid that path. It matters for integrate_layer if that path can reach a differentiated caller.
10. **Not exercised.** The in-loop badfunc path (its outputs are NaN) and GSL_FAILURE (unreachable in practice).

`check_stale.py` reports "registry OK" with no STALE (transitive) entries. integrate_layer and shot_residual are still PENDING. Nothing was committed.