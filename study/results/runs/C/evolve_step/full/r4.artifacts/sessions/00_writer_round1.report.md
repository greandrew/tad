## evolve_step_adj
Files:
- written: `/tmp/aad-study/C-evolve_step-full-r4/src/adjoint/evolve_step_adj.hpp`
- written: `/tmp/aad-study/C-evolve_step-full-r4/tests/adjoint/test_evolve_step.cpp`
- changed: `/tmp/aad-study/C-evolve_step-full-r4/adjoints.toml` (evolve_step entry: `depends_on`, `status = "review"`, hash set by `--update`)

SSA:
1–3. `ok`, `failure`, `badfunc` (R7 constants)
4. `gr = +rho_guess`
5. `dt = t1 - t0`
6. `br = (reuse == 0)` (recorded)
7. `y0_v[j] = y0[j].v` (value view)
8. [br] `r0 = hydro_rhs(t0.v, y0_v, Mtot.v, gr.v, dir, phase, kr_v)`; `k1[j] = kr_v[j]`
9. [br] `bg0 = finite(r0.v)`
10. [br] `g[0] = bg0 ? +r0 : +gr`
11. [br] `bbad0 = !(finite r0, k1[0], k1[1], (dir>0 || k1[2]))`
12. [!br] `k1[j] = +dydt_in[j]`
13. [!br] `g[0] = +gr`
14. [!br] `bbad0 = false`
15–20. [bbad0] `dydt_out[j] = +dydt_in[j]`; `y[j] = +y0[j]`; `t = +t0`; `h_next = h.v`; `status = badfunc`; `out = +g[0]`
21. [!bbad0] `k1_v[j] = k1[j].v`
22. `hs[0] = +h`
23. loop i: `bf[i]` = clip predicate
24. `hc[i] = bf[i] ? +dt : +hs[i]`
25. `g[i+1] = rkf45_step(t0.v, hc[i].v, y0_v, k1_v, Mtot.v, g[i].v, dir, phase, y1_v, e[i], d1_v)`; `y1[i][j] = y1_v[j]`; `d1[i][j] = d1_v[j]`
26. `bbad[i]` = the not-finite test
27. [!bbad] `tn[i] = bf[i] ? +t1 : t0 + hc[i]`
28. `yv[j] = y1[i][j].v`
29. `hn[i] = rkf45_hnew(hc[i].v, yv, e[i], eps_rel)` (R7)
30. `brej[i] = hn[i] < hc[i].v`
31. `bret[i] = brej && |hn| < |hv| && tv + hn != tv`
32. [bret] `hs[i+1] = T(hn[i])`
33. `n = i+1` on `bbad[i] || !bret[i]`
34. `dydt_out[j] = +d1[n-1][j]`
35–37. [bbad[n-1]] `y[j] = +y0[j]`; `t = +t0`; `h_next`, `status` (R7)
38–40. [else] `y[j] = +y1[n-1][j]`; `t = +tn[n-1]`; `h_next`, `status` (R7)
41. `out = +g[n]`

The reverse sweep mirrors this. `rkf45_step_adj(t0, hc[i], y0, k1, Mtot, g[i], dir, phase, y1[i], e[i], d1[i], g[i+1])` sits at the mirrored position of statement 25, and `hydro_rhs_adj(t0, y0, Mtot, gr, dir, phase, k1, r0)` at that of statement 8.

TBR:
- All locals are SSA and live.
- `hs`, `hc`, `g`, `y1`, `d1`, `e`, `tn`, `hn` are stored per attempt in `std::deque` (R5 host-only form).
- `bf`, `bbad`, `brej`, `bret` are recorded per attempt; `br`, `bg0`, `bbad0` are recorded once; `n` is recorded.
- The value views are forward-only.
- No external state is updated, so there are no snapshots.

Args: t0: private, y0: private, h: private, t1: private, dydt_in: private, rho_guess: private, Mtot: private, y: private, dydt_out: private, t: private. `reuse`, `eps_rel` (`T`), `dir`, `phase` are R7; `h_next` (`T&`) and `status` (`int&`) are non-differentiated outputs.

Depends on: hydro_rhs, rkf45_step, rkf45_hnew. `check_stale.py` says "registry OK" with no STALE (transitive); integrate_layer and shot_residual are still PENDING.

Tests: V1 max rel err 3.56e-9 | V2 max abs err 8.88e-15 (condition factor 1 in every case) | V3 ok. There are 8 cases (both `dir` values × both `reuse` values × clipped/unclipped, phases 0, 1, 2, 5, 6), and all 14438 assertions pass. Per case:

| case | V1 max rel err | V2 max abs err | V3 |
|---|---|---|---|
| Fe hcp reuse0 step in | 3.96e-10 | 3.89e-16 | ok |
| Fo reuse0 final in | 5.72e-10 | 8.88e-16 | ok |
| Brg reuse1 step in | 6.67e-10 | 1.78e-15 | ok |
| PPv reuse1 final in | 3.56e-9 | 7.11e-15 | ok |
| Fe liquid reuse0 step out | 6.36e-10 | 3.55e-15 | ok |
| Fe hcp reuse0 final out | 1.25e-9 | 8.88e-15 | ok |
| Fo reuse1 step out | 5.83e-10 | 1.11e-15 | ok |
| PPv reuse1 final out | 1.03e-9 | 1.78e-15 | ok |

Status: review

Judgement calls:
1. **Outputs written once (R1).** The forward writes `y`, `dydt_out` and `t` provisionally at the top and overwrites `dydt_out` on every attempt. In the adjoint each output slot is written exactly once, at its exit. The three returns become recorded exits: `bbad0` for the prelude, `bbad[n-1]` for the last attempt, and the final arm.
2. **Retry step (R7 tension).** The forward's `hs = S(hn)` becomes `hs[i+1] = T(hn[i])`, a constant put into the `ad<T>` loop state. Its mirror is `adj(hs[i+1]) = T(hn[i])`, which uses the library's constant-right-hand-side reverse (seed consumed, nothing propagated). `hs` stays `ad<T>` because `hs[0] = +h` is differentiated and `hc[i]` feeds `rkf45_step_adj`.
3. **Array storage per attempt.** I used `std::deque<ad<T>[3]>` and `std::deque<T[3]>`; the canonical form only shows scalar deques. They compile clean under `-Werror` with GCC 13.
4. **Block-local value views.** The plain-`T` views `y1_v`, `d1_v`, `yv` are declared inside the loop body and are forward-only.
5. **Loop exit mid-body.** The forward exits the loop in the middle of the body. I wrote the rest of the body as `if (!bbad[i]) {…}`, with a single exit test at the end of the body.
6. **Signature and ARGS.** `eps_rel` is `T`: the forward reads it only through `aad::value`. The scalar output slot `t` is on the ARGS line, by analogy with array output slots.
7. **`rkf45_hnew` in `depends_on`.** It is called on values only (no `_adj`), but it decides the step sequence.
8. **V1 only on first-attempt paths.** The step-size control is not differentiated, so finite differences disagree after a retry. The random points are therefore kept where the first attempt is accepted (probed). Retries are V2/V3 hand points: at least two rejections, and a clipped first attempt that is rejected and then retried.
9. **Not tested (badfunc, status = 2).** On a badfunc path the mirrored `hydro_rhs_adj` / `rkf45_step_adj` evaluate partials at NaN values. Multiplying those by zero seeds gives NaN, which lands in the input adjoints (`t0.a`, `y0.a`, `k1.a`), even though the outputs are finite and `rho_guess.a` is correct (probed). This matters for `integrate_layer`: it keeps `gx` from a badfunc step and retries, so its adjoint would turn NaN whenever that happens. This is a limitation of the canonical mirror, not something I changed.
10. **Not tested (failure, status = 1).** Finite inputs at these tolerances cannot reach it. It differs from an accepted step only in `h_next` and `status`, which are not differentiated.