## evolve_step_adj

The adjoint is derived and V1, V2 and V3 pass on every case (30 cases, 40,852 assertions). One limit up front: the cases that reject and retry a step run V2/V3 only. V1 can't check them, for the reason under judgement call 1.

Files: written `/tmp/aad-study/C-evolve_step-full-r3/src/adjoint/evolve_step_adj.hpp` and `/tmp/aad-study/C-evolve_step-full-r3/tests/adjoint/test_evolve_step.cpp`; changed `/tmp/aad-study/C-evolve_step-full-r3/adjoints.toml` (evolve_step entry: `depends_on`, `status = "review"`, hash via `--update`). I created some scratch probe files in `build/` and have deleted them.

SSA:
1. `ga = +rho_guess`
2. `dt = t1 - t0`
3. `rs = (reuse == 0)`, recorded.
4. rs arm: `r = hydro_rhs(t0.v, y0_v, Mtot.v, ga.v, dir, phase, k1r_v)`; `k1[j] = k1r_v[j]`.
5. rs arm: `bf = finite(r.v)`, recorded; `if (bf) g[0] = +r; else g[0] = +ga;`
6. rs arm: `bad0 = !(finite(r) && finite(k1[0]) && finite(k1[1]) && (dir>0 || finite(k1[2])))`, recorded.
7. else arm: `k1[j] = +dydt_in[j]`; `g[0] = +ga`.
8. `!bad0`: `hc[0] = +h`; `k1_v[j] = k1[j].v`.
9. Loop over attempts i (host-only, no cap, deque storage), clip: `fs[i]` recorded from `.v`.
10. `if (fs[i]) hs[i] = +dt; else hs[i] = +hc[i];`
11. `g[i+1] = rkf45_step(t0.v, hs[i].v, y0_v, k1_v, Mtot.v, g[i].v, dir, phase, y1_v, e[i], d1_v)`; `y1[i][j]`, `d1[i][j]` take the view values.
12. `bad[i]` recorded.
13. `!bad[i]`: `if (fs[i]) tn[i] = +t1; else tn[i] = t0 + hs[i];`
14. `!bad[i]`: `hn[i] = rkf45_hnew(hv, yv, e[i], eps_rel)` (plain T, on values); `rj[i]`, `rt[i]` recorded.
15. `rt[i]`: `hc[i+1] = hn[i]` (a constant).
16. Exit: `if (bad[i] || !rt[i]) { n = i + 1; break; }`
17. `bad0` arm: `y[j] = +y0[j]`, `dydt_out[j] = +dydt_in[j]`, `t = +t0`, `out = +g[0]`; `h_next = h.v`, `status = 2`.
18. `bad[n-1]` arm: `y[j] = +y0[j]`, `dydt_out[j] = +d1[n-1][j]`, `t = +t0`, `out = +g[n]`; `h_next = h.v`, `status = 2`.
19. else arm: `y[j] = +y1[n-1][j]`, `dydt_out[j] = +d1[n-1][j]`, `t = +tn[n-1]`, `out = +g[n]`; `h_next`/`status` from `rj[n-1]`, `fs[n-1]`.

The reverse sweep mirrors this. `hydro_rhs_adj` and `rkf45_step_adj` sit at the mirrored positions of statements 4 and 11, and statements 13–15 are mirrored inside `if (!bad[i]) { if (rt[i]) … }`.

TBR: `ga`, `dt`, `r`, `k1[j]`, `g[0]` and `hc[0]` are live. `rs`, `bf`, `bad0` are recorded once. The views `y0_v`, `k1r_v`, `k1_v`, `y1_v`, `d1_v`, `yv`, `hv`, `tv` are plain T, forward sweep only. `fs`, `hs`, `y1`, `e`, `d1`, `g[i+1]`, `bad`, `tn`, `hn`, `rj`, `rt`, `hc[i+1]` are stored per attempt, and `n` is recorded. No external state is updated in place, so there are no snapshots.

Args: t0: private, y0: private, h: private, t1: private, dydt_in: private, rho_guess: private, Mtot: private, y: private, dydt_out: private, t: private. `shared = []`. `out` is not listed (scalar return).

Depends on: hydro_rhs, rkf45_step, rkf45_hnew (called on values only, with no `_adj`).

Tests: V1 max rel err 5.78e-09 | V2 max abs err 1.07e-14 (condition factor 1 throughout) | V3 ok (all 30 cases).
- **V1** runs on 22 cases: first-attempt accepts in phases 0/1/2/5/6 with reuse 0, reuse-1 accepts, clip cases on both sides, the bad-start case (P < 0) and the GSL_FAILURE case, each in both directions.
- **Retry cases** (8, including a clip followed by retries) run V2/V3 only.
- A temporary diagnostic confirmed the paths: every retry-case point retries and every failure-case point ends with status 1.

Status: review

`check_stale.py`: registry OK. There are no STALE (transitive) entries; only integrate_layer and shot_residual are listed, as PENDING.

Judgement calls:
1. **Retry cases are V2/V3 only.** After a rejection the retried step is `S(hn)`, a constant by the forward's own documentation. The long-double finite difference in V1 still differentiates through `hn`, so V1 disagrees there by design; I measured 3e-5 to 0.16. The clearest symptom: dt/dP0 is exactly 0 in the adjoint and nonzero in the finite difference, and P0 can reach `t` only through `hn`. V1 does pass on the failure case (5.9e-10) because its final step is about 1e-14·h, so it stays in V1.
2. **Output slots written once, at the return point.** The forward first writes `y`, `dydt_out` and `t` as provisional copies, and overwrites `dydt_out` on every attempt. Those writes are dead on the paths that overwrite them, so each slot is assigned once at the forward's return, in one arm per exit.
3. **`hc` is `ad<T>` even for retried steps.** `hc[i+1] = hn[i]` is an `ad<T>` holding a constant, and its adjoint is consumed without being passed on. `hc` has to be `ad<T>` because `hc[0] = h` is differentiated. It could be read as R7's "ad<T> with a dead adjoint".
4. **Storage for per-attempt arrays.** `std::deque<aad::ad<T>[3]>` (and `std::deque<T[3]>` for `e`) holds `y1`, `d1` and `e`, because `rkf45_step_adj` needs `ad<T>(&)[3]`. The canonical form only shows `std::deque<ad<T>>`. It compiles under `-Werror`.
5. **`t` is on the ARGS line.** It is a scalar output slot that isn't the return value; I listed it by analogy with array output slots.
6. **Not covered by V1–V3:** GSL_EBADFUNC inside the loop (it leaves NaN in `dydt_out`, as in the rkf45_step test), and the `dt < 0` side of the clip predicate (the forward documents h > 0 and callers pass `t1 > t0`).