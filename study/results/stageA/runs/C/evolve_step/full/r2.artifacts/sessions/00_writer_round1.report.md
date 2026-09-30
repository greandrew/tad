## evolve_step_adj
Files: `/tmp/aad-study/C-evolve_step-full-r2/src/adjoint/evolve_step_adj.hpp` (new), `/tmp/aad-study/C-evolve_step-full-r2/tests/adjoint/test_evolve_step.cpp` (new), `/tmp/aad-study/C-evolve_step-full-r2/adjoints.toml` (entry changed: `depends_on`, `status = "review"`, hash set with `--update`).
SSA:
1 `g0 = +rho_guess`
2 `dt = t1 - t0`
3 `b0 = (reuse == 0)`
- [b0 arm]
  - 4 `r = hydro_rhs(t0.v, y0_v, Mtot.v, g0.v, dir, phase, k1_r)`, then `k1[k] = k1_r[k]`
  - 5 `bf = finite(r.v)`
  - 6 `g[0] = bf ? +r : +g0`
  - 7 `bad0 = !(bf && finite(k1[0..1]) && (dir>0 || finite(k1[2])))`
- [else arm]
  - 8 `k1[k] = +dydt_in[k]`
  - 9 `g[0] = +g0`
- [bad0]
  - 10 `y[k] = +y0[k]`; `dydt_out[k] = +dydt_in[k]`; `t = +t0`; `h_next = h.v`; `status = 2`; `out = +g[0]`
- [else]
  - 11 `hp[0] = +h`
  - Host loop, for each attempt i:
    - 12 `fs[i]` = clip predicate on `hp[i].v`, `dt.v`
    - 13 `hs[i] = fs ? +dt : +hp[i]`
    - 14 `g[i+1] = rkf45_step(t0.v, hs[i].v, y0_v, k1_v, Mtot.v, g[i].v, …, y1_v, e[i], d1_v)`, then `y1[i][k]`, `d1[i][k]` from the views
    - 15 `fin[i]`
    - [fin] 16 `tn[i] = fs ? +t1 : t0 + hs[i]`
    - [fin] 17 `hn[i] = rkf45_hnew(hv, yv, e[i], eps_rel)` (plain T)
    - [fin] 18 `rj[i] = hn < hv`
    - [fin] 19 `rt[i]` = retry test
    - [fin] 20 [rt] `hp[i+1] = T(hn[i])`
    - `n = i+1` recorded at the exit
  - 21 exit arm on `fin[n-1]`:
    - true: `y = +y1[n-1]`, `dydt_out = +d1[n-1]`, `t = +tn[n-1]`, `out = +g[n]`, `h_next`/`status` from `rj`/`fs`
    - false: `y = +y0`, `dydt_out = +d1[n-1]`, `t = +t0`, `out = +g[n]`, `status = 2`
- The reverse sweep is this list mirrored. `rkf45_step_adj` and `hydro_rhs_adj` sit at the mirrored positions. The reverse loop runs `n-1 … 0` with no exit test.

TBR: every local is SSA and stays live. Per-iteration state is kept in `std::deque` storage and `n` is recorded (R5): `hp`, `fs`, `hs`, `g`, `y1`, `e`, `d1`, `fin`, `tn`, `hn`, `rj`, `rt`. The bools `b0`, `bf`, `bad0` are recorded once (R4). Plain-T value views are used only in the forward sweep. No external state is updated in place, so no snapshot is needed.
Args: t0: private, y0: private, h: private, t1: private, dydt_in: private, rho_guess: private, Mtot: private, y: private, dydt_out: private, t: private (shared list empty; reuse/eps_rel/dir/phase R7; h_next/status non-differentiated)
Depends on: rkf45_step, hydro_rhs, rkf45_hnew
Tests: V1 max rel err 1.12e-9 (worst of 10 cases; 0 on the badfunc identities) | V2 max abs err 1.42e-14 (condition factor 1 in every case) | V3 ok (all 10 cases)
Status: review
Judgement calls:
1. **Output slots assigned only at the exits.** The forward writes defaults first (`y = y0`, `dydt_out = dydt_in`, `t = t0`, `h_next`, `status`) and rewrites `dydt_out` on every attempt. In SSA each slot is assigned once, in the exit arm, with the value it holds on that exit. GSL_FAILURE and acceptance share the differentiated exit statements; only `h_next` and `status` differ.
2. **The step carried between attempts is an `ad<T>` deque `hp`.** On a retry, `hp[i+1] = T(hn[i])` is a constant (GSL's `S(hn)`). Its mirror `adj(hp[i+1]) = T(hn[i])` consumes the seed and propagates nothing. The alternative was branching on `i == 0` in the body; I kept the literal SSA of the forward's `hs`. The reviewer may treat this as R7 (an `ad<T>` holding a constant).
3. **Per-iteration array storage is `std::deque<ad<T>[3]>` and `std::deque<T[3]>`.** The canonical form only shows `std::deque<ad<T>>`. This extends it the way `burgers_steps` uses `u[N+1][M]`, and it compiles under `-Werror`. The bools `bf` and `bad0` are declared before the branch and assigned once inside it, because they are set in an inner block.
4. **`rkf45_hnew` is in `depends_on`** even though it is called only on values and has no adjoint call. It still shapes the path the adjoint takes; this follows the pre-populated `integrate_layer` entry.
5. **`t` is listed on the ARGS line.** It is a scalar output parameter, not the trailing return, so I treated it like the array output slots.
6. **Test design, found by a path probe.** Random `dydt_in` with `reuse = 1` does not match the state, so GSL retried down to about 1e-8 of the step. My first version passed V1 on that retry path without testing what it claimed. Fixes:
   - The `reuse = 1` V1 cases run at `eps_rel = 1e-2`, or at 1e-12 with h in [1e14, 5e14].
   - Retried steps (golden MAGRATHEA rows at lines 79, 83 and 88 of `tests/primal/test_evolve_step.cpp`) are V2/V3 points only, because the retry length is not differentiated by design.
   - No tolerance was changed.
   - A throwaway probe confirmed every case's path and was then deleted.
   - A deliberate mutation (dropping `+dt` in the clip arm's mirror) failed V1 and V2, and was reverted.
7. **Coverage gaps.**
   - The in-loop GSL_EBADFUNC path leaves NaN in `dydt_out`, so those cases do not expose `dydt_out`; they check `y`, `t` and the density.
   - GSL_FAILURE (status 1) is not reached at any reasonable input, so V1–V3 do not cover it. It shares every differentiated statement with acceptance.
   - `check_stale.py` reports `registry OK` with no STALE (transitive) dependents. `integrate_layer` and `shot_residual` remain PENDING.