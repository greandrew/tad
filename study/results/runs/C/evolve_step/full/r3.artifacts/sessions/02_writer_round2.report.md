## evolve_step_adj
Files:
- `/tmp/aad-study/C-evolve_step-full-r3/src/adjoint/evolve_step_adj.hpp` (changed)
- `/tmp/aad-study/C-evolve_step-full-r3/tests/adjoint/test_evolve_step.cpp` (changed)
- `/tmp/aad-study/C-evolve_step-full-r3/adjoints.toml` (evolve_step status `failed` → `review`, hash re-recorded with `--update`; it is unchanged because the forward did not change)

SSA:
1. `ga = +rho_guess`
2. `dt = t1 - t0`
3. `rs = (reuse == 0)`
4. [rs] `r, k1[j] = hydro_rhs(t0, y0, Mtot, ga)`
5. [rs] `bf = finite(r.v)`; `g[0] = bf ? +r : +ga`
6. [rs] `bad0 = !(finite r, k1[0], k1[1], (dir>0 || k1[2]))`
7. [!rs] `k1[j] = +dydt_in[j]`; `g[0] = +ga`; `bf = false`; `bad0 = false`
8. [!bad0] `hc[0] = +h`
9. loop i (host-only, deque storage): `fs[i]` (clip predicate on .v)
10. `hs[i] = fs ? +dt : +hc[i]`
11. `g[i+1], y1[i][j], e[i][j], d1[i][j] = rkf45_step(t0, hs[i], y0, k1, Mtot, g[i])`
12. `bad[i]`
13. [!bad] `tn[i] = fs ? +t1 : t0 + hs[i]`
14. [!bad] `hn[i] = rkf45_hnew(values)`; `rj[i]`; `rt[i]`
15. [rt] `hc[i+1] = hn[i]` (a constant, R7)
16. exit when `bad[i] || !rt[i]`, recording `n = i+1`
17. [bad0] outputs: `y = +y0`, `dydt_out = +dydt_in`, `t = +t0`, `out = +g[0]`
18. [bad[n-1]] outputs: `y = +y0`, `dydt_out = +d1[n-1]`, `t = +t0`, `out = +g[n]`
19. [else] outputs: `y = +y1[n-1]`, `dydt_out = +d1[n-1]`, `t = +tn[n-1]`, `out = +g[n]`

The reverse sweep is the exact mirror. The loop runs `n-1 … 0` and `hydro_rhs_adj` / `rkf45_step_adj` sit at the mirrored positions.

TBR: every value is an SSA local or a per-iteration deque element, so all are live. `rs` is recorded once. `bf` and `bad0` are now declared without initialisers and assigned exactly once in each arm (reviewer finding 2). `n` is recorded (R5). The plain-T value views are used in the forward sweep only. No external state is updated, so there are no snapshots.

Args: t0: private, y0: private, h: private, t1: private, dydt_in: private, rho_guess: private, Mtot: private, y: private, dydt_out: private. `t` is dropped from ARGS (reviewer finding 3).

Depends on: hydro_rhs, rkf45_step, rkf45_hnew (the last is called on values only, with no mirror). profile = "host", shared = [].

Tests: V1 max rel err 5.78e-9 | V2 max abs err 1.07e-14 | V3 ok. That is 38 cases for V2/V3, 26 of them also under V1, and a new path check with 49216/49216 assertions passing.
- **In-loop EBADFUNC (finding 1):** four new cases, `badfunc loop reuse{0,1} 1 Fe liquid {in,out}`. Each has a finite start derivative (phase 1 with P0 below the EOS reference pressure P0, as covered by test_hydro_rhs) and P < 0 at stage 2 of the first attempt. `dydt_out` is replaced by the constant 0 and seeded 0.
  - V1 4.2e-16 (reuse 0) and 0 (reuse 1).
  - V2 ≤ 4.4e-16.
  - V3 ok.
- **Zero-seed path:** these cases run `rkf45_step_adj` through non-finite stages with zero seeds, and no NaN leaks.
- **Path check (finding 1 and suggestion 4):** a new `paths: evolve_step` TEST_CASE runs `evolve_step<double>` at every V1 and V2/V3 point. It checks status == 2 with a non-finite `dydt_out` for the in-loop cases, status == 2 with a finite `dydt_out` for start-EBADFUNC, status == 1 for failure, status == 0 with t equal to the first attempt's t for accept, and status == 0 with a different t for retry.
- **Weak retry case found:** the path check showed that `retry reuse0 2 Fo` accepted 4 of its 8 random points on the first attempt at eps_rel = 1e-12. I changed that case to eps_rel = 1e-15 with h in [1e25, 2e25], and every point now retries.

Status: review

Judgement calls:
1. For the dir = −1 in-loop EBADFUNC cases, dP/dx is positive in the physical domain, so P never goes negative on its own. To make it negative I used a negative dP/dm domain in `dydt_in` (reuse 1) and Mtot in [5e26, 9e26] < t0 (reuse 0). Mtot < t0 is unphysical but hydro_rhs is well defined there. Both overrides apply to both reuse values of that arm.
2. The `retry reuse0 2 Fo` domain change above (tighter eps_rel and h restricted to the longer half of the default range).
3. The in-loop cases check "EBADFUNC inside the loop" as status 2 plus a non-finite `dydt_out`. The adjoint signature does not expose the attempt count, so this is how the test tells the in-loop exit from the start exit.
4. I left the old REJECT text in `reviewer_notes` unchanged, because that field belongs to the main agent.

`check_stale.py` reports "registry OK" with no STALE (transitive) dependents; integrate_layer and shot_residual are listed as PENDING. Nothing was committed.