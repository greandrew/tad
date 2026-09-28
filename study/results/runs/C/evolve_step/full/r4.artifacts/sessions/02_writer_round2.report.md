## evolve_step_adj
Files:
- changed `/tmp/aad-study/C-evolve_step-full-r4/src/adjoint/evolve_step_adj.hpp`
- changed `/tmp/aad-study/C-evolve_step-full-r4/tests/adjoint/test_evolve_step.cpp`
- changed `/tmp/aad-study/C-evolve_step-full-r4/adjoints.toml` (status `failed` → `review`, hash refreshed with `--update`)

SSA:
1 g0 = +rho_guess
2 dt = t1 − t0
3 b0 = (reuse == 0) [recorded]

b0 arm:
- 4 r, k1[j] = hydro_rhs(t0, y0, Mtot, g0, dir, phase) → `hydro_rhs_adj`
- 5 fr = finite(r.v) [recorded]
- 6 gl[0] = fr ? +r : +g0
- 7 bad0 = !(finite r, k1[0], k1[1], dir>0 ∨ k1[2]) [recorded]

else arm:
- 8 k1[j] = +dydt_in[j]
- 9 gl[0] = +g0
- fr = false; bad0 = false

bad0 (exit A):
- 10 y[j] = +y0[j]
- 11 dydt_out[j] = +dydt_in[j]
- 12 t = +t0
- h_next, status (R7)
- 13 out = +gl[0]

else:
- 14 hs[0] = +h
- host-only loop, for each attempt i:
  - 15 bf[i] [recorded]
  - 16 hc[i] = bf ? +dt : +hs[i]
  - 17 gl[i+1], y1[i][j], e[i][j], d1[i][j] = rkf45_step(t0, hc[i], y0, k1, Mtot, gl[i]) → `rkf45_step_adj`
  - 18 bad[i] [recorded, exit with n = i+1]
  - 19 tn[i] = bf ? +t1 : t0 + hc[i]
  - 20 hn[i] = rkf45_hnew(values) (R7)
  - 21 rt[i] [recorded, exit with n = i+1]
  - 22 hs[i+1] = hn[i]
- after the loop, exit B, bad[n−1]:
  - 23 y[j] = +y0[j]
  - 24 dydt_out[j] = +d1[n−1][j]
  - 25 t = +t0
  - 26 out = +gl[n]
- exits C/D:
  - 27 y[j] = +y1[n−1][j]
  - 28 dydt_out[j] = +d1[n−1][j]
  - 29 t = +tn[n−1]
  - fl, h_next, status (R7)
  - 30 out = +gl[n]

The reverse sweep is the exact mirror, and `adj(hs[0]) = +h` closes the else arm.

TBR:
- g0 and dt are live.
- b0 is recorded once. fr and bad0 are recorded once on every path; they are now declared without initialisers and assigned in both arms, so finding 1 is fixed.
- r and k1[j] (stmt 4) are recomputed identically by `hydro_rhs_adj`.
- gl[0] and k1[j] (else arm) are live.
- hs, hc, gl, y1, d1 and tn are stored per iteration in std::deque (R5). e and hn are R7 values, stored per iteration.
- bf, bad and rt are recorded per iteration, and n is recorded.
- The value views, now including `fl`, are forward sweep only (finding 5).
- No external state is updated, so there is no snapshot.
- h_next and status are no longer on the TBR line (finding 3).

Args: t0: private, y0: private, h: private, t1: private, dydt_in: private, rho_guess: private, Mtot: private, y: private, dydt_out: private. `t` is dropped from the ARGS line (finding 4).

Depends on: hydro_rhs, rkf45_step, rkf45_hnew

Tests (`ctest -R adjoint_evolve_step -V`: 22 cases, 29672 assertions, all passing):
- V1 max rel err 7.20e-9 (final in); the other cases are 4.2e-10–8.0e-10. The new cases give 0 (badstep in / badstep out).
- V2 max abs err 1.42e-14 (final out), condition factor 1 everywhere. The new cases give 2.2e-16 (badstep in) and 0 (badstep out).
- V3: ok for all 22 cases, including badstep in and badstep out.

Status: review

Judgement calls:
- **New exit-B test (finding 2).** The new `badstep` case, for both dir values, uses reuse = 1, eps_rel = 1e-2, P ∈ [1e12, 8e12] and h ∈ [5e24, 2e25]. dP/dm ∈ [−1e-10, −3e-11] for both directions (one negative range, not the usual per-direction sign). So the stage-2 pressure is at most about −2.9e13, eos_density returns NaN, and the first attempt fails the finiteness test. In these cases the wrappers report `dydt_out` as 0 in the forward and seed it with 0 in the adjoint. V1, V2 and V3 then check y, t and the density on the 8 random points.
- **Exit B not confirmed by a direct status check.** A scratch program that would assert status == 2 on the badstep domain was blocked: the sandbox would not let me write outside the repo. I rely on the reasoning instead:
  - with reuse = 1, exit A cannot happen;
  - the pressure bound above leaves a wide margin;
  - V1's error is exactly 0 in both badstep cases, which only the identity map y = y0, t = t0, ρ = rho_guess gives (exits C/D would have nonzero ∂y/∂h).
- **Old REJECT note left in the registry.** `reviewer_notes` still holds the previous REJECT text. That field belongs to the main agent, so I did not edit it.
- **`fr = false` in the else arm.** It is never read there; I added it because the reviewer asked for it. It gives fr a value on every path.

`check_stale.py` reports registry OK with no STALE (transitive) entries. Only `integrate_layer` and `shot_residual` are listed, as PENDING, as before. Nothing was committed.