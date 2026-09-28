I stopped before registering: `shot_residual_adj` still fails V2/V3 at earth points 10–11, and the cause is outside it. The NaN comes from a dependency chain whose entries are all marked `verified`. I left the entry at `status = "failed"` rather than `review`, and did not run `--update`.

## shot_residual_adj
Files: changed `/tmp/aad-study/C-shot_residual-full-r3/src/adjoint/shot_residual_adj.hpp` (finding 2 only). The test `/tmp/aad-study/C-shot_residual-full-r3/tests/adjoint/test_shot_residual.cpp` is unchanged, with points 10–11 kept. The temporary diagnostics (`tests/adjoint/test_zzdiag.cpp`, `build/diag/`, printf lines) are deleted and the build is reconfigured.
SSA: unchanged from the reviewed body, which the reviewer confirmed agrees with an independent derivation.
- 1–5: Mc, Mm, Mtot, Mfit0, then Mfit on branch bfit.
- 6–20: central ball and adiabatic step (rg_c, rho_c=eos_density, M1, r1, P1, rho_g on branch bg, Pc_GPa, Pc_s, rho_s=eos_density, Vc, gam, dTdV, dP_s=eos_dP, dTdP, T1).
- 21–27: yi, rg_i0, rs_i0, h_i0, me_i0, oi0=integrate_layer, then mi1/Ri1/Pi1/Ti1.
- 28–34: mantle arm bml (ym, rg_i1, rs_i1, h_i1, me_i1, oi1=integrate_layer, mi2…Ti2).
- 35–39: inside-out extrapolation bex (Mlast_i, rlast_i, Ri3, Pi3, Ti3).
- 40–46: yo, mo0, h_o0, rs_o0, me_o0, oo0=integrate_layer, mo1…To1.
- 47–53: core arm bco (yc, rg_o1, rs_o1, h_o1, me_o1, oo1, mo2…To2).
- 54–57: outside-in extrapolation bex2 (Mlast_o, Ro3, Po3, To3), then F[0..2].
- Early returns are the recorded guard chain ok1…ok13.
TBR: unchanged. Every local is live under R1/R2; no external state is updated in place; the ctl-derived Mprev/Tprev/Mnext/Pnext/Tnext are plain T (R7). mmol, V0, gamma0, beta, gammainf are now `T` locals (R7 constants), as finding 2 asked.
Args: Rp private, Pc private, Tc private, M private, fc private, F private
Depends on: integrate_layer, eos_density, eos_dP
Tests: V1 max rel err 8.11e-07 (earth), 5.82e-07 (fit shift), 7.81e-07 (small core), 8.14e-07 (liquid core) | V2 max abs err 7.00e-12 / 7.11e-15 / 7.55e-15 / 1.73e-14 on the finite points, but **fail** at earth points 10 and 11 (⟨x̄,ẋ⟩ = NaN; ⟨ȳ,ẏ⟩ = −6340.01 and −1.60e8) | V3 fail (earth: x̄ NaN for Pc, Tc, M, fc at points 10–11), ok for the other three cases
Status: failed (not changed to review; V2/V3 do not pass)
Judgement calls: I did not set `review` and did not run `--update`. The skill tells me to, but the state machine defines `review` as "writer finished V1–V3", and that is not true here.

**Why finding 1 can't be fixed in shot_residual.** I checked with temporary ctest drivers.
- At point 10, `integrate_layer_adj` gets finite seeds and returns NaN for every input. It still does so with **all-zero seeds**. So the problem is not in this file's seeding or TBR. The NaN shows up only once `m_end` reaches the P_stop exit; at 0.99999 of that mass it is absent.
- The reviewer's first guess is ruled out: the last-point density is finite (ρ = 8.3996), and `eos_density_adj` with a zero seed pushes exact zeros.
- The real chain: near the surface the last `evolve_step` tries a step that overshoots to negative pressure. There `hydro_rhs` gives a NaN density, the step returns `badfunc`, and `integrate_layer` discards it and retries with half the step (its brt arm).
- In reverse, the mirror of that discarded trial runs `evolve_step_adj` → `rkf45_step_adj` → `hydro_rhs_adj` at the NaN state. With zero seeds, `hydro_rhs_adj` at P = −1e5 returns NaN for y[0] and y[2]; `rkf45_step_adj` and `evolve_step_adj` do the same for t0, h, y and k1. So every callee is a correct mirror, and 0·NaN on a path the forward throws away poisons the result.

**What is missing (not mine to change):** a rule for how the reverse sweep treats a discarded non-finite trial. There are two options, and choosing between them is a design decision:
- a library change so that `propagate` skips a zero seed (`include/aad/`, DESIGN §6);
- a DESIGN canonical form for recorded non-finite exits, after which `hydro_rhs`, `rkf45_step` and `evolve_step` would be re-derived, then `integrate_layer`.

Either way it needs test points on the `badfunc` path (evolve_step, and integrate_layer with dir = +1 stopping at P_stop), which none of those tests has now. Once that's done, rerun `ctest --test-dir build -R adjoint_shot_residual -V` unchanged; this adjoint should need no further edits.

`check_stale.py`: no stale entries, transitive or otherwise; only `FAILED: shot_residual`.