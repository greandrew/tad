## eos_dP_fd_adj
Files: none written or changed. I stopped before step 4 because the fix needs changes I'm not allowed to make. The existing `/tmp/aad-study/C-eos_dP_fd-full-r4/src/adjoint/eos_dP_fd_adj.hpp` and `/tmp/aad-study/C-eos_dP_fd-full-r4/tests/adjoint/test_eos_dP_fd.cpp` are unchanged.
SSA: 1 eps, 2 h_rho, 3 h_T (constexpr, R7) · 4 b0 = (wrt == 0) · 5 x = +rho | +Temp · 6 h (plain T) · 7–18 per b0 arm: z{m1,p1,mh,ph} = x ∓ h, x ∓ h/T(2); E.. = eos_press(z.v, …); f.. = E.. − P · 19 r3 · 20 r5 · 21 e3 · 22 e5 · 23 dy · 24 r_0 = r5/h · 25 trunc · 26 round · 27 error (plain T) · 28 b1 · in the b1 arm: 29 h_opt = h·pow(round/(2·trunc), 1/3); 30–41 w/G/g at h_opt (b0 arms); 42 q3; 43 q5; 44 f3, 45 f5, 46 dy_opt (plain T); 47 r_opt; 48 trunc_opt, 49 round_opt, 50 error_opt (plain T); 51 b2 · 52 out = +r_opt when b1 && b2, +r_0 otherwise.
TBR: every local (stmts 1–51) stays live under R1/R2. b0, b1 and b2 are recorded once (R4). There are no loops and no external state.
Args: rho: private, Temp: private, P: private (phase and wrt are R7)
Depends on: eos_press
Tests (current adjoint, rebuilt and rerun): V1 max rel err 2.31e-6 (wrt ρ, phase 2; fails in all 7 wrt-ρ specs, wrt T ≤ 1.9e-7 passes) | V2 max abs err 1.52e-9 (wrt ρ phase 4; wrt T ≤ 2.6e-12) | V3 fail in all 14 specs. All 145 failing V3 assertions are the doubling check; `y.a == 0`, `y.v` and inputs-unchanged all pass.
Status: failed, left as it was. I did not set it to `review` because steps 6–7 require passing tests, and I did not run `--update`.
Judgement calls: I stopped instead of rewriting.

**Why I stopped:**
- **My reproduction matches the reviewer's.** Its finding 5 says the adjoint mirrors the forward statement for statement. I checked it against the forward and the canonical forms and agree.
- **The V3 failures show the conditioning problem directly.** Many are on P̄, whose exact value is 0 because P cancels in every difference. Example: xbar1 = 8.5e-13 and xbar2 = 8.5e-13, because each of the second call's ±(4/3)/h ≈ 1e4 contributions rounds away against the running sum. No rewrite of the adjoint or the test can pass a 1e-14 bound on a sum of 1e4-sized terms.
- **Finding 3 (the `aad::max` tie at stmt 23) has no reachable test point.** It needs |r5| == |r3| exactly in floating point, and I can't aim input values at that.
- **Finding 4 needs no action.**
- **I didn't test the arithmetic in higher precision.** I tried to compare the V2 gap in double and long double in a scratch file under `/tmp/eos_scratch/`, but permission to write it was not granted.

**What is missing, and each option is outside what I may do:**
1. **A condition-aware bound for V1–V3 in DESIGN.md §9**, like V4's `c` factor. Suggested scales are the sum of absolute contributions per leaf, or the `f<dual>` rounding deviation. It would also need a matching change to `tests/adjoint/verify.hpp` (`tol::` and the three drivers) and to `.claude/skills/aad-semantics`. All three are files I may not edit.
2. **Or a restructured forward.** For example, `eos_density` and `eos_dTdm` could take the exact tangent instead of differentiating through GSL's central difference. That changes a ported MAGRATHEA/GSL function and its dependents (`eos_density`, `eos_dTdm`, `shot_residual`), so it is a design decision for you, not a derive-adjoint step.

Once either exists, `eos_dP_fd` can go through derive-adjoint again. That run should also re-check finding 2: whether stable V1 points exist on arm B, arm C for wrt T, and arm C for wrt ρ in phases 0 and 6.

`check_stale.py` exits 1. The only non-informational line is `FAILED: eos_dP_fd`. There are no STALE entries; eos_density, eos_dTdm, hydro_rhs, rkf45_step, evolve_step, integrate_layer and shot_residual are PENDING.