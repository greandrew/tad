## integrate_layer_adj
Files: none changed. `/tmp/aad-study/C-integrate_layer-full-r4/src/adjoint/integrate_layer_adj.hpp`, `/tmp/aad-study/C-integrate_layer-full-r4/tests/adjoint/test_integrate_layer.cpp` and `adjoints.toml` are as the reviewer left them. I made a scratch diagnostic file in `build/` and deleted it.
SSA: not re-derived. I stopped at step 1 because the defect is not in this function. The reviewer found the body to be an exact mirror, and R3 requires the `evolve_step_adj` call that brings the NaN in.
TBR: unchanged from the reviewed version.
Args: m0 private, y0 private, h0 private, rho0 private, m_end private, Mtot private, out private (existing ARGS line, unchanged).
Depends on: evolve_step, hydro_rhs, rkf45_step, rkf45_hnew, eos_density (unchanged).
Tests (rebuilt and rerun, current tree): V1 max rel err 7.88e-7 (A–E, H, I; B is the largest) | V2 max abs err ≤ 1.6e-13 in A–I and K, **fail in J**: ⟨x̄,ẋ⟩ = NaN at all 9 points | V3 ok in A–I, **fail in J**: x̄ = NaN in slots 0–5.
Status: **failed (left as it was, not set to review).** Setting review with case J still failing would misstate the result.

Judgement calls / why I stopped:

1. **The fix needs forward changes to other functions, not a re-derivation of integrate_layer.** Following the finding means editing forward code in two verified functions that also run on device. Then hydro_rhs, rkf45_step, evolve_step and integrate_layer all need re-deriving, leaves first. derive-adjoint step 7 says those are separate runs. Choosing and changing the forward design is a decision for you or the main agent, not a mechanical derivation, so I have not made it.

2. **Changing only rkf45_step/evolve_step would not fix it; hydro_rhs must change too.** The call that first returns NaN has to stay in the forward sweep, because that is where the failure is detected. So its mirror `hydro_rhs_adj` always runs over the NaN density, and even with zero seeds it produces NaN:
   - In `hydro_rhs.hpp:48/53` (`dydx[0] = ±1/(4π y0² rho)`), the partials with respect to `y[0]` and `rho` are NaN. The same happens in the `eos_dTdm_adj(…, rho, …)` call. This is the reviewer's own point 3, and it happens inside the stage that failed.
   - `eos_density_adj` itself is clean on J's path. With P < 0 its output is the constant `T(NAN)`, so nothing is pushed back.

   So a working fix needs, leaves first:
   - **(a) hydro_rhs:** record `finite(rho)` in a bool and make the non-finite arm assign constant `S(NAN)` to `dydx`, skipping the arithmetic.
   - **(b) rkf45_step:** record per-stage finiteness and skip the later stage, `y1` and `err` arithmetic once a stage fails. Otherwise, in `yt_{k+1} = y + h·(… + b·k_k)` the partial with respect to `h` is NaN, and the zero-seeded `adj(yt…)`/`adj(y1)` still push 0·NaN into `h.a`.
   - **(c) evolve_step:** re-derive only because it becomes transitively stale. Its statements after badfunc (`dydt_out = +d1`) are identity nodes and need no forward change.
   - **(d) integrate_layer:** re-derive with case J unchanged.
   - **Tests:** a non-finite case for hydro_rhs and rkf45_step, and a badfunc case with live seeds for test_evolve_step, as the reviewer asked.

   I got this from reading the code. I could not run the scratch program because executing it needed approval.

3. **A related risk outside case J:** when `eos_density_adj` fails to converge, its output is `T(NAN)` but its reverse loop still runs over the stored iterates. If an iterate is non-finite (the loop exits on `!finite(rho)`), the same 0·NaN leak can happen. Whoever redesigns the forward code should check this path too.

4. **Transitive effect:** changing hydro_rhs makes rkf45_step, evolve_step, integrate_layer and shot_residual (pending) stale. rkf45_step and hydro_rhs are device (AAD_HD) functions, so their V4 device tests need rerunning as well.

To continue, I need approval to change the forward code of `src/forward/tierC/hydro_rhs.hpp` and `src/forward/tierC/rkf45_step.hpp`, followed by separate `/derive-adjoint` runs in this order: hydro_rhs → rkf45_step → evolve_step → integrate_layer.