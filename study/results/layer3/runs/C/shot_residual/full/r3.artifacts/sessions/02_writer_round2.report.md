## shot_residual_adj
**Blocked: not registered.** I didn't move the entry to `review`. The fix for finding 1 is in a dependency, `integrate_layer_adj`, which needs its own derivation run.

Files:
- Changed: `/tmp/aad-study/C-shot_residual-full-r3/tests/adjoint/test_shot_residual.cpp`. I added the two golden bex points (Pc/5 = 868746155267.51465 and Pc/20 = 217186538816.87866 at the root's Rp, Tc, M = 1, fc = 0.325) as V2/V3 points of case "earth". I added a case "liquid core" (Pc 4.30–4.40e12, Tc 8500–9500 K, U[Tc] = 2¹³) and updated the header comment.
- Unchanged: `/tmp/aad-study/C-shot_residual-full-r3/src/adjoint/shot_residual_adj.hpp`. The forward hash still matches, and neither finding is in its body. The reviewer passed it on R1–R9, and its bex arm (fwd 236–242 / rev 393–398) has finite partials wherever its forward value is finite.
- `adjoints.toml`: not touched.

SSA: unchanged from the current adjoint, statements 1–57:
- Fitting mass: Mc, Mm, Mtot, Mfit0, Mfit (bfit).
- Central ball: rg_c, rho_c, M1, r1, P1, rho_g (bg), Pc_GPa, Pc_s, rho_s, Vc, gam, dTdV, dP_s, dTdP, T1.
- Inside-out: yi, rg_i0, rs_i0, h_i0, me_i0, `integrate_layer` → oi0, mi1…Ti1; mantle arm ym … mi2…Ti2 (bml); extrapolation Mlast_i, rlast_i, Ri3, Pi3, Ti3 (bex).
- Outside-in: yo, mo0, h_o0, rs_o0, me_o0 → oo0, mo1…To1; core arm yc … mo2…To2 (bco); extrapolation Mlast_o, Ro3, Po3, To3 (bex2).
- Output: F[0..2]. Early returns become the guard chain ok1…ok13.

TBR: every local stays live (R1/R2). Callee outputs are recomputed identically by their `_adj`. `ctl`, Mprev/Tprev and Mnext/Pnext/Tnext are plain T (R7) with no reverse statement. No external state is updated in place.

Args: Rp private, Pc private, Tc private, M private, fc private, F private.

Depends on: integrate_layer, eos_density, eos_dP.

Tests (ctest `adjoint_shot_residual`: failed, 10 of 1404 assertions):
- **V1** max rel err: earth 8.11e-7, fit shift 5.82e-7, small core 7.81e-7, liquid core 8.14e-7 (all pass).
- **V2** max abs err: earth 7.00e-12 (condition factor 325.6), fit shift 7.1e-15, small core 7.5e-15, liquid core 1.73e-14.
  - V2 fails at earth point 10 (Pc/5): ⟨ȳ,ẏ⟩ = −6340.01 but ⟨x̄,ẋ⟩ = NaN.
  - V2 fails at earth point 11 (Pc/20): ⟨ȳ,ẏ⟩ = −1.604e8 but ⟨x̄,ẋ⟩ = NaN.
- **V3**: earth fails (x̄ is NaN in slots 1–4 = Pc, Tc, M, fc at both bex points). Fit shift, small core and liquid core are ok.

Status: failed (unchanged, left as the main agent set it). It is not `review`.

What the run established:
1. **Finding 1 is confirmed by execution**, not just by the old test comment. At both golden bex points the `f<dual>` tangent is finite and the adjoint gives NaN.
   - The NaN appears only in the adjoints of Pc, Tc, M and fc; Rp's adjoint is finite. Rp only enters the outside-in branch, so the NaN comes from the inside-out branch.
   - At these points Pi ≤ P0 after the core call, so the mantle arm is not taken.
   - The central ball is the same code that passes at every other point, and the bex arm's partials are finite. That leaves `integrate_layer_adj(M1, yi, …)` on a core segment that ends at its P_stop exit.
   - Likely mechanism, not confirmed: a dead value at the last grid point, such as `rt[n]` from `eos_density` at P ≤ 1e5 µbar, has a non-finite partial. Its zero adjoint then pushes 0·NaN into the state, while the tangent's NaN on that value never reaches `out`. I couldn't compile or run a standalone probe to pin down the exact statement (both commands needed approval, which isn't available here).
2. **Finding 2 is fixed**: the liquid-core case passes V1, V2 and V3.

What the main agent needs to do:
- Set `integrate_layer` to `failed`. That's the main agent's transition, not the writer's.
- Run `/derive-adjoint src/forward/tierC/integrate_layer.hpp::integrate_layer` and add a P_stop-exit case to `test_integrate_layer.cpp`. Its current header says that exit is untested ("loop-count kink for V1"), so the case would be V2/V3 only. A core segment from about 17–87 GPa ending at P ≤ 1e5 µbar reproduces this.
- If it turns out to be a 0·NaN from a dead leaf, the fix may need a DESIGN or library decision rather than a body change. That is outside the writer's remit.
- Then re-run this derivation. The adjoint body likely needs no change: rebuild, check that the bex points pass V2/V3, run `--update shot_residual` and set `review`.

`check_stale.py` reports only `FAILED: shot_residual`: nothing is stale, including transitively.

Judgement calls:
- I kept the bex points in the test even though they fail now, so finding 1 stays reproducible by ctest. They are V2/V3 only because the P_stop exit's last grid point comes from the step control (a loop-count kink).
- The liquid-core case has random points only. Its domain sits at least 144 K above the melting line (h_Tc ≈ 0.06 K) and at least 500 K below the 10000 K limit.