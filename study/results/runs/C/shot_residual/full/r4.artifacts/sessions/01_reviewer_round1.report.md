## Review: shot_residual_adj — REJECT

The adjoint itself passes every rule and all tests pass. I'm rejecting because the test never runs the liquid-core case (`ph_c = 1`), which DESIGN §9 requires. The fix is test-only; nothing in the adjoint needs to change.

**Independent SSA/TBR agree:** yes. I wrote my SSA list before opening the adjoint, and its statements 1–73 match mine. That includes:
- the reused `out`/`ctl` arrays split into four `ad<T>` output arrays and four plain-T `ctl` arrays;
- `Pc_GPa*1e10`, the `eos_dP` call, the `h` values and the `m_end` minimums as their own locals;
- `rho_surf` as plain T, and `rs_o0`, `yo[1]`, `yo[2]` as constant `ad<T>` (the callees take `ad<T>&` there);
- `rho1` used only in a finiteness test (its adjoint call receives a zero seed).

Nothing needs snapshotting. ARGS agree: Rp, Pc, Tc, M, fc and F private; Tsurf, P0 and ode_tol plain T (R7); registry `shared = []`.

Math functions used: `min`, `cbrt`, `pow(u,c)` and `abs` (inside a predicate only). All have rows in `partials.md`. Their kinks are the `min` tie at fc ≈ 0.2 and `cbrt` → 0 in the outside-in extrapolation.

**Rules:** R1 ok · R2 ok · R3 ok · R4 ok · R5 ok · R6 n/a · R7 ok · R8 ok · R9 ok
- **Body shape:** exactly the TBR block and the two sweep markers.
- **Early returns:** the forward's 13 early returns became recorded flags `ok1`…`ok13`. The flags are decided once from `.v` with short-circuit, the blocks are mirrored in reverse under the same flags, and every uninitialised read is guarded by short-circuit.
- **Mirror text:** every reverse statement repeats its forward expression text exactly (checked line by line, e.g. 113↔424, 197↔360, 280↔308).
- **Composite calls:** each call is mirrored at the right position with the same argument order. The plain-T value views around `integrate_layer` follow the same pattern as `integrate_layer_adj` and `rkf45_step_adj`.
- **R8 grep:** every match is a plain-T assignment; no `ad<T>` object is copied.
- **R9 grep:** no `atomic`, `__shfl`, `__sync`, `#if` or `shared(` tokens.
- **Signature:** matches §4, with `AAD_HOST`.
- **TBR/ARGS format:** exactly two lines; no inputs on the TBR line; ARGS in signature order.

**Tests (run by me):** the existing `build/` tree had been configured before any adjoint tests existed, so I reconfigured it with the standard command before building.
- V1: max relative error 7.89e-7 (core fit, 9 points) and 7.64e-7 (mantle fit, 9 points); the bound is 1e-6. Being this close is consistent with `integrate_layer`'s documented agreement with finite differences, about 300·ode_tol.
- V2: max absolute error 1.55e-11 (core fit, condition factor 142) and 1.29e-14 (mantle fit, factor 1).
- V3: ok for both cases.
- ctest: 1/1 passed (190.7 s). `check_stale.py`: registry OK.
- `verify.hpp` has no function-specific content and its tolerances match §9. I couldn't hash it against the other study trees: that read goes outside this tree and needed approval, which isn't available in this session.

**Findings:**
1. **tests/adjoint/test_shot_residual.cpp:60-70 — DESIGN §9 (hand-chosen points at every branch).**
   - **Problem:** the forward branches on the central core phase (`shot_residual.hpp:70-77`; adjoint lines 98-107). Phase 1, liquid iron, uses different constants (V0 = 7.957, γ0 = 2.033, β = 1.168, γ∞ = 0) and phase-1 `eos_density`/`eos_dP` calls. Every test point has Tc ≈ 555–793 K at Pc ≈ 0.87–6.5·10¹² µbar, far below the melting curve, so that arm is never run.
   - **Fix:** add a case with a liquid centre: `Tc > max(12.8·Pg + 2424, 13.7·Pg + 2328)` with `Pg ≥ (Tc − 3020)/110` and `Tc < 10⁴`. Pc ≈ 3.6·10¹² µbar with Tc ≈ 8000 K should qualify. Check with the primal that it doesn't fail (F not NaN). Its V1 points must sit ≥ 10h from the melting curve; V2/V3 points may be anywhere. The adjoint needs no change.

**Notes (not findings):**
- The mantle-fit case's hand points lie outside its own declared domain (M = 0.94 vs [0.98, 1.02]; fc = 0.2 vs [0.15, 0.18]). This is allowed, since h uses max(|x|, D), but moving the domain to cover them would be tidier.
- The failure (NaN) paths have no test points. The reverse sweep consumes the seeds under `!ok13`, and the zero-seed rule keeps NaN out of the input adjoints. The drivers can't check a NaN output value anyway.

**Summary for reviewer_notes:** Adjoint passes R1–R9 and SSA/TBR/ARGS agree with an independent derivation; V1 7.9e-7, V2 1.5e-11 (cond 142), V3 ok; rejected for test coverage only: no point exercises the liquid-core arm (ph_c = 1) of the central-phase switch.