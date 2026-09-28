## shot_residual_adj
I did not move this back to `review`: it's blocked on `integrate_layer_adj`. The entry stays `failed` and `adjoint_shot_residual` currently fails. On the P0 = 1e5 inside-extrapolation path the f<dual> tangent is finite, but the adjoint returns NaN. The NaN comes from `integrate_layer_adj`, not from this adjoint. Per finding 2, `integrate_layer` needs to be marked `failed` and re-derived before this function can be approved.

Files:
- `/tmp/aad-study/C-shot_residual-full-r4/src/adjoint/shot_residual_adj.hpp` (changed): the TBR line is rewritten and the explanations moved into the header comment ("TBR notes", which also lists the statement numbers). The body is unchanged.
- `/tmp/aad-study/C-shot_residual-full-r4/tests/adjoint/test_shot_residual.cpp` (changed): new hand points in the core case, and the header updated.
- I used a temporary probe `tests/adjoint/test_shot_residual_diag.cpp` and `build/probe_sr/`. Both are deleted and CMake is reconfigured.

SSA: 1 Mc; 2 Mm; 3 Mtot; 4 Mfit0; [bfit] 5 Mfit; [ph_c, ok1] 6 ng_c; 7 rho_c = eos_density; [ok2] 8 M1; 9 r1; 10 P1; [brg] 11 rho_g; 12 Pc_GPa; 13 Pcs; 14 rho_s = eos_density; 15 Vc; 16 gam; 17 dTdV; 18 dPr = eos_dP; 19 dTdP; 20 T1; [rho1, ok3] 21 yi; [ph_i0, ok4] 22 ng_i0; 23 rs_i0; 24 h_i0; 25 me_i0; 26 oi1 = integrate_layer (+ctl_i1); 27 mi1/Ri1/Pi1/Ti1; [ok5, bman] 28 ym; [ph_i1, ok6] 29 ng_i1; 30 rs_i1; 31 h_i1; 32 me_i1; 33 oi2 = integrate_layer (+ctl_i2); 34 mi2/Ri2/Pi2/Ti2 (else: copies, ctl_i2 = ctl_i1); [ok7, bexi] 35 MlI; 36 rlI; 37 Ri3; 38 Pi3; 39 Ti3; [ph_s, ok8, rho_surf, ok9] 40 yo; 41 mo0; 42 h_o0; [ph_o0, ok10] 43 rs_o0; 44 me_o0; 45 oo1 = integrate_layer (+ctl_o1); 46 mo1/Ro1/Po1/To1; [ok11, bcor] 47 yc; [ph_o1, ok12] 48 ng_o1; 49 rs_o1; 50 h_o1; 51 me_o1; 52 oo2 = integrate_layer (+ctl_o2); 53 mo2/Ro2/Po2/To2 (else: copies, ctl_o2 = ctl_o1); [ok13, bexo] 54 MlO; 55 Ro3; 56 Po3; 57 To3; 58 F[0..2] (T(NAN) if !ok13).

TBR:
- Every `ad<T>` local is `(stmt k) live` (R1, no overwrites).
- ctl_i2[j] (stmts 33, 34) and ctl_o2[j] (stmts 52, 53) are live; they are the only plain-T locals the reverse sweep reads.
- bfit, brg, bman, bexi, bcor, bexo and ok1–ok13 are recorded once (R4).
- Following findings 3–8, the line no longer lists constants, phase ids, value views, rho1/rho_surf or F[j], and has no prose.

Args: Rp private, Pc private, Tc private, M private, fc private, F private (unchanged; the reviewer confirmed it).

Depends on: eos_density, eos_dP, integrate_layer.

Tests (`ctest -R adjoint_shot_residual -V`, 387 s):
- **V1:** max rel err 1.35e-07 (core, 10 points including the liquid centre), 1.52e-07 (mantle), 5.15e-07 (extrapolation).
- **V2:** max abs err 1.34e-11 (core, condition factor 34.4), 1.11e-14 (mantle), 5.82e-11 (extrapolation). The core figure leaves out the two P0 = 1e5 points, which fail: ⟨x̄,ẋ⟩ = NaN against ⟨ȳ,ẏ⟩ = −1.62e6 and −4.41e7.
- **V3:** core fails on the same two points (8 checks: the Pc, Tc, M, fc adjoints are NaN); mantle ok; extrapolation ok.
- Overall 10 of 1226 assertions fail, all at those two points.

Status: failed (unchanged). I deliberately did not set it to `review` and did not run `--update`; the forward is unchanged and `check_stale.py` reports no STALE entries, only this FAILED one.

Per finding:
1. **Liquid centre (fixed).** V1 point Pc = 4.3e12, Tc = 9000 K: 781 K above the binding melting line (13.7·430 + 2328 = 8219 K), with h(Tc) ≈ 0.055 K. V2/V3 points at Tc = 9000 and 8250 K. All pass, and in probes dual, adjoint and FD agree to about 1e-7.
2. **P0 = 1e5 inside extrapolation (points added; they fail, blocked on the callee).** Points Pc = 8.7e11 and 2.2e11 at P0 = 1e5.
   - The f<dual> tangent is finite there, e.g. dF/dM = 1.215, 2.142, −1.493 at 8.7e11, matching FD to about 1e-7.
   - Called alone on the first inside-out call (dir +1, layer 0, P_stop = 1e5; end point P = 27736 µbar), `integrate_layer_adj` returns NaN for m0, y0[0..2], h0 and rho0 under every single output seed. That includes out[0], whose tangent is exactly (1, 0, …, 0). The same call with P_stop = 1e10 matches the tangent.
   - `eos_density_adj` at the end point is finite, so that isn't the source.
   - My unverified guess: a discarded retry or trial step in `integrate_layer_adj` has non-finite partials, and a zero seed times those partials gives NaN (0·inf). This fits the reviewer's side note and the "retry arm checked by inspection only" note on `integrate_layer`.
   - I kept both points on purpose, as finding 2 asks. Once `integrate_layer` is re-derived, `adjoint_shot_residual` should pass unchanged.
3. **TBR format (fixed)**, as described under TBR above.

`check_stale.py` reports no STALE (transitive) dependents.

Judgement calls:
- **Registry status left at `failed`.** The task said to leave it at `review`, but `review` means V1–V3 passed, and finding 2 says this function can't be approved until `integrate_layer` is re-derived. The main agent decides from here.
- **No new test cases.** I put the new hand points into the existing core case, which already runs at P0 = 1e5. A new case would add 8 random points and about 2 minutes of runtime.
- **Scratch probe location.** Writing and running probes outside the repo was blocked, so I used a temporary globbed test file and deleted it afterwards.
- **Harness blind spot.** The `V2 max abs err` summary line doesn't show NaN errors, because `std::max` drops NaN. The per-point CHECK still fails.