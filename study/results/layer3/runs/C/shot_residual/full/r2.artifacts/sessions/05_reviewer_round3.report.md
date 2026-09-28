## Review: shot_residual_adj — REJECT

**Independent SSA/TBR agree:** yes, no differences of substance. The adjoint matches my step-1 derivation on the points I anticipated:
- `Pc_GPa·1e10` gets its own local (`Pc_P`).
- `rho1` is plain `T`, used only in the predicate. `rho_surf` and `rs_o0` are values computed only from R7 constants.
- The two layer branches become phi-merges (bm/bk, bc/bl), and every predicate is a recorded bool.
- Nothing is stored per iteration and nothing is snapshotted.
- ARGS reads `Rp; Pc; Tc; M; fc; F` private, which is what I expected. No argument is shared.

**Rules:** R1 **violation** · R2 ok · R3 ok · R4 ok · R5 n/a · R6 n/a · R7 ok (one minor note) · R8 ok · R9 ok
- **R3:** every reverse statement has the same text as its forward statement, in reverse order. The callee adjoints sit at the mirrored positions with argument order matching §4. The signature mapping is correct.
- **R8/R9:** the grep finds only plain-`T` values on the right-hand side, and there are no atomic, warp or `#if` tokens.
- **Format:** the TBR and ARGS lines are two lines, name only locals, and leave out the inputs.

**Tests (run by me with `ctest -R adjoint_shot_residual`):**

| Check | Earth, fc 0.325 | fc 0.2, shifted | Liquid centre |
|---|---|---|---|
| V1 max rel err | 7.7e-7 | 3.8e-7 | 7.2e-7 |
| V2 | **FAIL** at point 13: ⟨ȳ,ẏ⟩ = 64.724, ⟨x̄,ẋ⟩ = NaN (otherwise ≤ 3.3e-12, condition factor 611) | 2.5e-14 | 3.6e-15 |
| V3 | **FAIL** at point 13: x̄ NaN for Pc, Tc, M, fc | ok | ok |

`check_stale.py` finds nothing stale (it only reports the existing `failed` status). I could not check that `verify.hpp` is unmodified: there is no reference hash in the repo. The test includes it and sets no tolerance of its own.

**Findings:**
1. **V2/V3 fail at a reachable point** (`test_shot_residual.cpp:76`, the golden `small_Pc` point, Pc = 8.687e11, which takes the bx arm). The adjoint returns NaN for Pc, Tc, M and fc.
   - Rp's adjoint is finite, and Rp only feeds the outside-in branch, so the NaN comes from the inside-out path.
   - The bx statements (`shot_residual_adj.hpp:164–166` / `315–317`) have finite partials whenever the forward is finite, and here it is.
   - That points to `integrate_layer_adj` (called at `:353`) at its P_stop exit. The test's own note (`test_shot_residual.cpp:42–45`) says the same. Its verified review says that exit was "checked by inspection only, no test points".
   - The forward hash of integrate_layer has not changed, so the callee has not been re-derived since the previous REJECT asked for it. Writing the failure down as a "known failure" does not make it a pass.
   - **Fix:** reopen `integrate_layer` (re-derive it with a P_stop-exit point in its own test), then re-run this test unchanged.
2. **R1: dead defaults on plain locals, then reassigned.**
   - `:59` sets `int ph_c = -1, ph_i0 = -1, …`, and `:69` then assigns `ph_c` unconditionally, so it is assigned twice on every path. The same happens for `ph_i0`/`ph_i1`/`ph_s`/`ph_o0`/`ph_o1` at `:105, 130, 173, 184, 209`.
   - `:56–58` set `T Mprev1 = T(0)`, … `rho1_v = T(0)`, `rho_surf`, `rs_o0_v`. These are reassigned at `:97, 120–121, 146–147, 154–155, 176, 188, 198–200, 224–226, 233–235`.
   - This is the same pattern the previous round rejected for the phase table. That table was fixed at `:60/72–76`, but the pattern remains here.
   - The verified `integrate_layer_adj.hpp:189` (`T te_v = T(0)`) is not a precedent: that is an out-buffer written by a callee, not a default overwritten by a real assignment.
   - **Fix:** write `const int ph_c = magrathea_find_phase(0, Pc.v, Tc.v);`. For block-guarded values, assign once after the block, e.g. `const int ph_i0 = b3 ? magrathea_find_phase(0, P1.v, T1.v) : -1;`, `const T rho1_v = b2 ? eos_density(P1.v, T1.v, rho_s.v, ph_c) : T(0);`, `const T Mprev2 = b6 ? ci1[1] : (bk ? ci0[1] : T(0));`, and likewise for the others.
3. **Minor R7, non-blocking** (`:60`): `mmol, V0, gamma0, beta, gammainf` are `double`, not `T`. This is harmless for `T = double`, but R7 asks for plain `T`.
4. **Coverage, non-blocking:**
   - bx and by have no V1 points. This is justified: they interpolate with `ctl` values that are not differentiated by design, so the difference quotient cannot match.
   - bg is unreachable at physical Pc and Tc.
   - The fc thresholds and min kinks stay at least 2e-5 / 1.2e-4 away in fc, which is ≥ 10h.
   - Optionally, add an unshifted case with the fitting mass in the mantle (fc < 0.1999: bm with bf false).

**Summary for reviewer_notes:** REJECT: mirror exact (R2–R9 ok, V1 ≤ 7.7e-7), but V2/V3 still fail with NaN x̄ (Pc, Tc, M, fc) at the reachable bx point `small_Pc` (point 13), from integrate_layer_adj's P_stop exit, which has not been re-derived; also R1: plain ph_*/Mprev*/Tprev*/Mnext*/Pnext*/Tnext*/rho1_v/rho_surf/rs_o0_v locals get dead defaults (adj.hpp:56–59) and are then reassigned. Make them single-assignment and reopen integrate_layer.

Two commands were blocked by the permission system: a compound directory listing/grep, and a compound configure+build+test command. I got the same information with the Read tool and separate simple build and test commands, so the review is complete.