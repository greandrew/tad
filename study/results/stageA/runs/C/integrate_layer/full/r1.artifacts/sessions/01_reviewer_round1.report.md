## Review: integrate_layer_adj — REJECT

Only the test is at fault. The adjoint body is correct as far as I can check it, and every test run passes. I'm rejecting because the test never reaches several branches of this function, which step 3 requires. One of those branches is easy to reach.

**Independent SSA/TBR agree: yes.** My own step-1 analysis matches the adjoint on every point:
- **Differentiated state:** m, y, rhot, gx, gM, gy, grho, dydt, and the crossing values hc, g0, g1, s, gs, slope, gb, kb, ye, yb, db. After the first `evolve_step` call, h only ever carries constants.
- **Plain `T` (R7):** dm, size, hmax, pM/pP/pT and the boundary coefficients.
- **Loops:** the outer while loop and the do-loop are host-only, with deque storage and the counts `n` and `nd[i]` recorded. The Newton loop is bounded by `nb_max = 8`, with `nbn[i]` recorded.
- **R6:** not applicable; there is no in-out slot.
- **ARGS:** m0, y0, h0, rho0, m_end, Mtot, out, all private; shared is empty. The adjoint's ARGS line says exactly this.
- **Math:** the abs calls only feed the break test, so they have no derivative role. The min/max Newton clamp is the only kink in the partials table that matters here.

**Rules: R1 ok R2 ok R3 ok R4 ok R5 ok R6 n/a R7 ok R8 ok R9 ok**
- **R3:** I checked the mirror arm by arm and found no mismatch. That covers the retry arm, the accepted-step arm, each do-loop pass (restore vs grid, the step that fails the finiteness check, rejected vs accepted), the crossing block, the Newton loop (bounded, `nbn[i]` recorded, reversed with no exit test), the final assignment of the four outputs, and the initial state.
- **Composite calls:** `evolve_step_adj`, `hydro_rhs_adj`, `rkf45_step_adj` and `eos_density_adj` sit at the mirrored positions, with argument order matching their signatures. No argument is passed as an in-out slot.
- **R8 and R9 greps:** no `ad<T>` object is copied and no forbidden tokens appear.
- **Signature (§4):** matches the forward.

**Tests (my run, `ctest -R adjoint_integrate_layer`): all 5406 assertions pass.**
- **V1:** worst relative error per case ranges from 2.2e-11 to 6.4e-8. The highest are the mantle phase-crossing cases: 4.3e-8 and 6.4e-8.
- **V2:** absolute error at most 2.0e-15, condition factor 1 in all 9 cases.
- **V3:** ok in all 9 cases.
- I could not hash-check `tests/adjoint/verify.hpp` against a reference because that command was blocked. The test does include it, calls only its drivers, and sets no tolerance of its own.

**Findings**
1. **The q == 6 (PPv) boundary arm is never reached, though it is easy to reach.** The code is at `src/adjoint/integrate_layer_adj.hpp:403-407` (forward line 227), and the mantle cases at `tests/adjoint/test_integrate_layer.cpp:76-87` only reach q = 5, 4 and 3. Fix: add an inside-out mantle case starting in PPv (phase0 = 6) that crosses P = 112.5 + 7e-3·T GPa, for example P0 ≈ 1.32e12 µbar at T ≈ 2500 K. It needs V1 random points plus a V2/V3 point.
2. **Other branches no point reaches, which the test header admits (`test_integrate_layer.cpp:36-38`):**
   - the do-loop step that fails the finiteness check (adj:338-346, reverse 608-612);
   - the do-loop step the step control rejects (adj:366-371, reverse 617-619);
   - a crossing step whose ends don't bracket the boundary, i.e. `cs && !xb` (adj:442-445 and 481-489);
   - the Newton fraction hitting its min/max clamp (adj:465 and 566). This is the kink from `partials.md`, so step 1 requires a test point for it.

   Fix: add V2/V3 points that reach these paths. Where a path truly can't be reached, write the argument into the test header instead of just saying "not reached". Leaving out the failure exits is fine, since their NaN outputs can't be checked.
3. **The Fe-core crossing has V2/V3 points only, no V1** (the `line1` arms, adj:396-402; test:28-33). The test explains why: at this crossing the forward's derivative differs from finite differences by 1.3e-6 at ode_tol = 1e-10. That is a property of the forward, not an adjoint bug, since V2 matches the tangent to 5e-15. But it contradicts the forward's documentation, which claims agreement to about 300·ode_tol (`src/forward/tierC/integrate_layer.hpp:66-68`). The main agent should add a note there about the phase line that runs nearly parallel to the adiabat. This does not block the verdict.
4. **Format finding: the TBR line has prose beyond its items** (adj:76). Examples are "recomputed identically by evolve_step_adj", "forward sweep only except phase[i] (R7 argument of the callee adjoints)" and "rewritten identically by rkf45_step_adj". Fix: cut each item down to `<local> (stmt k) stored per pass | recorded (R4/R5) | R7`. This does not block by itself.
5. **Not blocking:** `ha[i]` is an `ad<T>` that only ever holds a constant and only feeds `wh[i][0] = +ha[i]`. It could simply be `wh[i][0] = T(ehn[i])`. The `wh` and `h[i≥1]` entries need to stay `ad<T>`, because the callee adjoints take h as `ad<T>&`.

**Summary for reviewer_notes:** Adjoint body is correct (independent SSA/TBR agree; R1–R5 and R7–R9 ok, R6 n/a; mirror checked arm by arm; V1 ≤ 6.4e-8, V2 ≤ 2e-15, V3 ok on 9 cases), but rejected on test coverage: no point reaches the q==6 PPv arm (easy to reach), the do-loop rejected/non-finite fixed steps, the non-bracketing crossing, or the Newton min/max clamp; format finding for prose on the TBR line; fix is in the test only.