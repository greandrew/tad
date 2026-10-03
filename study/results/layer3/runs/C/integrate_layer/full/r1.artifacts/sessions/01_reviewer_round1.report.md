## Review: integrate_layer_adj — REJECT

The adjoint is correct as written: it matches the forward's own derivative and follows R1–R9. I reject it because its test fails V1 at two points. The cause is in the forward function, so the fix belongs there, not in the adjoint. The tests also never exercise several branches.

**Independent SSA/TBR agree:** yes. My analysis of the forward reached the same conclusions as the adjoint:
- **Stored per iteration:** everything carried from one outer iteration to the next (m, h, rhot, gx, gM, grho, y, gy, dydt).
- **Halving loop:** it has no cap and carries state, so its values need nested per-iteration storage, with the count recorded per outer iteration.
- **Newton loop:** it has a cap of 8, fixed-size storage, and a recorded count.
- **Branches:** every one is recorded as a bool from `.v`.
- **Non-differentiated values:** the step control, the phase ids and pM/pP/pT stay plain.
- **Callees:** the calls map to `evolve_step_adj`, `hydro_rhs_adj`, `rkf45_step_adj` and `eos_density_adj` in the same argument order. None of them takes an in-out slot: `dydt_in` is a const input and `dydt_out` is a separate output.
- **Arguments:** all private; `ctl` is a plain `T` output.
- **Math functions:** `abs` only feeds the Newton stop test. `min` and `max` clamp `s`, and both have rows in `partials.md`.

**Rules:** R1 ok · R2 ok · R3 ok · R4 ok · R5 ok · R6 n/a · R7 ok · R8 ok · R9 ok

- **R3:** I checked the order statement by statement in sections A–E, every branch arm, all three reversed loops, and the partial state left on each failure path.
- **R5:** the outer and halving loops use the host-only `std::deque` form, the Newton loop uses the bounded form. All reverse loops run n-1 … 0 with no exit test.
- **Signature:** matches DESIGN.md §4.
- **ARGS line:** correct.

**Tests (I ran `ctest -R adjoint_integrate_layer`; it took 133 s):**
- **V1:** fails.
  - core out 5.6e-10, core in 7.4e-10, mantle out Ol-Wds-Rwd 1.7e-7, mantle in PPv-Brg 2.7e-8.
  - core in hcp-liquid: **2 failures**, at point 3 (err 1.369e-6 > 1.245e-6) and point 5 (err 1.334e-6 > 1.243e-6), both for ∂T_out/∂T0.
  - The P_stop case skips V1 by design.
- **V2:** passes on all 6 cases, largest error 1.8e-12. So the adjoint equals the forward's `dual` tangent.
- **V3:** passes on all 6 cases.
- **ctest overall:** FAILED.

**Findings:**
1. **The test fails V1 (DESIGN §9).** Location: `tests/adjoint/test_integrate_layer.cpp:113-119`; the test's own header already records this failure at `:39-43`. Because V2 matches, the adjoint faithfully reproduces the forward's derivative, and the gap comes from `src/forward/tierC/integrate_layer.hpp:254,260-263`. When the chord estimate `s = g0/(g0-g1)` already passes the Newton stop test, no Newton step runs. `s` then carries the derivative of the chord's root, not of the true phase boundary. The test notes the gap does not depend on the finite-difference step and grows as `ode_tol` shrinks.
   - **Fix:** change the forward so `s` always gets at least one Newton step, for example by moving the stop test after the first update or adding a final unconditional Newton correction. Then its derivative is the true boundary's. Re-run `/derive-adjoint` afterwards.
   - Neither editing the adjoint nor dropping the two points is a valid fix.
2. **Missing test points for branches.** The test header (`:37-38`) admits some of these are untargeted:
   - the crossing step whose ends don't bracket the boundary (adjoint `:498-506`, `:602-609`);
   - the control rejecting a fixed step in the halving loop (`rjF`, `:360-364`, `:651-653`);
   - non-finite right-hand side in a fixed step (`b1F` / `!fnF`, `:332-338`, `:353-357`);
   - the badfunc halving retry (`bh`, `:233-250`, `:705-718`);
   - the layer-0 boundary's `line1 == true` arm (`:408-413`). The only layer-0 crossing is at about 125 GPa, which is above the 320/3 ≈ 106.7 GPa point where the two melting lines meet, so `cP = -12.8`, `c0 = -2424` never runs. That meeting point is also a kink with no test point;
   - the `min`/`max` clamp on `s` actually taking effect (`:480`).

   **Fix:** add points for each of these: a hot-core crossing below about 100 GPa, a halving case where the control rejects a step, and a non-bracketing crossing, as V2/V3 points where V1 can't apply. Any branch that genuinely can't be reached (possibly badfunc) should be justified in the test header.
3. **Format finding, TBR line (`src/adjoint/integrate_layer_adj.hpp:58`).**
   - It names the arguments `out[c]` and `ctl[c]`, which are not locals or external state.
   - It ends with the item "no external state updated in place, no snapshot", which names nothing.
   - Several items carry extra prose such as "values recomputed identically by evolve_step_adj".

   **Fix:** drop the `out`/`ctl` items and the closing item, and cut each item down to a name and a status.
4. **Registry entry (`adjoints.toml:423-433`).** For the main agent:
   - `status = "pending"`, where the workflow expects `review`.
   - `forward_sha256 = ""`.
   - `depends_on = []`, even though the adjoint calls `evolve_step`, `hydro_rhs`, `rkf45_step`, `eos_density` and `rkf45_hnew`, so stale-hash checks won't cascade to it.

   **Fix:** set `depends_on = ["evolve_step", "hydro_rhs", "rkf45_step", "rkf45_hnew", "eos_density"]` and fill in the hash, then set `failed` for this verdict.

I could not diff `verify.hpp` against a pristine copy because the directory is not a git repository. The test includes it and states no tolerance of its own.

**Summary for reviewer_notes:** Adjoint follows R1–R9 and matches independent SSA/TBR; V2/V3 pass (V2 ≤1.8e-12), but V1 fails on hcp-liquid points 3 and 5 (∂T_out/∂T0, ~1.35e-6 > 1.24e-6) because the forward keeps the chord's derivative for s when no Newton step runs (fix the forward, then re-derive); tests miss the non-bracketing, control-reject, badfunc, line1-true and clamp branches; TBR line names out/ctl plus a prose item; registry depends_on is empty.