## Review: integrate_layer_adj — REJECT

The adjoint body itself is correct and I found no rule violations in it. The rejection is for the test only: several differentiated arms of the adjoint have no test point, which step 3 requires. `src/adjoint/` needs no change.

**Independent SSA/TBR agree:** yes. My own pass, done before opening the adjoint, reached the same conclusions:
- **Arguments:**
  - `m0`, `y0[3]`, `h0`, `rho0`, `m_end`, `Mtot` and `out[4]` are private and differentiated.
  - `P_stop` and `ode_tol` are plain `T` (R7); `dir`, `layer` and `phase0` stay `int`.
  - `ctl` is a non-differentiated `T(&)[4]`.
  - Nothing is shared, which matches the registry's `shared = []`.
- **Non-differentiated quantities:** `pM`, `pP`, `pT`, `dm`, `hmax` and `size` are plain `T`. `h` is differentiated only into the first `evolve_step` call; after that it is always rebuilt from values.
- **Loops:**
  - The outer loop is host-only with `std::deque` storage.
  - The halving loop is host-only with storage per outer iteration.
  - The Newton loop is bounded by `nb_max = 8`, with its count recorded in `nbn[i]`.
- **Composite calls:** `evolve_step`, `hydro_rhs`, `rkf45_step` and `eos_density` are differentiated. `rkf45_hnew`, `find_phase` and `finite` are control only.
- **Callee signatures:** every callee adjoint signature matches its call site. None of the callees has an in-out `S&` slot, so the "composite call with in-out argument" rejection does not apply.

**Rules:** R1 ok · R2 ok · R3 ok · R4 ok · R5 ok · R6 n/a · R7 ok · R8 ok · R9 ok
- **R1:** each state element is assigned once per path. The failure breaks (`lo`, `fe`, `pf`) leave later slots unassigned, and the reverse skips them.
- **R3:** checked statement by statement. This covers the initial block, the `rt`, accepted, `pf` and `df` paths, the halving loop (both `rs` arms, all four fixed-step arms, both `ac` arms), the crossing, the chord and Newton steps, and the grid-point update.
- **R5:** the host-only form is correct, and every reverse loop runs `n-1 … 0` with no exit test.
- **R7:** `hE` and `Hd` are `ad<T>` although they only ever hold constants. This is acceptable: they are SSA copies of the forward's differentiated `h`, and they are passed as `ad<T>&` to `evolve_step_adj` and `rkf45_step_adj`.
- **R8:** every hit of the grep is a plain `T`/`int`/`bool`, an `ad<T>` assigned from a `T` value view, or an expression. There is no `ad<T>` object copy.
- **R9:** no `atomic`, `__shfl`, `__sync` or `#if` tokens, and no `shared(`.
- **Format:** exactly two lines, `// TBR:` and `// ARGS:`. The TBR line names no inputs. The ARGS line lists m0, y0, h0, rho0, m_end, Mtot and out in signature order, all private, with `ctl` absent as it should be. No format finding.

**Tests (my runs, `ctest -R adjoint_integrate_layer`, 76.7 s):**
- **V1:** max relative error 6.5e-8 (A), 7.9e-7 (B), 8.2e-8 (C), 3.2e-8 (E), 1.3e-11 (D), 9 points each. G and F run without V1; the test file justifies this in its comments.
- **V2:** max absolute error ≤ 1.4e-14 on all 7 cases, condition factor 1.
- **V3:** ok on all 7 cases.
- The test includes `verify.hpp`, sets no tolerance of its own, and its declared domains respect the constraints (h0 > 0, starts ≥ 0.5 GPa or 6 K inside the start phase).
- I could not diff `verify.hpp` against an original because `git` was denied in this session.

**Findings** (all in the test; `tests/adjoint/test_integrate_layer.cpp` is abbreviated to `test` below)
1. **Crossing step with no halving is untested.** This is the case where the phase changes after a step no longer than hmax.
   - Where: adjoint lines 191 and 539 (the `Hd[i][0] = +hE[i]` arm with `cq[i]` and `nd[i] == 0`); test lines 51–52 declare it "not covered".
   - Rule: §9 / step 3, every branch needs a hand point.
   - Why it matters: this is the only path where `HC = Md[i][0] − MB0` has a nonzero derivative. It is where the final-step clip and `h0` feed the boundary cut. On the halving path that derivative cancels exactly (`mb0 + h − mb0`).
   - Fix: add a hand point with `m_end − m0` < hmax (6e16 g at tol 1e-11) and the start state within that step of a boundary. The first, clipped step then crosses with `dm ≤ hmax`. Run V2/V3 on it, and V1 if it resolves.
2. **The "ends do not bracket the boundary" arm is untested.**
   - Where: adjoint lines 381–386 and 470–475; test line 51.
   - Rule: §9 / step 3.
   - Fix: add a V2/V3 point where the phase switch goes through a boundary other than the `q` curve, so that `g0` and `g1` have the same sign. Two ways: a layer-0 start near the corner where `line1` flips (T ≈ 12.8P + 2424 = 13.7P + 2328, P ≈ 107 GPa), or a mantle step that skips a phase.
3. **The Newton clamp kinks are untested.**
   - Where: adjoint lines 362 and 462, `aad::min(aad::max(…, T(0)), T(1))`.
   - Rule: the min/max rows in partials.md ("tie → first argument"), so each kink needs a test point.
   - Fix: add a V2/V3 point where the Newton update leaves [0, 1], for example a chord `s` near 0 or 1. If one cannot be constructed, record that and the reason in the test's "not covered" list.
4. **The outer badfunc-retry arm is untested and not listed as not covered.**
   - Where: adjoint lines 147–164 and 546–557.
   - Also: the `!fk` / `!fy` arms of the fixed step (lines 256–261 and 514–517) are probably not exercised either.
   - Note: `adj()` does not skip a zero seed. In those arms `hydro_rhs_adj` runs on a right-hand side that is not finite, so a 0·inf partial could put NaN into the input adjoints. The forward's tangent does not see this, because the non-finite `K1` is never used.
   - Fix: add a point that drives the right-hand side to a non-finite value, such as a state just outside the EOS range. If that is infeasible, list it explicitly under "not covered" with the reason.
5. **Minor:** the only hand V1 point per case is the domain centre, and the pressure-stop exit has no V2/V3 point. V2/V3 run on the same path, so they would still be valid there. Fix: add one V2/V3 point per direction that ends on `P_stop`.

**Summary for reviewer_notes:** Adjoint body clean: exact mirror, R1–R9 ok, TBR/ARGS format ok. V1 ≤ 7.9e-7 (5 cases), V2 ≤ 1.4e-14, V3 ok (7 cases). Rejected for test coverage: no points for the crossing without halving (the only path with a differentiated hc), the no-bracket arm, the Newton clamp kinks, or the outer badfunc retry. Fix is test-only.