## Review: integrate_layer_adj — REJECT

The adjoint body itself looks correct. I'm rejecting because the test fails: V1 on the "core out melt Mars" case breaks the bound 13 times. That case is the only one that exercises the core `line1` crossing arm, and the previous review rejected this entry for lacking coverage of that arm.

**Independent SSA/TBR agree:** yes. My own derivation from the forward matched the adjoint in every respect:
- **Signature:** `ad<T>&` for `m0, y0[3], h0, rho0, m_end, Mtot`; plain `T` for `P_stop` and `ode_tol` (R7); `int` for `dir, layer, phase0`; `ad<T>(&)[4]` for `out`; `T(&)[4]` for `ctl`.
- **ARGS:** every argument private, `out` listed, `ctl` not listed, `shared = []`.
- **Storage:** all loop-carried state (m, y, gx, rhot, dydt, gM, gy, grho, h) is stored per outer iteration and per halving iteration in `std::deque`. The Newton state is stored per iteration under the cap of 8.
- **Recorded controls:** all control is recorded from `.v`, including `line1`, the bracket test and the finiteness tests. The loop counts are recorded in `n`, `ND[i]` and `KN[i]`.
- **Math:** only `abs` (used only in the Newton exit test, on values, so not differentiated) and `min`/`max` (the clamp of s to [0, 1]). Both have rows in `partials.md`.

The adjoint has one extra feature I did not anticipate: `Hd` and `H` (for i ≥ 1) are `ad<T>` locals holding step-control constants. That is forced by the `ad<T>& h` parameter of `rkf45_step_adj`/`evolve_step_adj`, and `evolve_step` was approved with the same pattern, so I don't count it as an R7 violation.

**Rules:** R1 ok R2 ok R3 ok R4 ok R5 ok R6 n/a R7 ok R8 ok R9 ok
- **R3:** checked block by block. The outer loop, the halving loop (all of `rs`, `f1`, `f2`, `sk`, `so`, `nq`), the crossing and Newton blocks, the retry arm and the outputs are all mirrored in the right order. Each of the four composite calls (`evolve_step`, `hydro_rhs`, `rkf45_step`, `eos_density`) has its `_adj` at the mirrored position with the same argument order.
- **R5:** host-only form. Each deque element is added with `emplace_back` before it is assigned, and every reverse loop runs `n-1 … 0` with no exit test.
- **Structure:** the body is exactly the TBR/ARGS lines, then the forward sweep, then the reverse sweep.

**Tests (ctest `adjoint_integrate_layer`, run by me: FAILED, 13 of 4401 assertions):**
- **V1:**
  - core out 4.5e-9, core in 4.2e-9, core out melt 9.6e-7, mantle out 9.4e-7, mantle in PPv 8.2e-11, PPv-Brg 4.2e-8.
  - **core out melt Mars fails** at points 0 (the hand point), 1, 3, 4, 5 and 7, on outputs 9, 10 and 11. The worst case is 3.65e-6 against a bound of 1.40e-6 (output 11, component 3, T0).
- **V2:** all 7 cases pass, at most 1.7e-10 (core in) and at most 2.8e-14 elsewhere, condition factor 1. So `f_adj` equals `f<dual>`, and the V1 failure is a gap between the forward's derivative and finite differences.
- **V3:** ok on all 7 cases.

**Findings:**
1. **V1 fails on "core out melt Mars"** (`tests/adjoint/test_integrate_layer.cpp:101-105`). The test's own comment at lines 45-46 says this case does not meet V1 at any `ode_tol` tried, yet it was left in the suite as a failing case. It is the only case that exercises the `line1` arm of the core crossing, so that arm has no passing V1 coverage.
   - Fix: either find a `line1` (melting at under 106.7 GPa) configuration that meets V1 with points at least 10h from its kinks, or change the forward so its derivative on the crossing path matches finite differences, then re-run `/derive-adjoint`.
   - Neither weakening the tolerance nor deleting the case is acceptable.
2. **Untested branches** (test file). No case is shown to reach:
   - the crossing arm whose step ends don't bracket the boundary (`cx && !br`, `integrate_layer_adj.hpp:425/464`), where the switch stays at the end of the step;
   - the badfunc retry arm (`!eo && rt`, `:484-502`);
   - the non-finite fixed-step arms of the halving loop (`!f1`, `!f2`, `:327`, `:346`).

   Fix: add V2/V3 hand points that reach each arm (for `!br`, a core crossing step that straddles the 106.7 GPa line switch), or document for each arm why it cannot be reached.
3. **Domain** (`test_integrate_layer.cpp:114-115`, "mantle in PPv"). The m0 range `[1.12e27, 1.125e27]` overlaps the m_end range `[1.1236e27, 1.1242e27]`. Random points can therefore land where the loop runs zero times, or near that change in loop count, which V1 treats as a kink (R5). Fix: keep the largest m0 below the smallest m_end.
4. **Format** (`integrate_layer_adj.hpp:89`). The TBR line groups several locals into one item, e.g. `M[i], Y[i][c], H[i], … stored per iteration (R5, std::deque)` and `eo[i], rt[i], nf[i], … recorded per iteration (R4)`. Fix: one `;`-separated item per local. This does not by itself reject.

I could not hash-check `verify.hpp` against the original because shell reads outside build/test were not approved. The test declares no tolerance of its own and uses only the `_io` drivers.

**Summary for reviewer_notes:** REJECT: adjoint is an exact mirror (R1–R9 ok, V2 ≤2.8e-14 except core in 1.7e-10, V3 ok on 7 cases), but V1 fails 13 checks on "core out melt Mars", the only core line1 crossing case (up to 2.6× the bound, acknowledged in the test comment); the !br crossing, badfunc retry and !f1/!f2 arms have no demonstrated coverage; PPv m0/m_end domains overlap; TBR line groups locals (format).