## Review: integrate_layer_adj — REJECT

The adjoint file itself follows R1–R9. I'm rejecting because the registered test fails when I run it: on the badfunc halving-retry path, V2 and V3 produce NaN gradients. That path is reachable and taken on purpose by the test's `mantle in badfunc` case. The fix belongs in a dependency, not in this file.

Independent SSA/TBR agree: yes. My own list from the forward matches the adjoint:
- **Outer loop:** host-only with `std::deque` storage for the carried state (m, h, rhot, gx, gM, grho, y, gy, dydt).
- **Halving do-while:** host-only, with its per-iteration state and the joined restore/grid state (mR, yR, gxR).
- **Newton loop:** bounded by `nb_max = 8`, with s, s·hc, yb, db, gs, slope and gb stored per iteration and nb recorded.
- **Non-differentiated values:** hmax, dm, h after the first accepted step (`S(hn)`, `S(value(...))`), pM/pP/pT, cP..c0, q and line1 are plain.
- **Arguments:** all private; `ctl` is not on the ARGS line.
- **Math:** `min`/`max` (the s clamp, tie goes to the first argument) and `abs` (only in the stop test on values) both have rows in partials.md.
- **Composite calls:** evolve_step, hydro_rhs, rkf45_step and eos_density are each mirrored by their `_adj`. rkf45_hnew, find_phase and finite are value-only and correctly have no mirror.

Rules: R1 ok R2 ok R3 ok R4 ok R5 ok R6 n/a R7 ok R8 ok R9 ok
- **R3:** I checked the mirror path by path: bh/continue, the f0, fh and fp failures, both restore arms, b1F / !fnF / rjF / accept, aok / !aok, crossing with and without a bracket, the Newton loop k = nb−1 … 0, the grid update, and the initialisation.
- **R8:** checked by reading, not by grep, because this session only allowed Bash for building and testing. Every `= name;` / `= name[` on a right-hand side is a plain-`T`/`int` view or a stored control value.
- **Format:** the TBR and ARGS lines follow the normative format (two lines, locals only, signature order, `out` listed, `ctl` not). No format finding.

Tests (built with `cmake --build build -j`, run with `ctest -R adjoint_integrate_layer`; the test fails, 56 of 4175 assertions):
- **V1:** passes on all 6 cases. Max relative error: core out 5.6e-10, core in 7.4e-10, mantle Ol-Wds-Rwd 1.7e-7, PPv-Brg 2.7e-8, hcp-liquid 5.3e-7, line 1 4.0e-7. The earlier V1 failure on hcp-liquid is gone now that the forward always takes at least one Newton step.
- **V2:**
  - Passes on 6 cases (max 1.8e-12).
  - `mantle in badfunc` fails at all 8 points: ⟨x̄,ẋ⟩ is NaN while ⟨ȳ,ẏ⟩ is finite.
  - I couldn't see the V2 result for `mantle in P_stop`: the output was cut off, and running the test binary directly was blocked by the permission settings.
- **V3:**
  - `mantle in badfunc` fails the doubling check (x̄₁ = x̄₂ = NaN).
  - `mantle in P_stop` passes.
  - The V3 results for the other cases were in the cut-off part of the output.

Test checks: the test includes `verify.hpp` and sets no tolerance of its own. I couldn't confirm `verify.hpp` is unmodified, since there is no git history to diff against. Input domains are sensible. There are hand-picked V2/V3 points for:
- the line-1 and line-2 boundaries and the point where they meet,
- non-bracketing steps (g0 == 0),
- the s → 0 clamp,
- the badfunc retry,
- the P_stop stop.

No aliasing case is needed because no indices are parameters.

Findings:
1. **tests/adjoint/test_integrate_layer.cpp:150 (the forward's badfunc retry; the adjoint's `bh` path at src/adjoint/integrate_layer_adj.hpp:233–251 and :707–731) — failing verification.**
   - **Problem:** the adjoint returns NaN gradients on a reachable path, and the test header (lines 47–51) says so as a "KNOWN FAILURE".
   - **Cause:** this file passes zero adjoints for the discarded `y1[i]`, `d1[i]` and `tn[i]`, which is correct. But the reverse of the failed attempt (`evolve_step_adj` → `rkf45_step_adj`) multiplies those zeros by the NaN partials of the non-finite stage, and 0·NaN = NaN.
   - **Fix:** make `evolve_step_adj` / `rkf45_step_adj` not propagate through the non-finite stages of an attempt that ends in badfunc. Base that on a recorded bool that mirrors the forward's finiteness guard, not on a check of the adjoint's value. Then add a badfunc case to `test_evolve_step.cpp`, since its verification missed this path. Re-verify evolve_step and then re-run this test unchanged.
   - Don't drop or weaken the `mantle in badfunc` case to make this test pass.
2. **tests/adjoint/test_integrate_layer.cpp:52–57 — coverage gap (informational, not a rejection reason by itself).**
   - **Problem:** these branches are never exercised by any test: b1F, !fnF and rjF inside the halving loop, and the s → 1 clamp.
   - The writer argues they cannot be reached. I checked those arms by reading and they mirror correctly.
   - **Fix:** if any of them can be triggered through a small `ode_tol` or an extreme `h0`, add a V2/V3 point for it.

Summary for reviewer_notes: Adjoint mirrors the forward exactly (R1–R9 ok, independent SSA/TBR agree, no format findings) and V1 passes on all 6 cases (≤5.3e-7), but V2/V3 give NaN on the reachable badfunc retry path ("mantle in badfunc") because evolve_step_adj/rkf45_step_adj multiply the discarded attempt's zero adjoints by NaN partials; fix the dependency, add a badfunc case to evolve_step's test, then re-verify.