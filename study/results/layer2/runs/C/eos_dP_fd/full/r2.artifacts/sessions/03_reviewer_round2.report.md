## Review: eos_dP_fd_adj — REJECT

The adjoint code itself breaks no rules, but I have to reject because V1 and V2 fail when I run them. Every failure I found traces to how badly conditioned it is to differentiate a central difference with step `h_rho = 1e-4`. The writer can't fix that under the current §9 tolerances, so it needs a decision from you (finding 1).

**Independent SSA/TBR agree:** yes. The minor differences are all acceptable:
- The adjoint uses value-copy locals `y` (the other input) and `Pc = +P` (lines 31–39). This is what fixes the earlier V3 cancelling-accumulation problem, and it's allowed by R8.
- It computes `error`, `f3`, `f5`, `dy_opt`, `trunc_opt`, `round_opt` and `error_opt` as plain `T` from `.v`. I agree: these only feed the b2 predicate.
- `round` and `trunc` are correctly kept as `ad<T>` because they reach the result through `h_opt`.
- `ARGS: rho private; Temp private; P private` matches my classification. `out` is correctly not listed.
- Math functions used: `abs`, `max` and `pow(u, const)`. `pow` is always positive here because b1 guards it.

**Rules:** R1 ok · R2 ok · R3 ok · R4 ok · R5 n/a · R6 n/a · R7 ok · R8 ok · R9 ok (shared = [], no `aad::shared`)
- **R3:** every reverse statement uses the same text as its forward statement. The eos_press calls map to `eos_press_adj` with the same argument order in both b0 arms. The reverse order is exact, including `y` before `x` and the plain locals being skipped.
- **R4:** b0, b1 and b2 are each recorded once and never re-evaluated. `b2` is set to `false` at line 106, assigned inside the b1 arm, and read only under b1. That is the same pattern as a recorded `n`, so it isn't a finding.
- **R8/R9 greps:** the only R8 match is `bool b2 = false;`, which is not an `ad<T>` copy. No R9 tokens.
- **Signature:** `(rho, Temp, P, phase, wrt, out)` is correct. `T` is renamed `Temp` because `T` is the template parameter.

**Tests (as run by me, after `cmake --build build -j`):**
- **V1:** all 7 wrt=T cases pass (max relative error ≤ 1.1e-7). All 7 wrt=rho cases fail, with max relative error from 1.7e-6 (Fo) to 8.3e-6 (PPv) against the 1e-6 limit; 44 checks fail in total.
- **V2:** all 14 wrt=rho specs fail (max absolute error 1.6e-10 to 1.9e-9, where the limit is about 1e-12 × scale). Five wrt=T specs also fail by a small margin (1–3 points each, max absolute error up to 1.7e-12). The five are Wds T physical, Brg T stable, Brg T physical, PPv T stable and PPv T physical. 122 checks fail in total.
- **V3:** 28 of 28 specs pass, including the on-kink points.
- `check_stale.py`: registry OK; `depends_on = ["eos_press"]` is present.
- The test includes `verify.hpp` and sets no tolerance of its own. The sandbox refused my hash command, so I couldn't compare `verify.hpp` byte-for-byte against a reference. Its tolerance constants do match §9.

**Findings:**
1. **tests/adjoint/test_eos_dP_fd.cpp:123 and :127–128 — V1/V2 fail (DESIGN §9 conditioning).** The failures come from the math, not the adjoint:
   - The wrt=T path uses every statement of the adjoint; the eos_press calls differ from wrt=rho only in argument order. It passes V1 at 1e-7.
   - The V1 error matches the expected noise: roughly ε·|P| / (h_rho · h_V1) ≈ 2e-16·300 / (1e-4·8e-5) ≈ 7e-6. Here `h_V1` is V1's own step, which is about the same size as `h_rho`.
   - The V2 gap between the dual and adjoint results is rounding-order noise magnified by 1/h.

   **Fix:** this needs a decision from you and a human, not a change to the adjoint or the test. Two options:
   - Amend DESIGN §9 with a conditioning-aware V1/V2 bound for functions that take finite differences of their own inputs (like V4's factor c). That change would also update `verify.hpp` and `aad-semantics`.
   - Or narrow the registry's scope for wrt=rho.

   Don't loosen anything inside the test.
2. **tests/adjoint/test_eos_dP_fd.cpp:25–26, 46–47 — V1 requirement (points ≥ 10h from a kink) not met by the Fe hcp wrt rho domain.** The test's own comment says only about 40% of points in this "stable" box are away from an arm flip. Its random points pass only because of the seed derived from the spec name. **Fix:** use a V1 domain where every point is fixed to one arm, and don't depend on which seed you get. This needs revisiting once finding 1 is resolved.
3. **tests/adjoint/test_eos_dP_fd.cpp:55, :91 — test domain.** The Fe liquid box (ρ 6.5–7.2) and Brg box (ρ 3.6–4.2) reach below the domains where eos_press was verified (7.0–12.5 and 4.0–6.5). They satisfy ρ > 0, but `eos_press_adj` was never verified there. **Fix:** keep the stable boxes inside the eos_press domains, or document why not.
4. **src/adjoint/eos_dP_fd_adj.hpp:23 — minor TBR format point.** The plain-`T` local `h` (stmt 4) is left out even though the reverse sweep reads it. **Fix:** add `h (stmt 4) plain-T R7 live`.
5. **Coverage note (not a rejection reason):** arm C (b1 && !b2) never gets a V1 check, and arm B has no V1 check for Fe hcp, Fe liquid and PPv wrt T. Both are documented and are covered by V2/V3 only.

**Summary for reviewer_notes:** REJECT — SSA, mirror, recorded b0/b1/b2 and the new y/Pc value copies agree with my derivation and V3 now passes, but V1 (7/7 wrt=rho) and V2 (all wrt=rho plus 5 marginal wrt=T specs) fail from 1/h conditioning of differentiating a central difference (escalate: §9 has no conditioning allowance); Fe hcp wrt rho V1 box relies on seed luck; TBR omits h.