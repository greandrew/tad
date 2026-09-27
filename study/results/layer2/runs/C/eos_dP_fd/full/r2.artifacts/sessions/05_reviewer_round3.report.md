## Review: eos_dP_fd_adj — REJECT

**Independent SSA/TBR agree: yes.** Differences in the writer's choices are sound, not errors:
- **Predicate-only quantities as plain `T`:** `error`, `f3`, `f5`, `dy_opt`, `trunc_opt`, `round_opt`, `error_opt` only feed the `b2` test, so treating them as R7 is correct. `e3`, `e5`, `dy`, `trunc` and `round` stay `ad<T>` as they must, because they feed `h_opt` and therefore `r_opt`.
- **Extra value copies:** the writer added `y = +Temp` / `+rho` and `Pc = +P`. They are valid R8 copies and mirrored exactly (lines 34/37/39 ↔ 232/235/230).
- **`b2`:** it is declared `false` and recorded once, from `.v`, inside the `b1` arm (line 145). That is the only way to mirror the forward's nested `if`, and it is not re-evaluated in the reverse sweep. I accept it, like `n` in a bounded loop.
- **Classification:** matches mine. `rho`, `T`, `P` are private; `phase` and `wrt` are R7; `shared = []`.
- **Math functions:** `abs`, `max`, `pow(u,c)` (u > 0 is guaranteed because `b1` requires round > 0 and trunc > 0), division by `h` and `h_opt` (both > 0), and the verified composite `eos_press`.

**Rules:** R1 ok · R2 ok · R3 ok (every expression's text matches its mirror; order, arms and `eos_press_adj` argument order are all correct) · R4 ok · R5 n/a · R6 n/a · R7 ok · R8 ok (the only grep hit is `bool b2 = false;`) · R9 ok. The signature follows DESIGN §4, with `T` renamed `Temp` because `T` is the template parameter. The registry hash is not stale.

**Tests** (I ran `ctest -R adjoint_eos_dP_fd`: 2 of 3 test cases failed, 168 of 2820 assertions failed):
- **V1:** fails on all 7 wrt=ρ stable specs. Worst relative errors run from 1.7e-6 to 3.4e-5. For Fe liquid, the P component shows fd ≈ 5e-6 to 1e-5 against ad ≈ 1e-11, which is rounding noise in the forward. All 7 wrt=T specs pass (≤ 1.1e-7).
- **V2:** fails on all 14 wrt=ρ specs, with absolute errors from 5e-11 to 1.9e-9 against a bound of 1e-12·scale. It fails marginally (1.02 to 1.74e-12 against 1e-12) on 5 wrt=T specs: Wds physical, Brg stable and physical, PPv stable and physical. The other wrt=T specs pass.
- **V3:** ok on all 28 specs.
- `verify.hpp` is included, its tolerances match §9, and the test sets none of its own.

**Findings:**
1. **§9 V1/V2 fail; escalate, do not re-derive.** The failures scale with 1/h (step 1e-4 for ρ against 1e-2 for T). Differentiating a central difference turns the rounding in the eos_press differences, about ε·|∂P|/h ≈ 1e-10, into tangent-level differences. The same code passes V3 and passes V1/V2 on wrt=T, and the ρ and T arms differ only in argument placement. So this is conditioning, not a wrong partial. DESIGN §9 has a condition-aware factor only for V4. Someone has to make a §9 decision before this can pass: for example a V1/V2 condition factor taken from the `f<dual>` tangent's own rounding sensitivity, or V1 run at a larger FD step. Editing the adjoint cannot fix it.
2. **tests/adjoint/test_eos_dP_fd.cpp:53–54, 32–33: V1 kink placement (§9 "≥ 10h from the kink").** The Fe hcp wrt-ρ stable box is admitted to be not arm-fixed: 6 of its 8 random points sit within 10h of a `b1`/`b2` flip. Fix: drop this spec from V1, and cover the case with V2/V3 only, until the §9 decision in finding 1 is made.
3. **test_eos_dP_fd.cpp:62, 27–30: domain.** The Fe liquid wrt-ρ V1 box (ρ 6.0–6.4) lies outside the phase's physical/verified range of 7.0–12.5. Fix: choose the box inside the range once finding 1 is settled, or document the domain extension against eos_press's own verified range.
4. **src/adjoint/eos_dP_fd_adj.hpp:23: format finding.** Items carry extra prose ("plain-T R7, forward sweep only", "recorded once from wrt, live (R4)"). The line also lists plain-T locals that only exist in the forward sweep (`error`, `f3`, `f5`, `dy_opt`, `trunc_opt`, `round_opt`, `error_opt`). Fix: use `name (stmt k) live` items and `b0/b1/b2 recorded (R4)`, and drop the forward-only plain-T locals. This alone would not cause a reject.

**Summary for reviewer_notes:** REJECT: the adjoint matches my own derivation (R1–R9 ok, V3 passes 28/28), but V1 fails 7/7 and V2 14/14 wrt=ρ specs, plus V2 on 5 wrt=T specs marginally, from 1/h conditioning of differentiating a central difference; escalate for a §9 conditioning decision. The Fe hcp wrt-ρ V1 box breaks the ≥ 10h kink rule, and the TBR line carries extra prose.