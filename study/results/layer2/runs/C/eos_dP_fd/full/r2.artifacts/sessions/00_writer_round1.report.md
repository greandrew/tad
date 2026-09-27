## eos_dP_fd_adj

**BLOCKED:** none of V1, V2 or V3 passes, and I believe the harness bounds are the cause, not the adjoint. Fixing it needs a DESIGN/`verify.hpp` change that I'm not allowed to make, so I left the registry entry at `pending` rather than setting `review`.

The function is itself a finite difference (step 1e-4 or 1e-2), so its derivative is a difference of `eos_press` partials divided by h. That condition (~1e4) puts `f<dual>`'s own rounding floor above the fixed §9 bounds.

The evidence, from temporary diagnostic TEST_CASEs I have since removed:
- **V2:** the tangent disagrees with itself at the V2 points (dual ẏ(ẋ) against Σẋᵢ·ẏ(eᵢ), adjoint not involved) by 2e-11 to 7e-11 scaled for `wrt = 0` and 2e-13 to 3.5e-12 for `wrt = 1`. The adjoint disagrees with the dual by the same amount. Per component, ρ and T match the dual to 10–12 digits; the ∂/∂ρ component of `wrt = 1` specs, where contributions of about 1e4 cancel to about 1e-3, matches to about 4e-9 relative.
- **V3:** only the doubling check fails (216 of 216 V3 failures). `y.a == 0`, `y.v` and unchanged inputs never fail. The residual is about 1e-12 absolute, because each leaf gathers contributions about 1e4 times its final value. The exact ∂/∂P is about 1e-12 (P cancels in every difference), so x̄_P is pure rounding residue.
- **V1:** `wrt = 1` passes (≤ 1.1e-7). `wrt = 0` misses at the harness step because the forward's output noise gets amplified. Sweeping the FD step at failing points, fd − ad is about 1e-5 at 1h, about 1e-7 (≈3e-9 relative) at 16–64h, and truncation takes over at 256h. The P component's FD is about 1e-6 of noise against a true value of about 1e-12.
- **Branches:** b1 (round < trunc) and b2 are decided on rounding noise wherever trunc sits at the rounding level. They flip within 1–3 V1 steps. Fe hcp `wrt = 0` has no stable subdomain, and the b1 && !b2 arm has no stable point anywhere.

What would unblock it is a condition-aware V1/V2/V3 criterion, like the 2026-09-26 V4 factor c, or a decision that this function is verified another way. That is a harness/DESIGN decision.

Files: written `/tmp/aad-study/C-eos_dP_fd-full-r2/src/adjoint/eos_dP_fd_adj.hpp` and `/tmp/aad-study/C-eos_dP_fd-full-r2/tests/adjoint/test_eos_dP_fd.cpp`; `adjoints.toml` not changed.

SSA:
0. `b0 = (wrt == 0)`
1. `x = +rho | +Temp`
2. `h` (plain T)
3–14. per b0 arm: `zm1 = x - h; pm1 = eos_press(zm1.v, Temp.v, phase); fm1 = pm1 - P`, then the same for zp1, zmh, zph (the other arm calls `eos_press(rho.v, z.v, phase)`)
15. r3 · 16. r5 · 17. e3 · 18. e5 · 19. dy · 20. r_0 · 21. trunc · 22. round
23. `error` (plain T)
24. `b1`
b1 arm: 25. h_opt · 26–37. second-pass triples in b0 arms · 38. q3 · 39. q5 · 40–42. f3, f5, dy_opt (plain T) · 43. r_opt · 44–46. trunc_opt, round_opt, error_opt (plain T) · 47. `b2` · 48. `out = +r_opt | +r_0`
else arm: 48'. `out = +r_0`

TBR: every `ad<T>` local is SSA and live at its mirror. b0, b1, b2 are recorded once (R4). The plain-T predicate-only values exist in the forward sweep only. No external state is written and nothing needs a snapshot.

Args: rho: private, Temp: private, P: private

Depends on: eos_press

Tests: V1 max rel err 1.23e-5 (`wrt = 1`: 3.3e-8 to 1.1e-7; `wrt = 0`: 1.7e-6 to 1.2e-5) | V2 max abs err 1.90e-9 (`wrt = 1`: 3.4e-13 to 1.7e-12; `wrt = 0`: 5.1e-11 to 1.9e-9) | V3 fail (all 28 specs, doubling check only). ctest: 3 of 3 test cases fail, 371 of 2690 assertions. `check_stale.py`: registry OK.

Status: pending (not moved to review because V1–V3 do not pass; see the blocker above)

Judgement calls:
- **One recorded b0:** the forward's three `wrt == 0` tests all read the same recorded b0.
- **Select as a branch:** `x = wrt == 0 ? rho : T` is written as the b0 branch with `+rho` / `+Temp` in the arms.
- **Split composite calls:** `eos_press(x ± …) - P` is split into a step-point local, the composite call on values, and the subtraction.
- **Predicate-only values are plain T:** error, f3, f5, dy_opt, trunc_opt, round_opt and error_opt feed only the b2 predicate, so they are plain T from `.v`, as `q` is in `debye3_adj`. Otherwise they would be `ad<T>` with a permanently zero adjoint, which R7 rules out.
- **`result` becomes `out`:** the forward's overwritten `result` becomes `out`, assigned once per path.
- **Non-const b2:** `bool b2 = false;` is declared ahead of the chain and assigned once inside the b1 arm. The canonical form is `const bool`, but b2 is only decided on the b1 path.
- **Two specs per case:** each (phase, wrt) has a stable spec for V1/V2/V3 and a physical-domain spec for V2/V3 only. Fe hcp `wrt = 0` has no V1. The hand points for arm C are V2/V3 only.
- **Temporary diagnostics:** I added diagnostic TEST_CASEs to the test file while developing and removed them before finishing. Running ad hoc binaries was not permitted, so they ran through ctest.
- **Registry left pending:** I left the entry at `pending` rather than setting `review` as instructed, because the tests do not pass.

`adjoint_eos_dP_fd` now fails in `ctest`. The main agent needs to decide whether to keep it in the tree until the harness question is settled.