## Review: eos_dP_fd_adj — REJECT

**Independent SSA/TBR agree:** yes. My SSA matches the adjoint statement for statement: `x` is a value copy of `rho` or `T` selected by the recorded `b0`; each `eos_press(z, …) - P` is split into a step-point local `z`, the call on `.v`, and the subtraction. Every local is SSA, so nothing needs storing or snapshotting and there is no external state. Three bools are recorded: `b0` from `wrt`, `b1` from `round.v`/`trunc.v`, and `b2` from values. `error`, `f3`, `f5`, `dy_opt`, `trunc_opt`, `round_opt` and `error_opt` only feed the `b2` test, so treating them as plain `T` (R7) is right. ARGS: `rho`, `Temp`, `P` private; `phase` and `wrt` are R7 ints; nothing is shared. Math used: `abs`, `max` and `pow(u, c)` all have rows in partials.md, and `pow`'s base is > 0 inside the `b1` arm. The composite call `eos_press_adj(rho, Temp, phase, out)` is registered, verified and called with the right argument order.

**Rules:** R1 ok · R2 ok · R3 ok (both passes' blocks reversed with identical text, `h_opt` mirrored after its uses, `out` arms mirrored under the same `b1`/`b2`) · R4 ok (one nit, see 5) · R5 n/a · R6 n/a · R7 ok · R8 ok (the grep finds only line 99, a `bool`) · R9 ok (no `shared`, `atomic`, `__shfl`, `__sync` or `#if`).

**Tests (my run):** `ctest -R adjoint_eos_dP_fd` fails all 3 test cases, with 371 of 2690 assertions failing.
- **V1:** every wrt=T spec passes (max relative error 3e-8 to 1.1e-7). Every wrt=rho spec fails (max relative error 1.7e-6 to 1.2e-5). On component 2 (`P`), fd ≈ 1e-6 while ad ≈ 1e-12.
- **V2:** every wrt=T spec passes (errors 3e-13 to 1.7e-12). Every wrt=rho spec fails (errors 5e-11 to 1.9e-9 against a limit of 1e-12·scale).
- **V3:** 26 of 28 specs fail. It is always the doubling check (verify.hpp:191); consumed, value and inputs-unchanged all pass.

The adjoint and the dual tangent agree to about 1e-11 relative, so I see no structural error. But the protocol's tolerances aren't met, so this is a REJECT.

Two things were blocked in this session: a compound build-and-test command, and running the test binary directly. I built and ran with separate `cmake --build` / `ctest` calls and read the details from `build/Testing/Temporary/LastTest.log`.

**Findings:**
1. **V3 doubling fails** (src/adjoint/eos_dP_fd_adj.hpp:49–71, 105–127, 159–221): the adjoint can be fixed.
   - **Cause:** `eos_press_adj(zm1, Temp, …)` and `eos_press_adj(rho, zm1, …)` accumulate the non-`x` input's adjoint directly into the input, 8 or 16 times. Each `… - P` does the same for `P`. These terms are about 1e4 in size and cancel down to about 1e-5 (or about 1e-13 for `P`). So a nonzero starting `.a` gets rounded away: `P`'s adjoint comes back as x̄₂ = x̄₁ = -6.8e-13, and the non-`x` input misses the 1e-14 doubling tolerance.
   - **Fix:** give both a zero-initialised SSA value copy, the way `x` already works. In the forward sweep write `if (b0) { x = +rho; y = +Temp; } else { x = +Temp; y = +rho; }` and `ad<T> Pc = +P;`, then use `y` and `Pc` in every call and subtraction. Mirror them at the end with `adj(Pc) = +P;` and the `b0` block `adj(y) = +Temp` / `+rho`. Each input then receives exactly one accumulation.
2. **V1/V2 fail for wrt=rho** (tests/adjoint/test_eos_dP_fd.cpp:40–70). The writer can't fix this; it needs escalating.
   - **Cause:** the gradient of a central difference with h = 1e-4 multiplies `eos_press`'s rounding by about 1/h. With P ≈ 100 GPa that gives about 2e-10 noise in both the adjoint and the dual tangent, and in the forward value that V1 differentiates. DESIGN §9 allows for conditioning only in V4.
   - **V1 on `P`:** the exact ∂/∂P is about 0 (P cancels in every difference except through eps-scaled `abs` terms), so fd there is pure noise.
   - **Fix:** the main agent should decide on a DESIGN §9 conditioning allowance for V1 and V2 (or restrict how this function is tested). Changing the adjoint cannot fix this.
3. **Test coverage** (test_eos_dP_fd.cpp:40, 25):
   - Fe hcp wrt rho turns V1 off with `v1=false`, which the protocol doesn't provide for.
   - Arm C (`b1 && !b2`) is only covered by V2/V3.
   - No hand point sits on the `abs` kinks at `f = 0` (P = P_EOS(z)). Their effect is eps-scaled, but a V2/V3 point there should be added.
   - The test includes `verify.hpp` and sets no tolerance of its own. The domains respect ρ > 0 and T > 0.
4. **TBR format finding** (adjoint:20):
   - It lists the constexpr constants `eps`, `h_rho`, `h_T` and the constant `h`.
   - It groups several locals into one item ("zm1, pm1, … (stmts 3-14) live").
   - It ends with prose ("no external state written, no snapshot").
   - **Fix:** one `;`-separated item per local, no constants, no prose. The ARGS line (adjoint:21) is correct.
5. **R4 nit** (adjoint:99, 138): `bool b2 = false;` is set once when declared and set again inside the `b1` arm. This is acceptable because it follows the recorded-count pattern and the reverse sweep reads it only under `b1`. `const bool b2 = b1 && (…)` computed inside the arm would be cleaner.
6. **Registry** (adjoints.toml:337–347): the entry has `status = "pending"` rather than `review`, an empty `forward_sha256`, and `depends_on = []` even though the function calls `eos_press`. **Fix:** `depends_on = ["eos_press"]`, plus the hash and status.

**Summary for reviewer_notes:** REJECT — SSA, mirror and recorded bools b0/b1/b2 agree with my independent derivation and wrt=T passes V1 and V2, but V3 doubling fails because the non-x input and P accumulate cancelling eos_press terms directly (fix: +Temp/+rho/+P value-copy locals), and wrt=rho V1/V2 fail from the 1/h conditioning of differentiating a central difference (escalate: §9 has no conditioning allowance); TBR line format nit; registry depends_on is missing eos_press.