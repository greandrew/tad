## Review: eos_dP_fd_adj — REJECT

The adjoint breaks no rule, and I found nothing to fix in it. I'm rejecting because V1 and V2 fail for every `wrt = rho` spec. The failures look like rounding noise inside the function's own finite difference, not an adjoint error. Fixing them needs a decision on DESIGN.md §9, not a new derivation.

**Independent SSA/TBR agree:** yes.
- **Arguments:** `rho`, `Temp` and `P` are private; `phase` and `wrt` are R7 ints.
- **SSA:** each of the 8 `eos_press` calls takes its argument through its own SSA local (`zm1 … zph_opt`) and is mirrored by `eos_press_adj`. `h` is a plain `T`. The values that only feed the `b2`/`b3` predicates (`error`, `f3`, `f5`, `dy_opt`, `trunc_opt`, `round_opt`, `error_opt`) are demoted to plain `T` from `.v`. `round`, `trunc`, `e3`, `e5` and `dy` stay `ad<T>` because they feed `h_opt`.
- **TBR:** nothing is stored or snapshotted.
- **Math functions:** `abs`, `max` and `pow(u,c)` all have rows in `partials.md`. `pow` only runs inside `b2`, where round and trunc are both > 0, so its argument is positive.
- **Differences from my list:** two extra value copies, `Pl = +P` and `y = +Temp | +rho`, each mirrored at lines 212–213. Both are legal (R8).

**Rules:** R1 ok · R2 ok · R3 ok · R4 ok · R5 n/a · R6 n/a · R7 ok · R8 ok · R9 ok
- **R1:** `b3` is one `const bool` (line 140), and `out` is assigned once (line 141). `error_opt` is only read when `b2` holds, because `&&` short-circuits.
- **R3:** I checked the mirror line by line: 26↔213, 33↔212, 48–72↔186–210, 74–81↔177–184, 102–135↔143–175. The expression text and argument order match (`eos_press(y.v, z.v, phase)` ↔ `eos_press_adj(y, z, phase, p)`).
- **R4:** `b1` comes from `wrt`; `b2` and `b3` come from `.v`.
- **R8/R9:** the greps for bare copies, device primitives and `shared` found nothing.
- **Signature:** `(rho, Temp, P, phase, wrt, out)` matches §4.
- **TBR/ARGS block:** exactly two lines, locals only, and the ARGS line reads `rho private; Temp private; P private`, as I expected.

**Tests (my run, `ctest -R adjoint_eos_dP_fd -V`):** 1 of 3 test cases passed, 135 of 2250 assertions failed.
- **V1:** every `wrt = rho` spec fails, with max relative error from 1.35e-6 to 6.19e-6. Every `wrt = T` spec passes (≤ 4.8e-8). The failures are mostly the P component, where the adjoint gives about 1e-12 (correct, since P cancels in the differences) and the finite difference gives about 2e-6. A few rho components fail at about 1.2× the bound (e.g. phase 1 point 8: fd = ad = 11.9475, error 1.6e-5).
- **V2:** `wrt = rho` fails at 1.3e-10 to 1.3e-9 absolute, which is about 1e-11 relative to scale. `wrt = T` passes (≤ 2.6e-12).
- **V3:** passes on all 14 specs.
- **Test file:** includes `verify.hpp` and sets no tolerance of its own. The domains are physical. There are V1 points at P = 0 and P = 100, at least 25 GPa from the `|f|` kink, and V2/V3 points on each arm of `b2`, `b3` and the `max`. No aliasing case is needed. I couldn't hash-compare `verify.hpp` against the other study copies because that command needed approval and was denied; within this tree, the tolerances are the §9 values.

**Findings:**
1. `tests/adjoint/test_eos_dP_fd.cpp` (specs s00–s60, `wrt = 0`), `verify.hpp:115` and `:143` — the §9 V1 and V2 gates fail. The sizes match noise in the function itself, not a wrong partial:
   - **V2:** the error is about ε × P′/h ≈ 1e-16·1e2/1e-4 = 1e-10. That is the cancellation floor of the ±ȳ/h eos_press contributions, and V2's result-based `scale` doesn't account for it.
   - **V1:** the rounding noise of `f<double>` (about ε·|f|/h) divided by V1's step gives about 1e-6.
   - **Pattern:** it scales as 1/h (the `wrt = T` specs, with a 100× larger step, pass everything), and V3 passes.
   - **Fix:** not in the adjoint and not in the test (a test may not set its own tolerance). It needs a DESIGN §9 decision, which should go to the user or main agent. One option is a condition-aware V1/V2: a V2 scale built from Σ|terms|, like the V4 `c` factor, and a V1 reference that isn't noise-limited, such as an extended-precision `f<dual>`. The other is to record this function as an accepted exception. After that, re-run as is; no re-derivation is needed.
2. No format findings. The TBR statement numbers skip the `constexpr` declarations (lines 27–29); that's cosmetic only.

**Summary for reviewer_notes:** Mirror, recorded b1/b2/b3 (b3 now a single const bool), 8+8 composite eos_press calls, Pl/y value copies and R7 demotions all correct, V3 passes on all 14 specs; REJECT only because V1 (wrt rho, ≤6.2e-6, the forward's own FD noise on ∂/∂P) and V2 (1e-10–1e-9, scales as 1/h) fail at the function's conditioning floor — needs a DESIGN §9 decision, not a re-derivation.