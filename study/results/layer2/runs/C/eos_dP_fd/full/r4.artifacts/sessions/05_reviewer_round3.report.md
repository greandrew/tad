## Review: eos_dP_fd_adj — REJECT

I reject because V1, V2 and the V3 doubling check fail under the fixed DESIGN §9 tolerances. The adjoint code itself breaks no rule, and the evidence points to the function's conditioning, not to a wrong partial. Another writer pass won't fix it; it needs a decision on DESIGN §9 or the forward function.

**Independent SSA/TBR agree:** yes.
- My step-1 list matches the adjoint statement for statement: `b0` records `wrt == 0`, `x` is `+rho` or `+Temp`, and `h` is a plain `T`.
- The eight `eos_press` stencil arguments are separate locals (`zm1…zph`, `wm1…wph`) whose values go into `eos_press(.v)`, so each has its own `eos_press_adj` at the mirrored position.
- `r3, r5, e3, e5, dy, r_0, trunc, round` and `h_opt, q3, q5, r_opt` are `ad<T>`, because they reach the result through `h_opt` via `pow`.
- `error, f3, f5, dy_opt, trunc_opt, round_opt, error_opt` feed only the predicates, so they are plain `T` computed from `.v`.
- `b1` and `b2` are recorded from `.v`, and `out` is assigned once on each path.
- There is no external state, so nothing needs a snapshot. ARGS is `rho private; Temp private; P private`, which matches registry `shared = []`.
- Math used: `abs`, `max`, `pow(u,c)` with u>0 guaranteed by `b1`, division, and the composite `eos_press`. Every one has a row in partials.md.

**Rules:** R1 ok · R2 ok · R3 ok · R4 ok · R5 n/a · R6 n/a · R7 ok · R8 ok · R9 ok
- **R1:** `x`, the stencil locals and `out` are assigned once per path; inputs are only read or accumulated through `eos_press_adj`.
- **R3:** both passes mirror exactly (fph→Eph call→zph … zm1, then `h_opt` last inside `b1`; round→…→r3, then `x`). The `eos_press_adj(rho|zX, Temp|zX, phase, EX)` argument order matches its signature.
- **R8:** the grep found nothing in code (only a match in a line-8 comment).
- **R9:** no device-primitive tokens, and nothing is wrapped in `aad::shared`.
- **Signature:** `(rho, Temp, P, int phase, int wrt, out)`. Renaming `T` to `Temp` is needed because `T` is the template parameter; the same convention is used in `eos_press_adj`.
- **TBR/ARGS format:** two lines, `;`-separated, no inputs on the TBR line, and the return output not on ARGS. Listing the constexpr constants as "live" is harmless.

**Tests:** I ran `ctest -R adjoint_eos_dP_fd` on host. Result: 2144 assertions, 246 failed, and all 3 test cases failed. V4 was not run because no CUDA tree is configured.

| Check | wrt = ρ (all phases) | wrt = T (all phases) |
|---|---|---|
| V1 max rel err | 1.3e-6 to 2.3e-6: **fail** | 2.8e-8 to 1.9e-7: pass |
| V2 max abs err | 1.4e-10 to 1.5e-9: **fail** | 5e-13 to 2.6e-12: **fail** at some points |

- **V1 detail:** the adjoint agrees with FD to 6–7 digits (e.g. 49.3721 vs 49.3719). For the P component, FD gives about 2e-6 while the adjoint gives 0 or 2e-12; the exact value is 0 because P cancels in every difference.
- **V2 detail:** both sides agree to 10–11 significant digits, and the error grows as 1/h: about 1e-9 at h=1e-4 against about 1e-12 at h=1e-2.
- **V3:** the result is consumed, its value matches `f<double>`, and the inputs are unchanged at every point. Only the doubling check fails (145 times), on x̄ values that are exactly 0 or small in exact arithmetic (x̄_P about 1e-12, x̄_T about 1e-5). These sit on top of cancelling ±|∂P|/h terms.
- **Test file:** it includes `verify.hpp` and sets no tolerance of its own. The domain is ρ, T > 0 and P in [0, 400]. It has one spec per (phase, wrt), points for each arm (A = no second pass, B = second pass rejected, C = second pass accepted), and points in V2/V3 for the `fp1 == 0` abs kink and for P = the pressure at (rho, T). No index parameters, so no aliasing case is needed.
- **Arm B has no V1 point:** `b1`/`b2` flip within 0.05h because `trunc` is rounding noise, so arm B is checked only by V2/V3.

**Findings:**
1. `tests/adjoint/test_eos_dP_fd.cpp` (whole file) against `verify.hpp:115/143/189` (V1/V2/V3 under DESIGN §9): the fixed host tolerances fail.
   - **Cause:** the result is a difference of rounded pressures of up to ~400 GPa divided by h = 1e-4 or 1e-2, so gradient terms of size about |∂P|/h cancel. The second-pass decision (`b1`/`b2`) and `h_opt` also depend on `trunc`, which is itself rounding noise. The underlying rule is smooth, but its computed value is noisy at about the 1e-6 level for wrt=ρ.
   - **Fix:** not a writer re-derivation; the adjoint text is right. It needs one of two things decided above the writer:
     - **(a)** A DESIGN §9 amendment making host V1/V2/V3 condition-aware, like V4's c factor. For example, scale V2 by Σ|contribution| instead of |⟨ȳ,ẏ⟩|, and make V1 and the doubling check relative to the forward's noise level.
     - **(b)** A restructured forward, for example differentiating an analytic ∂P/∂ρ and ∂P/∂T rather than a difference quotient.
   - Once either lands, re-run the verification.
2. None against R1–R9, signature or format.

**Summary for reviewer_notes:** Adjoint text clean against R1–R9 (both passes mirrored, recorded b0/b1/b2, h_opt differentiated, plain-T acceptance estimates, TBR/ARGS correct), but V1 (wrt ρ, rel err ≤ 2.3e-6), V2 (≤ 1.5e-9, 10–11 digits agreement) and the V3 doubling check fail from 1/h cancellation and noise-driven b1/h_opt; needs a DESIGN §9 condition-aware host bound or a restructured forward, not another writer pass.

Two small commands were blocked because they needed approval this session can't give: writing the ctest log to a `/tmp` file, and a `sed` filter. I got the same information by piping ctest output through `grep` instead.