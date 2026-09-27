I couldn't hash-compare `verify.hpp` with the other study trees because listing `/tmp/aad-study/` needed approval, which isn't available in this session. Its tolerances and `k_random_points = 8` do match DESIGN §9 line for line.

## Review: eos_dP_fd_adj — REJECT

The adjoint's mirror is correct, but the test fails V1 and V2 at the fixed §9 tolerances. The misses look like the function's own conditioning, not an adjoint error, and fixing that needs a §9 decision, not a change to the adjoint. I did not edit any file.

**Independent SSA/TBR agree:** yes. My step-1 analysis matches the writer's:
- **Branches:** the `wrt` branch is recorded once as `b1`. `x` is the value copy `+rho_c` or `+T_c`, and `h` is a plain `T`.
- **`eos_press` calls:** there are 8, each as argument local → call on `.v` → `- P_c`, and each mirrors to `eos_press_adj` at the right place.
- **Differentiated locals:** `r3`, `r5`, `e3`, `e5`, `dy`, `trunc` and `round` are `ad<T>` because they feed `h_opt` through `pow(u, c)`.
- **Predicate-only quantities:** `error`, `f3`, `f5`, `dy_opt`, `trunc_opt`, `round_opt` and `error_opt` are plain `T` from `.v`.
- **Output:** `result` becomes a single assignment to `out`, choosing `r_opt` or `r_0` via `b3 = b2 && accept`.
- **Storage and arguments:** nothing needs storing or snapshotting, and there are no loops. `rho`, `T` and `P` are private; `phase` and `wrt` are R7.
- **Math functions:** `abs`, `max` and `pow(u, c)` all have rows in `partials.md`. `pow` is only reached with `round/(2·trunc) > 0`, so it stays in its domain.

The one difference is the entry copies `rho_c = +rho`, `T_c = +Temp`, `P_c = +P` (adjoint:23–25). They are plain straight-line value copies (allowed by R8) with an exact mirror at 182–184, so each input gets one net accumulation. No rule is broken, and this is what makes V3 pass.

**Rules:** R1 ok · R2 ok · R3 ok · R4 ok · R5 n/a · R6 n/a · R7 ok · R8 ok (grep clean) · R9 ok (grep clean; registry `shared = []`, no `aad::shared` used)
- Signature `(rho, Temp, P, phase, wrt, out)` follows DESIGN §4. The `T` → `Temp` rename is needed because `T` is the scalar template parameter.
- The body structure (TBR block, forward sweep, reverse sweep) is correct.
- The ARGS line (`rho private; Temp private; P private`) is correct and leaves out `out`.

**Tests** (run by me with `ctest -R adjoint_eos_dP_fd`; 125 of 1981 assertions fail):

| Check | `wrt = T` specs (7) | `wrt = rho` specs (7) |
|---|---|---|
| V1 | all pass, max rel err ≤ 6.9e-8 | all fail |
| V2 | small misses of 1.2–2.9e-12 at scale ≈ 1 in some specs | all fail, max abs err 1.7e-10 to 1.3e-9 against a bound of 1e-12·scale (scale ≈ 1–60) |
| V3 | pass | pass |

- **V1 rho component:** relative error is 1.0–3.5e-6, for example phase 4 point 0: fd = 49.8443, ad = 49.8445.
- **V1 P component:** fd is about ±1e-6 while ad is about 1e-11. The true ∂/∂P is about 0, because P cancels in every difference.
- **Other checks:** the test adds no tolerance of its own, and the domains respect ρ > 0, T > 0 (Fe liquid T ≥ 1811 K). V1 hand points have 10h sign/outcome clearance, and points for b2 = false, b2 && !b3 and b2 && b3 sit in `v23_points`. The aliasing case is not applicable because there are no index parameters.

The V2 miss size matches what the scheme predicts. `r_0 = r5/h` with h = 1e-4 pushes about (4/3)·10⁴·∂P/∂ρ ≈ 7e5 into `rho_c.a` from each side, and those contributions nearly cancel. So the rounding floor is around 1e-10. The dual tangent (`f<dual>`) does the same cancellation with different rounding. With h = 1e-2 (`wrt = T`) the amplification is 100× smaller, and the misses drop to about 1e-12. Similarly, the V1 misses are the rounding noise of an outer finite difference taken on an inner finite difference.

**Findings:**
1. **tests/adjoint/test_eos_dP_fd.cpp:108–109 — DESIGN §9 V1 and V2 fail.** The misses sit at the conditioning floor of the difference scheme. I checked the arithmetic and the mirror found nothing wrong. The writer cannot fix this: the mirror can't change, and the test may not set its own tolerance.
   - **Fix:** the owner (main agent or user) makes a §9 decision, recorded in DESIGN.md, the `aad-semantics` skill and `verify.hpp`. For example: a condition-aware V2 scale (∑|contribution|, or scale × 1/h for difference-quotient functions) plus a V1 noise allowance for functions that are themselves difference quotients.
   - Then re-run. With the current §9 this adjoint cannot reach `verified`.
2. **src/adjoint/eos_dP_fd_adj.hpp:17 — TBR format finding.** Two items group several names together with prose: "eps, h_rho, h_T, h, error, … error_opt R7 plain T, live" and "b1 (stmt 4), b2 (stmt 28), b3 (stmt 51) recorded once, live (R4)". The `constexpr` literals `eps`, `h_rho` and `h_T` are listed as if they were live locals.
   - **Fix:** one `;`-separated item per local, e.g. `h (stmt 6) live; error (stmt 27) live; b2 (stmt 28) recorded (R4); …`, and drop the `constexpr` literals.

**Summary for reviewer_notes:** REJECT: mirror, R1–R9, signature and ARGS are correct and V3 passes in all 14 specs, but V1 (all wrt = rho specs, ~1–4e-6 rel) and V2 (wrt = rho up to 1.3e-9 abs, some wrt = T points ~2e-12) fail at the rounding floor of the 1/h = 1e4 difference scheme, so this needs a §9 decision (condition-aware V1/V2 for difference-quotient functions); plus a TBR format nit at line 17 (grouped items, constexpr literals listed).