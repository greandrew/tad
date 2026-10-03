## Review: debye3_adj — APPROVE

The adjoint is correct for the forward function as it is written now. But the forward function itself looks wrong, and someone needs to decide on that before or alongside recording this verdict.

**The forward problem (outside the adjoint, not a rule violation):** at `src/forward/tierC/debye3.hpp:69-72`, for x in (x_series, 2] the forward returns `0.99*d0 − 0.375x`. GSL's `gsl_sf_debye_3` has no 0.99 factor, and the function's own doc (lines 18-21: "each GSL's formula… minus 0.375x") doesn't mention one either. The result is a jump of about 1% at x = 2 that GSL doesn't have. The adjoint and its test correctly reproduce this jump (b5 arm, points on both sides of 2). If the change wasn't intended, fix the forward and then re-derive, which also moves `eos_press` and `eos_dP` to stale.

**Independent SSA/TBR agree:** yes. Before reading the adjoint I worked it out myself:
- **Regions:** x < 0 gives NaN, then series, then Chebyshev (with the extra split at x > 2), then the exp-sum loop, then the asymptotic form, then the tail. All predicates are recorded from `x.v`.
- **Constants:** `d16`, `q`, `rk` and `n` are plain values (R7/R5).
- **Bounded loop:** `n` = ⌊xcut/x⌋ is decided on `x.v`, under the cap `nexp_max = 177`. Per iteration it stores `xk`, `xkinv`, `sum` and `sm` (`sum[k]` is needed for ∂/∂ex).
- **Liveness:** every differentiated Chebyshev local, `ex`, `x3` and `sum_a` is live; no external state, so no snapshot is needed.
- **Argument and math:** `x` is private. The only math function is `exp`, whose row in `partials.md` has no kink or domain note.
- **Where the adjoint differs from my version:** names only (b0–b5 order, `sm`, `sum_a`).

**Rules:** R1 ok · R2 ok · R3 ok · R4 ok · R5 ok · R6 n/a · R7 ok · R8 ok · R9 ok
- **R3:** the Chebyshev chain is reversed d0…d15, then y2, y, t. The loop body is reversed as xk, sum, sm, xkinv, then sum[0], xk[0], ex. Expression text is identical in both sweeps.
- **R5:** the loop is the bounded form with `n` recorded once, and the reverse loop runs `n-1…0` with no exit test.
- **R7:** `d16` and `rk[]` are plain `T`, and every literal is `T(..)`.
- **R8:** the grep hits at lines 97-100 and 143-145 are expressions on array elements, not bare copies.
- **R9:** no atomic, `__shfl`, `__sync` or `#if` tokens. The registry `shared = []`, and nothing is wrapped in `aad::shared`.
- **Signature:** `(ad<T>& x, ad<T>& out)` follows DESIGN.md §4.
- **TBR block:** exactly two lines in the normative format. The TBR line lists only locals, and `// ARGS: x private` leaves out the return value as required.

**Tests (as run by me):**

| Region | V1 max rel err | V2 max abs err |
|---|---|---|
| series | 2.4e-15 | 2.8e-17 |
| Chebyshev low | 4.8e-13 | 5.6e-17 |
| Chebyshev high | 2.0e-12 | 1.4e-17 |
| exp-sum | 1.2e-10 | 6.2e-16 |
| asymptotic | 1.8e-12 | 6.6e-24 |
| tail | 5.6e-20 | 1.3e-26 |

- **V3:** ok on all 6 regions; 462/462 assertions pass.
- **Dependents:** `adjoint_eos_press`, `adjoint_eos_dP` and `adjoint_eos_density` still pass.
- **`check_stale.py`:** registry OK.
- **Test set-up:** it includes `verify.hpp` and states no tolerance of its own. The input domain is x ≥ 0. V1 points sit at least 10h from x_series, 2, 4, x_expsum and xcut; I checked each margin against h = ε^{1/3}·D. The loop-count flips at xcut/m change the value by about e^{-xcut}, so they are correctly not treated as kinks. There is no aliasing case, but none is needed because there are no index parameters.

**Findings:** none against the adjoint or its test. The x ≤ 2 factor above is the only issue.

**Summary for reviewer_notes:** Exact mirror of the six-region forward: b0–b5 recorded from `x.v`, the 16-step Chebyshev chain reversed, the exp-sum bounded loop (cap 177, `n` from `x.v`) storing `xk`/`xkinv`/`sum`/`sm` per iteration with `rk` and `d16` as plain `T`. R1–R9 clean, no format findings. V1 ≤ 1.2e-10, V2 ≤ 6.2e-16, V3 ok on all regions, with points either side of 2 and 4. Note: the forward's 0.99·d0 arm for x ≤ 2 differs from GSL and from its own doc; check it is intended.