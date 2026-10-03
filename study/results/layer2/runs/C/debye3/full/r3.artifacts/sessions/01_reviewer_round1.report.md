## Review: debye3_adj — APPROVE

I approve: all rules pass, there are no format findings, and V1–V3 pass. I couldn't do one planned step, the grep/diff that compares the two sweeps as text. It needed approval, which isn't available here, so it was denied. I compared all forward/reverse statement pairs by eye instead (forward lines 58–106 against reverse lines 110–152), and the expression text matches in every pair.

**Independent SSA/TBR agree: yes.** Before opening the adjoint, I worked out the following from the forward alone:
- **Branches:** five recorded bools taken from `x.v`: <0, <x_series, ≤4, <x_expsum, <xcut.
- **Chebyshev arm:** `t`, `y`, `y2` and `d15…d0` are `ad<T>` locals that must stay live. `d16` is a plain `T` constant.
- **Exp-sum arm:** `q` is a plain `T` from `.v`, and the count `nexp` is recorded once, capped at 177. `ex` stays live. `xk`, `xk_inv` and two SSA arrays for `sum` (after `*ex` and after `+term`) are stored per iteration. `rk` depends only on `nexp`, so it is a plain `T`.
- **Asymptotic arm:** `x3` and `sum` stay live.
- **External state:** none. **Arguments:** `x` private.
- **Math functions:** only `exp`; its row in `partials.md` has no domain note.

The adjoint matches all of this. The writer handled the loop differently from the textbook form: the first iteration is written out separately, because `sum` starts at the constant 0. That gives the same values bit for bit (0·ex + a == a when ex is finite and a > 0). The derivative is the same too, since the tangent of 0·ex is 0. It is safe because `nexp` ≥ 20 whenever that arm runs (x < 35.35). The reverse still covers iterations `nexp-1 … 0` in order, with no exit test.

**Rules:** R1 ok · R2 ok · R3 ok · R4 ok · R5 ok · R6 n/a · R7 ok · R8 ok · R9 ok
- **R1/R2:** every local is assigned once per branch; `nexp`, `q` and `rk` are control or plain values, and no left-hand side appears on its right.
- **R3:** each branch runs in exact reverse order. The plain-`T` statements (`rk`, `d16`) correctly have no mirror.
- **R5:** capped at 177, count recorded once from `.v`, reverse loop has no exit test.
- **R7:** all literals are `T(...)`; the `constexpr double` constants are copied unchanged from the forward.
- **R8/R9:** no bare `ad<T>` on any right-hand side, and no `atomic`, `__shfl`, `__sync` or `#if` in the body. The registry `shared` list is empty and nothing is wrapped in `aad::shared`.
- **Signature (§4):** `(ad<T>& x, ad<T>& out)` is correct.
- **TBR block:** exactly two lines. The TBR line lists only locals; the ARGS line reads `x private` and correctly leaves out `out`.

**Tests (run by me):** `ctest -R adjoint_debye3 -V` passed 278 of 278 assertions.
- **V1 max relative error:** 2.76e-7 on the small domain, 4.41e-10 on the main domain, 3.53e-19 on the large domain. The small-domain figure is what you'd expect from finite-difference rounding (ε·|f|/h ≈ 3.7e-7 with h ≈ 6e-10), not a derivative error.
- **V2 max absolute error:** 5.6e-17, 1.5e-16 and 5.2e-26.
- **V3:** ok on all three domains.
- **Registry:** `tools/check_stale.py` reports "registry OK".

The test includes `verify.hpp` and sets no tolerance of its own. I couldn't confirm the file is unmodified because there is no git history to compare against. I checked each kink's distance against the V1 step h = ε^{1/3}·max(|x|, domain bound):

| Kink | Test points | Nearest point's distance | 10h |
|---|---|---|---|
| x_series ≈ 4.21e-8 | 2e-8 / 1e-7 (small domain) | 2.2e-8 | 6.1e-9 |
| 4 | 3.99 / 4.01 | 0.01 | 3.6e-3 |
| x_expsum ≈ 35.3505 | 35.34 / 35.36 | 0.0095 | 3.6e-3 |
| xcut ≈ 708.396 | xcut ± 0.1 | 0.1 | 0.055 |

All of these are ≥ 10h away. V2/V3 points sit exactly on each boundary and on a term-count change (xcut/21). The count changes don't need V1 points, since each dropped term is about e^{-708}. No aliasing case is needed because there are no index parameters. The domain respects x ≥ 0.

**Findings:** none.

Notes, not rule violations:
- The x < 0 (NaN) branch is not tested, because V3 cannot compare NaN values. It is outside the declared domain, and the adjoint gives 0 there, which matches the forward's constant.
- The main-domain random V1 points can land within h of 0 or x_series. With the fixed seed they currently don't.

**Summary for reviewer_notes:** Adjoint matches an independently derived SSA/TBR (5 recorded branches, `nexp` recorded once with cap 177, exact first-iteration peel); R1–R9 and TBR format ok; V1 ≤ 2.8e-7, V2 ≤ 1.5e-16, V3 ok on three domains with all kinks ≥ 10h.