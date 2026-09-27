## Review: debye3_adj — APPROVE

I approve `debye3_adj`: the adjoint follows every rule and all V1–V3 tests pass.

Independent SSA/TBR agree: **yes**. I wrote my own analysis before opening the adjoint, and it matches on every point:
- **Branches:** five bools b1–b5, each recorded once from `x.v`, driving one if/else-if chain.
- **Constants (R7):** the Chebyshev start `d16`, the count ratio `q`, the weights `rk[i]` and the zero start `sum0` are plain `T`.
- **Bounded loop (R5):** the trip count `nexp` is recorded once from `.v` under the forward's own cap (`nexp_max = 177`). `xk`, `xk_inv`, `sm` and `sum` are stored per iteration.
- **Arguments and math:** `x` is private and `shared = []`. The only math function is `exp`, whose partial uses the cached value and has no kink note.

The only structural difference from my plan is that the first loop iteration is split out on its own, so the constant zero start enters as the plain `T` `sum0` instead of a dead `ad<T>`. The reverse loop runs `nexp-1 … 1` and then mirrors that first iteration's statements in reverse order. That is exactly the backwards run of the iterations the forward executed. It is safe because in this region x is between 4 and 35.35, so `nexp` is at least 20 and `sum[nexp-1]` always exists.

Rules: R1 ok R2 ok R3 ok R4 ok R5 ok R6 n/a R7 ok R8 ok R9 ok
- **R1:** each arm's locals are declared before the chain and assigned once, only in their own arm.
- **R3:** I compared all 20 Chebyshev statements and the loop and asymptotic arms line by line against their reverse lines. The expression text is identical and in reversed order.
- **R8, R9:** the grep checks found only `int` control variables (lines 22, 48, 96, 139), with no `atomic`, `__shfl`, `__sync`, `#if` or `aad::shared`.
- **Signature:** `debye3_adj(ad<T>& x, ad<T>& out)` matches DESIGN.md §4.
- **TBR/ARGS block:** exactly two lines. The TBR line names only locals, and the ARGS line reads `x private` without the return output.

Tests (run by me, Release build, `ctest -R adjoint_debye3`, 417/417 assertions passed):
- **V1:** largest relative error per region: series 6.8e-15, Chebyshev 2.0e-12, exp-sum 1.2e-10, asymptotic 1.8e-12, tail 5.6e-18.
- **V2:** largest absolute error 8.0e-15 (exp-sum); condition factor 1 in every region.
- **V3:** ok in all five regions.
- **Registry:** `primal_debye3` passes and `check_stale.py` reports the registry OK, so the debye3 hash is current.

The test includes `verify.hpp` and sets no tolerance of its own. Each region's domain respects x ≥ 0 and has its own spec, so the V1 step follows that region's scale. I checked every V1 point and random domain: each sits at least 10h from its kinks at x_series, 4, 35.35 and 708.396. The tightest is 35.4, about 11.7h above 35.35. V2/V3 points sit on 0, x_series, 4, 35.35, 708.396 and the count boundary 708.396/100. Count changes at 708.396/k alter the value by about e^{-708}, far below what V1 can detect, so they are not kinks. No indices are parameters, so no aliasing case is needed.

Findings: none. Three things I could not do mechanically:
1. **Mirror diff:** the permission sandbox blocked the automated diff between forward and reverse statements (process substitution). I did the comparison by reading instead.
2. **`verify.hpp`:** there is no git history to diff against, so I only confirmed by grep that it contains nothing debye3-specific.
3. **NaN arm:** the x < 0 branch (`out = T(NAN)`, mirrored by `adj(out) = T(NAN)`) is checked by reading only. It is outside the declared domain and no test can reach it, which is consistent with §9.

Summary for reviewer_notes: APPROVE — all R1–R9 rules pass: 5 recorded branches, bounded exp-sum loop (nexp ≤ 177 recorded from .v, first iteration handled separately so the zero start is plain T, mirrored exactly); V1 ≤ 1.2e-10 rel, V2 ≤ 8e-15, V3 ok in all 5 region specs, kinks at x_series/4/35.35/708.4 covered.