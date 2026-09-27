## debye3_adj
Files: written `/tmp/aad-study/C-debye3-full-r4/src/adjoint/debye3_adj.hpp` and `/tmp/aad-study/C-debye3-full-r4/tests/adjoint/test_debye3.cpp`; changed `/tmp/aad-study/C-debye3-full-r4/adjoints.toml` (debye3 entry: `status = "review"`, hash recorded by `--update`, `d18f99055aee…`)
SSA:
1. constexpr `val_infinity, xcut, x_series, x_expsum, nexp_max` (R7)
2. `const T d16 = T(-0.24e-17)` (R7, moved up so the reverse sweep can see it)
3–7. `b0 = x.v < 0`, `b1 = x.v < x_series`, `b2 = x.v <= 4`, `b3 = x.v < x_expsum`, `b4 = x.v < xcut`: all recorded from `x.v` and turned into one `if / else if` chain.
Then one statement group per arm:
- **b0:** 8 `out = T(NAN)`
- **b1:** 9 `out = 1 − 3x/8 + x²/20`
- **b2:** 10 `t`, 11 `y`, 12 `y2`, 13–28 `d15 … d0` (Clenshaw), 29 `out = d0 − 0.375x`
- **b3:**
  - 30 `const T q = T(xcut)/x.v` (R7)
  - 31 `nexp` from the forward's `while`: the count recorded for R5
  - 32 `ex = exp(−x)`, 33 `xk[0] = T(nexp)·x`, 34 `rk[0] = T(nexp)` (plain T), 35 `sum[0] = T(0.0)`
  - loop `i = 0 … nexp−1`: 36 `xk_inv[i] = 1/xk[i]`, 37 `se[i] = sum[i]·ex`, 38 `sum[i+1] = se[i] + poly(xk_inv[i])/rk[i]`, 39 `rk[i+1] = rk[i] − 1` (plain T), 40 `xk[i+1] = xk[i] − x`
  - 41 `out = val_infinity/(x·x·x) − 3·sum[nexp]·ex`
- **b4:** 42 `x3`, 43 `sum_asy`, 44 `out`
- **else:** 45 `out = ((val_infinity/x)/x)/x`

The reverse sweep mirrors this list arm by arm. Plain-T statements have no mirror, and the loop runs `nexp−1 … 0`.
TBR: All locals are SSA and live at their reverse positions. `b0..b4` are recorded once (R4). `nexp` is recorded (R5). `xk[i], xk_inv[i], se[i], sum[i]` are stored per iteration, and the plain-T `rk[i]` is too, because the reverse sweep reads it. `q` is used in the forward sweep only. There is no external state, so nothing is snapshotted.
Args: x: private
Depends on: none (`aad::exp` only; `shared = []`)
Tests: V1 max rel err 1.21e-10 (worst region, exponential sum; the others are between 5.6e-20 and 2.0e-12) | V2 max abs err 3.72e-15 (condition factor 1 in all five regions) | V3 ok in all five regions. 388/388 assertions passed and the build gave no warnings.
Status: review
Judgement calls:
- **Loop index.** The forward loop runs `i = nexp … 1` but never uses `i` in its body. I wrote it in the canonical bounded form `i = 0 … nexp−1`, so storage slot `i` holds the forward's iteration `nexp − i`. I kept the forward's `while` loop and the name `nexp` as the recorded count instead of the canonical `n`. The cap is `nexp_max = 177`, which never binds because `x > 4` in this region.
- **Branch recording.** The early-return chain is an `if / else if` chain on `b0..b4`, all recorded up front. rkf45_hnew uses the same pattern.
- **Hoisted locals.** Locals that are only set inside an arm are declared before the chain. `d16` is a literal with zero tangent, so it is a plain `T` constant placed next to the constexprs.
- **`sum[0]`.** It is an `ad<T>` array element assigned the constant `T(0.0)`, mirrored by `adj(sum[0]) = T(0.0)`, which only consumes its adjoint. I did not make it plain T because it belongs to the loop-carried differentiated array.
- **Recorded count changes.** `nexp` changes at `x = xcut/k`. The term gained or lost there is about 3e^{-708} ≈ 1e-308, below what V1 can resolve, so under DESIGN §9 it is not a kink. V1 includes the point `x = xcut/100`.
- **Test regions.** The test uses five specs, one per region, with each domain kept at least 10h from the region thresholds. V2/V3 points sit exactly on every threshold, and also one ulp to the side at x_series, 4, x_expsum and xcut.
- **Untested arm.** The NaN arm (`x < 0`) has no test: V3 cannot compare NaN values, and it is outside the domain.
- **Weak checks at large x.** For x > 35, V1/V2 pass mostly because of the harness's absolute floor of 1, since f and f′ are tiny there (below 1e-3). They still pass, and the observed V2 errors there are 1e-25 or smaller.
- **Registry check.** `python3 tools/check_stale.py` reports "registry OK" with no STALE (transitive) dependents; eos_press and eos_dP remain `pending`.

Nothing is committed.