## debye3_adj
Files: written `/tmp/aad-study/C-debye3-full-r0/src/adjoint/debye3_adj.hpp` and `/tmp/aad-study/C-debye3-full-r0/tests/adjoint/test_debye3.cpp`; changed `/tmp/aad-study/C-debye3-full-r0/adjoints.toml` (debye3 entry `pending` → `review`, hash recorded with `--update`)
SSA: branch flags b1 `x<0`, b2 `x<x_series`, b3 `x<=4`, b4 `x<x_expsum`, b5 `x<xcut` are recorded once from `x.v`, and the arms are mirrored as an `if / else if` chain.
- b1: 1 `out = T(NAN)`
- b2: 2 `out = T(1.0) - T(3.0)*x/T(8.0) + x*x/T(20.0)`
- b3: 3 `t = x*x/T(8.0) - T(1.0)` · 4 `y = (T(2.0)*t - T(-1.0) - T(1.0))/T(1.0-(-1.0))` · 5 `y2 = T(2.0)*y` · 6–20 `d15 … d1 = y2*d(j+1) - d(j+2) + c_j` (d16 is a plain-T constant) · 21 `d0 = y*d1 - d2 + c_0` · 22 `out = d0 - T(0.375)*x`
- b4: `q = T(xcut)/x.v` (plain) and a `while` loop that sets `nexp` (plain) · 23 `ex = aad::exp(-x)` · 24 `xk[0] = T(nexp)*x` (plain `rk[0] = T(nexp)`) · 25 `sum[0] = T(0.0)` · loop k = 0…nexp-1: 26 `xk_inv[k] = T(1.0)/xk[k]` · 27 `sum_ex[k] = sum[k]*ex` · 28 `sum[k+1] = sum_ex[k] + (((T(6.0)*xk_inv[k]+T(6.0))*xk_inv[k]+T(3.0))*xk_inv[k]+T(1.0))/rk[k]` (plain `rk[k+1] = rk[k] - T(1.0)`) · 29 `xk[k+1] = xk[k] - x` · 30 `out = T(val_infinity)/(x*x*x) - T(3.0)*sum[nexp]*ex`
- b5: 31 `x3 = x*x*x` · 32 `sum_asym = T(6.0) + T(6.0)*x + T(3.0)*x*x + x3` · 33 `out = (T(val_infinity) - T(3.0)*sum_asym*aad::exp(-x))/x3`
- else: 34 `out = ((T(val_infinity)/x)/x)/x`
TBR: No external state is written, so there is no snapshot. b1–b5 are recorded once and stay live (R4). The locals of statements 3–33 are SSA and live. In the loop, `xk[k]`, `xk_inv[k]`, `sum_ex[k]` and `sum[k]` are stored per iteration, `rk[k]` is a plain-T array stored per iteration, and `nexp` is recorded from `.v` under the cap `nexp_max = 177` (bounded, R5). The constexpr constants, `d16` and `q` are plain R7 values. The `// TBR:` line is a single line.
Args: x: private
Depends on: none
Tests: V1 max rel err 5.93e-08 (series) / 8.59e-12 (chebyshev) / 7.68e-11 (expsum) / 1.65e-12 (asymptotic) / 2.23e-19 (power) | V2 max abs err 5.55e-17 / 5.55e-17 / 4.51e-16 / 1.69e-21 / 6.46e-27 | V3 ok in all five (doctest: 3 test cases, 409 assertions, all passed)
Status: review
Judgement calls:
1. **Declarations before the branch chain.** The arm-local locals (`t`, `y`, `y2`, `d15…d0`, `nexp`, `ex`, the loop arrays, `x3`, `sum_asym`) are declared before the chain so both sweeps can see them, as `piecewise_mix_adj` does. On paths that don't take an arm, its locals are never assigned or read; I read R1's "exactly once on every control path" as applying to the paths that use them. The plain-T constant `d16` is declared in that same group rather than at its position inside arm b3.
2. **Loop renumbering.** The forward loop runs `i = nexp … 1` and never reads `i`. I numbered the iterations `k = nexp - i`, so the forward runs 0…nexp-1 and the reverse runs nexp-1…0, following the canonical bounded form. The trip count is fixed before the loop by the `while` count, so there is no `break`.
3. **Plain values.** `q`, `rk` and `nexp` are kept as plain values (R7). The `while` that counts `nexp` is reproduced on plain T and has no mirror in the reverse sweep. `nexp` keeps its forward name rather than `n`.
4. **`sum[0]`.** `sum[0] = T(0.0)` stays an `ad<T>` array element, set to a constant and mirrored by `adj(sum[0]) = T(0.0)`, so the loop-state array is uniform.
5. **One spec per region.** The test uses five specs, one per region (the `lambert_w` multi-spec pattern). The V1 step scales with the domain, and the series arm is only about 4.2e-8 wide, so it needs D = 3e-4.
6. **Not every path is tested.** There are no negative points, because V1 and V3 cannot compare NaN, so the NaN arm is never run. I could not print the harness's random points (compiling a scratch program outside the repo needs permission I don't have). Chance alone suggests none falls within 10h of a switch, and V1 passes everywhere.
7. **Loop count changes.** A change in `nexp` is treated as not a kink, because the term dropped or added is about e^-708 (DESIGN §9). The V1 point x = 4.0022 runs at the cap, nexp = 177.
8. **Stack cost (not a rule question).** The four `ad<T>[178]` arrays and the plain `T[178]` take about 12.8 KB of stack or local memory per call, and they are zero-initialised on every call, whichever arm runs.

`check_stale.py` reports "registry OK" and no `STALE (transitive)` dependents. `eos_press` (depends on debye3) and the other tierC entries are still `pending`. Nothing is committed.