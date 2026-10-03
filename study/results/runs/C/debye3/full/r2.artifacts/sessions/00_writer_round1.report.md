I wrote `debye3_adj`, and V1, V2 and V3 all pass. It builds with no warnings under `-Wall -Wextra -Werror`, and the registry entry is at `review`. One thing is not confirmed: I could not check that the 8 random V1 points sit at least 10h from each region boundary (see judgement call 6).

## debye3_adj
Files: written `/tmp/aad-study/C-debye3-full-r2/src/adjoint/debye3_adj.hpp` and `/tmp/aad-study/C-debye3-full-r2/tests/adjoint/test_debye3.cpp`; changed `/tmp/aad-study/C-debye3-full-r2/adjoints.toml` (debye3 entry: `status = "review"`, `forward_sha256` set by `check_stale.py --update`)
SSA:
1. `b0 = (x.v < T(0.0))`
2. `b1 = (x.v < T(x_series))`
3. `b2 = (x.v <= T(4.0))`
4. `b3 = (x.v < T(x_expsum))`
5. `b4 = (x.v < T(xcut))`
6. [b0] `out = T(NAN)`
7. [b1] `out = T(1.0) - T(3.0)*x/T(8.0) + x*x/T(20.0)`
8. [b2] `t = x*x/T(8.0) - T(1.0)`
9. `y = (T(2.0)*t - T(-1.0) - T(1.0)) / T(1.0 - (-1.0))`
10. `y2 = T(2.0)*y`
11. `d16 = T(-0.24e-17)` (plain T)
12–26. `d15 … d1` (Clenshaw recurrence)
27. `d0 = y*d1 - d2 + T(0.5*2.707737068327440945)`
28. `out = d0 - T(0.375)*x`
29. [b3] `q = T(xcut)/x.v` (plain T)
30. `nexp` counted from q (int, the recorded count)
31. `ex = exp(-x)`
32. `xk[0] = T(nexp)*x`
33. `rk[0] = T(nexp)` (plain T)
34. `sum[0] = T(0.0)`
35–39. loop i = 0 … nexp-1:
    - 35 `xk_inv[i] = T(1.0)/xk[i]`
    - 36 `sum_ex[i] = sum[i]*ex`
    - 37 `sum[i+1] = sum_ex[i] + (((T(6.0)*xk_inv[i]+T(6.0))*xk_inv[i]+T(3.0))*xk_inv[i]+T(1.0))/rk[i]`
    - 38 `rk[i+1] = rk[i] - T(1.0)` (plain T)
    - 39 `xk[i+1] = xk[i] - x`
40. `out = T(val_infinity)/(x*x*x) - T(3.0)*sum[nexp]*ex`
41. [b4] `x3 = x*x*x`
42. `sum_asym = T(6.0) + T(6.0)*x + T(3.0)*x*x + x3`
43. `out = (T(val_infinity) - T(3.0)*sum_asym*exp(-x))/x3`
44. [else] `out = ((T(val_infinity)/x)/x)/x`

TBR: `b0`–`b4` are recorded once from `x.v` (R4). All the Chebyshev locals (`t`, `y`, `y2`, `d15`…`d0`) are SSA and still live at their reverse position; `d16` is a plain-T constant (R7). `q` is plain T and used only in the forward sweep. `nexp` is recorded once (R5). `xk[i]`, `sum[i]`, `xk_inv[i]` and `sum_ex[i]` are stored per iteration; `rk[i]` is a plain-T array stored per iteration. `x3` and `sum_asym` are live. There is no external state, so no snapshots are needed (R6).
Args: x: private
Depends on: none
Tests: V1 max rel err 2.03002e-10 (debye3, 21 points) | V2 max abs err 5.9848e-17 (condition factor 1) | V3 ok
Status: review
Judgement calls:
1. **Early returns.** The forward's chain of early returns became an `if / else if` chain on `b0..b4`. All five predicates are recorded together before the chain rather than lazily, which is safe because each reads only the input `x.v`. The reverse sweep uses the same chain and the same bools.
2. **Declarations ahead of the chain.** Every local that is assigned inside a branch arm and used in the reverse sweep is declared before the chain. That includes the plain-T `d16` and `rk[]`, which I value-initialised (`T d16{};`, `T rk[...]{};`) to match what `ad<T>` declarations do.
3. **Loop re-indexed.** The source loop `for (i = nexp; i >= 1; i--)` never reads `i`. I wrote it in the canonical bounded form: counter `i = 0 … nexp-1`, cap `nexp_max`, recorded count `nexp`, reverse loop `nexp-1 … 0`. The dead final update `xk[nexp]` is kept and mirrored so the forward sweep matches the source line for line.
4. **Renames.**
   - The asymptotic arm's `sum` is renamed `sum_asym` because it would clash with the loop array `sum[]` at function scope.
   - The second update of `sum` in each iteration (`sum = sum * ex`) is its own local, `sum_ex[i]`.
   - I kept the source names `nexp` and `nexp_max` rather than the canonical `n` / `NMAX`.
5. **Test domain.** The random points use x in [0, 40]; I added hand-chosen V1 points up to 750.
   - The series region (x below about 4.2e-8) is narrower than 10h, so only V2/V3 cover it.
   - x < 0 (NaN) is untested.
   - When `nexp` changes, the value moves by about e^-708, so by DESIGN §9 that is not a kink.
   - V2/V3 have points exactly on each region boundary and on one `nexp` change (xcut/100).
6. **Random-point distances not confirmed.** I could not show that the 8 random V1 points keep at least 10h from the boundaries: running the test binary directly, or a scratch script to rebuild the generator, needed approval I didn't have. The excluded bands cover about 0.04% of [0, 40] per point, and V1 passes at 2e-10, but this is unconfirmed.

Registry: `check_stale.py` prints "registry OK" with no STALE (transitive) lines. The pending dependents (`eos_press`, `eos_dP`, etc.) are listed only as not yet derived.