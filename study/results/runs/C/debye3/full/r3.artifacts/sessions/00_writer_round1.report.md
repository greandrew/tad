## debye3_adj
Files: written `/tmp/aad-study/C-debye3-full-r3/src/adjoint/debye3_adj.hpp` and `/tmp/aad-study/C-debye3-full-r3/tests/adjoint/test_debye3.cpp`; changed `/tmp/aad-study/C-debye3-full-r3/adjoints.toml` (debye3 entry: `status = "review"`, hash recorded with `--update`)
SSA:
1. Constants (R7): `val_infinity, xcut, x_series, x_expsum` (constexpr double), `nexp_max = 177`, `d16 = T(-0.24e-17)`.
2. Branch flags, all recorded once from `x.v`: `b1 = x.v < 0`, `b2 = x.v < x_series`, `b3 = x.v <= 4`, `b4 = x.v < x_expsum`, `b5 = x.v < xcut`. They drive one if / else-if chain.
3. b1 arm: `out = T(NAN)`.
4. b2 arm: `out = 1 − 3x/8 + x·x/20`.
5. b3 arm:
   - `t = x·x/8 − 1`
   - `y = (2t − (−1) − 1)/(1 − (−1))`
   - `y2 = 2y`
   - `d15 = y2·d16 + c15`
   - `d14 … d1 = y2·d_{j+1} − d_{j+2} + c_j`
   - `d0 = y·d1 − d2 + c0`
   - `out = d0 − 0.375x`
6. b4 arm:
   - `q = xcut/x.v` (plain T); a while loop sets `nexp` (the recorded count n, capped at 177)
   - `ex = exp(−x)`
   - `xk[0] = nexp·x`, `rk[0] = nexp` (plain T), `sum[0] = 0`
   - for i = 0…nexp−1:
     - `xk_inv[i] = 1/xk[i]`
     - `sume[i] = sum[i]·ex`
     - `sum[i+1] = sume[i] + (((6·xk_inv[i]+6)·xk_inv[i]+3)·xk_inv[i]+1)/rk[i]`
     - `rk[i+1] = rk[i] − 1` (plain T)
     - `xk[i+1] = xk[i] − x`
   - `out = val_infinity/(x·x·x) − 3·sum[nexp]·ex`
7. b5 arm:
   - `x3 = x·x·x`
   - `sum5 = 6 + 6x + 3x·x + x3`
   - `out = (val_infinity − 3·sum5·exp(−x))/x3`
8. else arm: `out = ((val_infinity/x)/x)/x`.

The reverse sweep is this list mirrored per arm. The loop runs nexp−1…0 with no exit test. Plain-T statements (`q`, `rk`, `d16`) have no mirror.
TBR: the b1–b5 flags are recorded from `x.v` (R4). The Chebyshev locals, `ex`, `x3` and `sum5` stay live (R1). Per iteration, `xk[i]`, `xk_inv[i]`, `sume[i]` and `sum[i]` are stored, as is the plain `rk[i]`, and `nexp` is recorded (R5). No external state is written, so nothing needs a snapshot.
Args: x: private
Depends on: none
Tests: V1 max rel err 6.83e-15 (series) / 2.02e-12 (chebyshev) / 1.22e-10 (expsum) / 1.79e-12 (asymptotic) / 2.25e-19 (tail) | V2 max abs err 5.55e-17 / 5.55e-17 / 6.68e-15 / 3.31e-24 / 1.29e-26, condition factor 1 in every region | V3 ok in all five regions (doctest 399/399 assertions passed; ctest `adjoint_debye3` Passed)
Status: review
Judgement calls:
- **Early returns become one chain.** The forward's early returns are one if / else-if chain, with all five flags recorded up front from `x.v`. This follows the `rkf45_hnew_adj` precedent. Branch locals are declared before the chain.
- **Constants stay plain `T` (R7).** `d16` is a constant, `rk` is the term index and `q` only decides the trip count, so none of them is differentiated and none has a reverse statement. `sum[0] = T(0.0)` is an `ad<T>` array element, so it is mirrored as `adj(sum[0]) = T(0.0)`, as `sf_substeps` does.
- **Loop re-indexing.** The forward loop counts `i = nexp … 1` but its body never reads `i`. Storage is indexed by iteration 0…nexp−1, so iteration i is the forward's iteration nexp−i. The recorded count keeps the forward's name `nexp` rather than the canonical `n`.
- **Renames.** Each iteration's first `sum = sum*ex` becomes `sume[i]`. The asymptotic arm's `sum` is renamed `sum5` so it does not clash with the loop's `sum` array.
- **Test layout.** The test has one spec per region and calls `v1`/`v2`/`v3` directly, as `test_lambert_w` does. That way each region's V1 step h comes from its own domain, and each domain sits at least 10h inside its region.
- **Loop count is not a kink.** `nexp` changes at x = xcut/m, but the term it adds or drops is about 1e-308, far below what V1 can resolve (DESIGN §9).
- **x < 0 is not tested.** That arm returns NaN (GSL's domain error), and the harness has no NaN comparison.

`check_stale.py` reports "registry OK" with no STALE (transitive) dependents. The debye3 callers `eos_press` and `eos_dP` (and `eos_density` through them) are still `pending`. Nothing was committed.