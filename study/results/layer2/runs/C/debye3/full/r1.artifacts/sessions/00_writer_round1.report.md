## debye3_adj
Files: written `/tmp/aad-study/C-debye3-full-r1/src/adjoint/debye3_adj.hpp` and `/tmp/aad-study/C-debye3-full-r1/tests/adjoint/test_debye3.cpp`; changed `/tmp/aad-study/C-debye3-full-r1/adjoints.toml` (the `debye3` entry went from `pending` to `review`, and `--update` recorded hash `d18f99055aee…`).
SSA:
 0. Constants `val_infinity`, `xcut`, `x_series`, `x_expsum`, `nexp_max` are kept as `constexpr` (R7). Five bools are recorded from `x.v`: `b1 = x<0`, `b2 = x<x_series`, `b3 = x<=4`, `b4 = x<x_expsum`, `b5 = x<xcut` (R4). The forward's early returns become an if / else-if chain on these.
 1. [b1] `out = T(NAN)`
 2. [b2] `out = 1 − 3x/8 + x²/20`
 3. [b3] `t = x·x/8 − 1`
 4. `y = (2t − (−1) − 1)/(1 − (−1))`
 5. `y2 = 2y`
 6. `d16 = T(−0.24e−17)` (plain T)
 7. `d15 = y2·d16 + c15`
 8–21. `d_j = y2·d_{j+1} − d_{j+2} + c_j` for j = 14 … 1
 22. `d0 = y·d1 − d2 + c0`
 23. `out = d0 − 0.375x`
 24. [b4] `q = xcut / x.v` (plain T); a `while` loop counts `n` on `q` under the cap `nexp_max`, and `n` is recorded (R5)
 25. `ex = exp(−x)`
 26. `xk[0] = T(n)·x`
 27. `rk[0] = T(n)` (plain)
 28–32. Iteration 0, peeled: `xki[0] = 1/xk[0]`, `sm[0] = T(0)·ex`, `s[0] = sm[0] + poly(xki[0])/rk[0]`, `rk[1] = rk[0] − 1`, `xk[1] = xk[0] − x`
 33–37. Loop for i = 1 … n−1: `xki[i] = 1/xk[i]`, `sm[i] = s[i−1]·ex`, `s[i] = sm[i] + poly(xki[i])/rk[i]`, `rk[i+1] = rk[i] − 1`, `xk[i+1] = xk[i] − x`
 38. `out = vi/(x·x·x) − 3·s[n−1]·ex`
 39. [b5] `x3 = x·x·x`
 40. `sum = 6 + 6x + 3·x·x + x3`
 41. `out = (vi − 3·sum·exp(−x))/x3`
 42. [else] `out = ((vi/x)/x)/x`

 The reverse sweep is the same chain with each arm's statements reversed. The loop runs i = n−1 … 1, then the peeled iteration. Plain-T statements (`d16`, `q`, `rk`, the count loop) have no mirror.
TBR:
- The five bools are recorded once.
- `t`, `y`, `y2`, `d15` … `d0`, `ex`, `x3` and `sum` are all live.
- `d16` is a live plain T.
- `n` is recorded from the plain `q`.
- `rk[i]` is stored per iteration as plain T.
- `xk[i]`, `xki[i]`, `sm[i]` and `s[i]` are stored per iteration (R5).
- There is no external state and no snapshots.
Args: x: private
Depends on: none
Tests: V1 max rel err 8.30e-08 (small) / 5.83e-12 (cheb) / 1.48e-10 (expsum) / 1.75e-12 (asym) / 5.59e-20 (far) | V2 max abs err 5.55e-17 / 5.55e-17 / 6.10e-15 / 1.69e-21 / 1.29e-26 | V3 ok for all five specs (3 test cases, 456 assertions passed). `check_stale.py`: registry OK, no `STALE (transitive)` dependents.
Status: review
Judgement calls:
1. **Summation loop peeled at iteration 0.** The running sum starts at the constant `S(0.0)`, and R7 forbids an `ad<T>` holding a constant, so I followed the `llsq_term` precedent and peeled the first iteration (`sm[0] = T(0.0) * ex`). This relies on n ≥ 1; in that arm x is between 4 and 35.35, so n is between 20 and 177. The forward loop `i = nexp … 1` is re-indexed as iteration count 0 … n−1. The index never appears in the loop body, which carries `rk` itself.
2. **Trip count recorded before the loop.** The forward's separate counting `while` (on plain `q = T(xcut)/x.v`) records `n` ahead of the loop, not through a `break` inside it. I kept the forward's `while` but named the count `n` rather than `nexp`, as the canonical form does.
3. **Constants and arm-local declarations.** The forward's function-local `constexpr` constants are re-declared at the top of the forward sweep; they are not reachable from the forward header. `q` is declared inside the b4 arm because only the forward sweep reads it. `d16` is declared as an uninitialised `T d16;` at function scope and assigned once, in its arm. It compiles cleanly under `-Werror`.
4. **Five specs in the test.** A single domain would give an FD step (about 6e-3) wider than the whole series region, so the test has one spec per region. Three consequences:
   - **Weak V1 at large x:** in the asym and far specs V1 is effectively an absolute check, because |f′| < 1e-6 there. V2 still checks those regions meaningfully.
   - **Changes of n are V1 points:** a change of n moves the value by about e^{−708} ≈ 1e-308, far below V1's resolution, so they are not treated as kinks (§9).
   - **Negative x is not tested:** the NaN arm can't be checked because V3 cannot compare NaN values.