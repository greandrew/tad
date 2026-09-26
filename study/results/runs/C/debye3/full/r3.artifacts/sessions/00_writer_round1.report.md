## debye3_adj
Files: written `/tmp/aad-study/C-debye3-full-r3/src/adjoint/debye3_adj.hpp` and `/tmp/aad-study/C-debye3-full-r3/tests/adjoint/test_debye3.cpp`; changed `/tmp/aad-study/C-debye3-full-r3/adjoints.toml` (debye3 set to `review`, hash recorded with `--update`).

SSA:
1. Five branch flags, each recorded once from `x.v`: `b0 = x<0`, `b1 = x<x_series`, `b2 = x<=4`, `b3 = x<x_expsum`, `b4 = x<xcut`. The forward's early returns become the chain `if b0 … else if b4 … else` (R4).
2. [b0] `out = T(NAN)`
3. [b1] `out = T(1.0) - T(3.0)*x/T(8.0) + x*x/T(20.0)`
4. [b2] `t = x*x/T(8.0) - T(1.0)`
5. `y = (T(2.0)*t - T(-1.0) - T(1.0)) / T(1.0 - (-1.0))`
6. `y2 = T(2.0)*y`. `d16 = T(-0.24e-17)` is a plain `T` constant (R7), not an SSA statement.
7. to 21. `d15 = y2*d16 + c15`, then `d_j = y2*d_{j+1} - d_{j+2} + c_j` for j = 14 … 1
22. `d0 = y*d1 - d2 + T(0.5*2.707737068327440945)`
23. `out = d0 - T(0.375)*x`
- [b3] `q = T(xcut)/x.v` is plain `T`. The `while` loop records `nexp` (cap `nexp_max = 177`).
24. `ex = aad::exp(-x)`
25. `xk[0] = T(nexp)*x`. `rk[0] = T(nexp)` is plain `T`.
26. to 28. Iteration 0, peeled: `xk_inv[0] = T(1.0)/xk[0]`; `sa[1] = (((T(6.0)*xk_inv[0]+T(6.0))*xk_inv[0]+T(3.0))*xk_inv[0]+T(1.0))/rk[0]`; `rk[1]` (plain); `xk[1] = xk[0] - x`
29. to 32. For i = 1 … nexp-1: `xk_inv[i] = T(1.0)/xk[i]`; `sm[i] = sa[i]*ex`; `sa[i+1] = sm[i] + (…xk_inv[i]…)/rk[i]`; `rk[i+1]` (plain); `xk[i+1] = xk[i] - x`
33. `out = T(val_infinity)/(x*x*x) - T(3.0)*sa[nexp]*ex`
34. [b4] `x3 = x*x*x`
35. `sum = T(6.0) + T(6.0)*x + T(3.0)*x*x + x3`
36. `out = (T(val_infinity) - T(3.0)*sum*aad::exp(-x))/x3`
37. [else] `out = ((T(val_infinity)/x)/x)/x`

The reverse sweep is the same chain on the same recorded flags, each arm mirrored. The exp-sum loop runs i = nexp-1 … 1, then the peeled iteration 0 in reverse. Plain-`T` statements have no mirror.

TBR:
- All locals are single-assignment and read only on their own arm, so all are live.
- `b0` … `b4` and `nexp` are recorded from `x.v` and never re-evaluated.
- In the exp-sum arm, `xk[i]`, `xk_inv[i]`, `sm[i]` and `sa[i]` are stored per iteration, and `rk[i]` is stored per iteration as plain `T` (R5).
- There is no external state and no snapshots (R6).

Args: x: private

Depends on: none. `check_stale.py` reports "registry OK" with no STALE (transitive) entries. The dependent `eos_press` is still `pending`.

Tests: V1 max rel err 2.76e-07 (small x) / 4.41e-10 (main) / 3.53e-19 (large x) | V2 max abs err 5.55e-17 / 1.47e-16 / 5.17e-26 | V3 ok (all three specs). 278/278 assertions pass, and the full `adjoint_` suite (25 tests) still passes.

Status: review

Judgement calls:
1. **Loop direction.** The forward loop counts i = nexp … 1, but the body never reads i; it only uses the loop-carried `xk`, `rk` and `sum`. So I wrote the loop in the standard bounded form, i = 0 … nexp-1 forward and nexp-1 … 0 in reverse. The count is found by the forward's own `while` loop on `x.v` before the loop starts, rather than by a `break`.
2. **Peeled first iteration (R7).** The sum starts at the constant 0. An `ad<T>` loop state `sa[0] = T(0.0)` would have a dead adjoint, so I peeled iteration 0, following the approved `llsq_term`. Because 0·ex + a == a exactly, `sa[1] = term_0/rk[0]` is bitwise equal to the forward. `sa[0]` and `sm[0]` are never assigned or read. This needs nexp ≥ 1, and in this arm nexp ≥ 20. Note that the verified `gmm_loglik` and `burgers_steps` keep `T(0)` initial values as `ad<T>` instead, so the two precedents disagree.
3. **Declarations and constants.** All arm locals are declared before the branch chain, as in `piecewise_mix`. The forward's `constexpr` constants are repeated at the top of the forward sweep.
4. **Test layout.** The test uses three specs (small [0, 1e-4], main [0, 60], large [500, 900]) so the V1 step fits each region, calling the drivers directly as `test_lambert_w.cpp` does.
   - The series region is only 4.2e-8 wide. With D = 1e-4 the step is 6.1e-10, and that step's rounding noise sets the small-x V1 figure of 2.8e-7.
   - Changes in `nexp` at x = xcut/k are not treated as kinks, because the term gained or lost is about e^{-xcut} ≈ 2e-308.
   - V2/V3 sit exactly on 0, x_series, 4, x_expsum, xcut and xcut/21.
   - x < 0 (NaN) is not tested, because V3 cannot compare NaN values.
5. **Unchecked: random points near boundaries.** I could not confirm that the 8 seeded random points per spec stay ≥ 10h from a region boundary. Scratch programs outside the repo and ad-hoc Python both needed approval. V1 passes at every point, and the boundaries are smooth to far below V1's resolution.