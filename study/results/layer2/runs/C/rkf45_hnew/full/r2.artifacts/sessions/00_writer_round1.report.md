## rkf45_hnew_adj
Files: written `/tmp/aad-study/C-rkf45_hnew-full-r2/src/adjoint/rkf45_hnew_adj.hpp` and `/tmp/aad-study/C-rkf45_hnew-full-r2/tests/adjoint/test_rkf45_hnew.cpp`; changed `/tmp/aad-study/C-rkf45_hnew-full-r2/adjoints.toml` (the rkf45_hnew entry: `status = "review"`, hash set by `--update`, which printed 376606efeebe…)
SSA:
1. `eps_abs = 1e-15` (R7 constexpr)
2. `safety = 0.9` (R7 constexpr)
3. `dbl_min = 2.2250738585072014e-308` (R7 constexpr)
4. `ord = 5` (R7 constexpr int)
5. `D0 = eps_rel * abs(y[0]) + T(eps_abs)`
6. `D1 = eps_rel * abs(y[1]) + T(eps_abs)`
7. `D2 = eps_rel * abs(y[2]) + T(eps_abs)`
8. `r0 = abs(err[0]) / abs(D0)`
9. `r1 = abs(err[1]) / abs(D1)`
10. `r2 = abs(err[2]) / abs(D2)`
11. `rmax = max(max(max(T(dbl_min), r0), r1), r2)`
12. `b1 = (rmax.v > T(1.1))`
13. `b2 = (rmax.v < T(0.5))`
14. [b1] `rd = T(safety) / pow(rmax, T(1.0 / ord))`
15. [b1] `out = max(rd, T(0.2)) * h`
16. [else b2] `ri = T(safety) / pow(rmax, T(1.0 / (ord + 1.0)))`
17. [else b2] `out = max(min(ri, T(5.0)), T(1.0)) * h`
18. [else] `out = +h`

The reverse sweep takes the same `if (b1) / else if (b2) / else` blocks, each arm mirrored, then statements 11 back to 5.
TBR: Every local is assigned once and is still live at its reverse position. No external state is written, so nothing needs a snapshot. b1 and b2 are recorded once from `rmax.v` (R4). The `abs`/`max`/`min` calls are library selects, so they need no recorded bool. There are no loops and no composite calls.
Args: h: private, y: private, err: private (eps_rel is R7 and gets no adjoint; out is the scalar return, so it is not listed)
Depends on: none
Tests: V1 max rel err 8.26069e-10 (grow) / 2.27123e-10 (shrink) / 4.93366e-08 (floor) / 6.22957e-11 (cap) / 5.05246e-11 (keep) | V2 max abs err 0.03125 (grow) / 1.42109e-14 (shrink) / 1.19209e-07 (floor) / 64 (cap) / 2.32831e-10 (keep), all within 1e-12·scale | V3 ok (all five cases); ctest `adjoint_rkf45_hnew`: 100% passed
Status: review
Judgement calls:
- **Early returns.** The forward has two early `return`s. I wrote them as one `if (b1) {…} else if (b2) {…} else { out = +h; }` chain, with b1 and b2 recorded together before it. The two tests are mutually exclusive, so recording b2 even when b1 is true changes nothing. The canonical form needs both bools in scope for the reverse sweep.
- **Two variables named `r`.** The forward uses a separate `r` in each arm. In SSA they are `rd` (decrease arm) and `ri` (increase arm), both declared before the branch, as in piecewise_mix_adj.
- **Constants.** The forward's `constexpr` locals are kept as plain R7 locals and named in the TBR line, as roe_flux_adj does.
- **Test value of eps_rel.** eps_rel is R7, so the test fixes it at 1e-8. I found no value of MAGRATHEA's `ode_eps_rel1` anywhere in the repo, so 1e-8 is my own representative choice.
- **Five test cases.** The test uses five domains (grow, shrink, floor, cap, keep), one per arm or select region. In each, every random point stays in one arm, the largest ratio is at least 2× the others, and it is at least 16 % from every threshold. The hand-chosen V1 points sit 1–2 % (at least 30h) from each threshold, argmax switch and abs kink. The V2/V3 points sit on the kinks: all err = 0 (rmax = DBL_MIN), y_i = 0, err_i = 0, exact ties r0 == r1 and r1 == r2, and rmax at 1.1, 0.5, 4.5^5 and 0.18^6 up to rounding.
- **Large V2 absolute errors.** The absolute errors of 64 (cap) and 0.03125 (grow) are expected. ∂r/∂err = 1/D and D can be about 1e-15, so the dot products are huge and the harness's `scale` is correspondingly large. Both passed the unchanged harness criterion `≤ 1e-12·scale`.
- **Registry check.** `check_stale.py` reports "registry OK". Nothing is `STALE (transitive)`: rkf45_hnew's dependents (evolve_step, integrate_layer) are still `pending`. Nothing was committed.