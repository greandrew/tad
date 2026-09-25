## ode_rk4_step_adj
Files: written `/tmp/aad-study/A-ode_rk4_step-full-r0/src/adjoint/ode_rk4_step_adj.hpp` and `/tmp/aad-study/A-ode_rk4_step-full-r0/tests/adjoint/test_ode_rk4_step.cpp`; changed `/tmp/aad-study/A-ode_rk4_step-full-r0/adjoints.toml` (entry `ode_rk4_step`: status `pending` → `review`; `forward_sha256` set by `--update`)
SSA:
1. `ys[0] = +y[0]`
2. `k1[0] = +x[0]`
3. `k2[0] = +x[0]`
4. `k3[0] = +x[0]`
5. `k4[0] = +x[0]`
6. `y[0] = ys[0] + h / T(6) * (k1[0] + T(2) * k2[0] + T(2) * k3[0] + k4[0])`

Loop `for i = 1..N-1` (trip count is the template parameter `N`, index is `int`):

7. `ys[i] = +y[i]`
8. `k1[i] = x[i] * ys[i - 1]`
9. `k2[i] = x[i] * (ys[i - 1] + T(0.5) * h * k1[i - 1])`
10. `k3[i] = x[i] * (ys[i - 1] + T(0.5) * h * k2[i - 1])`
11. `k4[i] = x[i] * (ys[i - 1] + h * k3[i - 1])`
12. `y[i] = ys[i] + h / T(6) * (k1[i] + T(2) * k2[i] + T(2) * k3[i] + k4[i])`

The reverse sweep is the exact mirror: the loop runs `i = N-1..1` with statements 12→7, then statements 6→1.

TBR: `ys[i]` is the snapshot of `y[i]` taken before its update (R6), stored per component (R5). `k1[i]`, `k2[i]`, `k3[i]`, `k4[i]` are stored per component (R5). Each in-out slot `y[i]` appears on a right-hand side only in its snapshot and is written once. Nothing else needs recording: there are no branches and no math functions, and `h` is an R7 constant.
Args: y: private, x: private (`h` is R7 and receives no accumulation, so it is not listed; registry `shared = []`)
Depends on: none
Tests: V1 max rel err 1.83342e-11 (10 points, 4 outputs) | V2 max abs err 4.44089e-16 | V3 ok
Status: review
Judgement calls:
- **Copies at the end of the loop.** The forward's `yprev = yi; k1 = k1i; …; k4 = k4i;` are not SSA statements. They become indexing: the carried value at iteration `i` is the element `[i-1]` of `ys` or `k*`. The only `+x` copies left are the snapshot `ys[i] = +y[i]` and the seeds `k*[0] = +x[0]`.
- **Where `y[i]` is written.** Each `y[i]` is written inside the loop as an expression over locals, which §4 allows ("or an expression over locals"). Its snapshot comes just before, at the same place as the forward's `yi = y[i]`. It is not a single write-back after the loop.
- **Fixed `N` and `h` in the test.** `h` is an R7 constant, so it cannot be one of the `_io` driver's flat arguments: V1 would difference along it while the adjoint gives it zero. The test uses `N = 4` and `h = 0.5` (GradBench `h = 2/s`, `s = 4`), and packs the flat slots into the `y`/`x` arrays in the same way as `test_ring_fractions.cpp`. There is no second `N` or `h`, so the `N = 1` case (loop never runs) is not tested.
- **Classification of `x`.** I called `x` private (one problem per thread). If a kernel shares one `x` across all threads, it would be uniform instead.
- **Domain and hand-chosen points.** The function is polynomial, so the domain has no constraints and there are no kinks. The domain is `y` in [-1, 1] and `x` in [-2, 2]. The two hand-chosen points, in both the V1 and V2/V3 lists, are the GradBench start state (`y = 0`, `x = 1..4`) and a point where every parameter is negative.

`check_stale.py` reports "registry OK" with no STALE (transitive) entries; the six other GradBench functions are still PENDING. Nothing was committed.