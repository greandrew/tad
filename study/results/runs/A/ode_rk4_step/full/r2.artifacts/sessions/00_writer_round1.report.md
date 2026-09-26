The adjoint is done and at `status = "review"`. V1, V2 and V3 all pass, `check_stale.py` reports "registry OK" with no stale entries, and nothing was committed.

## ode_rk4_step_adj
Files:
- written: `/tmp/aad-study/A-ode_rk4_step-full-r2/src/adjoint/ode_rk4_step_adj.hpp`
- written: `/tmp/aad-study/A-ode_rk4_step-full-r2/tests/adjoint/test_ode_rk4_step.cpp`
- changed: `/tmp/aad-study/A-ode_rk4_step-full-r2/adjoints.toml` (status `pending` → `review`; hash recorded with `--update`, `d1cbd660c52c…`)

Signature: `template <int N, class T> AAD_HD void ode_rk4_step_adj(aad::ad<T> (&y)[N], aad::ad<T> (&x)[N], T h)`

SSA:
1. `y0[0] = +y[0]` (snapshot, R6)
2. `k1[0] = +x[0]`
3. `k2[0] = +x[0]`
4. `k3[0] = +x[0]`
5. `k4[0] = +x[0]`
6. `y[0] = y0[0] + h / T(6) * (k1[0] + T(2) * k2[0] + T(2) * k3[0] + k4[0])`
- loop `i = 1..N-1` (reverse loop runs `i = N-1..1`):
7. `y0[i] = +y[i]` (snapshot, R6)
8. `k1[i] = x[i] * y0[i - 1]`
9. `k2[i] = x[i] * (y0[i - 1] + T(0.5) * h * k1[i - 1])`
10. `k3[i] = x[i] * (y0[i - 1] + T(0.5) * h * k2[i - 1])`
11. `k4[i] = x[i] * (y0[i - 1] + h * k3[i - 1])`
12. `y[i] = y0[i] + h / T(6) * (k1[i] + T(2) * k2[i] + T(2) * k3[i] + k4[i])`

TBR:
- `y0[i]` is the snapshot of `y[i]` before its update (R6), stored per element (R5).
- `k1[i]`–`k4[i]` are stored per iteration (R5).
- Each in-out slot `y[i]` is written once, after its snapshot, and appears on a right-hand side only in that snapshot, whose partial is 1. Nothing else needs recording.
- `h` is R7 (plain `T`).

Args: y: private (in-out), x: private

Depends on: none (shared: none)

Tests: V1 max rel err 1.83342e-11 (11 points, 4 outputs) | V2 max abs err 2.22045e-16 | V3 ok (3 test cases, 539 assertions passed)

Status: review

Judgement calls:
1. **Carried copies renamed away.** The forward's `yprev = yi; k1 = k1i; …` do not appear as statements. In iteration `i`, `yprev` is the snapshot `y0[i-1]` and `k1..k4` are `k1[i-1]..k4[i-1]`. The four copies `k1..k4 = x[0]` are kept as separate `+x[0]` statements so the text stays close to the forward.
2. **In-out slots updated directly.** Each `y[i]` is updated by one expression over locals, as DESIGN §4 allows ("or an expression over locals"), rather than all snapshots first and `+`-copies back at the end. Every snapshot still comes before its slot's update.
3. **`x` classed as private, not uniform.** This assumes each thread integrates its own ODE instance. If a future kernel shares one `x` across threads that are integrating different states, it becomes uniform (the wrapper reduces it). It is not shared-scattered either way.
4. **Test setup.** N = 4 and h = 0.25 (GradBench's `2/s` with s = 8) are fixed in the test's flattening lambdas, following `test_ring_fractions`. `h` is not a driver argument because it is R7. The function is polynomial, so there are no kinks. The hand-chosen points are the GradBench start state (`y = 0`) with `x = 1`, the same state with distinct `x`, and a mixed-sign point.
5. **Stack size for the GradBench driver (for Session A3).** R5 per-iteration storage needs 5·N `ad<double>` locals, about 8 MB of stack at N = 100000. That is at or above a typical default stack limit. The adjoint is not wired into `bench/gradbench/aad/ode.cpp` yet; when it is, the driver will need a larger stack or another way to hold the storage. I did not change anything for this.