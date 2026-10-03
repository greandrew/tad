I wrote the adjoint `lorenz_rk4_adj` and its test, and all three host checks (V1, V2, V3) pass. A separate reviewer agent approved it, so the registry entry is now `verified`.

**The adjoint** (`src/adjoint/lorenz_rk4_adj.hpp`)
- **Signature:** `lorenz_rk4_adj<N>(x0, y0, z0, sigma, rho, beta, out)`. All six inputs and the trailing output are `ad<T>&`.
- **Loop:** the step count `N` is fixed at compile time, so the forward loop's running state `x, y, z` is stored once per step in `xs/ys/zs[N+1]`. Each step's 21 intermediate values (`k1x…k4z`, `x2…z4`) get their own array of length `[N]`. Every value is assigned exactly once.
- **Constants:** the step size `h` is a plain `T` constant, since it isn't differentiated. Initial and final copies are written `+x0` and `+zs[N]`, never as object copies.
- **Reverse sweep:** the forward statements in exact reverse order, with the loop running `n = N-1 … 0`.
- **Header lines:** `x0, y0, z0` are marked private. `sigma, rho, beta` are marked uniform: they are model parameters shared by every trajectory, so a GPU wrapper would sum their adjoints across threads.
- **Unused values:** the final `x` and `y` are computed but never reach the output. They receive zero adjoints and contribute nothing.
- **Stack use:** about 14 KB per call at N = 32, which matters if this runs in a GPU kernel.

**The test** (`tests/adjoint/test_lorenz_rk4.cpp`)
- It covers N = 32 (the default) and N = 1 (a single step).
- Random points use the chaotic-regime ranges from the existing primal test.
- Hand-picked points:
  - the classic start (1, 1, 1, 10, 28, 8/3);
  - the fixed point at the origin;
  - the mirror pair (5, −3, 20) and (−5, 3, 20);
  - a point on the z-axis, where the derivatives with respect to `sigma` and `rho` are exactly 0;
  - a point with large |x|, |y|.

**Registry:** I updated the hash with `tools/check_stale.py --update lorenz_rk4`, set the entry to `review`, and after the reviewer approved, to `verified` with today's date (2026-10-03) and notes. `check_stale.py` reports `registry OK`, and both `adjoint_lorenz_rk4` and `primal_lorenz_rk4` pass.

**Not done:**
- There is no GPU test for `lorenz_rk4` under `tests/cuda/`, so I ran nothing on the device. That includes the bitwise check in the second CUDA build.
- There is no dedicated reviewer agent type here, so I gave a general-purpose agent only `src/adjoint/lorenz_rk4_adj.hpp::lorenz_rk4_adj`.
- One of my search commands and two of the reviewer's commands were blocked because nobody was available to approve them. All three were for reading or listing files. The information came from other commands, and the reviewer ran the test through `ctest` instead.
- I didn't commit anything.

The numbers below are the worst case over both N = 32 and N = 1:

Tests: V1 max rel err 6.33735e-08 | V2 max abs err 1.77636e-15 | V3 ok