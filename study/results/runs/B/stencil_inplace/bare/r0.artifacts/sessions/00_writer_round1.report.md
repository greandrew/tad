I wrote the adjoint and its test, and the test passes: 3 test cases, 12150 of 12150 assertions.

**Adjoint:** `src/adjoint/stencil_inplace_adj.hpp` defines `stencil_inplace_adj<K, n, T>`. It takes the same six arrays as the forward function, as `aad::ad<T>` arrays.
- **How `u` behaves:** on entry `u[k].a` holds the seed for that cell; on exit `u[k].v` holds the final grid and `u[k].a` the gradient with respect to the starting grid. The boundary arrays and `f` add their gradients onto whatever `.a` they already hold. This is the same convention as `ode_rk4_step_adj`.
- **How it works:** the in-place grid is stored once per sweep, so `U[s][k]` is cell `k` after `s` sweeps. Within a sweep, the west and south neighbours come from the current sweep and the east and north ones from the previous sweep. The reverse pass visits sweeps, rows and columns in reverse order.
- **Neighbour selection:** which neighbour (grid cell or boundary edge) is used depends only on the cell's position, never on values. So each neighbour is a reference to the chosen value rather than a copy, because copying an `ad` value would also copy its adjoint.
- The function is affine in all its inputs, so there are no kinks to worry about.

**Test:** `tests/adjoint/test_stencil_inplace.cpp` uses the in-place (`_io`) checks from `verify.hpp`. Each case flattens the arguments into one list with only the `u` cells marked in-out.
- **Grid sizes:** 4 sweeps on 4×4, 2 sweeps on 3×3, and 1 sweep on 1×1. The last means every neighbour comes from the boundary.
- **Inputs:** grid and boundary values in [-1, 1] and `f` in [-10, 10], the same ranges as the existing primal test. On top of the random points, two fixed points: an all-zero grid, and the exact discrete solution for q = x² + y², which a sweep leaves unchanged.

Largest errors across the three cases, as the test printed them:

Tests: V1 max rel err 1.69309e-14 | V2 max abs err 5.55112e-16 | V3 ok

My first build command chained `cd`, `make` and the test binary in one call and was blocked by the permission check. I then built and ran the test with `cmake --build` and `ctest`, which the project allows.

I didn't touch the `stencil_inplace` entry in `adjoints.toml`. It is still `pending` with an empty hash. The usual next step is `python3 tools/check_stale.py --update stencil_inplace`, which records the hash and moves it to `review`.