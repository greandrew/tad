## lorenz_rk4_adj

I re-derived `lorenz_rk4_adj` after its forward changed. The return is now `z * ba_weight(S(0.01) * x)` instead of `z`, which makes this a composite call to `ba_weight`. V1, V2 and V3 all pass, the entry is at `status = "review"`, and nothing is committed.

Files: changed `/tmp/aad-study/D-maint-lorenz_rk4-maint-M7-r0/src/adjoint/lorenz_rk4_adj.hpp`, `/tmp/aad-study/D-maint-lorenz_rk4-maint-M7-r0/tests/adjoint/test_lorenz_rk4.cpp` (the comment describing the function; domain and points unchanged) and `/tmp/aad-study/D-maint-lorenz_rk4-maint-M7-r0/adjoints.toml`.

SSA:
1. `x[0] = +x0`
2. `y[0] = +y0`
3. `z[0] = +z0`
4. `h = T(lorenz_dt)` (plain T, R7)
5–28. Fixed loop `n = 0 … N-1`, unchanged: `k1x[n], k1y[n], k1z[n]`, `x2[n], y2[n], z2[n]`, `k2x[n], k2y[n], k2z[n]`, `x3[n], y3[n], z3[n]`, `k3x[n], k3y[n], k3z[n]`, `x4[n], y4[n], z4[n]`, `k4x[n], k4y[n], k4z[n]`, `x[n+1], y[n+1], z[n+1]`
29. `w = T(0.01) * x[N]`
30. `bw = ba_weight(w.v)` (composite; mirrored as `ba_weight_adj(w, bw)`)
31. `out = z[N] * bw`

The reverse sweep is `adj(out) = z[N] * bw; ba_weight_adj(w, bw); adj(w) = T(0.01) * x[N];`, then the unchanged reversed loop and the reversed snapshots.

TBR: all earlier items are unchanged (lorenz_dt and h are R7; x, y, z and the 21 stage locals are stored per iteration, R5). Added: `w (stmt 29) live; bw (stmt 30) live`. There is no external state and no snapshot.

Args: x0: private, y0: private, z0: private, sigma: uniform, rho: uniform, beta: uniform

Depends on: ba_weight (verified, not stale)

Tests: V1 max rel err 8.07e-7 (N=32), 7.6e-14 (N=1); B2 points 6.3e-8 / 4.7e-13 | V2 max abs err 1.69e-14 (N=32), 2.2e-16 (N=1); B2 points 1.4e-14 / 5.9e-17 | V3 ok (N=32, N=1, both B2 sets). 9 test cases and 1012 assertions passed.

Status: review. I ran `check_stale.py --update lorenz_rk4` (new hash 49175fac2105…), and `check_stale.py` then reports "registry OK" with no transitive stale dependents.

Judgement calls:
- In the registry entry I cleared `verified_at` and `reviewer_notes` to `""` (the registry template's empty form). The old values recorded an approval of the adjoint before this change, and they would be misleading next to `status = "review"`.
- `w` and `bw` are declared ahead and then assigned. This matches the `Dy = debye3(y.v);` pattern in `eos_press_adj`, rather than the `ad<T> u = g(...)` form in DESIGN §4.