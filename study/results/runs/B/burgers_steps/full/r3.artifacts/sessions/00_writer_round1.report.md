## burgers_steps_adj
Files: `/tmp/aad-study/B-burgers_steps-full-r3/src/adjoint/burgers_steps_adj.hpp` (new), `/tmp/aad-study/B-burgers_steps-full-r3/tests/adjoint/test_burgers_steps.cpp` (new), `/tmp/aad-study/B-burgers_steps-full-r3/adjoints.toml` (entry `burgers_steps` moved from pending to review; hash stored with `--update`, now `cd5f936f6721…`)
SSA:
1. `u[0][i] = +u0[i]`, for i = 0…M-1
2. `b[n][i] = (T(0.5) * (u[n][i].v + u[n][(i+1)%M].v) >= T(0))`, for n = 0…N-1 and i = 0…M-1 (recorded, R4)
3. `F[n][i] = T(0.5) * u[n][i] * u[n][i]` if `b[n][i]`, else `T(0.5) * u[n][(i+1)%M] * u[n][(i+1)%M]`, for each n, i
4. `u[n+1][i] = u[n][i] - T(burgers_lambda) * (F[n][i] - F[n][(i+M-1)%M])`, for each n, i
5. `J[0] = T(0)`
6. `J[i+1] = J[i] + u[N][i] * u[N][i]`, for i = 0…M-1
7. `out = +J[M]`

The reverse sweep is 7…1 mirrored. The n loop runs N-1…0, and within each step the update loop's mirror comes before the flux loop's mirror, reusing the same `b[n][i]`.
TBR: `burgers_lambda` is a constexpr (R7). `u[n][i]` is stored per step and cell (R5). `b[n][i]` is recorded per step and cell from `.v` (R4, R5). `F[n][i]` is stored per step and cell (R5). `J[i]` is stored per iteration (R5). No external state is written, so there are no snapshots. All loops are fixed (template N, M).
Args: u0: private
Depends on: none
Tests: V1 max rel err 3.00e-12 (<8,8> positive) / 4.27e-12 (<8,8> negative) / 9.24e-12 (<2,4> mixed) / 4.71e-12 (<1,2>) / 1.02e-15 (<2,1>) | V2 max abs err 6.66e-16 / 8.88e-16 / 2.22e-16 / 1.67e-16 / 1.11e-16 (condition factor 1 for all) | V3 ok (all five cases); doctest 3/3 test cases, 942/942 assertions; `check_stale.py` reports "registry OK" with no STALE (transitive) dependents
Status: review
Judgement calls:
- **Wave speed `a`:** the forward's `const S a` only feeds the branch test, so it is not differentiated (R7). I folded it into the recorded bool using the same expression text on `.v` values, rather than making it an `ad<T>` whose adjoint would be dead.
- **Neighbour indices:** `ip = (i+1)%M` and `im = (i+M-1)%M` are loop-control integers. I wrote them inline as `(i + 1) % M` and `(i + M - 1) % M` so both sweeps use identical text, with no extra non-mirrored statements.
- **Array-input test harness:** the test uses packing lambdas that flatten `u0[M]` for the drivers (the same pattern as `test_libor_pathwise.cpp`), because the template parameters N and M rule out `AAD_VERIFY_ADJOINT`.
- **Distance from the kink at V1 points:** I derived this analytically and did not measure it. I tried to check it with a scratch scanner in the build tree, but I don't have permission to run arbitrary binaries, so I deleted the scanner.
  - Domains [0.2, 1] and [-1, -0.2] keep |a| ≥ 0.2, because the scheme is monotone at λ = 0.5.
  - The mixed <2,4> domain and its two hand points were worked by hand over both steps, giving |a| ≥ 0.08 against 10h ≈ 6e-5.
  - V1 errors of about 1e-11 are consistent with no V1 point straddling a kink.
- **Points exactly on the kink** (alternating ±0.5, all zeros, single-interface ties) are in the V2/V3 lists only.
- **Cases:** M = 2 covers two interfaces joining the same pair of cells, and M = 1 covers the degenerate single cell. There are no index parameters, so no aliasing case is needed.