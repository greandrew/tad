## Review: lorenz_rk4_adj — APPROVE

**Independent SSA/TBR agree:** yes. Before opening the adjoint I worked out the same SSA from the forward alone:
- **State and stages:** state arrays `x/y/z[N+1]` start from `+x0/+y0/+z0`. The 21 stage values per step (`k1x…k4z`, `x2…z4`) are each stored as `[N]` arrays.
- **Constants:** `h` is a plain `T` constant (R7).
- **Final branch:** `x > y` is recorded once from `.v` in `b1` (R4).
- **Output:** `out = +z[N]` on one arm, `T(0.9) * z[N]` on the other.
- **Liveness:** the products need `sigma, rho, beta` (inputs), `x/y/z[n]` and `x2…z4[n]` when the reverse sweep reaches them, which per-step storage covers. There is no external state.
- **Arguments:** `x0, y0, z0` are private. `sigma, rho, beta` can be private or uniform; uniform is consistent with the registry's `shared = []`. None are shared.
- **Math functions:** only `+ - * /`, so no row in `partials.md` is needed. The one kink is a jump of factor 0.9 at `x_N == y_N`.

**Rules:** R1 ok · R2 ok · R3 ok · R4 ok · R5 ok · R6 n/a · R7 ok · R8 ok · R9 ok
- **R1/R2:** every SSA element is written once and no left-hand side appears on its own right-hand side.
- **R3:** each reverse line (72–101) has exactly the same expression text as its forward line (39–70), in reverse order. The branch is mirrored with the same `b1`.
- **R5:** a fixed loop with template `N`; the reverse loop runs `N-1 … 0`.
- **R7:** constants are written `T(0.5)`, `T(2)`, `T(6)`, `T(0.9)`, plus a `constexpr double`.
- **R8:** the grep hits are all the start of longer expressions; the only `= <name>;` hits are loop-control `int`s. There are no bare `ad<T>` copies.
- **R9:** no `atomic`, `__shfl`, `__sync`, `#if` or `aad::shared`, which is correct since the registry has `shared = []`.
- **Body and markers:** the body is exactly the TBR block, `// ---- forward sweep ----` and `// ---- reverse sweep ----`.
- **Signature:** six inputs in forward order, then the trailing `ad<T>& out`.
- **TBR/ARGS format:** exactly two lines. The TBR line names locals only (no inputs). The ARGS line lists the six inputs in signature order and leaves out `out`.

**Tests (I ran `ctest -R adjoint_lorenz_rk4 -V`):** 9/9 test cases and 1000/1000 assertions passed.

| Check | Point set | N=32 | N=1 |
|---|---|---|---|
| V1 max rel err | writer's points | 6.67e-07 | 4.29e-14 |
| V1 max rel err | B2 points | 6.34e-08 | 2.45e-13 |
| V2 max abs err | writer's points | 9.8e-15 | 1.1e-16 |
| V2 max abs err | B2 points | 1.8e-14 | 1.1e-16 |
| V3 | all | ok | ok |

- **Both arms covered:** the hand-chosen pair (5,−3,20,…) and (−5,3,20,…) is mapped onto itself by the Lorenz symmetry (x,y,z)→(−x,−y,z), so one point takes `out = z` and the other `out = 0.9z`, for both N=32 and N=1. A 10% jump would break V1's finite differences if either point were within the FD step of the kink, so passing V1 also shows they are clear of it.
- **Kink point:** the origin sits exactly on the kink and is correctly used for V2/V3 only.
- **Domain:** inputs stay in the stable chaotic regime.
- **Tolerances and aliasing:** the test includes `verify.hpp` and sets no tolerance of its own. No aliasing case is needed because there are no index parameters.

**Findings:** none that block. Three notes:
1. **Unverified items:** I couldn't confirm `verify.hpp` is byte-identical to a clean copy, because the session wouldn't let me run git. I also couldn't run `tools/check_stale.py`, because a combined command needed approval and was denied. The main agent should run the registry check before setting `verified`.
2. `tests/adjoint/test_lorenz_rk4.cpp:15-16` (comment only): it says the random points keep the predicate clear of its threshold. As far as I can see the test doesn't enforce that; the symmetric hand-chosen pair is what guarantees both arms.
3. `src/adjoint/lorenz_rk4_adj.hpp:18-38`: calling it with `N = 0` would declare zero-length arrays, which is ill-formed C++. Nothing uses `N = 0` (the default is 32), so this is not a rule violation.

**Summary for reviewer_notes:** Exact mirror of RK4 Lorenz with per-step storage and the final x>y branch recorded in b1; TBR/ARGS correct; V1/V2/V3 pass for N=32 and N=1, and the symmetric pair covers both branch arms.