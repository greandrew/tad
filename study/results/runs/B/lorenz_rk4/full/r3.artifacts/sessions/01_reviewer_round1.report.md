## Review: lorenz_rk4_adj — APPROVE

The adjoint passes every check and follows all nine rules. There is one small format problem in the TBR comment, which does not block approval.

**Independent SSA/TBR agree: yes.** I worked these out from the forward function before opening the adjoint:
- **SSA:** the three state values are stored per step as `x[N+1]`, `y[N+1]`, `z[N+1]`, starting from `+x0`, `+y0`, `+z0`. The 21 per-step values (`k1x…k4z`, `x2…z4`) each get an array `[N]`. The result is `out = +z[N]`.
- **Constants:** `h`, `0.5`, `6` and `2` are plain constants (R7).
- **Liveness:** the multiplications need the stored `x`, `y`, `z` and stage values, plus `sigma`, `rho` and `beta`. The `k` values only carry adjoints, but storing them per step is the standard form. There are no branches, no external state and no snapshots. The loop runs a fixed N times.
- **Arguments:** `x0`, `y0` and `z0` are private. `sigma`, `rho` and `beta` are uniform (model parameters every thread reads); calling them private would also be acceptable. The registry's `shared` list is empty.
- **Math functions:** none. Only `+ - * /` are used, and the one division is between two constants (`h / T(6)`). So there are no kinks or domain limits to cover with test points.

**Rules:** R1 ok · R2 ok · R3 ok · R4 n/a · R5 ok · R6 n/a · R7 ok · R8 ok · R9 ok
- **R3:** each of the 24 reverse statements (lines 73–96) has exactly the same text as its forward statement (lines 44–67), in reverse order. The start-up copies at lines 98–100 mirror lines 40–42 in reverse.
- **R5:** the loop has a fixed count N. The reverse loop runs from `N-1` down to 0.
- **R8:** the grep found only full expressions; nothing on a right-hand side is a bare `ad<T>` copy.
- **R9:** the grep found no `atomic`, `__shfl`, `__sync`, `#if` or `std::`, and no `aad::shared` (none is needed).
- **Signature:** `template <int N, class T>`, the six inputs in forward order, then a trailing `ad<T>& out`. This matches DESIGN.md §4.
- **ARGS line:** it matches my classification, and the scalar output is correctly left off.

**Tests (run by me, after a full rebuild):**

| Check | N = 32 | N = 1 |
|---|---|---|
| V1 max relative error | 1.59e-9 (12 points) | 5.82e-11 (10 points) |
| V2 max absolute error | 2.66e-15 | 1.53e-16 |
| V3 | ok | ok |

- 484 of 484 assertions passed, and `check_stale.py` reports "registry OK".
- The test includes `verify.hpp` and sets no tolerances of its own.
- There are no kinks or index parameters, so no kink points or aliasing case are needed. The hand-picked points are the classical case, the origin (an equilibrium), `rho = 0.5` (below the chaos threshold) and a negative starting state.

**Findings:**
1. `src/adjoint/lorenz_rk4_adj.hpp:11` — TBR format. The last item, "no external state written, no snapshot", is prose rather than a local or an external-state item. **Fix:** delete that item and end the line after "… k4z[n] stored per step (R5)". This does not block approval.

**Summary for reviewer_notes:** RK4 Lorenz-63 with x/y/z and all 21 per-step values stored per step in fixed-N arrays, exact reverse mirror, R1–R9 clean; V1 1.6e-9, V2 2.7e-15, V3 ok (N=32 and N=1); one format finding: prose item on the TBR line (line 11).