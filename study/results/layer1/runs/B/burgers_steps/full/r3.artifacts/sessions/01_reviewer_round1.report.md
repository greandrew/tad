## Review: burgers_steps_adj — APPROVE

**Independent SSA/TBR agree:** yes. The only difference is harmless: the adjoint folds my predicate-only local `a` straight into `b[n][i] = (T(0.5) * (u[n][i].v + u[n][ip].v) >= T(0))`. That gives the same value bit for bit, including the −0 edge case, and it creates no dead `ad<T>`.

- **SSA:** `u[0][i] = +u0[i]` → for each step n: `b[n][i]` then `F[n][i]` (upwind select), then `u[n+1][i] = u[n][i] − T(λ)·(F[n][i] − F[n][im])` → `Js[i+1] = Js[i] + u[N][i]²` → `J = +Js[M]`.
- **What must be stored:** `u` for every step (the flux and the final sum are quadratic in `u`), `b` for every (n,i), and `F` and `Js` as separate locals. The last two are only used linearly, so their values aren't needed; they're stored because every element is its own single-assignment local. Nothing external is written, so no snapshots.
- **Arguments:** `u0` private; nothing shared, nothing uniform.
- **Math used:** only `+ − *`, all listed in `partials.md`. The one kink is the upwind select at a = ½(uᵢ + uᵢ₊₁) = 0, including the interface that wraps from the last cell to the first.

**Rules:** R1 ok · R2 ok · R3 ok · R4 ok · R5 ok · R6 n/a · R7 ok · R8 ok · R9 ok (registry `shared = []`, nothing wrapped)

- **R1:** each `u[n][i]`, `F[n][i]`, `b[n][i]` and `Js[k]` is assigned once; `u0` is never assigned; `J` is assigned once.
- **R3:** the reverse sweep mirrors the forward one exactly. Lines 19/54, 25/50, 29/46, 34/40 and 36/38 have identical expression text. Loops run backwards (n from N−1, i from M−1), and the reverse sweep uses the same recorded `b[n][i]`.
- **R4:** the branch bool is computed once, from `.v`, and never re-evaluated.
- **R5:** trip counts are the template parameters `N` and `M`.
- **R7:** constants are written `T(0.5)`, `T(0)`, `T(burgers_lambda)`. `burgers_lambda` is a `constexpr double` that mirrors the forward code and is always wrapped in `T(...)` where used, which §8 allows.
- **R8:** the grep only matched lines 29 and 46, which are full expressions, not bare copies. Value copies use `+x`.
- **R9:** no atomic, warp, sync or `#if` tokens.
- **Signature:** `<int N, int M, class T>` with `(ad<T> (&u0)[M], ad<T>& J)` follows §4: the const array input keeps its position and the return value becomes the trailing output.
- **Body layout:** exactly the two-line TBR/ARGS block and the two sweep markers. The ARGS line (`u0 private`) is correct and correctly leaves out `J`.

**Tests** (as run by me: Release build, `ctest -R adjoint_burgers_steps`; 3 test cases, 585 of 585 assertions passed):
- **V1 (finite differences):** max relative error 2.03e-10 (3 steps × 6 cells, 12 points), 1.96e-10 (4×2, 11 points), 5.69e-11 (8×5, 9 points).
- **V2 (dot-product):** max absolute error 8.9e-16, 5.6e-17, 2.2e-16.
- **V3 (contract):** ok for all three cases.
- **Test file:** includes `verify.hpp`, which was last modified 2026-09-23, before this derivation, so it is unmodified. The test sets no tolerance of its own.
- **Domain:** [0.1, 1] respects the stability bound |u| ≤ 1 and keeps a ≥ 0.1 at every step (the minimum is preserved for positive data).
- **Hand-picked points:** all-negative data (the other branch), period-2 data with a = ±0.15 on both sides, and mixed data with both branches in every step (min |a| = 0.054, far more than 10h). The 4×2 case covers the wrap-around interface. The exact-kink points (a = 0) are used in V2/V3 only, which checks the tie convention (a ≥ 0 takes the left flux).
- **Aliasing case:** not needed, since no index is a parameter.
- **Registry:** `check_stale.py` reports "registry OK".

**Findings:**
1. **Format finding** (does not block approval), `src/adjoint/burgers_steps_adj.hpp:10`, TBR block format. The last item on the TBR line, "no external state written, no snapshot", is prose rather than a local or external state. Fix: drop it, so the line ends at `Js[i] stored per iteration (R5)`.

**Summary for reviewer_notes:** Independent SSA/TBR agree; R1–R9 clean (per-step u/F/b storage, recorded upwind bool from .v, exact mirror); V1 ≤2.0e-10, V2 ≤8.9e-16, V3 ok on 3×6/4×2/8×5 with both branches, wrap-around and exact-kink points; one format nit: prose item on the TBR line (line 10).