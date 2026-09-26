## Review: stencil_inplace_adj — APPROVE

**Independent SSA/TBR agree:** yes. Before opening the adjoint I derived the same structure: a plain `T h2` (R7), `u` snapshotted into `U[0]` (R6), per-sweep storage `U[K+1][n][n]` (R5) with W/S neighbours read from `U[s+1]` and E/N from `U[s]`, and `u` written once from `U[K]`. ARGS: every argument private, and the registry has `shared = []`. One small difference in the TBR reading: every statement is linear with constant partials (0.25 and −0.25·h2), so the reverse sweep needs no stored *values*. The storage the TBR line lists is there for SSA (R1/R5), and that is legitimate. No math functions are used, so there are no partials.md rows, kinks or domain constraints.

**Rules:** R1 ok · R2 ok · R3 ok · R4 ok · R5 ok · R6 ok · R7 ok · R8 ok · R9 ok
- **R1:** `U[0]`, `U[s+1][r][c]`, `uw/ue/us/un[s][r][c]` are each assigned once per path. `u[k]` is written once (line 49). `west/east/south/north/f` are never assigned.
- **R3:** The per-cell order is mirrored: forward `uw, ue, us, un, U` becomes reverse `U, un, us, ue, uw`. All loops run backwards, and the write and snapshot loops are mirrored at lines 55 and 71 with identical expression text.
- **R4:** The predicates depend only on the int indices r and c. They are recorded per iteration as bools and reused in the reverse sweep.
- **R6:** `u[...]` appears on a right-hand side only in the snapshot (line 29) and its mirror (line 71).
- **R8:** Every value copy is written `+x` (lines 29, 36–42, 49, 55, 62–65, 71). Bash `grep` was denied, so I checked this by reading the lines rather than with the grep patterns.
- **R9:** None of the forbidden tokens appear, and no `aad::shared` is used, which matches `shared = []`.
- **Signature (§4):** matches: `template<int K,int n,class T>`, with the six array arguments as `ad<T>(&)[·]` in forward order.

**Tests (my own `ctest -R adjoint_stencil_inplace -V`):**

| Case | V1 max rel err | V2 max abs err | V3 |
|---|---|---|---|
| `<2,3>` | 2.67e-11 | 1.39e-16 | ok |
| `<3,4>` | 3.78e-11 | 2.22e-16 | ok |

- 6/6 test cases passed (11,960 assertions), and `check_stale.py` reports registry OK.
- The test includes `verify.hpp` and sets no tolerance of its own. I could not diff `verify.hpp` against a pristine copy, because the tree is not a git repo and Bash is limited to build/test.
- The domain has no constraints, which is correct for a linear function. n=3 and n=4 run every neighbour arm (corner, edge and interior). The hand-chosen points are a harmonic fixed point and a Poisson start from zero.
- There are no index parameters, so no aliasing case is needed.

**Findings:**
1. **Format finding** at `src/adjoint/stencil_inplace_adj.hpp:14` (TBR line), non-blocking: two items carry prose beyond the item.
   - `h2 (stmt 0) plain T (R7), live`: shorten to `h2 plain T (R7)`.
   - `u[r * n + c] snapshotted into U[0][r][c] before update (R6), read only in its snapshot and written once (stmt 11)`: shorten to `u[r * n + c] snapshotted into U[0][r][c] before update (R6)`. The "(stmt 11)" reference doesn't point to anything identifiable.
2. **Observation**, not a rule violation (`tests/adjoint/test_stencil_inplace.cpp:22–24`): the adjoint can't be instantiated with n ≤ 2. GCC's `-Warray-bounds` (an error under `-Werror`) flags the unreachable out-of-range reverse arms, because it can't fold the recorded bools. The body stays in canonical form. Record the n ≥ 3 limit in the registry notes so a later user doesn't hit it without warning.

**Summary for reviewer_notes:** APPROVE: the SSA/TBR independently agree, R1–R9 are clean, and V1 ≤ 3.8e-11, V2 ≤ 2.2e-16 and V3 pass for <2,3> and <3,4>. There is one format finding (prose in the TBR line at :14), and the adjoint needs n ≥ 3 because of GCC `-Warray-bounds` under `-Werror`.