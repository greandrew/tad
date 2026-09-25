## Review: ba_weight_adj — APPROVE

I approve this adjoint: I found no rule violations and all tests pass. One command was blocked: a `cd` plus `cat`/`grep` to view the files needed permission, and none is available in this session. I read the same files with the Read tool instead, so nothing was skipped.

**Independent SSA/TBR agree:** yes, no differences. I worked this out from the forward function before opening the adjoint. The forward has one statement, `out = T(1) - w * w;`, where `S(1)` becomes `T(1)`. The reverse is `adj(out) = T(1) - w * w;`. The only partial is ∂/∂w = −2w, which needs `w.v`. `w` is an input and is never assigned, so nothing needs to be stored: `TBR: none`. The argument class is `w private`, since each observation has its own weight, and `shared = []` in the registry agrees. `out` is the seeded scalar return, so it is correctly left off the ARGS line. The function uses only `*` and `-` (partials.md rows `u * w` and `u - w`), so there are no math functions, kinks or domain limits.

**Rules:** R1 ok, R2 ok, R3 ok, R4 n/a, R5 n/a, R6 n/a, R7 ok (`T(1)`), R8 ok (no bare `ad<T>` on any right-hand side), R9 ok (no device tokens, and nothing is wrapped in `aad::shared` because the list is empty).
- **Body shape** (`src/adjoint/ba_weight_adj.hpp:7-12`): exactly the TBR block, the `// ---- forward sweep ----` marker, one statement, the `// ---- reverse sweep ----` marker, and the mirrored statement. The expression text is identical in both sweeps.
- **Signature:** `ba_weight_adj(ad<T>& w, ad<T>& out)`, with inputs first and the trailing output, as DESIGN §4 requires.
- **TBR/ARGS format:** exactly two lines in the required format, `// TBR: none` and `// ARGS: w private`.
- **Style:** the file header and layout match the verified `poly_adj.hpp`.

**Tests** (I ran `ctest -R adjoint_ba_weight -V` after building):

| Check | Result |
|---|---|
| V1 | max relative error 4.87e-12 over 11 points |
| V2 | max absolute error 5.55e-17 |
| V3 | ok |
| Assertions | 77/77 passed |
| `check_stale.py` | reports nothing stale |

- `test_ba_weight.cpp` includes `verify.hpp` and sets no tolerance of its own.
- The tolerances in `verify.hpp` match DESIGN §9 (1e-6, 1e-12, 1e-14, 1e-14). This is not a git repo, so I checked those values rather than diffing the file.
- The domain [−2, 2] is fine because the function has no constraints.
- The hand-picked points are w = 0 (where the derivative is zero), w = 1 (GradBench's nominal weight) and w = −1.5.
- No kink or aliasing cases are needed: there are no branches and no index parameters.

**Findings:** none.

**Summary for reviewer_notes:** Single-statement mirror of 1 - w*w; independent SSA/TBR/ARGS agree (TBR none, w private); R1-R9 and TBR format clean; V1 4.9e-12, V2 5.6e-17, V3 ok.