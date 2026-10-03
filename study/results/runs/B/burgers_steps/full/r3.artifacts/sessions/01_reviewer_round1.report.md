## Review: burgers_steps_adj — REJECT

**Independent SSA/TBR agree:** yes. I derived `u[N+1][M]` stored per step, a recorded bool per step and cell from `.v`, `F[N][M]`, the J reduction chain and `out = +J[M]`, with nothing external to snapshot and `u0 private`. The adjoint matches this. The only difference is how J starts (Finding 1). No math functions are used, so no `partials.md` rows are needed. The kink is at `u[n][i] + u[n][(i+1)%M] = 0`, and ties go to the left cell through `>=`, which the adjoint keeps.

**Rules:** R1 ok, R2 ok (including M=1, where the neighbour indices equal `i`), R3 ok, R4 ok, R5 ok (fixed N and M, reverse loops run `N-1…0` and `M-1…0` with no exit test), R6 n/a, **R7 violated**, R8 ok (only `+u0[i]` and `+J[M]`), R9 ok (no shared arguments, none wrapped).

**Tests:** I ran `ctest -R adjoint_burgers_steps -V` myself; all 942 assertions pass.
- **V1:** max relative error 3.0e-12 (8 steps × 8 cells, positive), 4.3e-12 (negative), 9.2e-12 (mixed, 2×4), 4.7e-12 (two cells, 1×2), 1.0e-15 (one cell, 2×1).
- **V2:** 6.7e-16, 8.9e-16, 2.2e-16, 1.7e-16 and 1.1e-16; condition factor 1 in every case.
- **V3:** ok for all 5 cases.

**Findings:**
1. **src/adjoint/burgers_steps_adj.hpp:30 and :40, R7.** `J[0] = T(0);` makes a constant `ad<T>`, and its adjoint is only filled at line 38 and then thrown away at line 40. DESIGN.md:206 says "Anything not differentiated is a plain `T`, never an `ad<T>` with a dead adjoint". This is the same issue that got llsq_term rejected and then fixed.
   - **Fix:** peel the first term, as llsq_term does. Declare `aad::ad<T> J[M];`, set `J[0] = u[N][0] * u[N][0];`, loop `for i = 1..M-1` with `J[i] = J[i - 1] + u[N][i] * u[N][i];`, and end with `out = +J[M - 1];`.
   - Mirror it in the reverse sweep: `adj(out) = +J[M - 1];`, then the loop from `i = M-1` down to 1, then `adj(J[0]) = u[N][0] * u[N][0];`.
   - M ≥ 1 is guaranteed because M is an array size. Update the TBR item to say `J[i]`.
   - The tests passing doesn't clear this: a dead-adjoint constant is numerically harmless, so no test can catch it. The rule is a textual one.
   - The gmm_beta and gmm_loglik approvals that let `T(0)` inits through don't override DESIGN.md.
2. **tests/adjoint/test_burgers_steps.cpp:81, test coverage (not blocking).** V1 covers both flux arms, but the closest point to the kink is |a| ≥ 0.05, which is thousands of FD steps (h ≈ 6e-6) away. No V1 point sits just outside the 10h limit. Exact ties are only checked by V2/V3.
   - **Fix:** add step-0 near-kink V1 points about 100h away on each side. For example, in the mixed case, `{0.3, 0.6, -0.3, -0.2995}` puts the interface between cells 3 and 0 at a ≈ +2.5e-4, and `{0.2995, 0.6, -0.3, -0.3}` gives a ≈ −2.5e-4.
3. **Format and TBR:** the TBR and ARGS lines follow the normative format, with no inputs, outputs or continuation lines. `burgers_lambda constexpr (R7)` is a local item, which is acceptable. There are no format findings.

**Not checked:** I could not confirm that `tests/adjoint/verify.hpp` is unmodified, because the directory is not a git repository and I had no reference copy. The test does include it and sets no tolerance of its own.

**Summary for reviewer_notes:** REJECT: the mirror, SSA and TBR are otherwise exact and V1 ≤ 9.2e-12, V2 ≤ 8.9e-16 and V3 pass on 5 cases, but `J[0] = T(0)` (adj.hpp:30/40) is an `ad<T>` constant with a dead adjoint (R7); fix by peeling the first J term as llsq_term does, and add V1 points about 100h either side of a=0.