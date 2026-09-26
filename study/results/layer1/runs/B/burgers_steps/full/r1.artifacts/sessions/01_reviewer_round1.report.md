## Review: burgers_steps_adj — APPROVE

**Independent SSA/TBR agree:** yes. I worked out my own version from the forward function first, then compared.
- **SSA:**
  - `u[N+1][M]`: every step's state stored. `u[n+1][i] = u[n][i] - T(0.5)*(F[n][i] - F[n][im])`.
  - `F[N][M]`, chosen per arm by a recorded bool `b[n][i]`.
  - The wave speed `a` is only used in the comparison, so it becomes a plain-`T` predicate computed from `.v` (R4/R7).
  - `J` is built up through `s[M]`. Because the forward starts from `S(0)`, either peel the first term or keep the constant out of an `ad<T>`.
- **TBR:** every `u[n][i]` is needed (the `F` partials read `u[n][i]` or `u[n][ip]`). `b[n][i]` is recorded. The `F` values are never read (they enter linearly), so they need an adjoint slot per step but not their values. `s[i]` is stored per iteration.
- **ARGS:** `u0 private`. The return value `J` is not listed.
- **Math functions:** only `+ - *` and `>=`, so there are no domain notes. The one kink is where `a = ½(u_i + u_{i+1})` crosses 0 at any step. The flux is continuous there and only its derivative jumps.
- **Difference from the writer:** the TBR line says "F[n][i] stored per step". Only per-step adjoint slots are needed, not the values. Storing them is still correct and conservative, so this is not a finding.

**Rules:** R1 ok · R2 ok · R3 ok · R4 ok · R5 ok · R6 n/a · R7 ok · R8 ok · R9 ok
- **R1:** every `u[n][i]`, `F[n][i]`, `b[n][i]` and `s[i]` is assigned once. `u0` is never assigned and `J` is assigned once.
- **R2:** every left-hand side is a different SSA element from anything on its right-hand side.
- **R3:** the reverse sweep mirrors the forward one line by line:
  - line 35 ↔ 37, 33 ↔ 39, 31 ↔ 41, 28 ↔ 44, 25 ↔ 47 and 20 ↔ 51 have identical text.
  - Loops run backwards, and within step `n` the `u` loop comes before the `F` loop, which is the reverse of the forward order.
- **R4:** `b[n][i]` is computed once from `.v` using the forward's `>=` tie rule, and reused, not recomputed, in the reverse sweep.
- **R5:** all trip counts are template parameters.
- **R7:** `T(0.5)` and `T(burgers_lambda)` are plain constants. The `constexpr double` matches the forward and follows existing verified adjoints (e.g. `gmm_*`).
- **R8:** no bare `ad<T>` appears on any right-hand side; copies use `+u0[i]` and `+s[M-1]`.
- **R9:** the registry's `shared` list is `[]`, and no argument is wrapped in `aad::shared`. No atomic, warp or `#if` tokens.
- **Signature:** `(ad<T>(&u0)[M], ad<T>& J)` with `<N, M>` kept, which matches DESIGN §4.
- **Body shape:** only the TBR/ARGS block and the two sweep markers. The TBR/ARGS block is exactly two lines, lists locals only, and ARGS omits `J`.

**Tests (as I ran them):** I rebuilt the target (it was already up to date) and ran `ctest -R adjoint_burgers_steps -V`. All 660 assertions passed.
- **V1** (finite-difference check), worst relative error:
  - N=4, M=6: 2.9e-10
  - N=8, M=8: 1.0e-9
  - N=3, M=2: 1.3e-10
  - N=2, M=1: 1.2e-12
- **V2** (dot-product check), worst absolute error: 1.3e-15 or less in every case.
- **V3** (contract check): ok in all 4 cases.
- **Test setup:**
  - The test includes `verify.hpp` and sets no tolerance of its own. There is no reference copy I can reach, so I could not confirm the file is unmodified byte for byte.
  - The domain is [-1, 1], the scheme's stable range.
  - There are hand-picked V1 points for both flux branches: all-positive and all-negative states, plus a shock and a rarefaction.
  - Exact kink points (`a = 0`, and the all-zero state) are used only for V2/V3.
  - Indices are not parameters, so there is no separate aliasing case to add. The wrap-around cases M=2 (`ip == im`) and M=1 (`ip == im == i`) are covered.

**Findings:** none.
- One non-blocking remark: the test comment claims the shock and rarefaction points are at least 10h from the kink, but only shows this for step 0. I could not check later steps without a script, since Bash was limited to building and running tests here. The largest V1 error of 1e-9 is consistent with no point being near a kink.

**Summary for reviewer_notes:** Independent SSA/TBR match; exact mirror with per-step u/F/b storage, a folded into a .v predicate (R4/R7), J sum peeled, u0 private, shared=[]; V1 ≤1.0e-9, V2 ≤1.3e-15, V3 ok for (N,M) = (4,6), (8,8), (3,2), (2,1) incl. periodic ip==im cases.

**Blocked:** my first build command (configure-if-missing, build, then run the test, joined with `&&`/`;`/pipes) was denied because shell operators need approval and nobody can grant it in this session. I ran build and test as separate plain commands instead. The first of those used the wrong target name, `test_burgers_steps`; I rebuilt with the correct one, `adjoint_burgers_steps`.