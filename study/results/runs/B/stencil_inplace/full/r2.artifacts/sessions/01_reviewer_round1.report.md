## Review: stencil_inplace_adj — REJECT

The adjoint body follows every rule R1–R9 and all tests pass. I'm rejecting because it fails to build for n=1, which the forward accepts: the forward compiles at n=1 with `-O3 -Wall -Wextra -Werror`, the adjoint doesn't, and the test leaves n=1 out on purpose instead of fixing it.

**Independent SSA/TBR agree:** yes. Before opening the adjoint I derived the same structure:
- **SSA:** snapshot `U[0][k] = +u[k]`. Each cell k in each sweep s gives `U[s+1][k] = T(0.25)*(W+E+S+N - h2*f[k])`. West and south neighbours read `U[s+1]` and east and north read `U[s]`, falling back to the boundary arrays at the edges. Then one update `u[k] = +U[K][k]`. `h2` is a plain `T` (R7).
- **TBR:** every statement is linear, so no values are needed in the reverse sweep. The storage exists only so each SSA local has its own adjoint. `u` is snapshotted before its update (R6).
- **ARGS:** all six arguments private; registry `shared = []`.
- **Math:** only `+ - *`, so no partials.md rows, no kinks, and no index parameters (no aliasing case needed).

The writer's extra per-iteration copies (`uw/ue/us/un`) faithfully rename the forward's `const S uw = …` locals. The recorded bools are safe, but they only repeat conditions on the loop counters.

**Rules:** R1 ok · R2 ok · R3 ok (reverse order is U, un, us, ue, uw; same expression text; same bools; loops reversed; snapshot and update loops mirrored) · R4 ok · R5 ok (fixed K, n) · R6 ok (`u[k]` is read only in the snapshot and its mirror) · R7 ok (`T(0.25)`, `T(1)`, `h2` plain) · R8 ok (the grep found no bare copies) · R9 ok (no device primitives, nothing wrapped, matches `shared = []`). Signature and argument order match DESIGN.md §4. The TBR and ARGS lines are in the correct format.

**Tests (as run by me, Release, `ctest -R adjoint_stencil_inplace -V`, after a full rebuild):**
- V1 max relative error: 1.21e-14 (K3 n3), 1.74e-14 (K2 n4), 7.67e-15 (K1 n2), 11 points each.
- V2 max absolute error: 2.2e-16, 5.0e-16, 1.1e-16, condition factor 1.
- V3 ok for all three cases. 14223/14223 assertions passed.
- V4: not run, because no CUDA tree is configured.

The test includes `verify.hpp` and sets no tolerance of its own. I couldn't confirm by hash that `verify.hpp` is unmodified: a command that only inspected it was blocked (Bash here is limited to building and testing).

**Findings:**
1. **`src/adjoint/stencil_inplace_adj.hpp:56–57` (the n=1 build failure; not an R1–R9 rule).** Built for `<2,1,double>` with `g++ -O3 -Wall -Wextra -Werror`, the adjoint fails with `-Werror=array-bounds` on `U[s][k + n]` (line 56) and `U[s + 1][k - n]` (line 57). Those lines are never run at n=1, but the compiler can't tell that from the stored bools. The same build of the forward succeeds. `tests/adjoint/test_stencil_inplace.cpp:22–23` confirms n=1 was left out for this reason.
   - **Fix:** re-derive so the adjoint compiles for every n ≥ 1. One option is to guard the reverse-sweep tests with the loop-counter conditions themselves (`c > 0`, `r < n - 1`, …), which is how the forward avoids the warning, or to record them once per cell rather than per sweep. Then add a `stencil_case<2,1>` test.
   - I tried to probe-compile the first option but that command was blocked, so it is untested.
   - If n=1 is meant to be unsupported, the forward should say so (e.g. `static_assert(n >= 2)`). That changes the forward's hash and needs `/derive-adjoint`.
2. **`tests/adjoint/test_stencil_inplace.cpp:85,89` (test hygiene).** The `mixed` point lies outside the declared domain: u up to 0.7·1.6 = 1.12 against [−1, 1], and f up to 3.0·1.6 = 4.8 against [−4, 4]. The function is affine, so correctness isn't affected, but the declared domain also sets the V1 step size. **Fix:** widen the ranges (e.g. [−2, 2] and [−5, 5]) or shrink the point.

**Summary for reviewer_notes:** Canonical forms R1–R9 all clean and V1/V2/V3 pass at ~1e-14, but the adjoint fails to compile for n=1 under -Werror (array-bounds at adj lines 56–57) while the forward compiles, and the test excludes n=1; re-derive so n=1 builds and is tested, and bring the `mixed` test point inside its declared domain.