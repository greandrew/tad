## Review: lorenz_rk4_adj — no verdict yet (no rule violations found, but I couldn't run the tests)

I couldn't run step 4. The build/ctest command needs approval, and this session has no way to give it, so the request was refused automatically. My compound read command and `tools/check_stale.py` were refused the same way. I didn't retry. Everything below comes from reading the code. The protocol makes running `verify-adjoint` a required step, so please don't set this to `verified` until someone runs:

```
cmake --build build -j
ctest --test-dir build -R adjoint_lorenz_rk4 -V
```

If V1–V3 pass, treat this as APPROVE. If any of them fails, treat it as REJECT.

**Independent SSA/TBR agree: yes**
- **My SSA:** the inputs `x0, y0, z0, sigma, rho, beta` are never assigned. `h` and the step size are plain-`T` constants (R7). With a fixed trip count `N`, the loop-carried `x, y, z, e` become `x[N+1]` … `e[N+1]` with `[0] = +x0`, `+y0`, `+z0`, `T(0)`. Each of the 21 stage locals per step (`k1x`…`k4z`, `x2`…`z4`) gets an `[N]` array.
- **My liveness check:** the reverse sweep needs the values of `x[n], y[n], z[n]`, all of `x2..z4`, `sigma`, `rho` and `beta`, because they appear in products. The `k*` values and `e` only enter linearly, so their values aren't needed. They're still stored per iteration because R1 requires each step to have its own SSA local. That matches the adjoint, and nothing needs a snapshot.
- **My argument classification:** `x0, y0, z0` are private. `sigma, rho, beta` are uniform, since they're system parameters every thread reads. The ARGS line agrees.
- **Math functions:** only `+`, `-` and `*`. `h / T(6)` is constant arithmetic. Each operation has a row in `partials.md` with no kink or domain note.

**Rules:** R1 ok · R2 ok · R3 ok · R4 n/a · R5 ok · R6 n/a · R7 ok · R8 ok · R9 ok
- **R3:** all 25 statements in the reverse loop (lines 76–100) are word-for-word copies of forward lines 70→46 in reverse order. `adj(out)` at line 74 matches line 72. Lines 102–105 mirror lines 44, 42, 41, 40. `h` has no mirror, which is correct for a constant. The reverse loop runs `N-1 … 0` with no exit test.
- **R5:** this is the fixed-trip-count form with an `N`/`N+1` array per local.
- **R8:** every value copy is written `+x0`, `+y0` or `+z0`, and no `ad<T>` appears bare on a right-hand side.
- **R9:** the registry's `shared` list is empty and nothing is wrapped in `aad::shared`. There are no atomics, warp intrinsics or `#if`.
- **Format:** the body has exactly the TBR block plus the two sweep markers. The signature matches DESIGN.md §4 (`template<int N, class T>`, the six inputs in order, then `out`). There are exactly two comment lines. The TBR line names only locals, and the ARGS line lists all six inputs in signature order without `out`. No format findings.

**Tests:**
- **What I checked by reading:** the test includes `verify.hpp`, but I couldn't confirm with a diff that the copy is unmodified. It sets no tolerance of its own, and all checks go through the `verify.hpp` drivers. The input ranges are reasonable: around the chaotic regime, with parameters bounded away from 0.
- **Kinks and aliasing:** neither applies, because there are no kinks and no index parameters.
- **Coverage:** `N=32` and `N=1` are both covered. Hand-picked points include the classic start, the origin fixed point, a symmetric pair and a point near the lobe switch.
- **V1/V2/V3:** not run, for the reason above.

**Findings:** none against the rules.
- Observation, not a rule finding: the registry's current `reviewer_notes` describe the earlier forward, which returned `z(N dt)` without the `+ 0.1·e` term. The forward has changed since then. Replace those notes, and recompute `forward_sha256` when the verdict is recorded.
- Minor, outside the adjoint: the B2 block in the test carries leftover comments and code from another test. There is an unused `hidden::normals` ("LIBOR paths") and a comment about "points on the kinks and ties". It's harmless, but it's misleading for a function with no kinks.

**Summary for reviewer_notes:** Code review only (tests not run because the session couldn't approve commands): my SSA/TBR matches, with x/y/z/e and the 21 RK4 stage values stored per step and the new e-accumulator mirrored correctly; R1–R9 clean, no format findings. V1–V3 still need to be run before this becomes `verified`.