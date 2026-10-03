## Review: roe_flux_adj — APPROVE

**Independent SSA/TBR agree:** yes. My SSA list, written before I opened the adjoint, matches it line for line:
- The six input copies are `+qL[i]` / `+qR[i]`, followed by EL … delta, the recorded `b1`/`b2`, `s1`/`s2`/`s3`, `w1`–`w3`, and `F[0..2]`.
- Every local stays live because the adjoint recomputes everything.
- Nothing is snapshotted and there are no loops. `F` is a pure output: written once, never read.
- ARGS: `qL private; qR private; F private`. The registry's `shared = []` agrees.
- The math used is `sqrt` and `abs`. Both are in partials.md, and their kinks are covered by test points.

**Rules:** R1 ok · R2 ok · R3 ok · R4 ok · R5 n/a · R6 n/a · R7 ok · R8 ok · R9 ok

- **R1:** `s1`/`s3` are declared as `ad<T> s1;`, which is safe because `ad<T>` zeroes both `v` and `a` by default (`include/aad/ad.hpp:24-25`). Each is then assigned once in each arm. Inputs are never assigned, and each `F[k]` is assigned once.
- **R3:** the reverse sweep (`src/adjoint/roe_flux_adj.hpp:58-94`) is the forward in exact reverse order. The expression text is identical, and the branch arms are mirrored as blocks on the same `b1`/`b2`.
- **R4:** `b1`/`b2` are computed once from `.v` (lines 43, 47) and are not re-evaluated.
- **R7:** the constant is `T(roe_gamma - 1.0)`, which reproduces the forward's value exactly (not `T(0.4)`). Literals are written `T(...)`.
- **R8/R9:** grepping for `= name;`, `= name[`, `atomic`, `__shfl`, `__sync`, `#if` and `shared` found nothing.
- **Signature:** it follows DESIGN §4: `(ad<T>(&qL)[3], ad<T>(&qR)[3], ad<T>(&F)[3])`, in forward order.

**Tests (run by me):** `cmake --build build -j`, then `ctest -R adjoint_roe_flux -V`: 3/3 test cases and 755/755 assertions passed.
- V1 max rel err 1.35e-09 over 16 points.
- V2 max abs err 1.11e-15, condition factor 1.
- V3 ok.
- `check_stale.py`: registry OK.
- V4 (device) was not run because no CUDA tree is configured in this session.

**Test coverage:**
- The domain keeps ρ, p > 0.
- V1 hand points cover both arms of `b1` (u = 0.94 / 0.95, with margins of about 6.6e-3 and 3.4e-3 against 10h ≈ 6e-5) and both arms of `b2` (u = −0.94 / −0.95).
- Transonic points sit deep in the fix arm with non-zero jumps. I checked point 5 by hand: l1 ≈ −0.016, δ ≈ 0.228.
- Both signs of ũ are covered (the |ũ| kink).
- V2/V3 also include points exactly on each kink.
- No index parameters, so no aliasing case is needed.
- The test states no tolerance of its own.

**Findings:**
1. **Format (does not block approval):** `src/adjoint/roe_flux_adj.hpp:11`. The `// TBR:` line should list only locals and external state. It currently also has:
   - an item for the output argument `F` with explanatory text ("pure output slots, written once and never read (§4 array parameters), no snapshot");
   - items for the `constexpr` R7 constants `roe_gamma` and `roe_eps`, which need no liveness entry.
   
   **Fix:** remove the `F[0], F[1], F[2] …` item and the two constant items, leaving the `;`-separated local items.

**Not checked:**
- I couldn't confirm that `tests/adjoint/verify.hpp` is unmodified. The hash and sibling-tree comparison needed approval, which isn't available in this session. The test does include it and states no tolerances of its own.
- V4 still needs to be run in both CUDA trees (`ctest --test-dir <tree> -R cuda_`).

**Summary for reviewer_notes:** Independent SSA/TBR agrees; R1–R9 ok (R5/R6 n/a); both Harten-fix branches and the |ũ| kink are covered by V1 points ≥10h away; V1 1.4e-9, V2 1.1e-15, V3 ok; format nit: the TBR line lists output F and the constexpr constants; V4 not run (no CUDA tree).