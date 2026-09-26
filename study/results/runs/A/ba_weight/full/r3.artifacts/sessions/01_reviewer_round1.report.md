## Review: ba_weight_adj — APPROVE

My own analysis agrees with the adjoint: yes, no differences. Before opening the adjoint I derived:
- **SSA:** one statement, `out = T(1) - w * w;`, mirrored as `adj(out) = T(1) - w * w;`.
- **TBR:** no locals, and `w` is an input that R1 keeps live, so the line should read `// TBR: none`.
- **ARGS:** `w private`; the return value `out` is not listed.
- **Math:** only `-` and `*`, so there is no `partials.md` row to check and no kink or domain point needed.
- **Signature:** `ba_weight_adj(ad<T>& w, ad<T>& out)`.

The adjoint matches all of this line for line (`src/adjoint/ba_weight_adj.hpp:6-12`).

**Rules:** R1 ok, R2 ok, R3 ok, R4 n/a, R5 n/a, R6 n/a, R7 ok, R8 ok, R9 ok
- **Body:** contains only the TBR/ARGS block and the two sweep markers. The TBR and ARGS lines are exactly two lines in the required format, and the ARGS line correctly leaves out `out`.
- **R3:** the reverse statement has the same expression text as the forward one, with `adj()` on the left.
- **R7:** the constant is written `T(1)`.
- **R8/R9:** grepping for `= [a-z_]*;`, `= [a-z_]*\[`, `atomic`, `__shfl`, `__sync` and `#if` found nothing. The registry's `shared` list is `[]`, and nothing in the adjoint is wrapped in `aad::shared`.
- **Argument order:** input first, return value as the trailing `ad<T>&`, as §4 requires.

**Tests (run by me):**
- **Test file:** includes `verify.hpp` and states no tolerance of its own. The domain [-2, 2] is valid because the function has no constraints. Hand-picked points are 0 (where the derivative is zero), ±1 and ±2. With no kinks and no index parameters, no kink or aliasing case is needed.
- **V1:** max rel err 4.87e-12 over 13 points, pass.
- **V2:** max abs err 5.55e-17, pass.
- **V3:** ok.
- **Overall:** doctest 91/91 assertions passed, ctest `adjoint_ba_weight` passed, and `check_stale.py` reports "registry OK".
- **V4 (device):** not run; I didn't use the CUDA trees in this review.

**Findings:** none.

Two limits on what I checked:
- My first combined build-and-test command was blocked because it used shell variable expansion (`$?`), which needs approval. I re-ran each step as a separate plain command and all of them completed.
- There is no git repository here, so I couldn't diff `verify.hpp` to confirm it is unmodified. I only confirmed that the test includes it and defines no tolerances of its own.

**Summary for reviewer_notes:** Single-statement straight-line adjoint of 1−w², `TBR: none` / `w private` correct, R1–R9 clean, V1 4.9e-12, V2 5.6e-17, V3 ok on host (V4 not run).