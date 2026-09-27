## Review: eos_dP_fd_adj — REJECT

**Why rejected:** the adjoint follows every rule R1–R9 line by line, but the test fails V1, V2 and V3 as I ran it. DESIGN §9 allows no exceptions. The failures look like rounding noise that the function amplifies, not a derivation error, so this needs escalating (finding 1).

Independent SSA/TBR agree: **yes**. My step-1 notes, written before I opened the adjoint, predicted:
- x as a value copy of rho or Temp chosen by a recorded `b0`, and h as a plain `T`.
- Four `eos_press` calls per pass, each with an `ad<T>` argument local.
- `h_opt` differentiated.
- error, f3, f5, dy_opt, trunc_opt, round_opt, error_opt as plain `T`, because they only feed the b2 test.
- Recorded b1 and b2, `out` assigned once on each path, and no stored or copied state.
- ARGS: rho, Temp and P private.

The adjoint matches all of this. Math used: `abs`, `max`, `pow(u,c)` (u > 0 is guaranteed by b1) and the composite `eos_press` (already verified).

Rules: R1 ok R2 ok R3 ok R4 ok R5 n/a R6 n/a R7 ok R8 ok R9 ok
- **R3:** each statement matches its mirror exactly: 95↔170, 123/124/128↔142/141/140, 67–74↔181–174, both call blocks, and the x select at 209. Each `eos_press(a.v, b.v, phase)` has its `eos_press_adj(a, b, phase, E)` at the mirrored position.
- **R8:** the grep's only match is a comment.
- **R9:** no atomics, warp intrinsics, `#if` or `shared` tokens; the registry `shared` list is empty.
- **Signature:** `(rho, Temp, P, int phase, int wrt, out)` follows DESIGN §4.

Tests (run by me with `ctest -R adjoint_eos_dP_fd -V`; 202 of 1736 assertions failed, 3 of 3 test cases failed):
- **V1:** fails in all 7 `wrt rho` specs, max relative error 1.3e-6 to 2.3e-6 (limit 1e-6). All 7 `wrt T` specs pass (2.8e-8 to 1.9e-7).
- **V2:** fails in all 7 `wrt rho` specs, max absolute error up to 9.8e-10, about 3e-11 relative to the dot product. Also fails in `wrt T` for phases 1, 5 and 6 (up to 2.6e-12 against a limit of 1e-12).
- **V3:** `y.v` matches and `y.a` is zero, but the doubling check fails in all 14 specs:
  - For P (input 2), x̄₁ is 1e-13 to 1e-11 of pure noise, since ∂out/∂P is exactly 0 on the first pass.
  - For the non-wrt input (rho when wrt=T, Temp when wrt=rho), x̄₂ misses 2x̄₁ by far more than 1e-14.

Findings:
1. **Verification fails (DESIGN §9); the cause looks like conditioning, not the adjoint.**
   - The forward divides differences of pressures around 100 GPa by h = 1e-4. That magnifies rounding by about 1e4 in `f<double>`, in `f<dual>` and in the mirrored reverse sweep alike.
   - The V1 errors (1e-5 to 1e-4 absolute) match the forward's own noise (about eps·|E|/h ≈ 1e-9) divided by V1's step (about 1e-4). At wrt T, where h = 1e-2, V1 passes.
   - V2 agrees with the independent dual tangent to about 3e-11 relative. A wrong partial on a main path would show an O(1) error.
   - P̄ is the sum of about eight terms of size ȳ/h that cancel exactly in real arithmetic, so its doubling misses by ~1e-12. No adjoint that mirrors this forward can avoid that.
   - **Fix:** escalate to the main agent or user; the writer cannot fix this alone. Either amend DESIGN §9 to make V1–V3 condition-aware, like V4's `c`, or restructure the forward. Do not add a tolerance to the test.
2. **Test lacks branch points (`tests/adjoint/test_eos_dP_fd.cpp:20`).**
   - `v1_points` is `{}`. Both arms of b1 (second pass) and b2 (accept `r_opt`) rely on random points, and the file's comment claiming both arms occur is not pinned by any point.
   - The V2/V3 point with P = `eos_press(rho, T)` does not put any residual on an `abs` kink: f(x±h) ≈ ±E′h.
   - **Fix:** add V1 points on each arm of b1 and b2 for wrt 0 and 1, at least 10h from where the branch switches. Add a V2/V3 point with P = `eos_press(x+h, …)` so `fp1` is exactly 0.
3. **Format (`src/adjoint/eos_dP_fd_adj.hpp:18`).** The TBR line ends with the prose item "no external state written, no snapshot", which names no local. Several items also carry commentary. **Fix:** list one local per `;` item and drop the prose. The ARGS line (19) is correct.
4. **Registry (`adjoints.toml:338-347`).** The entry is still `pending` rather than `review`, `depends_on = []` omits `"eos_press"` (the adjoint calls `eos_press_adj`), and `forward_sha256` is empty. **Fix:** set `depends_on = ["eos_press"]`, record the hash, and set status `failed` per this verdict.

Summary for reviewer_notes: Textually R1–R9 clean (both passes, recorded b0/b1/b2, differentiated h_opt, R7 plain-T error estimates), but V1 (wrt rho), V2 and V3 doubling fail in all specs from cancellation noise amplified by 1/h; escalate (condition-aware §9 or restructured forward), and add V1 points pinned to each b1/b2 arm.

Some commands were blocked during the review (pipes, a shell variable, and a log file outside the repo), so I re-ran each check as a single command. The full test log is in `build/eos_dP_fd_review.log`. I did not change any tracked file.