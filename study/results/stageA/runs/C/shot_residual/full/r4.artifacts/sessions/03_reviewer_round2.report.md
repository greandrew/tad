## Review: shot_residual_adj — APPROVE

I approve `shot_residual_adj`. It follows every rule (R1–R9), has no format problems, and passes V1, V2 and V3 on all three test cases when I ran them. The registry still holds an earlier REJECT note for this entry (no test covered the liquid-core arm, ph_c = 1). The test now has a liquid-core case with V1 and V2/V3 points, so that gap is closed.

**Independent SSA/TBR agree: yes.** I built my own list from the forward alone and it matches the adjoint's 73 statements. The differences are cosmetic:
- **`rho1`:** I would have made it a plain `T` because it only feeds a finiteness check. The adjoint keeps it as an `ad<T>` with a mirrored `eos_density_adj` call that receives a zero seed. That is correct, just wasted work.
- **`rs_o0`:** it is a constant `ad<T>` whose mirror recomputes `eos_density` just to consume the seed. Also correct.

Everything else matches my step-1 notes:
- **Branch flags:** each branch is a bool recorded once from values: b_fit, b_rg, bm, be_i, bc, be_o, and ok1–ok13 for the 13 early returns.
- **Merges:** each merge copies with `+x` in the arm that doesn't run.
- **Plain `T` values:** ctl values, the core phase table and `rho_surf`.
- **Constant `ad<T>` locals:** gc, gi0, gi1, go1 = −1 and yo[1], yo[2] = P0, Tsurf. The callees take `ad<T>&` in those slots, so this is forced.
- **ARGS:** Rp, Pc, Tc, M, fc and F are all private; `shared = []`.
- **Math partials:** abs (used only in a predicate), min (tie goes to the first argument), cbrt and pow(u, c) all have rows in partials.md.

**Rules:** R1 ok · R2 ok · R3 ok · R4 ok · R5 ok · R6 n/a · R7 ok · R8 ok · R9 ok
- **R3:** each block runs under the same flag in the reverse sweep, in reverse order. The four `integrate_layer_adj` calls, the five `eos_density_adj` calls and the `eos_dP_adj` call sit at their mirrored positions with the same argument order.
- **R5:** the only loops are the fixed 3- and 4-element ones: the value views for the calls and the NaN fill of F, which is mirrored as `k = 2…0`.
- **Composite calls:** passing plain-`T` value views for array outputs follows `integrate_layer_adj`, which is already verified.
- **Signature:** matches DESIGN.md §4.

**Tests (run by me with `ctest -R adjoint_shot_residual`, 283 s, 1209 assertions):**

| Case | V1 max rel err | V2 max abs err | V3 |
|---|---|---|---|
| core fit | 7.9e-7 | 1.5e-11 (condition factor 142) | ok |
| mantle fit | 7.0e-7 | 8.9e-15 (factor 1) | ok |
| liquid core | 7.8e-7 | 8.8e-11 (factor 1.9) | ok |

The test states no tolerance of its own, and the input domains respect the constraints. The hand-picked points cover:
- **Fitting-mass move:** the b_fit arm at fc = 0.2, which sits 1e-4 from each edge of its window, about 1e-6 in fc from the min(Mfit, Mc·ME) switch.
- **Layer order:** both paths — fc > 0.2 runs the core branch outside-in, fc < 0.2 runs the mantle branch inside-out.
- **Central phase:** both arms, ph_c = 0 and ph_c = 1.
- **Extrapolation:** both branches, as V2/V3 points only. That fits the forward's documentation, which says the previous grid point those corrections use is not differentiated.
- **Aliasing:** not applicable, since no indices are parameters.

I couldn't confirm that `tests/adjoint/verify.hpp` is unmodified. The listing I ran to check it needed approval and was denied, and the directory isn't a git repository. The test does include it and adds no tolerance of its own.

**Findings:** none that reject the adjoint. Three things were checked by reading only, not by tests:
1. The rho_c < 0.01 branch (b_rg) in `src/adjoint/shot_residual_adj.hpp:115-116` and `:422` can't be reached with iron densities. Its mirror is correct.
2. No test covers the failure paths. In `:301-302`, `adj(F[k]) = T(NAN)` consumes the seed, so F.a ends at 0. The flag-gated reverse blocks for stages that did run then get only zero seeds.
3. Optional speed-up, not required: `rho1` at `:126`/`:412` could be a plain `T` like `rho_surf`, which would save one `eos_density_adj` call with a zero seed.

**Summary for reviewer_notes:** Matches my independent SSA/TBR/ARGS and R1–R9 are clean, with the 13 early returns recorded as stage flags ok1–ok13 mirrored block by block and all four integrate_layer_adj calls at mirrored positions; V1 ≤ 7.9e-7, V2 ≤ 8.8e-11 (condition factor ≤ 142), V3 ok on the core-fit, mantle-fit (with the b_fit point) and liquid-core (ph_c = 1) cases; the b_rg arm and the failure paths were checked by inspection only.