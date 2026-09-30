## Review: shot_residual_adj — APPROVE

I approve this adjoint. It passes V1, V2 and V3, and I found no rule violations and no format findings.

**Independent SSA/TBR agree:** yes. I wrote my own analysis before opening the adjoint, and it matches:
- **Signature:** `(ad<T>& Rp, Pc, Tc, M, fc, T Tsurf, T P0, T ode_tol, ad<T> (&F)[3])`.
- **Storage:** none needed. The function has no data loops and no external state, so the TBR line correctly lists only live locals, recorded bools, control integers and R7 values.
- **ARGS:** Rp, Pc, Tc, M, fc and F are all private, and nothing is shared. The ARGS line says exactly this.
- **Plain values:** `rho1` and `rho_surf` are only used to decide exits, and `rs_o0v` depends only on constants, so all three are plain `T` with no reverse statement. That is what I expected.
- **Math functions:** abs (only in a predicate), min, cbrt and pow(u,c) all have rows in `partials.md`. The kinks are:
  - `min` at fc = 0.2, on both the inside-out and outside-in end masses;
  - the Mfit shift band |fc − 0.2| < 1e-4;
  - the `M1` min at Mc ≈ 1.9e-14 Earth masses, which a real planet never reaches.

**Rules:** R1 ok · R2 ok · R3 ok · R4 ok · R5 n/a (no loops over data; the k-loops copy independent elements) · R6 n/a · R7 ok · R8 ok · R9 ok

- **R1/R3/R4:** The forward's 13 early returns become the recorded chain `ok1`…`ok13`. The branches `b_fit`, `b_g`, `b_m`, `b_x`, `b_c` and `b_y` are each computed once from `.v`.
  - The reverse sweep takes the stage blocks in reverse order under the same guards, with the same expression text.
  - Each composite call is mirrored as `eos_density_adj`, `eos_dP_adj` or `integrate_layer_adj`, with the forward's argument order.
  - Every output `F[k]` is assigned exactly once on each path: the residual, or NaN on a failure path. The NaN path's reverse statement is `adj(F[k]) = T(NAN)`.
- **R8:** Every hit from the grep is a plain `T`, `double` or `int` (`o_v`, `ci*`, `co*`, `mFe`); no `ad<T>` is copied.
- **R9:** No device-primitive tokens, and no `aad::shared` (the registry `shared` list is empty).

**Tests (my own run, ctest `adjoint_shot_residual`, 256 s):**

| Check | Core fitting point | Mantle fitting point | Moved fitting point |
|---|---|---|---|
| V1 max rel err (8 pts × 3 outputs) | 7.52e-7 | 7.61e-7 | 7.37e-7 |
| V2 max abs err (condition factor) | 2.0e-11 (1.53) | 6.4e-15 (1) | 5.3e-15 (1) |
| V3 | ok | ok | ok |

- `check_stale.py` reports "registry OK".
- The test includes `verify.hpp`, which still carries the DESIGN §9 bounds, and sets no tolerance of its own.
- The V1 domains stay clear of the kinks:
  - core case fc ∈ [0.31, 0.34] and mantle case fc ∈ [0.14, 0.16], one on each side of 0.2;
  - moved case fc ∈ [0.20003, 0.20007], at least 3e-5 from the shift-band edges (10h ≈ 1e-6). Inside that band both `min` calls stay on one arm.
- V2/V3 hand points cover b_fit at fc = 0.2 exactly and at both band edges, plus the two extrapolation arms (b_x with Pc = 1e11, b_y with Rp = 2e8).
- No index parameters, so no aliasing case is needed.

**Findings:** none. Three observations that don't block approval:
1. **Constant `ad<T>` slots** (`shot_residual_adj.hpp:84, 117, 140, 192–193, 202, 223`): `g_c`, `g_i0`, `g_i1`, `g_o1`, `yo[1]`, `yo[2]` and `rs_o0` are `ad<T>` locals holding constants. The callee adjoints take these arguments as `ad<T>&`, so there is no other way to pass them. Each has a mirrored reverse statement, and verified `integrate_layer_adj` does the same (`DY[0][k] = T(0)`). This is consistent with R7.
2. **Extrapolation arms (b_x, b_y) are checked by V2/V3 only.** They read the grid point before the last one, which the forward documents as not differentiated, so a finite-difference check can't agree there. I also couldn't confirm that those hand points actually take the arms rather than a failure path: that would need a scratch program, and Bash is limited to building and running tests here.
3. **The failure (NaN) paths aren't exercised by the tests.** I checked them by inspection: when F is NaN, the reverse sweep consumes the seed and every earlier stage then runs with zero adjoints, which matches the zero tangent of `f<dual>`.

**Summary for reviewer_notes:** Matches my independent SSA/TBR/ARGS; the 13 early returns are a recorded ok1–ok13 chain with stage blocks mirrored in reverse and b_fit/b_g/b_m/b_x/b_c/b_y recorded once; eos_density_adj/eos_dP_adj/integrate_layer_adj sit at mirrored positions, with constant-valued ad<T> slots only where the callee signatures require them; R1–R9 clean, no format findings; V1 ≤ 7.6e-7, V2 ≤ 2.0e-11 (factor 1.53), V3 ok on core/mantle/moved-fitting-point cases; extrapolation arms V2/V3 only (non-differentiated grid point), NaN failure paths checked by inspection only.