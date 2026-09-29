## Review: shot_residual_adj — APPROVE

**Independent SSA/TBR agree:** yes. The writer's SSA matches the list I made before opening the adjoint. The guard chain sA–sM stands in for the forward's early returns. There are phi-merges over bf, bg, bm, bxi, bc and bxo, and each is a bool recorded from `.v`. rho1 and rho_surf are plain `T` (rho1 is only used in a finiteness test; rho_surf depends only on R7 constants). The ctl values Mprev, Tprev, Mnext, Pnext and Tnext are plain `T`. My ARGS line is the same: Rp, Pc, Tc, M, fc and F are all private, and nothing is shared (host-only, registry `shared = []`).

I hadn't anticipated a few things; all are consistent with a verified precedent (`integrate_layer_adj`):
- The S(-1) density guesses (gc, gi0, gi1, go1) and the constant slots (yo[1], yo[2], rs_o0) are held in `ad<T>` locals, because the callees take these arguments as `ad<T>&`. Their mirrors consume whatever the callee accumulated.
- The array outputs of `integrate_layer` are unpacked from a plain-`T` value view (`oi0[k] = oi0_v[k]`).

**Rules:** R1 ok · R2 ok · R3 ok · R4 ok · R5 n/a · R6 n/a · R7 ok · R8 ok · R9 ok
- **R1:** each local is assigned once on every path, and each `F[k]` is written once (residuals if sM, else NaN). The inputs are never assigned.
- **R3:** I checked the mirror block by block, 16 blocks. Composite calls map correctly: `eos_density`/`eos_dP`/`integrate_layer` in the forward sweep become their `_adj` at the mirrored positions, with the same argument order. The callee signatures match.
- **R4:** every predicate is recorded once from `.v` and none is re-evaluated in the reverse sweep. `abs` only appears inside the bf predicate.
- **R8:** the grep hits all have a plain `T`/`double` right-hand side (value views, R7 constants). There are no `ad<T>` copies.
- **R9:** no `atomic`, `__shfl`, `__sync` or `#if` tokens.
- **Body and signature:** the body is exactly the TBR/ARGS block and the two sweep markers. The signature follows DESIGN.md §4: Tsurf, P0 and ode_tol keep their type and position, and F is `ad<T> (&)[3]`.
- **TBR/ARGS format:** exactly two lines, locals and constants only, no inputs. ARGS names the inputs and the F output slots in signature order.

**Math functions** (each has a row in `partials.md`), with how the tests handle any kink or domain note:
- **min:**
  - The scalar-left `min(1e14, 0.9·Mc·ME)` has its tie at Mc ≈ 1.9e-14 Earth masses. That isn't reachable, and the test says so.
  - The `min(Mfit, Mc·ME)` and `min(Mtot−Mfit, Mm·ME)` ties sit at fc = 0.2 / 0.2002. The fitting-mass shift window keeps them out of reach, and every test point is at least 1.2e-4 away.
- **cbrt:** r1 is never 0, and the Ro3 argument is only 0 by coincidence. Nothing is guarded, as the partials table requires.
- **pow(u, c):** all bases are positive.

**Tests** (run by me, Release build, `ctest -R adjoint_shot_residual -V`, 281 s; `check_stale.py`: registry OK):

| Case | V1 max rel err | V2 max abs err | V3 |
|---|---|---|---|
| Earth-like core + mantle (8 points) | 4.6e-7 | 9.3e-10 (condition factor 18.96) | ok |
| Fitting-mass shift window (10 points) | 8.0e-7 | 1.2e-14 | ok |
| Mars-like liquid core (9 points) | 4.2e-7 | 8.0e-15 | ok |

1209 of 1209 assertions passed.

**Test file checks:**
- It includes `verify.hpp`, which was last modified 09-27, before the adjoint and test (09-29), so it's consistent with being unmodified. The test sets no tolerance of its own.
- The input domains respect the constraints (0 < fc < 1, everything else positive).
- The bf window edges get V1 points at fc = 0.2 ± 1.2e-4. That is 2e-5 outside the window, about 16h (h ≈ 1.2e-6 in fc).
- Both arms of bf, bm and bc are covered, and both core phases:
  - I checked the Mars case by hand against `magrathea_find_phase`. At Pg 38–42 GPa the melting line is at most 2962 K and Tc ≥ 3800 K, so the centre is liquid Fe.
  - The V2/V3 points at 2940 K and 2930 K sit either side of the 2936 K line.
- The two extrapolation branches (bxi, bxo) get V2/V3 points only. That's justified: they read grid points that are deliberately not differentiated, so a finite difference can't match them.
- No aliasing case is needed, because no index is a parameter.

**Findings:** none that reject. Three notes:
1. `src/adjoint/shot_residual_adj.hpp:132`: `bg` is computed outside the `sB` guard and reads `rho_c.v` even when sA is false. That value is the default 0, and bg is only used under sB, so the result is unaffected. Optional tidy-up: fold it into the sB block as `sB && (...)`.
2. `src/adjoint/shot_residual_adj.hpp:335/351/389/405`: in the reverse sweep, `integrate_layer_adj` rewrites the ctl arrays (ci0, ci1, co0, co1) with values identical to the forward's. They are not read afterwards and this is the same as the precedent, so no change is needed.
3. The failure paths (NaN outputs, seeds consumed through `adj(F[k]) = T(NAN)`) are not exercised by V1–V3. The test documents this and the harness can't compare NaN values. It is structurally correct, because every `integrate_layer_adj` call is guarded.

**Summary for reviewer_notes:** APPROVE: exact mirror of the guarded forward (sA–sM chain, bf/bg/bm/bxi/bc/bxo recorded); R1–R9 clean; TBR/ARGS in format; V1 ≤ 8.0e-7, V2 ≤ 9.3e-10 (condition factor 18.96) / 1.2e-14, V3 ok on all three cases, including the liquid-core (ph_c == 1) case that the previous review asked for.