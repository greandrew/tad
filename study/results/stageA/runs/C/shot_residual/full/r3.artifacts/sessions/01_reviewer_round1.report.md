## Review: shot_residual_adj — APPROVE

**Independent SSA/TBR agree:** yes. Before reading the adjoint I worked out the signature (`AAD_HOST`; Rp, Pc, Tc, M, fc as `ad<T>&`; Tsurf, P0, ode_tol as plain `T`; `ad<T> (&F)[3]`), the SSA list, the argument classes, and three expectations. The adjoint matches all of it:
- `Pc_GPa·1e10` is a separate local, not `Pc`.
- `rho1` and `rho_surf` only feed finiteness guards, so they are plain `T` with no mirror.
- The mantle start density uses `T1`, not `Ti`.

It also agrees on: the recorded branches `bf`, `bg`, `bm`, `be`, `bc`, `bx` plus the failure guards g1–g13; F assigned once per path, NaN on failure with a mirror that consumes the seed; the ctl outputs as plain `T`; no snapshots needed; and ARGS = Rp, Pc, Tc, M, fc, F all private, with registry `shared = []`.

**Rules:** R1 ok · R2 ok · R3 ok · R4 ok · R5 n/a · R6 n/a · R7 ok · R8 ok · R9 ok
- R1: every block-scoped local is assigned once per path and only read under a guard that implies it was assigned.
- R3: all 13 stages are exact mirrors in reverse order. Each `integrate_layer_adj` call that overwrites `oi0`/`oo0` runs only after the last reverse statement that reads those values.
- R5 is n/a because the body has no loops of its own; the only loops copy fixed-size value views for the callee calls, following the `integrate_layer_adj` precedent.
- R6 is n/a because there is no in-place external state.
- R8: `yo[1] = P0` and `oi0[k] = oi0_v[k]` have plain `T` on the right, which is allowed.
- R9: no `atomic`, `__shfl`, `__sync` or `#if`, and no `aad::shared`, matching `shared = []`.
- The TBR/ARGS block is two lines in the normative format. It names no inputs, and the ARGS line is in signature order with F listed as array output slots.

**Tests (as run by me):** `adjoint_shot_residual` passed, 1076/1076 assertions in 367 s.
- **V1** max relative error: 4.3e-7 (core fit, 9 points), 2.3e-7 (mantle fit), 3.9e-7 (fit at the core–mantle boundary).
- **V2** max absolute error: 3.5e-10 (condition factor 55), 2.3e-10 (factor 5.5), 5.3e-15 (factor 1).
- **V3:** ok in all 3 cases.
- `check_stale.py`: registry OK.

**Test coverage:**
- The test includes `verify.hpp` and states no tolerance of its own.
- The domains satisfy the constraints: 0 < fc < 1, and pressure and temperature are positive.
- The fc = 0.2 kink of the two `min` calls is at least 1.3e-4 from every random point.
- The `bf` band (|fc − 0.2| < 1e-4) is covered by the random points and by a V2/V3 point exactly on the flip. The V1 margin to the flip is 3e-5, about 25h.
- Both arms of `bm` and `bc` are covered by the random points.
- `be` and `bx` are covered by V2/V3 points only. That is justified: those extrapolations read a grid point that `integrate_layer` does not differentiate, so a finite-difference check would not match by design.
- The `min` in `M1` only kinks at Mc ≈ 1.9e-14 Earth masses, which is not physical.
- No aliasing case is needed because no index is a parameter.

**Findings:** none that reject.

These notes do not block approval:
1. `src/adjoint/shot_residual_adj.hpp:58,61,101,125,175–176,186,208`: `rg_c`, `rg_i0`, `rg_i1`, `rg_o1`, `yo[1]`, `yo[2]` and `rs_o0` are `ad<T>` locals holding constants. That is unavoidable, because the callee adjoints take `ad<T>&` for those slots. Each is mirrored and documented in the file header.
2. `:309`: `adj(rs_o0) = eos_density(P0, Tsurf, T(-1), ph_o0);` reruns a Newton solve in the reverse sweep just to consume the adjoint of a constant. It is correct under the straight-line mirror rule; the only cost is time.
3. `:31`: the TBR line leaves out the scoped plain-`T` value views (`yi_v`, `oi0_v`, …, `oo1_v`). That is not one of the listed format violations.
4. `:52`: the phase table uses `double`, as the forward does, rather than `T`. This makes no difference for `T = double`.
5. Four kinds of arm are checked by inspection only: the `bg` arm, the default case of the switch, and the failure exits g1–g13 (the test drivers cannot check NaN outputs) are unreachable with the declared domains.

**Summary for reviewer_notes:** Matches my independent SSA/TBR/ARGS. R1–R9 clean, TBR/ARGS in format; guard chain g1–g13 and branches bf/bg/bm/be/bc/bx recorded and mirrored exactly; eos_density/eos_dP/integrate_layer_adj at mirrored positions; rho1/rho_surf plain T. V1 ≤ 4.3e-7, V2 ≤ 3.5e-10 (condition factor ≤ 55), V3 ok on the core-fit, mantle-fit and core–mantle-boundary cases. Failure and bg arms checked by inspection only.

**Blocked actions:** I used Bash only for building and running tests. Two commands were denied because they needed an approval nobody could give in this session:
- A `grep` loop over the callee headers. I read those files with Read instead.
- A combined configure-and-build command. I ran configure, build and ctest as separate plain commands.

I could not check byte-for-byte that `tests/adjoint/verify.hpp` is unmodified, because there is no git history here. The test includes the shared harness from `tests/adjoint/` and defines nothing that overrides it.