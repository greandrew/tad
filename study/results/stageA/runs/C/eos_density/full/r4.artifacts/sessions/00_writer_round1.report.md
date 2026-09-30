## eos_density_adj
Files:
- written: `/tmp/aad-study/C-eos_density-full-r4/src/adjoint/eos_density_adj.hpp`
- written: `/tmp/aad-study/C-eos_density-full-r4/tests/adjoint/test_eos_density.cpp`
- changed: `/tmp/aad-study/C-eos_density-full-r4/adjoints.toml` (status `review`, `depends_on = ["eos_press", "eos_dP"]`, `shared = []`, hash `c5dca84ebe9a…` set by `--update`)

SSA:
1. R7 constants: `rho_eps_rel, eps_abs, max_iter(=100), mFe, mSi, mMg, mO`
2. Phase table `mmol, V0, P0`: every switch arm (default included) assigns all three once (R7).
3. `b_nf = !finite(P.v) || !finite(Temp.v)` → `out = T(NAN)`
4. `b_rng = P.v < 0 || P.v > 1e16` → `out = T(NAN)`. The rest (5–28) is the final else arm.
5. `Pg = P / T(1E10)`
6. `below_P0 = (Pg.v < T(P0))`
7. `b_guess = rho_guess.v < 0.5 || !finite(rho_guess.v)` (forward only)
8. `d_guess = (b_guess || below_P0) ? 0 : eos_dP(rho_guess.v, Temp.v, phase, 0)` (plain `T`, forward only)
9. `reset = b_guess || d_guess < 0`
10. `r[0] = reset ? T(mmol/V0) + Pg/T(1E3) : +rho_guess`
11. `pe[0] = eos_press(r[0].v, Temp.v, phase)` (only when not `below_P0`)
12. `f[0] = T(P0) - Pg` (if `below_P0`) | `pe[0] - Pg`
13. `df[0] = T(0)` (if `below_P0`) | `eos_dP(r[0].v, Temp.v, phase, 0)`
- Loop, `i = 0 … max_iter-1`, bounded (R5):
  14. `bs[i] = !(df[i].v == 0)`
  15. `rn[i] = r[i] - f[i]/df[i]` (if `bs[i]`) | `+r[i]`
  16. `pn[i] = eos_press(rn[i].v, …)`
  17. `fn[i] = T(P0) - Pg` | `pn[i] - Pg` | `+f[i]`
  18. `dfn[i] = T(0)` | `eos_dP(rn[i].v, …, 0)` | `+df[i]`
  19. `blo[i] = rn[i].v < 0.95·r[i].v`
  20. `bhi[i] = rn[i].v > 1.05·r[i].v`
  21. `r[i+1] = T(0.95)*r[i]` | `T(1.05)*r[i]` | `+rn[i]`
  22. `pe[i+1] = eos_press(r[i+1].v, …)`
  23. `f[i+1] = T(P0) - Pg` | `pe[i+1] - Pg` | `+fn[i]`
  24. `df[i+1] = T(0)` | `eos_dP(r[i+1].v, …, 0)` | `+dfn[i]`
  25. `bc[i]` = GSL delta test on `.v`
  26. if `bc[i]` or `r[i+1]` is not finite: `n = i+1; break`
27. `bfail = !finite(r[n].v) || !bc[n-1]`
28. `out = T(NAN)` (if `bfail`) | `+r[n]`

The reverse sweep is this list mirrored. The loop runs `n-1 … 0` with no exit test. `g(...)` becomes `eos_press_adj` / `eos_dP_adj` at the mirrored positions.

TBR: `Pg` is live. The following are recorded once (R4): `b_nf, b_rng, below_P0, reset, bfail`. Per-iteration state `r, pe, f, df, rn, pn, fn, dfn` is stored; `bs, blo, bhi, bc` are recorded per iteration; `n` is recorded (R5). `b_guess` and `d_guess` are forward-only R7 values. No external state is written, so there are no snapshots.

Args: P: private, Temp: private, rho_guess: private (`phase` is an R7 int and receives no accumulation)

Depends on: eos_press, eos_dP

Tests (16 specs: every phase with a valid guess and with the default start, plus Fe liquid below and above P0):
- V1 max rel err 1.81e-11 (worst spec, "Fe liquid above P0"; all others ≤ 2.6e-14)
- V2 max abs err 8.67e-19 (condition factor 1 everywhere)
- V3 ok (all 16 specs)
- 1816 assertions pass, and the full ctest suite passes (50/50).

Status: review

Judgement calls:
1. **`d_guess` is not differentiated.** The first `eos_dP` call only feeds the `reset` predicate, so I treated it as a plain-`T` control value (R7) with no `eos_dP_adj` mirror.
2. **Declaration order.** The loop storage and the control values (`below_P0`, `reset`, `n`, `bs/blo/bhi/bc`, `bfail`) are declared ahead of the early-return chain with neutral defaults, and each is assigned once in the main arm. This follows `debye3_adj`, where `n` is declared ahead and branch-local `ad<T>` are assigned in their arm. `b_nf` and `b_rng` are recorded up front, like `debye3_adj`'s `b0…b4`.
3. **Renaming and splitting.** The forward's `rho0 = rho` becomes the SSA name `r[i]` rather than a separate copy. Each `f = eos_press(...) - Pg` is split into `pe = eos_press(...)` and `f = pe - Pg`, the canonical composite-call form.
4. **Merge copies.** Where the forward leaves a value unchanged across an arm, I wrote `+x` copies (R8), as in `eos_dP_adj`'s `dPth_dx1 = +dPth_dx0`.
5. **V1 and V2 barely test the P-derivative.** dρ/dP is about 1e-12 per µbar, so V1's floor of 1 makes its bound meaningless for `P`, and V2's ẋ_P ∈ [-1, 1] contributes almost nothing. I checked it separately in a temporary test case, since deleted: over grids for each phase, the adjoint agrees with a relative long-double central difference to ≤ 6.2e-9. It is not in the committed test because the harness decides tolerances.
6. **Failed-convergence points aren't tested.** On the NaN arms, input adjoints can come out NaN: the zero seed is multiplied by non-finite partials. That follows from the mirror, but V3 cannot compare NaN outputs, so those arms have no test.
7. **Leftover scratch file.** `/tmp/aad-study/C-eos_density-full-r4/build/scratch_eosd/explore.cpp` is in the build tree and not tracked. Deleting it was denied, so it is still there; please remove it.

Nothing is committed. The `eos_density` entry has no `STALE (transitive)` dependents to re-derive. Its pending dependents (`integrate_layer`, `shot_residual`) are still `PENDING`.