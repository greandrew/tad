## rkf45_step_adj

I wrote the adjoint and its test. V1, V2 and V3 pass on all 16 cases, and the registry entry is back at `status = "review"`. All three reviewer findings are fixed: both files now exist, the `adjoint_rkf45_step` ctest target is registered by the glob, and the entry has the forward hash and `depends_on = ["hydro_rhs"]`.

Files:
- written: `/tmp/aad-study/C-rkf45_step-full-r2/src/adjoint/rkf45_step_adj.hpp`
- written: `/tmp/aad-study/C-rkf45_step-full-r2/tests/adjoint/test_rkf45_step.cpp`
- changed: `/tmp/aad-study/C-rkf45_step-full-r2/adjoints.toml` (the rkf45_step entry: `depends_on = ["hydro_rhs"]`, `status = "review"`, `forward_sha256 = f161a4d2…` set by `--update`; `reviewer_notes` left as it was)

SSA:
1. `constexpr` tableau `ah0…ec6` (R7)
2. `g[0] = +rho_guess`
3. `yt2[i] = y[i] + T(ah0) * h * k1[i]`
4. `tk2 = t + T(ah0) * h`
5. `rho2 = hydro_rhs(tk2.v, yt2v, Mtot.v, g[0].v, dir, phase, k2v); k2[i] = k2v[i]`
6. `b2 = magrathea_finite(rho2.v)`
7. `if (b2) g[1] = +rho2; else g[1] = +g[0]`
8–12. Stage 3 in the same shape: `yt3`, `tk3`, `k3`/`rho3`, `b3`, `g[2]`
13–17. Stage 4: `yt4`, `tk4`, `k4`/`rho4`, `b4`, `g[3]`
18–22. Stage 5: `yt5`, `tk5`, `k5`/`rho5`, `b5`, `g[4]`
23–27. Stage 6: `yt6`, `tk6`, `k6`/`rho6`, `b6`, `g[5]`
28. `y1[i] = y[i] + h * (c1 k1 + c3 k3 + c4 k4 + c5 k5 + c6 k6)`
29. `tk7 = t + h`
30. `rho7 = hydro_rhs(tk7.v, y1v, Mtot.v, g[5].v, dir, phase, dv); dydt_out[i] = dv[i]`
31. `b7`
32. `g[6]`
33. `err[i]` is plain T from `.v`, with no reverse statement
34. `out = +g[6]`

The reverse sweep is this list mirrored: `hydro_rhs_adj` sits at the positions of statements 30, 25, 20, 15 and 10, and the per-component loops run from 2 down to 0.

TBR: the locals are all live under R1/R2. `b2`…`b7` are recorded once (R4). The `yt*v`, `k*v`, `y1v` and `dv` arrays are plain-T value views used only in the forward sweep (R7). `y1[i]` is written once and then read by statement 30. `err` is a non-differentiated output. No external state is updated in place, so there are no snapshots. The TBR block in the file is the normative two lines.

Args: t: private, h: private, y: private, k1: private, Mtot: private, rho_guess: private, y1: private, dydt_out: private. `err` receives no accumulation and `out` is the scalar return output, so neither is listed. `shared = []`.

Depends on: hydro_rhs

Tests (ctest `adjoint_rkf45_step`: 3/3 test cases, 29,386 assertions passed):
- 16 cases: 7 phases × both `dir` values, plus phase 1 below P0 × both.
- V1 max rel err 6.54e-08 (worst case: 6 PPv out).
- V2 max abs err 5.13e-14 (worst case: 1 Fe liquid below P0 in; condition factor 1 everywhere).
- V3 ok in all 16 cases.

A deliberate one-coefficient error in the reverse sweep (`adj(tk5)` using `ah4` instead of `ah3`) made V2 fail at about 1e-10, so the test detects it. V1 missed it because that path is below V1's resolution. I reverted the change and re-ran: pass.

`check_stale.py`: "registry OK", exit 0, no STALE (transitive) dependents. Nothing committed.

Status: review

Judgement calls:
1. **Array outputs of a composite call.** The canonical form `ad<T> u = g(a.v, …)` only covers a scalar result, but `hydro_rhs` also writes an array. I pass plain-T views to it and copy its outputs element by element (`k2[i] = k2v[i]`, `dydt_out[i] = dv[i]`). That call plus the copies are mirrored by one `hydro_rhs_adj` call. The input views follow the `gmm_loglik_adj` precedent; the output copies have no precedent in the repo, so the reviewer should look at this.
2. **Density-guess updates.** Each `if (magrathea_finite(rho)) g = rho;` becomes a recorded bool with two arms, `g[k] = +rho` or `g[k] = +g[k-1]` (the value just passes through). The not-finite arm can't be tested: it only runs when eos_density fails, and then every output except the returned guess is NaN.
3. **Test units.** In the test only, every argument and output is rescaled by an exact power of two (hydro_rhs's test rescaled only outputs). In raw cgs units V2 could not see the t, h and Mtot adjoints at all.
4. **Test points.**
   - The V2/V3 point with `rho_guess = 0.5` (exactly on eos_density's reset threshold) is added only where the phase's guess domain contains 0.5. For Brg (domain [3.5, 8.5]) the forward itself returns NaN from that start, which caused the only failures of the first run.
   - P lower bounds are raised to 2e10, so each stage's P stays in the range where eos_density converges.
   - The below-P0 cases use steps h in [1e16, 6e16], so the stage pressures stay well below the P0 jump at 1e6 microbar.