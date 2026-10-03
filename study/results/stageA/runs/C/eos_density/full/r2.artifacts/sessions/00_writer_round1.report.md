## eos_density_adj
Files: written `/tmp/aad-study/C-eos_density-full-r2/src/adjoint/eos_density_adj.hpp` and `/tmp/aad-study/C-eos_density-full-r2/tests/adjoint/test_eos_density.cpp`; changed `/tmp/aad-study/C-eos_density-full-r2/adjoints.toml` (the eos_density entry only)
SSA:
 0. R7 constants: rho_eps_rel, eps_abs, max_iter (= NMAX 100), mFe, mSi, mMg, mO
 1. Phase table mmol, V0, P0: R7 values in a switch. Each arm, including default, assigns each one once.
 2. `b_nf = !finite(P.v) || !finite(Temp.v)`, which leads to `out = T(NAN)`
 3. `b_rng = P.v < 0 || P.v > 1e16`, which leads to `out = T(NAN)` (an else-if chain; the rest of the function is the third arm)
 4. `Pg = P / T(1E10)`
 5. `below_P0 = (Pg.v < T(P0))`
 6. `bg`, `d_guess` (R7 plain T; `eos_dP` called on values only, no adjoint), `reset = bg || d_guess < 0`
 7. `reset ? rho[0] = T(mmol/V0) + Pg/T(1E3) : rho[0] = +rho_guess`
 8. If `below_P0`: `f[0] = T(P0) - Pg; df[0] = T(0)`. Otherwise: `p0 = eos_press(rho[0].v,…); f[0] = p0 - Pg; df[0] = eos_dP(rho[0].v,…,0)`
 9. Loop i = 0 … n−1. Record `bn[i] = !(df[i].v == 0)`.
    - If `bn[i]`: `rhoN[i] = rho[i] - f[i]/df[i]`, then `fN[i]`/`dfN[i]` as in step 8 (below_P0 arm, or `pN[i] = eos_press(rhoN[i].v…)`).
    - Otherwise: `rhoN[i] = +rho[i]; fN[i] = +f[i]; dfN[i] = +df[i]`.
10. Record `blo[i]`, `bhi[i]`.
    - `blo`: `rho[i+1] = T(0.95)*rho[i]`, with `pL[i]`, `f[i+1]`, `df[i+1]` re-evaluated.
    - `bhi`: the same with `T(1.05)`.
    - Neither: `rho[i+1] = +rhoN[i]; f[i+1] = +fN[i]; df[i+1] = +dfN[i]`.
11. Record the stopping test `cv[i]` from `.v`. The loop exits when `cv[i] || !finite(rho[i+1].v)`, setting `n = i+1`.
12. `bfail = !finite(rho[n].v) || !cv[n-1]`, then `bfail ? out = T(NAN) : out = +rho[n]`

The reverse sweep is this list mirrored: loop `n-1 … 0`, the same recorded bools, and each `eos_press`/`eos_dP` call becomes `eos_press_adj`/`eos_dP_adj(…, 0, …)` at the mirrored position.

TBR: no external state is written, so there are no snapshots. Pg and rho[0], p0, f[0], df[0] are live. rho/f/df[i], rhoN/fN/dfN[i] and pN/pL[i] are stored per iteration. bn/blo/bhi/cv[i] are recorded per iteration and n is recorded (R5). b_nf and b_rng are recorded up front from the input values; below_P0, reset and bfail are recorded once (R4).
Args: P: private, Temp: private, rho_guess: private (registry `shared = []`)
Depends on: eos_press, eos_dP
Tests: V1 max rel err 1.14e-13 | V2 max abs err 2.51e-16 (condition factor 1 in all cases) | V3 ok
- 18 cases in all: every phase 0–6 with a reset guess and a real guess, a slope-reset guess (`eos_dP` < 0) for phases 0 and 2, and a below-P0 case (P < 10⁶ µbar) for phase 1.
- 2403/2403 assertions pass, and all 30 `adjoint_` tests pass.
- `check_stale.py` reports "registry OK" with no STALE (transitive) dependents.
Status: review
Judgement calls:
1. The forward's `const S rho0 = rho;` has no copy statement. It is treated as an SSA name for `rho[i]`.
2. below_P0, reset and bfail are declared ahead of the NaN chain with a `false` initialiser, then recorded once in the third arm (the same pattern as `int n = NMAX;`). Without the initialiser GCC compiled clean, but I could not run clang here (it needs approval). Clang's path-insensitive `-Wsometimes-uninitialized` would likely reject the uninitialised version.
3. The start-point `if/else` is flattened into `bg`, a ternary `d_guess` and `reset = bg || d_guess < 0`. d_guess only decides a branch, so it is plain T with no `eos_dP_adj`.
4. The `below_P0` arms inside the loop can never run (df is 0 there, so the step is skipped and no limit fires). They are mirrored anyway to keep the mirror literal.
5. **The tests are weak on P and T.** In these units dρ/dP is about 1e-12 per µbar and dρ/dT about 1e-4 per K. With the harness scale floor of 1, V1's bound of 1e-6 barely tests P and T, and V2 barely tests P. As a separate check, I used a temporary test case (removed before registration) to compare the adjoint with the dual tangent: P and T agree to ≤ 1e-15 relative in every case. The rho_guess derivative is about 2e-16 at most, as expected for a converged root. The harness was not changed.
6. **Not covered by the tests:** the NaN returns (V3 cannot compare NaN), hitting the cap n = 100, and a skipped Newton step outside below_P0. On the bfail path with non-finite iterates, the mirrored reverse loop can push 0·inf, i.e. NaN, into the input adjoints. That follows mechanically from the mirror and is untested.
7. The loop storage is about 13 KB of `ad<double>` per call, which on device sits in local memory.