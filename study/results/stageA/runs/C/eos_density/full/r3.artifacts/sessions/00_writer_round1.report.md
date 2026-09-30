## eos_density_adj
Files: written `/tmp/aad-study/C-eos_density-full-r3/src/adjoint/eos_density_adj.hpp` and `/tmp/aad-study/C-eos_density-full-r3/tests/adjoint/test_eos_density.cpp`; changed `/tmp/aad-study/C-eos_density-full-r3/adjoints.toml` (the eos_density entry only)
SSA: (the forward's `T` parameter is renamed `Temp`)
0. R7 constants `rho_eps_rel, eps_abs, max_iter=100, mFe, mSi, mMg, mO`. R7 phase table `mmol, V0, P0`: every switch arm, default included, assigns all three.
1. `b0 = !fin(P.v) || !fin(Temp.v)`; `b1 = P.v<0 || P.v>1e16`; `below_P0 = P.v/T(1E10) < T(P0)`; `b_rg = rho_guess.v<0.5 || !fin(rho_guess.v)`
2. `d_guess = (b_rg || below_P0) ? T(0) : eos_dP(rho_guess.v, Temp.v, phase, 0)` (plain T, R7); `reset = b_rg || d_guess < 0`
3. `Pg = P / T(1E10)`
4. `r[0] = reset ? T(mmol/V0) + Pg/T(1E3) : +rho_guess`
5. `below_P0 ? {f[0] = T(P0)-Pg; df[0] = T(0)} : {p0 = eos_press(r[0].v,…); f[0] = p0-Pg; df[0] = eos_dP(r[0].v,…,0)}`
6. Bounded loop, `i < max_iter`:
   - `bn[i] = !(df[i].v == 0)`
   - If `bn[i]`: `rn[i] = r[i] - f[i]/df[i]`, then `{fn[i] = T(P0)-Pg; dfn[i] = T(0)}` if `below_P0`, else `{pn[i] = eos_press(rn[i].v,…); fn[i] = pn[i]-Pg; dfn[i] = eos_dP(rn[i].v,…)}`. Otherwise `rn/fn/dfn[i] = +r/+f/+df[i]`.
   - `blo[i]`, `bhi[i]` from `.v`
   - If `blo[i]`: `r[i+1] = T(0.95)*r[i]` and recompute via `pc[i]`. Else if `bhi[i]`: the same with `T(1.05)`. Otherwise `r/f/df[i+1] = +rn/+fn/+dfn[i]`.
   - `cv[i]` = the GSL delta test on `.v`; exit on `cv[i] || !fin(r[i+1].v)` with `n = i+1`, else `n = max_iter`.
7. `bf = !fin(r[n].v) || !cv[n-1]`; `out = bf ? T(NAN) : +r[n]`. Steps 3–7 sit in the `else` arm of the `b0 / b1` NaN chain.
TBR: constants and the phase table are R7; `b0, b1, below_P0, b_rg, reset` recorded once (R4); `d_guess` is R7, used in the forward sweep only; `Pg` and `p0` live; `r[i], f[i], df[i], rn[i], fn[i], dfn[i], pn[i], pc[i]` stored per iteration; `bn[i], blo[i], bhi[i], cv[i]` recorded per iteration; `n` recorded (R5); `bf` recorded once. No external state is written, so there are no snapshots.
Args: P: private, Temp: private, rho_guess: private (`phase` is R7; `out` is the seeded return value and not listed)
Depends on: eos_press, eos_dP (debye3 transitively)
Tests: V1 max rel err 1.14e-13 (worst case: Fe hcp; all 8 cases 3.3e-21 to 1.14e-13) | V2 max abs err 1.40e-18 (PPv; condition factor 1 in every case) | V3 ok (all 8 cases: 7 phases plus a separate "Fe liquid below P0" case)
Status: review (`check_stale.py --update eos_density` run; `check_stale.py` says "registry OK", with no STALE or STALE (transitive) entries)
Judgement calls:
1. **Predicates recorded up front.** All the predicates in SSA steps 1–2 are recorded before the NaN chain, so the reverse sweep can see them.
   - `below_P0` is computed as `P.v / T(1E10) < T(P0)`, which is bitwise the forward's `Pg.v`.
   - `d_guess` is guarded only by `b_rg || below_P0`. On the `b0`/`b1` NaN paths it is still evaluated, but only as a value; the output is NaN there anyway.
2. **`bf` default.** `bf` is declared ahead of the chain as `bool bf = false;` and assigned once inside the arm. This follows the recorded-count pattern `int n = …`.
3. **`eos_dP` at `rho_guess` is not differentiated.** It only feeds the `reset` predicate, so it is R7 with no `_adj` call. `eos_dP` is still in `depends_on` because of the differentiated slopes `df`.
4. **The df == 0 and no-limit arms use `+x` value copies (R8).** This keeps one SSA name per path.
5. **The harness barely checks the P and T derivatives.** dρ/dP is about 1e-12 and dρ/dT about 1e-4. V1's reference floor `max(1,…)` and V2's scale ≥ 1 are far larger, so a wrong P derivative would still pass. That is why V1 reads about 1e-13.
   - To check them properly, I temporarily added a diagnostic TEST_CASE to my own test file and removed it before the final run.
   - The adjoint agreed with the implicit-function-theorem derivatives (dρ/dP = 1/(1e10·∂P/∂ρ), dρ/dT = −∂P/∂T / ∂P/∂ρ, via `eos_dP` at the root) to ≤ 3e-15 relative, with one point at 1.6e-13.
   - It agreed with long-double central differences to ≤ 1.5e-10 relative.
   - The main agent may want to raise this unit-scale gap for the harness. I did not change it.
6. **Test design.** `below_P0` is reachable only for Fe liquid (P0 = 1e-4 GPa; every other phase has P0 ≤ 0 ≤ P), so it has its own case. It is the only real V1 kink: a jump at rho_guess = 0.5 and at P = 1e6 µbar. V1 points stay ≥ 10h from both, and the exact-threshold points (P = 0, rho_guess = 0.5) are in V2/V3 only. The seeded points also hit the spinodal reset (`d_guess < 0`, rho_guess adjoint exactly 0) and both step limits.
7. **Adjoints on the NaN path.** When `bf` is true, the reverse sweep still runs `eos_press_adj`/`eos_dP_adj` with zero seeds on possibly non-finite iterates. That can put NaN into the input adjoints of a NaN output. This is untested, since V3 cannot compare NaN.
8. **Scratch file.** I wrote a probe into `build/` and deleted it; running it needed approval, so it was never run. Nothing outside the listed files is left behind. Nothing was committed.