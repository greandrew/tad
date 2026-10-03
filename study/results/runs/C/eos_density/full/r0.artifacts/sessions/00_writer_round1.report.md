## eos_density_adj
Files: `/tmp/aad-study/C-eos_density-full-r0/src/adjoint/eos_density_adj.hpp` (new), `/tmp/aad-study/C-eos_density-full-r0/tests/adjoint/test_eos_density.cpp` (new), `/tmp/aad-study/C-eos_density-full-r0/adjoints.toml` (the `eos_density` entry: `depends_on`, `status = "review"`, hash set with `--update`)

SSA: (the phase table is R7: each switch arm assigns mmol, V0, P0, expansion, K0, K0p, alpha0 once; T0, alpha1, xi are const doubles)
1. `b0 = !finite(P.v) || !finite(Temp.v)`, NaN arm
2. `b1 = P.v < 0 || P.v > 1e16`, NaN arm
3. `b_exp = expansion && Temp.v > T0`, recorded up front
4. `Pg = P / T(1E10)`
5. `below_P0 = Pg.v < T(P0)`
6. `bg`, `d_guess = eos_dP(rho_guess.v, Temp.v, phase, 0)` (values only, R7), `reset = bg || d_guess < 0`
7. `rho[0] = reset ? T(mmol / V0) + Pg / T(1E3) : +rho_guess`
8. `pr[0] = eos_press(rho[0].v, …)`, only when not below_P0
9. `f[0] = below_P0 ? T(P0) - Pg : pr[0] - Pg`
10. `df[0] = below_P0 ? T(0) : eos_dP(rho[0].v, …, 0)`

Loop `i = 0 … n-1` (bounded, cap `max_iter = 100`):

11. `nz[i] = !(df[i].v == 0)`
12. `rn[i] = rho[i] - f[i] / df[i]`, or `+rho[i]` when df is 0
13. `prn[i] = eos_press(rn[i].v, …)`
14. `fn[i]`: `T(P0) - Pg`, or `prn[i] - Pg`, or `+f[i]`
15. `dfn[i]`: `T(0)`, or `eos_dP(rn[i].v, …)`, or `+df[i]`
16. `lo[i]`, `hi[i]`
17. `rho[i+1]`: `T(0.95) * rho[i]`, or `T(1.05) * rho[i]`, or `+rn[i]`
18. `pr[i+1]`
19. `f[i+1]`, same shape as 14
20. `df[i+1]`, same shape as 15
21. `cv[i]`; exit and record `n = i + 1` when `cv[i] || !finite(rho[i+1].v)`

After the loop:

22. `b_fail = !finite(rho[n].v) || !cv[n-1]`
23. `out`: `T(NAN)`, or `rho[n] * aad::exp(…)`, or `+rho[n]`

In the reverse sweep, each `eos_press` / `eos_dP` becomes `eos_press_adj` / `eos_dP_adj` at the mirrored position.

TBR:
- Pg is live throughout.
- Each iteration's state is stored per iteration (R5): `rho, pr, f, df` at index i+1 and `rn, prn, fn, dfn` at index i.
- The branches `nz[i]`, `lo[i]` and `hi[i]` are recorded per iteration, and `n` is recorded.
- `b0, b1, b_exp, below_P0, reset, b_fail` are each recorded once (R4).
- `bg`, `d_guess` and `cv[i]` are only needed in the forward sweep.
- No external state is written, so there is no snapshot.

Args: P: private, Temp: private, rho_guess: private (phase is an R7 int; the return output is not listed)
Depends on: eos_press, eos_dP (debye3 comes in through them)
Tests: V1 max rel err 1.1e-13 | V2 max abs err 3.6e-16 (condition factor 1 in every case) | V3 ok
- 27 cases (12 phases, default start and supplied guess, plus a below_P0 case and the Ice VI/VII 300 K split), 3474 assertions.
- V1 by case: 1.1e-13 for Fe hcp default, 1.0e-13 for Fe liquid guess, the rest ≤ 6.7e-14.
- V2: 3.6e-16 for Wds guess, 9.8e-17 for Fo guess, the rest ≤ 5.5e-17.
- V3 ok in all 27 cases.

Status: review

Judgement calls:
1. **`rho0` copy removed:** the forward's `const S rho0 = rho;` is just `rho[i]` in SSA, so there is no separate `+x` local for it.
2. **`d_guess` not differentiated:** the `eos_dP` call at `rho_guess` only decides `reset`. It runs on `.v` and has no reverse statement, so it is not a `g_adj` mirror.
3. **Where the bools are recorded:**
   - `below_P0`, `reset` and `b_fail` depend on values inside the main arm. They are declared ahead uninitialised and assigned once in that arm, following `eos_dP_adj`; the build is clean under `-Werror`.
   - `b_exp` is recorded up front, although the forward tests it after the loop. It depends only on phase and `Temp.v`.
   - `hi[i]` is recorded alongside `lo[i]` and only consulted when `lo[i]` is false, as in `rkf45_hnew_adj`.
4. **Arms that cannot run:** the `below_P0` arms inside the Newton step, and the not-`nz` / not-below_P0 combination, can never execute. They are kept so the mirror stays structural.
5. **Weak test for the P component:** ∂ρ/∂P is about 1e-11 to 1e-13 per µbar and ∂ρ/∂T about 1e-4. The harness floors (V1 scale ≥ 1, V2 bound 1e-12 absolute) therefore barely resolve the P component; only the soft ice phases give it about 10 % sensitivity in V2.
   - I tried an extra relative check against the dual tangent and a long-double FD, but I don't have permission to run an ad-hoc binary. That check was not done, and the scratch file was deleted.
   - I did not rescale P to GPa in the test wrappers: that would need chain-rule code in the test.
   - The reviewer should check the Pg path (statements 4, 7, 9, 14, 19, 23) by inspection.
6. **Stack size:** about 13 KB of per-iteration `ad<double>` storage per call, plus the frames of the called adjoints. This matters for V4, which was not run here.
7. **Registry check:** `check_stale.py` exits 1 because `eos_dTdm` is STALE ("forward changed since derivation"). I didn't touch that forward. Its dependents hydro_rhs, rkf45_step, evolve_step, integrate_layer and shot_residual are STALE (transitive), so re-derive them leaves-first. `eos_density` itself is not stale. Nothing is committed.