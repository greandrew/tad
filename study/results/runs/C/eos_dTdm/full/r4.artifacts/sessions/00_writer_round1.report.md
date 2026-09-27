## eos_dTdm_adj
The adjoint is written and passes V1, V2 and V3 on all 21 test cases (7 phases × 3 radius ranges). It is registered at `review` and nothing is committed. At real planetary sizes the checks can't catch a wrong gradient, so the evidence comes from a rescaled case (details below).

Files:
- written: `/tmp/aad-study/C-eos_dTdm-full-r4/src/adjoint/eos_dTdm_adj.hpp`
- written: `/tmp/aad-study/C-eos_dTdm-full-r4/tests/adjoint/test_eos_dTdm.cpp`
- changed: `/tmp/aad-study/C-eos_dTdm-full-r4/adjoints.toml` (entry `eos_dTdm`: status `review`, `depends_on = ["eos_dP"]`, hash recorded with `--update`)

SSA:
1. R7 constants `pi`, `G`, `mFe`, `mSi`, `mMg`, `mO`. The phase table `mmol`, `V0`, `gamma0`, `beta`, `gammainf` is plain `double`, assigned once in every switch arm; the `default` arm takes the forward's NaN initialisers.
2. `V = T(mmol) / rho`
3. `gamma = T(gammainf) + T(gamma0 - gammainf) * aad::pow(V / T(V0), T(beta))`
4. `dTdV = -gamma * Temp / V`
5. `const bool b1 = (r.v < T(1))` (R4)
6. Arm `b1`: `out = T(0)` (the early return; mirrored as `adj(out) = T(0)`)
7. Arm `!b1`: `dPr = eos_dP(rho.v, Temp.v, phase, 0)`, mirrored as `eos_dP_adj(rho, Temp, phase, 0, dPr)`
8. Arm `!b1`: `dPT = eos_dP(rho.v, Temp.v, phase, 1)`, mirrored as `eos_dP_adj(rho, Temp, phase, 1, dPT)`
9. Arm `!b1`: `out = T(1E-10) * dTdV * T(G) * m / (T(4 * pi) * aad::pow(r, T(4))) / (rho / V * dPr - dTdV * dPT)`

TBR: the R7 constants and the table are set once. `b1` is recorded once from `r.v`. `V`, `gamma` and `dTdV` are live. `dPr` and `dPT` are declared before the branch, assigned only in the `!b1` arm and live there. There is no external state, no loop and no snapshot.

Args: m: private, r: private, rho: private, Temp: private. `phase` is R7 (not differentiated); `out` is the scalar return output and is not listed.

Depends on: eos_dP (verified)

Tests: V1 max rel err 6.51e-08 | V2 max abs err 5.59e-09 | V3 ok (all 21 cases)
- **V1:** the largest per-case errors are 1.80e-08 (phases 0–5) and 6.51e-08 (PPv), both in the scaled cases. Planetary cases are at most 6.8e-32 and centre cases are 0.
- **V2:** the largest error is 5.59e-09 (Wds, scaled), against a scale of 1e8 or more (|f| is about 1e2 to 4e7). The condition factor is 1 in every case. Planetary cases are at most 3.7e-39 and centre cases are 0.
- **V3:** ok in all 21 cases.
- **Registry:** `check_stale.py` reports "registry OK" with no STALE (transitive) dependents. The six remaining PENDING entries are unchanged.

Status: review

Judgement calls:
1. **Planetary checks are empty.** At physical sizes (m about 1e25–6e27 g, r about 1e8–7e8 cm) dT/dm is about 1e-25 K/g. The harness scales errors by `max(1, …)` in absolute terms, so V1, V2 and the V3 value/doubling checks pass whatever the gradient is (hence the 1e-32 and 1e-40 errors). I kept the planetary case as a smoke test, and I did not touch the harness or any tolerance.
   - I added a "scaled near centre" case with m in [1e24, 1e26] and r in [1.5, 10]. That makes V1 a relative check on r, ρ and T, and V2 a relative check on all four arguments.
   - V1 on m can never be meaningful here. ∂f/∂m = f/m is at most about 2e-18 for any r ≥ 1, far below the floor of 1, so the m adjoint is covered by V2 only.
   - The main agent may want to raise this floor behaviour for cgs-scale Tier C functions separately.
2. **The r < 1 step is a discontinuity, not just a kink.** With planetary domains the FD step in r is about 4e3 cm, so the step can't be tested there.
   - The "scaled near centre" case holds the V1 point at r = 1.01, with 10h at most 6e-4. Its V2/V3 point sits exactly on r = 1 (the `!b1` arm).
   - The "centre" case uses r in [0, 0.9] and holds the V1 point at r = 0.99 (the `b1` arm, zero gradient). Its V2/V3 points are at r just below 1 and at r = 0.
3. **Registry dependency.** The registry had `depends_on = []`, but the forward calls the registered `eos_dP` twice. I set `["eos_dP"]` as step 1 requires.
4. **Renames and placement.** I renamed the forward's parameter `T` to `Temp`, because `T` is the adjoint's template parameter; `eos_dP_adj` does the same. The two `eos_dP` calls stay inside the `!b1` arm, where the forward makes them, and their result locals are declared before the branch.
5. **Skipped mutation check.** I tried an extra check that deletes one `eos_dP_adj` call and confirms the test fails, run in a scratch directory outside the repo. The sandbox needed approval for it, so it did not run. The procedure doesn't require it.