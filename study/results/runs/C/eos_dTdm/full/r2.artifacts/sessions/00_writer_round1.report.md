## eos_dTdm_adj
Files: written `/tmp/aad-study/C-eos_dTdm-full-r2/src/adjoint/eos_dTdm_adj.hpp` and `/tmp/aad-study/C-eos_dTdm-full-r2/tests/adjoint/test_eos_dTdm.cpp`; changed `/tmp/aad-study/C-eos_dTdm-full-r2/adjoints.toml` (the `eos_dTdm` entry only: `depends_on`, `status`, hash written by `--update`)
SSA:
1. `pi` (R7 constexpr)
2. `G` (R7 constexpr)
3. `mFe` · 4. `mSi` · 5. `mMg` · 6. `mO` (R7 constexpr)
7. `switch(phase)` sets `mmol, V0, gamma0, beta, gammainf` (R7 double). Every arm, default included, assigns each once; the default arm assigns `NAN`.
8. `V = T(mmol) / rho`
9. `gamma = T(gammainf) + T(gamma0 - gammainf) * aad::pow(V / T(V0), T(beta))`
10. `dTdV = -gamma * Temp / V`
11. `const bool b0 = (r.v < T(1))` (R4)
12. [b0] `out = T(0)`
13. [!b0] `dPr = eos_dP(rho.v, Temp.v, phase, 0)`, mirrored as `eos_dP_adj(rho, Temp, phase, 0, dPr)`
14. [!b0] `dPT = eos_dP(rho.v, Temp.v, phase, 1)`, mirrored as `eos_dP_adj(rho, Temp, phase, 1, dPT)`
15. [!b0] `out = T(1E-10) * dTdV * T(G) * m / (T(4 * pi) * aad::pow(r, T(4))) / (rho / V * dPr - dTdV * dPT)`

TBR: V, gamma and dTdV (statements 8–10) and dPr and dPT (statements 13–14) are all live at their reverse positions. b0 is recorded once (R4). There is no external state, no loop and no snapshot.
Args: m: private, r: private, rho: private, Temp: private (phase is R7 and gets no accumulation; out is the seeded return output and is not listed)
Depends on: eos_dP
Tests (21 specs: 7 phases × interior / centre / amplified):
- V1 max rel err: interior ≤ 9.8e-30, centre ≤ 4.7e-20, amplified 1.7e-9 to 6.5e-8 (worst: PPv amplified)
- V2 max abs err: interior ≤ 2.3e-36, centre ≤ 8.1e-28, amplified ≤ 9.5e-7 at a scale of about 1e9 (about 1e-16 relative). Condition factor 1 everywhere except PPv amplified, 1.29.
- V3: ok on all 21 specs
- 4092 of 4092 assertions passed. `check_stale.py` reports "registry OK" and no `STALE (transitive)` dependents.

Status: review
Judgement calls:
1. **Renamed the temperature parameter.** The forward's `T` is `Temp` in the adjoint, because `T` is the template scalar. `eos_dP_adj` sets the precedent.
2. **Early return as a branch.** `return S(0)` for r < 1 became the R4 branch `b0`. Its arm is `out = T(0)`, mirrored as `adj(out) = T(0)`, which `ref<T,rev>::operator=(T)` supports. `dPr` and `dPT` are declared ahead of the branch and assigned once in the other arm, following `eos_dP_adj`.
3. **R7 phase table and TBR format.** The table follows `eos_dP_adj`'s SSA pattern, and the TBR line lists each R7 constant as its own item. That layout passed review with no format findings for `eos_dP`.
4. **Vacuous interior checks.** At planetary scales dT/dm is about 1e-25 K/g. The harness floors V1/V2 errors at an absolute 1, so the interior specs check almost nothing. I added "amplified" specs (m in [1e27, 1e28] g, r in [1.5, 4] cm, where |f| is about 1e6–1e9). There, the r, rho and T components of V1 and all of V2 are relative checks.
5. **The m partial is never checked meaningfully.** ∂f/∂m = f/m, which is below 1e-17 for any r ≥ 1. It stays under V1's floor of 1 in every spec, and no choice of domain can change that. The partial comes from a single `* m` leaf in statement 15. Only the harness could fix this, and I did not touch it; flagging for the main agent.
6. **Testing the r = 1 kink.** The "centre" specs (r in [0, 0.95]) cover the zero arm. Their V1 points r = 1.05 and r = 0 are more than 10h from r = 1. V2/V3 add r = 1 exactly (takes the formula arm) and the largest double below 1 (takes the zero arm).

Nothing was committed.