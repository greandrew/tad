## eos_dTdm_adj
Files: written `/tmp/aad-study/C-eos_dTdm-full-r1/src/adjoint/eos_dTdm_adj.hpp` and `/tmp/aad-study/C-eos_dTdm-full-r1/tests/adjoint/test_eos_dTdm.cpp`; changed the `eos_dTdm` entry in `/tmp/aad-study/C-eos_dTdm-full-r1/adjoints.toml` (status, depends_on, and the hash via `--update`)
SSA: 1–6 `pi, G, mFe, mSi, mMg, mO` constexpr (R7) · 7 switch(phase) → `mmol, V0, gamma0, beta, gammainf` (R7; each arm, default included, assigns each once, default NAN) · 8 `V = T(mmol) / rho` · 9 `gamma = T(gammainf) + T(gamma0 - gammainf) * pow(V / T(V0), T(beta))` · 10 `dTdV = -gamma * Temp / V` · 11 `b0 = (r.v < T(1))` · 12 [b0] `out = T(0)` · 13 [!b0] `dP0 = eos_dP(rho.v, Temp.v, phase, 0)` · 14 [!b0] `dP1 = eos_dP(rho.v, Temp.v, phase, 1)` · 15 [!b0] `out = T(1E-10) * dTdV * T(G) * m / (T(4 * pi) * pow(r, T(4))) / (rho / V * dP0 - dTdV * dP1)`. The reverse sweep is the exact mirror: the same `b0` block; in the else arm `adj(out)`, then `eos_dP_adj(…, 1, dP1)` and `eos_dP_adj(…, 0, dP0)`; then `adj(dTdV)`, `adj(gamma)`, `adj(V)`.
TBR: all locals (V, gamma, dTdV, dP0, dP1) are single-assignment and live at their reverse positions. b0 is recorded once (R4). The R7 table constants are listed one per item. There is no external state and no loops, so nothing is snapshotted.
Args: m: private, r: private, rho: private, Temp: private (phase is an R7 int; out is the seeded return and not listed)
Depends on: eos_dP
Tests: V1 max rel err 6.51e-08 (PPv near-centre; 1.80e-08 for the other near-centre cases, ≤ 6e-30 interior, 0 centre) | V2 max abs err 9.54e-06 (Fe liquid near-centre, on a dot-product scale of about 1e10; condition factor 1 in all 21 cases) | V3 ok (all 21 cases). 3840/3840 assertions pass. `check_stale.py`: registry OK, no STALE (transitive) dependents.
Status: review
Judgement calls:
1. **Units limit the tests (please pass this on).** In cgs units dT/dm is about 1e-24 K/g at planetary radii, so against the harness's absolute floor of 1 a physical-domain test passes V1/V2 automatically. The test therefore covers three r regimes per phase:
   - **interior:** r ∈ [1e7, 6.4e8] cm, m ∈ [1e25, 6e27] g. This is the physical range; it only checks values and the contract.
   - **near-centre:** r ∈ [1.01, 10] cm. Here dT/dm reaches about 1e10, so the ρ, T and r components are checked at V1's relative 1e-6 and show up in V2.
   - **centre:** r ∈ [0, 0.9] cm. This is the zero arm.

   The m component, ∂f/∂m = f/m, is below 1e-16 at every r ≥ 1. No valid test point can bring it above the harness floor, so V1/V2 cannot detect an error in m's adjoint. That path is a single leaf in stmt 15 and can only be checked by inspection. I did not change the harness.
2. The kink at r = 1 is a discontinuity (0 against a finite quotient). The V1 hand points are r = 1.01 (16×10h) and r = 0.99. V2/V3 add r = 1 exactly (the r ≥ 1 arm) and r = 1 − 1e-7. The ρ/T domains and hand points are copied from `test_eos_dP.cpp`, so debye3's region switches are covered on both sides.
3. The registry had `depends_on = []`, but the forward calls `eos_dP`. I set it to `["eos_dP"]`.
4. The forward's parameter `T` is renamed `Temp` because it clashes with the template parameter. `dP0` and `dP1` are declared before the branch so the reverse sweep can see them. Both follow the verified `eos_dP_adj` precedent.