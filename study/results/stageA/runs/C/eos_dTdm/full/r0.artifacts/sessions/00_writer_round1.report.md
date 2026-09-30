## eos_dTdm_adj
Files: /tmp/aad-study/C-eos_dTdm-full-r0/src/adjoint/eos_dTdm_adj.hpp (new), /tmp/aad-study/C-eos_dTdm-full-r0/tests/adjoint/test_eos_dTdm.cpp (new), /tmp/aad-study/C-eos_dTdm-full-r0/adjoints.toml (entry `eos_dTdm`: `depends_on = ["eos_dP"]`, `status = "review"`, hash recorded with `--update`)
SSA: 1 pi · 2 G · 3 mFe · 4 mSi · 5 mMg · 6 mO (R7 constexpr) · 7 switch(phase) → mmol, V0, gamma0, beta, gammainf (R7 double; every arm assigns all five, default NAN) · 8 V = T(mmol)/rho · 9 gamma = T(gammainf) + T(gamma0 − gammainf)·pow(V/T(V0), T(beta)) · 10 dTdV = −gamma·Temp/V · 11 b0 = (r.v < T(1)) · 12 [b0] out = T(0) · 13 [!b0] dP0 = eos_dP(rho.v, Temp.v, phase, 0) · 14 [!b0] dP1 = eos_dP(rho.v, Temp.v, phase, 1) · 15 [!b0] out = T(1E-10)·dTdV·T(G)·m/(T(4·pi)·pow(r, T(4))) / (rho/V·dP0 − dTdV·dP1). Reverse: the b0 branch mirrored (`adj(out) = T(0)` | `adj(out) = …; eos_dP_adj(…, 1, dP1); eos_dP_adj(…, 0, dP0);`), then `adj(dTdV)`, `adj(gamma)`, `adj(V)`.
TBR: no loops and no external state. All locals (V, gamma, dTdV, dP0, dP1) are single-assignment and live. The R7 constants are listed one per item. b0 is recorded once (R4). dP0 and dP1 are declared ahead of the branch so both sweeps see them.
Args: m: private, r: private, rho: private, Temp: private (phase is an R7 control int; out is not listed)
Depends on: eos_dP
Tests: V1 max rel err 6.51e-08 (PPv hot outer; others 1.1e-09 to 1.8e-08; centre cases 0) | V2 max abs err 7.25e+24 on scales of at least ~1e36, condition factor 1 in all 28 cases, so every point is within 1e-12 relative | V3 ok (all 28 cases; 4928/4928 assertions passed)
Status: review
Judgement calls:
1. **Output rescaled in the test, and the harness has a gap.** dT/dm in cgs is about 1e-25 K/g, with gradients of 1e-52 to 1e-26. `verify.hpp` floors every scale at 1 (V1 `max(1, |fd|, |f|/D_i)`, V2 `max(1, …)`, V3 `max(1, …)`). So for this function V1, V2 and V3 all collapse to absolute bounds that a zero adjoint would pass. A first run passed with "V1 max rel err 1e-29" and proved nothing.
   - Without touching the harness or its tolerances, the test's wrapper lambdas report y' = K·f with K = 2^186, a power of two so the rescaling is exact.
   - The adjoint wrapper does `y.a *= K;` before the call and `y.v *= K;` after it.
   - I narrowed the outer domains to m ∈ [1e27, 3e27] g and r ∈ [2e8, 4e8] cm so that |K·f|/D_i ≥ 1 for every argument. That turns V1 back into the harness's relative, unit-invariant check on every component.
   - The inputs are not rescaled. The quoted numbers are from this version.
   - I tried to confirm the vacuity with a mutated copy of the adjoint built outside the repo; the permission system denied that command, so the argument rests on reading `verify.hpp`.
   - For the DESIGN owners: the harness's `max(1, …)` floor makes any function with very small outputs untestable as written. This probably affects other cgs Tier C functions too.
2. **eos_dP calls hoisted.** The forward calls `eos_dP` twice inside its return expression. They are hoisted into the SSA locals dP0 (wrt 0) and dP1 (wrt 1), in textual order, inside the r ≥ 1 arm. `eos_dP_adj` is called at the mirrored position.
3. **Registry dependency added.** The pending registry entry had `depends_on = []`. I set it to `["eos_dP"]` because the forward calls that registered function.
4. **Naming and test layout.**
   - The forward's parameter `T` is renamed `Temp`, since `T` is the scalar template parameter (same as `eos_dP_adj`).
   - The r < 1 arm and the kink are covered by separate "centre" cases (r ∈ [0, 0.9]), with V1 at r = 0.5. V2/V3 add r = 0, r = 1 − 1e-7 and r = 1 exactly.
   - rho and T domains and points come from test_eos_dP.cpp.

Registry: `check_stale.py` reports "registry OK". No STALE or STALE (transitive) entries; the listed PENDING dependents (eos_density, hydro_rhs, …) are informational only. Nothing committed.