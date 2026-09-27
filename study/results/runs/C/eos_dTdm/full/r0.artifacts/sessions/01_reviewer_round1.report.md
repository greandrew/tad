## Review: eos_dTdm_adj — APPROVE

**Independent SSA/TBR agree:** yes. I wrote this before opening the adjoint:
- **SSA:** phase table (plain `double` R7 constants, one assignment per switch arm) → `V = T(mmol)/rho` → `gamma = T(gammainf) + T(gamma0-gammainf)*pow(V/T(V0), T(beta))` → `dTdV = -gamma*Temp/V` → `b0 = (r.v < T(1))` recorded → if `b0`: `out = T(0)`; else `dP0 = eos_dP(rho.v, Temp.v, phase, 0)`, `dP1 = eos_dP(…, 1)`, `out = …`.
- **TBR:** `V`, `gamma`, `dTdV`, `dP0`, `dP1` are live SSA locals, and `b0` is recorded. Nothing is stored or snapshotted, and there is no external state.
- **Arguments:** `m`, `r`, `rho` and `Temp` are private; `phase` is an R7 constant; nothing is shared or uniform.
- **Math:** only `pow(u, c)` (on `V/V0 > 0` and on `r ≥ 1`, so no domain issue), plus the composite call `eos_dP`, which brings in `debye3`'s y/y0 = 4 region switch.
- **Kinks:** the source-level `r < 1` branch, and the inherited `debye3` switch.

**Rules:** R1 ok, R2 ok, R3 ok, R4 ok, R5 n/a, R6 n/a, R7 ok, R8 ok, R9 ok (the registry's `shared` list is empty and nothing is wrapped).
- **R1:** `dP0`/`dP1` are declared before the branch and assigned once, in the `r ≥ 1` arm. They are neither assigned nor read on the `b0` path, the same pattern as "elements past n" in the bounded-loop form, and it is needed so the mirrored branch can see them.
- **R3:** the forward statements at `eos_dTdm_adj.hpp:38–40` and `:49` have the same text as the reverse statements at `:59–61` and `:55`, in reversed order. The reverse sweep reuses the same `b0`, and `eos_dP_adj(rho, Temp, phase, 1, dP1)` and then `(…, 0, dP0)` sit at the mirrored positions with the callee's argument order.
- **R8/R9:** a grep for `= x;` / `= x[` found only the plain-`double` phase table, and there are no atomic, warp-intrinsic or `#if` tokens.
- **Signature:** `(m, r, rho, Temp, phase, out)` follows DESIGN.md §4. `T` is renamed `Temp` only because `T` is the template parameter.
- **TBR/ARGS format:** exactly two lines, and the TBR line lists only locals. The ARGS line lists the four inputs in order, leaving out `phase` (never accumulated) and the return value `out`. It matches the approved `eos_dP_adj` precedent.

**Tests** (a full rebuild with `-Werror` gave no warnings; `ctest -R adjoint_eos_dTdm -V`): 3/3 test cases and 4928/4928 assertions pass.
- **V1:** max rel err ≤ 6.5e-8 on the `r ≥ 1` cases (worst: PPv hot) and 0 on the `r < 1` cases, across all 7 phases × 2 point sets.
- **V2:** passes on every case, with condition factor 1. The absolute errors look large (up to about 7e24) only because the output is rescaled by 2^186; the check is relative to that scale.
- **V3:** ok on all 28 cases.
- **Registry:** `check_stale.py` reports the registry OK.
- **Test file:**
  - It includes `verify.hpp` and states no tolerance of its own. `verify.hpp`'s timestamp is older than the writer's files; I couldn't compare it against another study tree because that command was blocked for lack of approval.
  - Scaling the output by exactly 2^186 is a legitimate change of units, not a tolerance: without it every check would sit under the harness's floor of 1 and pass trivially.
  - The domains respect ρ > 0, T > 0 and r ≥ 0.
  - Both arms of `r < 1` get V1 points at least 10h from r = 1 (r = 0.5 with h ≈ 5.5e-6, and r ≥ 2e8). V2/V3 also run at r = 0, 1 − 1e-7 and exactly 1.
  - The (ρ, T) points from `eos_dP` cover both sides of `debye3`'s boundary.
  - No aliasing case is needed because there are no index parameters.

**Findings:** none. One non-blocking note: the "centre" cases' V2/V3 hand points at r = 1.0 and 1 − 1e-7 (`test_eos_dTdm.cpp:43`) lie outside that spec's declared r domain [0, 0.9]. Only V1 uses the domain (for its step size h), so this is harmless. Declaring r in [0, 1] would make it consistent, at the cost of a slightly larger h at r = 0.5.

**Summary for reviewer_notes:** Adjoint of dT/dm along the adiabat is an exact mirror (phase table in R7 SSA form, r<1 branch recorded in b0, dP0/dP1 composite eos_dP calls hoisted and mirrored by eos_dP_adj). V1/V2/V3 pass on all 7 phases × 2 point sets on both sides of r=1 and debye3's y=4, with the output rescaled exactly by 2^186. No format findings.