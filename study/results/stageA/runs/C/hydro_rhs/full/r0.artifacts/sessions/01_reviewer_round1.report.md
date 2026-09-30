## Review: hydro_rhs_adj — APPROVE

**Independent SSA/TBR agree:** yes, with no differences that matter.
- **SSA:** `rho` comes from the `eos_density` composite call, and the branch is recorded once as `b1 = (dir > 0)`.
  - In the `dir > 0` arm, `eos_dTdm`'s result goes straight into the output slot `dydx[2]`. This is equivalent to the canonical `ad<T> u = g(…)` form, because `eos_dTdm_adj` consumes the slot's seed through `adj(out)`.
  - In the other arm, `Mtot − x` is held in the local `mx` and `eos_dTdm`'s result in the local `dT`, which is negated into `dydx[2]`. Both are declared ahead of the branch, so the mirrored reverse arms can see them. The default constructor zeros `.a`.
  - `out = +rho` comes last.
- **TBR:** `rho`, `mx` and `dT` are live and `b1` is recorded. Nothing needs storing or a snapshot. The TBR line also lists the `constexpr` constants `pi` and `G`. They are locals, so the format allows this, and the verified `eos_dTdm_adj` does the same.
- **ARGS:** x, y, Mtot, rho_guess and dydx are all private, listed in signature order, and `out` is not listed.
- **Math:** `pow(u, c)` has its row in partials.md, and `c = 4` makes it safe for r > 0. The composite calls bring in the callees' switches: rho_guess ≷ 0.5, below_P0, the recorded Newton count, and `eos_dTdm`'s r < 1.

**Rules:** R1 ok · R2 ok · R3 ok · R4 ok · R5 n/a · R6 n/a · R7 ok · R8 ok · R9 ok
- **Structure:** the body is exactly the TBR block, the forward sweep and the reverse sweep.
- **Mirror (R3):** the reverse sweep runs `adj(out)`, then the arms in reverse order with identical expression text, then `eos_density_adj` last. That matches the reversed forward order, and `eos_dTdm_adj` sits at its mirrored position in both arms.
- **Recorded bool (R4):** `b1` is reused in the reverse sweep, not re-evaluated.
- **R8/R9 greps:** the grep for bare `ad<T>` on a right-hand side found nothing, and there are no `atomic`, `__shfl`, `__sync` or `#if` tokens.
- **Shared arguments:** the registry `shared` list is empty and nothing is wrapped in `aad::shared`.
- **Signature (§4):** differentiated arguments first, then `dir` and `phase` in place, then `dydx` as three output slots, then the trailing return output `out`.

**Tests:** I ran `ctest -R adjoint_hydro_rhs -V`; it passed 11519/11519 assertions.
- **V1:** max relative error across the 17 cases ranged from 3.6e-9 to 2.5e-8. The cases are 7 phases × both `dir` arms, the below_P0 case in both arms, and the centre case (`dir = +1` only).
- **V2:** passed on every case. The absolute errors look large (up to 8e31) only because the test rescales outputs by exact powers of two (up to 2^186) so the checks aren't vacuous. Condition factors ran from 1 to 1492, the largest on Fo.
- **V3:** ok on all 17 cases.
- **Test file:** it includes `verify.hpp` and states no tolerance of its own. I couldn't run `git status`, but `verify.hpp`'s timestamp (10:32) is older than this derivation run (15:43 onwards), so it looks unmodified.
- **Domains and hand points:**
  - P, T and rho_guess follow `eos_density`'s domains per phase; geometry keeps `Mtot − x ≥ 1e27`.
  - rho_guess points sit on both sides of 0.5, and 0.5 exactly is in the V2/V3 points.
  - below_P0 has its own case whose V1 points are about 1e5 µbar from P0 (h ≈ 5.5), with P = P0 exactly used only in V2/V3.
  - For the r = 1 switch, the V1 point is r = 0.5, and V2/V3 add r = 1 − 1e-7 and r = 1.
- **Aliasing case:** not needed, since no indices are parameters.

**Findings:** none.

**Summary for reviewer_notes:** Exact mirror of hydro_rhs: dir branch recorded in b1, eos_density_adj/eos_dTdm_adj at mirrored positions (the dir>0 arm's dT/dm result goes straight into output slot dydx[2]), Mtot−x as SSA local mx; V1/V2/V3 pass on 7 phases × both dir arms plus below_P0 and an r≈1 centre case, outputs rescaled by exact powers of two; no format findings.