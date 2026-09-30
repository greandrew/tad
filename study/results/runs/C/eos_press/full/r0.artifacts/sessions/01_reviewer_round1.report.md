## Review: eos_press_adj — APPROVE

**Do my own SSA/TBR conclusions agree with the adjoint? Yes.** I wrote mine from the forward function alone before opening the adjoint:
- **SSA:** the phase table is R7 constants (plain `double`/`int`/`bool`, one value per `switch` path). The steps are `V = mmol/rho`, `eta = V0/V`, then `Pcold` in one of three arms (BM3, Vinet or Keane, picked by `eqn`). The ice phases (`!debye`) return early with `out = +Pcold`. Otherwise the steps are `x`, `xb = pow(x,β)`, `gamma`, `Theta`, `y = Theta/Temp`, `Dy = debye3(y.v)`, `Eth`, `y0 = Theta/T(T0)`, `D0 = debye3(y0.v)`, `Eth0`, then `Pth` in one of two arms (`electronic`), then `out = Pcold + Pth`.
- **TBR:** every intermediate is a single-assignment local and stays live. Nothing needs storing or snapshotting, and there is no external state.
- **Arguments:** `rho` and `T` are private (`T` is renamed `Temp` because it would clash with the template parameter). `phase` is an R7 `int`. No argument is uniform or shared, which matches the registry's `shared = []`.
- **Math functions used:** `pow(u, c)`, `exp` and `log` (all in `partials.md`, no kink notes) plus the composite `debye3`. The only value-dependent switches come from `debye3`: its region boundary at 4 for both `y` and `y0`, and its loop-count flips in the exp-sum region. The region boundaries at `x_series` and 35.35 cannot be reached here (Θ < 10⁴ K, T ≥ 300 K).

**Rules:** R1 ok · R2 ok · R3 ok · R4 ok · R5 n/a · R6 n/a · R7 ok · R8 ok · R9 ok (n/a for `shared`)
- **Body:** the TBR block, the two sweep markers and the statements, nothing else.
- **R1:** each `switch` arm, including `default`, assigns every table local exactly once. I checked all 12 phases and the default against the forward's cases and initialisers, and they match. `Kinfp` is moved up to the top as a plain `double` constant, which is legitimate.
- **R3:** the reverse sweep is an exact mirror. Every `adj()` line has the same expression text as its forward line. The order is correct: `Eth0` → `debye3_adj(y0,D0)` → `y0` → `Eth` → `debye3_adj(y,Dy)` → `y` → `Theta` → `gamma` → `xb` → `x`, then the `Pcold` arm, `eta`, `V`. The `b2` block is mirrored before the `b0`/`b1` block.
- **R4:** the branches are recorded once in `b0`–`b3`, which come from the R7 table, and are never re-evaluated.
- **R8:** the only value copy is `out = +Pcold`. `Dy` and `D0` are assigned plain `T` values from `debye3(·.v)`.
- **R9:** no atomic, warp-intrinsic or `#if` tokens.
- **Signature:** `(ad<T>& rho, ad<T>& Temp, int phase, ad<T>& out)`, which follows DESIGN.md §4. The composite calls match `debye3_adj(ad<T>& x, ad<T>& out)`.
- **TBR/ARGS lines:** exactly two lines. TBR names locals only, with no inputs. `ARGS: rho private; Temp private` is in signature order and does not list `out`. This matches the format of the already-verified `eos_dP_adj`.

**Tests (I built and ran `adjoint_eos_press` myself):**
- **Setup:** the test includes `verify.hpp` and sets no tolerance of its own. The domains respect ρ > 0 and T > 0.
- **Kink coverage:** at T = 300 K, `y` equals `y0`. For phases 0 and 2–6 the hand-picked V1 points sit on both sides of the `y0 = 4` crossing: the nearest point is about 0.14 g/cm³ from it, while 10h in ρ is about 10⁻⁴. So both `debye3` regions are exercised for both calls. Phase 1 (Fe liquid) has no V1 points straddling 4, but its other points passed.
- **Aliasing:** not applicable, since there are no index parameters.
- **V1:** passes for all 12 phases; worst relative error 1.05e-9 (PPv).
- **V2:** passes for all 12; worst absolute error 1.14e-13, condition factor 1.
- **V3:** passes for all 12.
- **Overall:** doctest reports 3/3 test cases and 1348/1348 assertions passed.

**Findings:** none that affect the verdict. Two notes:
- **Not checked:** I could not confirm that `verify.hpp` is unmodified. There is no git history to diff against, and my one extra command (a Python calculation of the debye3 arguments at the V1 points) was denied, because Bash here is for building and running tests only. I did the margin check by hand instead, as above.
- **Harmless:** the adjoint file has an explanatory `//` header above the function. It is outside the function body, is the same as the `eos_dP_adj` header, and is not a Doxygen `///` block.

**Summary for reviewer_notes:** Twelve-phase P(ρ,T) adjoint is an exact mirror: phase table in single-assignment R7 form with `Kinfp` hoisted, `eqn`/`!debye`/`electronic` branches recorded in b0–b3, the early return as the b2 arm with `out = +Pcold`, and two `debye3_adj` calls at mirrored positions on SSA locals y and y0. V1/V2/V3 pass on all 12 phases; for phases 0 and 2–6 the V1 points are well beyond 10h on both sides of `debye3`'s y0 = 4 boundary. No format findings.