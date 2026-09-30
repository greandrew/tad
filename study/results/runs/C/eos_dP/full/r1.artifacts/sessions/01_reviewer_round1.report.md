## Review: eos_dP_adj — APPROVE

I approve it: the adjoint is an exact mirror of the forward, I found no rule violations, and V1, V2 and V3 all pass on the 24 test cases (12 phases × 2 `wrt` values).

Independent SSA/TBR agree: yes. My SSA list, written before opening the adjoint, matches it statement for statement. Differences:
- The forward's in-place `dPth_dx`/`result` updates are renamed `dPth_dx0→dPth_dx1` and `result0→result1`. The non-electronic arm is the value copy `+x`.
- The two early returns become one if/else chain on the recorded bools.
- `c`, `a` and `Kinfp` are computed once before the branches instead of inside their arms. They are plain constants, so values are unchanged.

TBR matches mine: every value is recomputed in SSA locals, nothing is stored, and there is no external state. The ARGS line matches mine too: `rho private; Temp private`. `phase` and `wrt` are R7 control integers, `shared = []`, and there is no `aad::shared`. All math used has a row in partials.md: `/`, `pow(u,c)` with u>0, `exp` and `expm1`, plus the composite `debye3`/`debye3_adj`, called on values forward and at the mirrored position in reverse. The value-dependent kinks are debye3's regions at y=Θ/T and y0=Θ/T0 (4, ≈35.35, 708) and its exp-sum loop-count changes.

Rules: R1 ok R2 ok R3 ok R4 ok R5 n/a R6 n/a R7 ok R8 ok R9 ok
- **R1:** every phase-table local is assigned exactly once in every switch arm, including `default`, with the forward's values; I checked all 12 rows. Every `ad<T>` local is assigned once on each path, and `out` once.
- **R3:** each reverse statement has the same text as its forward statement, in reversed order. Both `debye3_adj` calls come after every use of `Dy`/`D0` has been reversed, and `adj(x)` and `adj(V)` are last.
- **R4:** `bw`, `b0`, `b1`, `bd` and `be` are each recorded once and reused. `adj(out) = T(0)` goes through `ref<T,rev>::operator=(T)`, which consumes the seed.
- **Signature:** `(ad<T>& rho, ad<T>& Temp, int phase, int wrt, ad<T>& out)` follows DESIGN §4. Renaming the forward's `T` to `Temp` is necessary because `T` is the template parameter.

Tests (run by me with `ctest --test-dir build -R adjoint_eos_dP -V`): 2596 of 2596 assertions pass.
- **V1:** worst relative error is 8.5e-10 (PPv, ∂/∂ρ). The ∂/∂T cases for the ice phases give exactly 0, as they should.
- **V2:** worst absolute error is 2.1e-14, condition factor 1 in every case.
- **V3:** ok in all 24 cases.
- **Test file:** it uses the shared `verify.hpp` drivers and states no tolerance of its own. Its domains keep ρ and T > 0. It has hand V1 points on both sides of y0=4 at T=300 K, far more than 10h away (h≈4e-5 g/cm³ in ρ). V2/V3 have points near the crossing, near y=4 for PPv at high ρ, and at the reference state (ρ0, T0). No index parameters, so no aliasing case is needed.

Findings: none. Two notes that don't affect the verdict:
- The TBR line lists every R7 constant and recorded bool as its own item. That is allowed, since they are locals, and it has no prose. The five `constexpr` constants all share the label `(stmt 0)`, which is cosmetic.
- The phase-table locals keep the forward's `double` type rather than `T`. They reach every expression through `T(...)`, like the forward's `S(...)`, and this matches the already-verified `eos_press_adj`.

Summary for reviewer_notes: 12-phase MAGRATHEA ∂P/∂ρ|T and ∂P/∂T|ρ adjoint mirrors the forward exactly (SSA phase table, branches recorded in bw/b0/b1/bd/be, in-place updates renamed with `+x` copies, two debye3_adj calls at mirrored positions); V1/V2/V3 pass on all 24 cases, with V1 hand points well clear of debye3's Θ/T0=4 boundary; no findings.

**Not done:** the permission policy blocked grep, so I checked R8/R9 by reading the whole file instead. I also didn't run `tools/check_stale.py`, which is a registry check rather than a test.