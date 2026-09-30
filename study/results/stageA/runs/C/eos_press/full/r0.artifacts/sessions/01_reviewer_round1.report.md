## Review: eos_press_adj — APPROVE

I found no rule violations and my V1, V2 and V3 runs all pass. There is one format finding in the TBR line. Two of my own checks were blocked: a Python script to compute the kink distances, and a combined `cat`/`grep` of the test file. The kink check below was done by hand instead.

**Independent SSA/TBR agree: yes.** Before opening the adjoint I derived this from the forward function alone:
- **SSA order:** V → eta → Pcold (3 arms by `eqn`) → x → xb → gamma → Theta → r=Θ/T → D=debye3(r.v) → Eth → r0=Θ/T(T0) → D0=debye3(r0.v) → Eth0 → Pth (2 arms by `electronic`) → out.
- **Liveness:** every value is a single-assignment local that stays live. Nothing needs to be stored or snapshotted, and there is no external state.
- **Arguments:** rho private, T private (renamed `Temp`, which is correct because `T` is the template parameter), phase is a plain control `int`, and nothing is shared.
- **Math functions:** pow with a constant exponent, exp, log and `/` all have rows in partials.md, and none of those rows has a kink or domain note. The composite `debye3` brings its own region boundaries, mainly at Θ/T = 4 and Θ/T0 = 4.

The adjoint matches all of this.

**Rules:** R1 ok, R2 ok, R3 ok, R4 ok, R5 n/a, R6 n/a, R7 ok, R8 ok, R9 ok.
- **R1:** each phase-table constant is assigned exactly once in every switch arm, including `default`. I checked every value against the forward function and they match.
- **R3:** each reverse statement has the same text as its forward statement, in exact reverse order. The two `debye3_adj` calls sit at the mirrored positions.
- **R4:** the branch choices are recorded once in `b0`, `b1`, `b2`.
- **R7:** moving `Kinfp` ahead of the branches is fine; it is a plain constant with the same value.
- **R8:** there are no bare `ad<T>` values on any right-hand side.
- **R9:** there are no device primitives, and the registry's `shared` list is empty, as it should be.
- **Signature (DESIGN §4):** `(ad<T>& rho, ad<T>& Temp, int phase, ad<T>& out)` is correct.

**Tests:** the test includes `verify.hpp` and sets no tolerance of its own. I couldn't confirm the harness file is unmodified by hash, because my Bash use is limited to building and running tests. Each phase has its own domain, all with ρ > 0 and T ≥ 300.
- **Kink margins (hand-checked):** debye3's r0 = 4 crossings fall at ρ ≈ 4.36 (Fo), 4.69 (Wds), 4.57 (Rwd), 4.54 (Brg) and 5.28 (PPv). For Fe hcp (Θ ≈ 1226 at ρ = 23, 1137 at ρ = 21), r0 = 4 falls between those two points, at least about 0.6 g/cm³ from both. Every V1 point is at least 0.14 g/cm³ from a crossing, well beyond 10h (at most 2.1e-3).
- **Other debye3 regions:** the series region and the region above 35.35 are never reached. Changes in the exp-sum term count shift the value by about e⁻⁷⁰⁸, which is below what V1 can resolve.
- **Aliasing:** n/a, because no index is a parameter.

My results from `ctest -R adjoint_eos_press$ -V`:
- **V1:** max relative error 1.05e-9 (PPv); all 7 phases pass, 83 points.
- **V2:** max absolute error 1.14e-13; condition factor 1 for every phase.
- **V3:** ok for all 7 phases.

**Findings:**
1. `src/adjoint/eos_press_adj.hpp:18`, TBR format finding. It does not cause a rejection, but it is not harmless either:
   - The last item, "no external state, no snapshot", is prose rather than a local or external state.
   - The first item lumps 16 plain constants into one comma-separated item, when the format calls for one `;`-separated item per local.
   - **Fix:** remove the trailing prose item and either split or drop the constant list. The constants are plain values that nothing needs recorded, so a line like `// TBR: b0, b1, b2 recorded (R4); V (stmt 1) live; …; Pth (stmt 14) live` would do.

**Summary for reviewer_notes:** Seven-phase MAGRATHEA P(ρ,T) adjoint is an exact mirror (phase-table constants in single-assignment form, branches recorded in b0–b2, two debye3_adj calls at mirrored positions). V1/V2/V3 pass on all 7 phases, with V1 points at least 0.14 g/cm³ from debye3's Θ/T=4 region boundary. One TBR format finding: a prose item and lumped constants on the TBR line.