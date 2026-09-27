## Review: eos_press_adj — APPROVE

This is a re-review. The earlier R1 finding (phase constants initialised and then reassigned in the switch) is fixed: each constant is now declared without a value and assigned exactly once in every case, including `default`, with the same values as the forward.

**Independent SSA/TBR agree: yes.** My order from the forward alone was `V, eta, Pcold` (three arms on `eqn`), then `x, xb, gamma, Theta, z=Theta/T, D=debye3(z.v), Eth, z0=Theta/T0, D0=debye3(z0.v), Eth0, Pth` (two arms on `electronic`), then `out`. All 15 are SSA locals and live. Nothing needs storing or snapshotting, and the only recorded bools are the ones for `eqn` and `electronic`. Arguments: `rho` and `T` private, `phase` an R7 int, and `out` is the seeded return. Math functions: `pow(u,c)`, `exp` and `log` (arguments stay > 0 because rho > 0) and the composite `debye3`. The adjoint matches all of this: `b1`/`b2`/`b3` and `D`/`D0` via `debye3_adj`.

**Rules:** R1 ok · R2 ok · R3 ok · R4 ok · R5 n/a · R6 n/a · R7 ok · R8 ok · R9 ok
- **R3:** the reverse sweep is the forward reversed exactly. I compared all 15 statements' text one by one, including all three `Pcold` arms, both `Pth` arms, and `debye3<T>(z.v)` ↔ `debye3_adj(z, D)` in the mirrored position.
- **R7:** the phase constants stay plain `double`/`int`/`bool` as in the forward.
- **Signature:** `(ad& rho, ad& Temp, int phase, ad& out)` follows DESIGN.md §4. Renaming `T` to `Temp` is needed because `T` is the scalar template parameter.
- **Registry:** `check_stale.py` reports "registry OK"; eos_press is not stale.

**Tests (all run by me, all pass):**
- **V1:** max relative error 4.1e-11 to 1.4e-10 across the 7 phases, 11 points each (3 chosen by hand plus 8 seeded random).
- **V2:** at most 2.1e-14 absolute, within the 1e-12·scale bound.
- **V3:** ok for all 7 phases.
- The `debye3` dependency test also passes: V1 at most 5.9e-8, V2 at most 4.5e-16, V3 ok.
- **Test file:** it includes `verify.hpp` and sets no tolerance of its own. Each of the 7 phases has its own case, which covers every cold-curve arm (BM3, Vinet, Keane) and the electronic term.
- **debye3 switch at 4:** I computed the hand points' `z0 = Theta/T0` myself. They fall on both sides of 4, and the closest is Rwd at rho = 4.5 (z0 ≈ 3.947, about 150·h away). The exact switch point (phase 0, T = 80.5, z = 4) is used only in V2/V3.
- **Other checks:** the upper `debye3` switch at 35.35 is unreachable in the declared domains. No argument is an index, so no aliasing case is needed.

**Findings:**
1. `src/adjoint/eos_press_adj.hpp:19` — TBR-line format finding (does not by itself reject). Several names are grouped into single items: `R, mFe, mSi, mMg, mO …`, `eqn, n, electronic, V0, … T0 …`, and `b1, b2 …`. There is also prose inside items ("R7 constexpr constants", "assigned once in every switch case (R1)"). **Fix:** one `;`-separated item per local, e.g. `eqn R7 constant; n R7 constant; …; b1 recorded (R4); b2 recorded (R4)`, with the explanation kept in the file-header comment.
2. Not a finding: I could not hash `tests/adjoint/verify.hpp` because that command was blocked by permissions. Reading it, it looks intact: tolerances are hard-coded in `aad::verify::tol` and `k_random_points = 8` is fixed.

**Summary for reviewer_notes:** Re-review: R1 fixed (phase constants assigned once per case incl. default); independent SSA/TBR agree, exact mirror incl. composite debye3_adj and recorded b1/b2/b3; V1 ≤1.4e-10, V2 ≤2.1e-14, V3 ok on all 7 phases with z0 on both sides of debye3's switch at 4; one TBR format finding (grouped items and prose at adj.hpp:19).