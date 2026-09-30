## Review: eos_press_adj — APPROVE

**Independent SSA/TBR agree: yes.** I worked these out from the forward function before opening the adjoint:
- **SSA order:** V, eta, Pcold (3 arms: BM3/Vinet/Keane), then a `!debye` branch. One arm is `out = +Pcold`. The other is x, xb, gamma, Theta, y=Theta/T, Dy=debye3(y.v), Eth, y0=Theta/T(T0), D0=debye3(y0.v), Eth0, Pth (electronic or not), `out = Pcold + Pth`.
- **TBR:** every local is written once and never overwritten, so each stays live. Nothing needs to be stored or snapshotted.
- **Arguments:** rho and Temp are private; phase is a control integer (R7); `out` is the seeded return value.
- **Math:** `/ * + - pow(u,c) exp log`, plus the composite call `debye3` (registry entry `verified`).
  - The partials.md rows for these have no kinks. Their domain conditions (positive base for `pow` and `log`) hold, because eta and x are positive whenever ρ > 0.
  - The only kinks that depend on the inputs sit inside debye3, at y = 4 and y0 = 4, plus changes in its exp-sum count. The other debye3 region boundaries (4.2e-8 and 35.35) can't be reached with T ≥ 300 K.

The writer's adjoint matches this. It keeps the forward's single `T` suffix split into y/Dy and y0/D0. `Kinfp` is a plain constant moved ahead of the branches, as in the approved `eos_dP_adj`. The phase table is written in single-assignment form: every switch arm, including `default`, assigns every value exactly as the forward does, including the default initialisers.

**Rules:** R1 ok · R2 ok · R3 ok · R4 ok · R5 n/a · R6 n/a · R7 ok · R8 ok · R9 ok
- **R3:** the reverse sweep is the exact reverse of the forward: out, Pth, Eth0, `debye3_adj(y0,D0)`, y0, Eth, `debye3_adj(y,Dy)`, y, Theta, gamma, xb, x, then Pcold's three arms, eta, V. Each statement uses the same expression text as its forward counterpart.
- **R4:** the four branch flags b0–b3 come from control integers and booleans, and the reverse sweep reuses them without re-evaluating.
- **R8:** there are no bare `ad<T>` copies; the early-return arm uses `out = +Pcold`.
- **R9:** nothing in the registry is `shared` and there are no device-primitive tokens.
- **Signature:** `(rho, Temp, phase, out)` follows DESIGN §4. Renaming `T` to `Temp` is needed because `T` is the template parameter, and matches `eos_dP_adj`.
- **ARGS line:** `rho private; Temp private`. It is correct: it names no output and no control integer.

**Tests (my runs):** all 12 phases pass.
- **V1:** passes. Largest relative error is 1.05e-9 (PPv); points per phase range from 10 to 12.
- **V2:** passes. Largest absolute error is 1.14e-13 (PPv); condition factor is 1 everywhere.
- **V3:** passes for all 12 phases.

On test coverage:
- Every eqn, debye and electronic path is covered, and each is decided by the phase alone.
- The hand-picked V1 points sit on both sides of debye3's y0 = 4 boundary (Fo 4.2/4.5, Wds 4.5/4.9, Rwd 4.3/4.9, Brg 4.3/4.8, PPv 5.0/5.6, Fe hcp 21/23). Each is at least ~0.1 g/cm³ from the boundary, far more than the required 10h (about 4e-4).
- The input domains keep ρ > 0 and T ≥ 300 K for the phases with thermal pressure.
- The test sets no tolerance of its own.
- No aliasing case is needed, because no argument is an index.
- `verify.hpp` is included and contains nothing specific to this function. I could not compare it byte-for-byte with a reference copy, because listing directories to find one was blocked (Bash is limited to builds and tests).

**Findings:**
1. **Format finding, minor, does not reject** (`src/adjoint/eos_press_adj.hpp:20`): some TBR items group several locals into one item, e.g. `R, mFe, mSi, mMg, mO (stmt 1) R7 constants` and the 16-name phase-table item. The format asks for one `;`-separated item per local. **Fix:** split them into one item per local (`R (stmt 1) R7 constant; mFe (stmt 1) R7 constant; …`), as `eos_dP_adj` does. No other TBR/ARGS deviations: exactly two lines, no inputs on the TBR line, and no output or `phase` on the ARGS line.

**Summary for reviewer_notes:** Twelve-phase P(ρ,T) adjoint is an exact reverse of the forward (phase table in single-assignment form, eqn/early-return/electronic recorded in b0–b3, `out = +Pcold` early arm, two debye3_adj calls in reverse order); V1/V2/V3 pass on all 12 phases, with V1 points ≫10h on both sides of debye3's y0=4; one minor TBR format finding (several locals grouped per item).