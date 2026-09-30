## Review: eos_press_adj — APPROVE

The adjoint of `eos_press` is correct and follows every rule: I found no rule violations and no format problems, and all three verification tests pass on all 12 phases. I did my own SSA/TBR analysis from the forward function before opening the adjoint, and it matches the adjoint.

**Independent SSA/TBR agree: yes.**
- **SSA chain:** V, eta, then Pcold (three arms: BM3 / Vinet / Keane). After that either the early return (`!debye`) or x, xb, gamma, Theta, y=Theta/T → debye3, Eth, y0=Theta/T0 → debye3, Eth0, Pth (with or without the electronic term), out.
- **TBR:** every differentiated local is a live SSA value. There are no loops and no external state, so nothing needs to be stored or snapshotted.
- **Arguments:** rho and T are private. phase is an R7 control integer. The registry `shared` list is empty.
- **Math used:** `pow(u, c)` (constant exponents only), `exp`, `log` and the arithmetic operators, plus the composite `debye3`. None of these has a kink note in partials.md. The only value-dependent switches come from debye3's regions at y = 4 and y0 = 4.
- **Minor differences, all legitimate:**
  - The forward's parameter `T` is renamed `Temp`, because `T` is the adjoint's template parameter.
  - The Keane-only constant `Kinfp` is moved ahead of the branch chain. It is a plain R7 double, so this is harmless.
  - The phase table is rewritten so each `switch` arm, default included, assigns every table local exactly once (R1). I checked all 12 arms and the default value by value against the forward; they match.

**Rules:** R1 ok R2 ok R3 ok R4 ok R5 n/a R6 n/a R7 ok R8 ok R9 ok
- **R3:** the reverse sweep repeats each forward expression verbatim (lines 139–170 against 92–135), in reverse order. Both `debye3` calls are mirrored as `debye3_adj(y0, D0)` and `debye3_adj(y, Dy)` at the right positions. `debye3_adj`'s signature is `(ad<T>& x, ad<T>& out)`.
- **R4:** the four branch decisions are recorded once in `b0`–`b3`. They come from phase-table integers and bools, so no `.v` is involved, and they are never re-evaluated.
- **R8:** grepping for `= name;` and `= name[` only finds plain `double`/`int`/`bool` table assignments and `const bool b3 = electronic;`. The early return is written `out = +Pcold;`.
- **R9:** no `atomic`, `__shfl`, `__sync` or `#if` tokens, and no use of `aad::shared` (correct, since nothing is shared).
- **Signature:** `(ad<T>& rho, ad<T>& Temp, int phase, ad<T>& out)` matches DESIGN §4.
- **TBR/ARGS lines:** exactly two lines. The TBR line lists locals only, with no inputs. The ARGS line is `rho private; Temp private`, without phase or out. Listing R7 constants on the TBR line isn't required, but it is allowed.

**Tests** (built and run by me with `ctest -R adjoint_eos_press -V`: 3/3 test cases and 1348/1348 assertions passed):
- **V1:** max relative error 2.4e-11 to 1.05e-9 across the 12 phases (PPv is the largest).
- **V2:** max absolute error 2.7e-15 to 1.1e-13, condition factor 1 everywhere.
- **V3:** ok on all 12 phases.
- **Test file:** it includes `verify.hpp` and sets no tolerance of its own. The domains keep rho > 0 and T > 0.
- **Branch coverage:** every branch path is tested (BM3, Vinet and Keane; with and without Debye; with and without the electronic term). No aliasing case is needed because there are no index parameters.
- **Distance from the y0 = 4 crossing:** I worked out where y0 = 4 falls for each phase: rho ≈ 22.39 (Fe hcp), 4.36 (Fo), 4.69 (Wds), 4.57 (Rwd), 4.54 (Brg), 5.28 (PPv). Fe liquid never reaches it. Every V1 hand point is at least 0.14 g/cm³ away, far more than 10h (≤ 2.1e-3). The V2/V3 lists put a point right at each crossing on purpose.

**Findings:** none.

**Blocked commands:** two actions were denied because they needed approval, which isn't available here, and I didn't retry them:
- **Compound commands** that read files after `cd`. I redid these as separate reads with absolute paths.
- **Listing `/tmp/aad-study`,** which I wanted so I could compare `verify.hpp` with a sibling run's copy. As a result I could not confirm byte-for-byte that `verify.hpp` is unmodified. The test does include it and sets no tolerances of its own.

**Summary for reviewer_notes:** 12-phase MAGRATHEA P(ρ,T) adjoint is an exact mirror (phase table in single-assignment R7 form incl. default, eqn/!debye/electronic recorded in b0–b3, early return as out=+Pcold, two debye3 calls on SSA locals y, y0 mirrored by debye3_adj); V1/V2/V3 pass on all 12 phases, with V1 points ≥0.14 g/cm³ (≫10h) from each phase's y0=4 crossing. No format findings.