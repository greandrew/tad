## Review: eos_dP_adj — APPROVE

**Independent SSA/TBR agree:** yes. My SSA list from the forward alone matches the adjoint's forward sweep: V, x, xb, gamma, Theta, y, Dy, Dpy, then on the wrt==0 arm eta, the eqn arm locals, Eth, y0, D0, Eth0, dE, Dp0, dgamma_dx, dTheta_dx, ddE_dx, dPth_dx0→dPth_dx1, result1; on the wrt==1 arm result0→result1. There are no loops or external state, so nothing needs storing or snapshotting. The two debye3 composite calls sit at mirrored positions (lines 82↔185, 119↔160). ARGS: rho private and Temp private; phase and wrt are ints, shared is empty, and the return output is correctly left off.

The only differences from how I would write it are harmless:
- The forward's `T` parameter is renamed `Temp`, which is needed because `T` is the template scalar.
- The plain constants c, a and Kinfp are computed ahead of the branches instead of inside their arms. They are plain doubles assigned once on every path, so no adjoint value changes.

I checked every phase-table value in all 7 cases plus default against the forward, including the initial values the forward leaves unchanged (e0/g = NaN, T0 = 300, n, eqn, electronic). All match.

**Rules:** R1 ok, R2 ok, R3 ok, R4 ok, R5 n/a, R6 n/a, R7 ok, R8 ok, R9 ok
- **R3:** I compared all 30 reverse statements against the forward by hand. Each has the same expression text, they run in exactly reversed order, and each arm is mirrored as a block using the same recorded b0–b3. The python script I wanted for this check was blocked by the permission system.
- **R4:** b0–b3 come from `wrt`, `eqn` and `electronic` (int/R7 values) and are recorded once, never re-evaluated.
- **R8:** the only line matching the pattern is `const bool b3 = electronic;`, which is a bool, not an `ad<T>`.
- **R9:** no atomic, `__shfl`, `__sync`, `#if` or `aad::shared` tokens; shared is `[]`.

**Tests:** I ran them myself (`ctest -R adjoint_eos_dP`, Release build): 3 test cases and 1596 assertions, all passed.
- **Coverage:** 14 cases, covering all 7 phases × both wrt values. That hits every eqn arm (BM3: phases 2–4; Vinet: 0, 1, 5; Keane: 6) and both electronic arms.
- **V1:** worst relative error 8.5e-10 (PPv drho). The dT cases are at about 1e-14 to 1e-12.
- **V2:** worst absolute error 2.1e-14, condition factor 1 throughout.
- **V3:** passes for all 14 cases.
- **Test setup:** the test includes `verify.hpp` and sets no tolerance of its own. The domains keep ρ > 0 and T ≥ 300 K.
- **Kink points:** the only value-dependent kinks come from debye3's region boundaries (y = 4 and y0 = 4, plus exp-sum count flips). V1 hand points are well clear of y0 = 4; for Fo, V1 uses 4.2 and 4.5 against a crossing at ρ≈4.36, and 10h is about 4e-4. The v23 lists put points on those crossings, e.g. (35.0, 1912.5) at y≈4 for PPv.
- **Aliasing:** not applicable, since there are no index parameters.

**Findings:**
1. **Format finding** (TBR block), `src/adjoint/eos_dP_adj.hpp:23`. The TBR line breaks the one-item-per-`;` format in two ways:
   - It lumps several names into single items: "eqn, n, electronic, V0, … T0 R7 constants (stmt 0)", "c, a, Kinfp R7 constants hoisted (stmt 0)" and "b0, b1, b2, b3 recorded once (R4)".
   - It ends with the prose item "no external state, no snapshot".

   **Fix:** list only the `ad<T>` locals, one per `;`-separated item (e.g. `V (stmt 1) live; …; result1 (stmts 29, 31, 32) live`). Drop the prose item, and drop the R7 constant and bool groups (or give each name its own item). On its own this does not reject the adjoint. It is the same kind of finding already recorded for debye3 and eos_press.

**Summary for reviewer_notes:** Seven-phase MAGRATHEA ∂P/∂ρ|_T and ∂P/∂T|_ρ adjoint mirrors exactly (all 7 phases plus default match, branches recorded in b0–b3, dPth_dx and result renamed for R1, two debye3_adj calls at mirrored positions). V1 (worst 8.5e-10), V2 (worst 2.1e-14) and V3 pass on all 14 phase×wrt cases, with V1 points clear of debye3's y0 = 4 boundary. One TBR format finding: lumped R7 and bool items plus a prose item on the TBR line.