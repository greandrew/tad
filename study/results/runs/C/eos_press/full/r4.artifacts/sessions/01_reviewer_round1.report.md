## Review: eos_press_adj — APPROVE

**Independent SSA/TBR agree:** yes. I worked out my own version from the forward function before opening the adjoint:
- **SSA order:** `V`, `eta`, `Pcold` (three arms on `eqn`), then the early return on `!debye`. On the other path: `x`, `xb`, `gamma`, `Theta`, `y = Theta/T`, `debye3(y)`, `Eth`, `y0 = Theta/T0`, `debye3(y0)`, `Eth0`, `Pth` (two arms on `electronic`), and finally `out = Pcold + Pth`.
- **TBR:** every value a partial needs is an SSA local or an input that nobody overwrites, so nothing has to be stored or snapshotted.
- **Arguments:** `rho` and `T` are private; `phase` is an R7 control integer; nothing is shared. That matches the registry's `shared = []`.
- **Math functions:** `pow(u, c)` (u > 0 in this domain), `exp`, `log`, division, and the registered composite `debye3`. None of the partials.md rows has a kink note here. The only switches that depend on values are inside `debye3`: at y = 4, and where the exp-sum term count changes.

**Differences from my version (none affect correctness):**
- `Kinfp` is computed before the branches instead of inside the Keane arm. It is a constant, not a statement to mirror.
- The early return is rewritten as `if (b2) out = +Pcold; else {…}`, with the branch locals declared before the branches.

**Rules:** R1 ok · R2 ok · R3 ok · R4 ok · R5 n/a · R6 n/a · R7 ok · R8 ok · R9 ok
- **R1:** every arm of the phase switch, including default, assigns all 16 table locals exactly once. I checked each case against the forward's values and defaults, e.g. case 6 `P0=0`, case 1 `T0=1811`, default `debye=true`.
- **R3:** the reverse order is out, Pth, Eth0, `debye3_adj(y0, D0)`, y0, Eth, `debye3_adj(y, Dy)`, y, Theta, gamma, xb, x, then Pcold, eta, V. That is the exact reverse of the forward. The expression text in every mirrored pair is character-for-character the same as the forward sweep, and the forward sweep matches the forward source.
- **R4:** `b0`–`b3` are computed once from `eqn`, `debye` and `electronic`, and are never evaluated again.
- **R7:** the phase table is plain `double`, the forward's own type. The verified `eos_dTdm_adj` does the same.
- **R8:** the only copy is `out = +Pcold`; there are no bare `ad<T>` values on any right-hand side.
- **R9:** no atomics, intrinsics or `#if` in the body, and no `aad::shared`, which is correct since the registry lists nothing as shared.

**Signature (§4):** `(rho, Temp, phase, out)`. Differentiated inputs keep their positions, `phase` keeps its position, and the output comes last. `T` is renamed `Temp` because `T` is the template parameter.

**Body shape:** the TBR and ARGS lines, `// ---- forward sweep ----` and `// ---- reverse sweep ----`, and nothing else.

**Tests:**
- The test includes `verify.hpp` and sets no tolerance of its own. The domain is ρ > 0, T ≥ 300.
- All 12 phases are covered. For phases 0–6 there are hand-picked V1 points on both sides of y0 = 4 with margin well above 10h, plus V2/V3 points near the y = y0 = 4 crossing, and a y = 4 point for PPv.
- The `eqn`, `debye` and `electronic` branches depend only on `phase`, so within one test case they are not kinks. There are no index parameters, so no aliasing case is needed.

**What I ran:** `cmake --build build -j`, then `ctest --test-dir build -R adjoint_eos_press -V`. All 1298 assertions passed.
- **V1:** max relative error 1.05e-9 (PPv); every phase is at or below that.
- **V2:** max absolute error 1.14e-13 (PPv), condition factor 1 everywhere.
- **V3:** ok for all 12 phases.
- **V4:** not run (device trees are outside this review).

**Could not run:** I also wanted to do a combined configure-if-missing, build and filtered-ctest call. It was blocked because it needed approval and none is available in this session. The plain build and ctest commands above ran instead, so every result above is from my own run.

**Findings:**
1. `src/adjoint/eos_press_adj.hpp:20` — TBR format finding (does not by itself cause a reject). The TBR line ends with the item `no external state written, no snapshot`, which is prose rather than a local or external state. **Fix:** delete that last `;`-item so the line ends at `Pth (stmts 28, 29) live`, as in `eos_dTdm_adj`.

**Summary for reviewer_notes:** Independent SSA/TBR agree. The adjoint mirrors the forward exactly: the 12-phase R7 table is in SSA form, the eqn, early-return and electronic branches are recorded in `b0`–`b3`, and both `debye3` calls are hoisted to `y`/`y0` and mirrored by `debye3_adj`. R1–R4 and R7–R9 are ok, R5/R6 n/a. V1 ≤ 1.1e-9, V2 ≤ 1.1e-13 (factor 1) and V3 ok on all 12 phases, with points on both sides of `debye3`'s y = 4. One format finding: prose at the end of the TBR line (line 20).