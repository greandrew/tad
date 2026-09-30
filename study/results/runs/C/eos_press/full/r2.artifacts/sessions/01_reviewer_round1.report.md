## Review: eos_press_adj — APPROVE

**Independent SSA/TBR agree:** yes. My SSA from the forward alone matches the adjoint statement for statement:
- **Cold curve:** V, eta, Pcold (three arms on `eqn`).
- **`!debye` early return:** becomes the b2 arm with `out = +Pcold`.
- **Thermal branch:** x, xb, gamma, Theta; the two `debye3` calls go through the SSA locals y=Theta/Temp → Dy and y0=Theta/T0 → D0; then Eth, Eth0, and Pth (the `electronic` branch); finally out.
- **Storage:** all locals are SSA and stay live. There are no loops at this level (the loop is inside `debye3_adj`) and no external state, so nothing is stored or snapshotted.
- **ARGS:** `rho private; Temp private`, with the `int phase` excluded. The adjoint agrees.
- **Math rows:** `pow(u,c)`, `exp`, `log`, `/` and `*` all have rows in `partials.md`, and none of their notes applies here (eta > 0 and x > 0 because ρ > 0). The kink carried in from `debye3` is y=4 for both Theta/T and Theta/T0.

**Rules:** R1 ok R2 ok R3 ok R4 ok R5 n/a R6 n/a R7 ok R8 ok R9 ok
- **R1:** the phase table is in single-assignment R7 form. Every arm, including the default, assigns every table local once, and I checked all 12 arms and the default against the forward's values and initialisers. `Kinfp` is hoisted as a plain `double`, and the branch-local `ad<T>` are assigned once in their arm.
- **R3:** the else arm reverses as out, Pth, Eth0, `debye3_adj(y0, D0)`, y0, Eth, `debye3_adj(y, Dy)`, y, Theta, gamma, xb, x, followed by Pcold, eta, V. The expression text is identical to the forward's. Each `adj(Eth*)` runs before the `debye3_adj` call that consumes the output's adjoint.
- **R4:** b0–b3 are recorded once from `phase`-derived ints and bools, and reused in the reverse sweep.
- **Signature:** the forward argument `T` is renamed `Temp` to avoid clashing with the template parameter, as in the verified `eos_dP_adj`. Argument order is kept.
- **R8/R9:** checked by reading every line, not by grep. My compound grep command was blocked because it needed approval, which isn't available in this session. There is no bare `ad<T>` on any RHS; the only value copy is `+Pcold`. There are no `atomic`, `__shfl`, `__sync` or `#if` tokens and no `aad::shared`, which is correct because the registry `shared` list is empty.
- **Format:** there are exactly two lines, `// TBR:` and `// ARGS:`. Neither names an input or the return output, and each carries only `;`-separated items. `eos_press` itself is not stale in the registry (its forward hash matches).

**Tests, as run by me:**
- `ctest -R adjoint_eos_press$ -V`: 3/3 test cases and 1348 assertions pass.
- **V1:** max relative error ≤ 1.05e-9, the worst case being PPv. 11–12 points per phase across all 12 phases.
- **V2:** max absolute error ≤ 1.14e-13, condition factor 1 everywhere.
- **V3:** ok for all 12 phases.

On test design:
- The test includes `verify.hpp` and sets no tolerance of its own.
- Its domains respect ρ > 0 and T > 0.
- Every arm is covered: BM3, Vinet, Keane, Debye, the electronic term, and no thermal pressure.
- V1 points sit on both sides of the y0=4 crossing for phases 0 and 2–6, clear of 10h; the points near the crossing are only in the V2/V3 lists.
- Aliasing doesn't apply because there are no index parameters.

**Findings:** none against `eos_press_adj`. One thing outside this review: `tools/check_stale.py` reports `eos_dP` and `eos_dTdm` as STALE (their forward changed since derivation). The CLAUDE.md hook rule says to re-derive them before continuing other work.

**Summary for reviewer_notes:** 12-phase MAGRATHEA P(ρ,T) adjoint is an exact mirror (phase table in single-assignment R7 form, eqn/!debye/electronic recorded in b0–b3 with the early return as the b2 arm, two debye3_adj calls at mirrored positions via SSA y/y0); V1 ≤ 1.1e-9, V2 ≤ 1.2e-13 (factor 1), V3 ok on all 12 phases, with V1 points on both sides of debye3's y0=4 crossing; no format findings.