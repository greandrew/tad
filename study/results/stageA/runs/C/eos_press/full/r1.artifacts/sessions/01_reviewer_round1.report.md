## Review: eos_press_adj — REJECT

The adjoint is mathematically correct and all tests pass. I'm rejecting on one textual R1 violation in the phase-constant block.

**Independent SSA/TBR agree:** yes. The differentiated chain is V → eta → Pcold{BM3 | Vinet | Keane} → x → xb → gamma → Theta → u1 = Theta/T → D1 = debye3 → Eth → u0 = Theta/T0 → D0 = debye3 → Eth0 → Pth{electronic | not} → out. There are no loops and no external state. Every local stays live because it is read back at its forward value, so nothing needs storing or snapshotting. Both arguments are private. The math functions used are `pow(u, c)`, `exp`, `log`, `*` and `/`, all in `partials.md` with no kink rows on this domain (rho > 0 gives eta, x > 0). `debye3` is a registered, verified composite. The adjoint matches all of this:
- The reverse order is out, Pth, Eth0, `debye3_adj(u0, D0)`, u0, Eth, `debye3_adj(u1, D1)`, u1, Theta, gamma, xb, x, Pcold, eta, V.
- The expression text is identical in both sweeps.
- b1/b2/b3 are recorded once and reused in the reverse sweep.
- The composite-call form is correct.

**Rules:** R1 **violation** · R2 ok · R3 ok · R4 ok · R5 n/a · R6 n/a · R7 deviation (finding 2) · R8 ok · R9 ok/n/a (registry `shared = []`, no `aad::shared`, no atomics, intrinsics or `#if`)

**Tests (run by me, `adjoint_eos_press`, Release):**
- **V1** (max relative error) passes on all seven phases: Fe hcp 2.95e-10 (13 points), Fe liquid 3.46e-10, Fo 3.20e-11, Wds 2.54e-11, Rwd 1.99e-11, Brg 2.66e-11, PPv 2.47e-10.
- **V2** (max absolute error) is ≤ 2.3e-13 with condition factor 1 on every phase.
- **V3** is ok on all seven phases. 830 of 830 assertions passed.

The test adds no tolerance of its own. The domain respects rho > 0 and T > 0. There is one spec per phase, which covers every source arm: BM3 (phases 2, 3, 4), Vinet (0, 1, 5), Keane (6) and electronic (1). Hand points include the reference state (eta = 1, T = T0) and the domain corners. The test's argument that the debye3 region change at argument 4 and the exp-sum term-count changes fall below V1's resolution is sound. By my estimate, Fe hcp at rho = 22.5, T = 300 does cross argument 4 (Theta/T ≈ 4.01), and V1 passes there. Aliasing is n/a because there are no index parameters.

I could not confirm that `verify.hpp` is unmodified. The permission layer blocked the commands that would compare its hash with other trees or list file times. Its sha256 is `933ed317…df7f`.

**Findings:**
1. **`src/adjoint/eos_press_adj.hpp:27–63`, R1 (rule violation, reason for rejection).** DESIGN §5 R1 says every local is assigned exactly once on every control path, and its only exemption is loop indices and recorded counts. Here `eqn`, `n`, `electronic`, `V0`, `K0`, `K0p`, `mmol`, `P0`, `Theta0`, `gamma0`, `beta`, `gammainf`, `e0`, `g` and `T0` are each initialised on lines 27–31. Every `case 0`–`6` path then assigns them again (e.g. `eqn = 0;` then `eqn = 2;`). Nothing is miscomputed, since all of this happens before the first `ad<T>` statement, but it is a textual violation.
   - **Fix:** make each constant a single `const` initialisation selected on `phase`. For example `const int eqn = (phase == 6) ? 4 : (phase == 0 || phase == 1 || phase == 5) ? 2 : 0;` and `const double V0 = phase == 0 ? mFe / 8.43 : phase == 1 ? 7.957 : … : NAN;`. The fallback must keep the forward's default-case values: eqn 0, n 1, P0 0.0, T0 300.0, electronic false, NaN elsewhere. `b1`, `b2` and `b3` stay as they are, and nothing changes in the reverse sweep.
2. **Same lines, R7 (deviation).** R7 says non-differentiated quantities are plain `T`, but these locals are `double`. The header comment's reason is sound: `T(double-expr)` is then bitwise the forward's `S(double-expr)` for `float`. There is precedent: `libor_pathwise_adj`'s `double strike[]` was approved. Either keep `double` for that reason, or make the finding-1 initialisers `const double` / `constexpr`-style selections, which also keeps the bitwise match.
3. **`src/adjoint/eos_press_adj.hpp:19`, TBR format (format finding).** The first item groups 21 compile-time and phase constants under one "R7 constants" item, and `b1, b2, b3` share one item. The TBR line should list live or stored locals, one `;`-separated item each. **Fix:** drop the constants item, split `b1 recorded (R4); b2 recorded (R4); b3 recorded (R4)`, and keep the per-statement `live` items. The ARGS line is correct: `rho private; Temp private`, with no `phase` and no `out`.
4. **`src/adjoint/eos_press_adj.hpp:18`, note only, no action.** Renaming the forward's `T` to `Temp` is forced by the template parameter's name. Its position and role are unchanged, so it complies with §4.

**Summary for reviewer_notes:** REJECT — mirror, recorded b1–b3, debye3/debye3_adj composite and TBR agree with independent derivation; V1 ≤ 3.5e-10, V2 ≤ 2.3e-13, V3 ok on all 7 phases; R1 violation: phase-constant locals (eqn, n, electronic, V0…T0) reassigned in the switch (adj.hpp:27–63) → single const selections on phase; R7 double-locals deviation; TBR-line format finding; verify.hpp integrity not hash-checked (permission blocked).