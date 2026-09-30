## Review: eos_press_adj — APPROVE

**Independent SSA/TBR agree:** yes. My SSA list, done from the forward alone, matches the adjoint's statements 1–19:
- **Constants:** the phase table gives R7 constants and `Kinfp`; b1/b2/b3 are recorded from `eqn`/`electronic`.
- **Locals:** V, eta, Pcold (three arms), x, xb, gamma, Theta, then u1 → D1 = debye3(u1.v) → Eth and u0 → D0 → Eth0, then Pth (electronic arm), then out.
- **Liveness:** every local is SSA and stays live, so there is no loop, no external state and no snapshot.
- **ARGS:** rho private, T private, which the adjoint writes as `Temp`.
- **Math:** pow(u,c), exp, log and `/` have no kinks on the domain (eta and x are > 0). The only kinks come from the composite call to debye3: its region boundaries at Θ/T and Θ/T0 = 4 and 35.35, and its loop-count changes.

**Rules:** R1 ok · R2 ok · R3 ok · R4 ok · R5 n/a · R6 n/a · R7 ok · R8 ok · R9 ok

- **R1:** each phase arm assigns every constant once, and every arm matches the forward's defaults plus its overrides. `Kinfp` is moved up so it is computed on every path; it is an R7 constant, so this is harmless.
- **R3:** the reverse sweep is in exact reverse order with identical expression text. The composite calls are mirrored correctly: `D1 = debye3<T>(u1.v)` ↔ `debye3_adj(u1, D1)`, and the same for u0/D0. Both branch chains reuse the recorded bools.
- **R4:** b1, b2 and b3 are recorded once, from int/bool data that depend only on `phase`.
- **R7:** the phase constants stay `double` and are wrapped `T(...)` at each use. This matches the forward exactly and follows the verified `debye3_adj`.
- **R8:** there is no bare `ad<T>` on any right-hand side.
- **R9:** there are no device tokens, and nothing is wrapped in `aad::shared`, which is correct because the registry lists no shared arguments.
- **Signature (§4):** the adjoint is `(ad& rho, ad& Temp, int phase, ad& out)`. Renaming `T` to `Temp` is needed because `T` is the template parameter.

**Tests:** I built and ran `adjoint_eos_press` myself.
- **V1:** passes. Max relative error by phase: Fe hcp 1.5e-10, Fe liquid 2.0e-10, Fo 4.0e-11 (12 points), Wds 2.8e-11, Rwd 1.9e-11, Brg 2.5e-11, PPv 1.2e-11.
- **V2:** passes. Max absolute error is ≤ 5.0e-14 in every phase, with condition factor 1.
- **V3:** ok for all 7 phases. In total 736 of 736 assertions pass, and `check_stale.py` reports "registry OK".
- **Harness:** the test includes `verify.hpp` and sets no tolerance of its own. I could not compare `verify.hpp` against a reference hash: that command was blocked by the permission system. Its header and use look standard.
- **Coverage:** all 7 phases are tested, which covers the BM3, Vinet and Keane arms and the electronic arm (Fe liquid). The hand-chosen V1 points cover the other side of each debye3 kink:
  - Fo at T = 200, 28 and 26 gives z1 ≈ 4.7 and 33.9 (exp-sum region) and 36.5 (asymptotic region).
  - Brg at ρ = 4.2 and PPv at ρ = 5.0 give z0 of about 3.6 and 3.74, on the Chebyshev side.
  - The V2/V3 points sit exactly on the kinks.
- **Kink distances:** I checked by hand that the claimed z ranges hold (Brg z0 min ≈ 4.06, PPv ≈ 4.10). The margins are far larger than 10h. Loop-count changes in the exp-sum region only drop terms of order e^−700, which is below V1's resolution.
- **Aliasing:** n/a, since no argument is an index.

**Findings:**
1. **Format finding** at `src/adjoint/eos_press_adj.hpp:14` (TBR block format). The last item on the TBR line, "no external state, no snapshot", is prose rather than a local or external-state item. Fix: delete that trailing item. This does not cause rejection on its own, but it is a finding, not harmless.
2. **Observation, no action needed** at `src/adjoint/eos_press_adj.hpp:25` and `:60` (R7). The R7 constants are declared `double` rather than `T`. This keeps the forward's exact constant arithmetic before the `T(...)` cast at each use, and `debye3_adj` (already verified) does the same with its `constexpr double` constants.

**Summary for reviewer_notes:** Exact mirror of the 7-phase EOS: phase table as R7 constants, BM3/Vinet/Keane and electronic branches on recorded b1–b3, two debye3 composite calls on SSA locals u1/u0; V1/V2/V3 pass for all 7 phases, with hand points on each side of the debye3 z = 4 and z = 35.35 kinks; one TBR format finding (trailing prose item).