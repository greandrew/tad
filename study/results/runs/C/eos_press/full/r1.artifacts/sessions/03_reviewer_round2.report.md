## Review: eos_press_adj — APPROVE

**Independent SSA/TBR agree:** yes. My derivation from the forward alone gave the same 14 SSA locals (V, eta, Pcold, x, xb, gamma, Theta, u1, D1, Eth, u0, D0, Eth0, Pth), all live with nothing stored or snapshotted. It gave the same recorded bools for the cold-curve chain (`eqn`) and the electronic term, and the same classification (ρ private, T private, `phase` is an R7 int, nothing shared). The math functions used are pow(u,c), exp and log, all in `partials.md` with no kinks in this domain. debye3 is a verified composite call.

**Rules:** R1 ok R2 ok R3 ok R4 ok R5 n/a R6 n/a R7 ok R8 ok R9 ok
- **R1:** each phase constant is a single const ternary selection. I checked every value for phases 0–6 and the default fallback against the forward switch (`eqn`, `n`, `electronic`, V0, K0, K0p, mmol, P0, Θ0, γ0, β, γ∞, e0, g, T0), and all match. Pcold and Pth are assigned once per branch arm. The inputs are never assigned, and `out` is assigned once.
- **R3:** the reverse order is out, Pth, Eth0, `debye3_adj(u0,D0)`, u0, Eth, `debye3_adj(u1,D1)`, u1, Theta, gamma, xb, x, Pcold, eta, V. That is the exact mirror, with identical expression text in every statement and branch arm.
- **R4:** b1, b2 and b3 are recorded once and reused in the reverse sweep, never re-evaluated.
- **R8:** the grep's only match is `const bool b3 = electronic;`, a plain bool, so there is no ad<T> copy.
- **R9:** no atomic, `__shfl`, `__sync` or `#if` tokens. The registry `shared` list is `[]` and nothing is wrapped.
- **Signature:** `(ad& rho, ad& Temp, int phase, ad& out)` follows DESIGN.md §4. Renaming T to `Temp` is needed because the forward's `T` would clash with the template parameter.
- **TBR/ARGS:** exactly two lines. The TBR line names only locals and recorded bools. The ARGS line is `rho private; Temp private`, with no return output.

**Tests (as I ran them):**
- `adjoint_eos_press` passed on all 7 phases:
  - V1 max relative error 2.0e-11 to 3.5e-10
  - V2 max absolute error 1.1e-14 to 2.3e-13, condition factor 1 everywhere
  - V3 ok everywhere
- Its dependency `adjoint_debye3` also passes V1, V2 and V3 on all 5 regions.
- `check_stale.py` reports "registry OK".
- The test includes `verify.hpp` and sets no tolerance of its own. The domain keeps ρ > 0 and T > 0, and there is one spec per phase, so every arm is covered (BM3: 2, 3, 4; Vinet: 0, 1, 5; Keane: 6; electronic: 1).
- There are no kinks in (ρ, T). debye3's region switch at Θ/T = 4 does not change the value beyond rounding (~1e-16). A change in the exp-sum term count moves it by only ~e⁻⁷⁰⁸. Θ/T stays below 35.35 across the domains. No index parameters, so no aliasing case is needed.

**Findings:** none that block. Two notes:
1. `eos_press_adj.hpp:24–53`: the phase constants are `double` locals, not `T`. I don't count this as an R7 violation. Every use enters an expression as `T(...)` with the forward's exact text (`T(1.5 * K0)` ↔ `S(1.5 * K0)`), so the constants match the forward bit for bit even when T = float. Switching to `T` locals would break that match.
2. I couldn't confirm `tests/adjoint/verify.hpp` is unmodified. There is no reference hash in the repo; its sha256 is `933ed317…df7f`.

**Summary for reviewer_notes:** APPROVE — the phase constants are now single const selections that match the forward switch for all 7 phases plus the default (the earlier R1 finding is fixed); exact mirror with recorded b1–b3 and debye3/debye3_adj composite calls; TBR/ARGS agree with an independent derivation; V1 ≤ 3.5e-10, V2 ≤ 2.3e-13, V3 ok on all 7 phases; double constant locals accepted (bit-for-bit match with the forward's constants); verify.hpp could not be hash-checked (no reference hash).