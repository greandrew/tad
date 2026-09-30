## Review: eos_dTdm_adj — APPROVE

I approve this adjoint: it mirrors the forward correctly, breaks no rule, and passes V1, V2 and V3 in all 21 test cases. One thing I could not check: the command comparing `tests/adjoint/verify.hpp` with the other study copies needed approval and was blocked. I only confirmed that the test includes the harness and adds no tolerance of its own.

**Independent SSA/TBR agree: yes (no differences)**

Before reading the adjoint I derived this from the forward:
- **Phase table:** `mmol, V0, gamma0, beta, gammainf` are R7 constants chosen by the integer `phase`. This is a constant selection, not a value-dependent branch.
- **Statements:** `V = mmol/rho` → `gamma = γ∞ + (γ0−γ∞)·pow(V/V0, β)` → `dTdV = −gamma·T/V` → recorded `b0 = (r.v < 1)`.
  - If `b0`: `out = 0`.
  - Otherwise: `dPr = eos_dP(rho.v, T.v, phase, 0)` and `dPT = eos_dP(…, 1)` as composite calls, then the final expression. The two calls use different `wrt` values, so they can't be merged.
- **TBR:** `V`, `gamma`, `dTdV`, `dPr` and `dPT` are live and `b0` is recorded. Nothing needs storing or snapshotting, and there is no external state.
- **Arguments:** `m`, `r`, `rho` and `T` are all private. Nothing is shared or uniform, the registry `shared = []`, and the return value is not listed.
- **Math:** `pow(u, c)` only, which has a row in `partials.md`. Its domain note (u ≤ 0) can't be reached because V/V0 > 0 for ρ > 0, and r ≥ 1 on the formula arm.
- **Kinks:** the jump at r = 1. Through `eos_dP`, `debye3`'s region boundaries at y = 4 and y0 = 4 also carry over; they are continuous to rounding, as the verified `eos_dP` review already established.

The adjoint matches all of this.

**Rules:** R1 ok · R2 ok · R3 ok · R4 ok · R5 n/a · R6 n/a · R7 ok · R8 ok · R9 ok
- **Structure:** the body is exactly the TBR block and the two sweep markers.
- **Mirror:**
  - Lines 49 and 55, 40 and 59, 39 and 60, 38 and 61 have identical expression text.
  - The `eos_dP_adj` calls (lines 56–57) sit in mirrored order, with arguments in the same order as the forward calls on lines 47–48.
  - The branch reuses `b0`, which is computed from `r.v`.
- **Phase table:** it keeps the forward's `double` type (DESIGN.md line 113), the same form as the verified `eos_dP_adj`. The default arm assigns every table entry exactly once.
- **Signature:** `(m, r, rho, Temp, phase, out)`. `T` is renamed `Temp` because the template parameter is already called `T`.
- **Rule checks:** there are no bare `ad<T>` copies and no atomic, shuffle, sync or `#if` tokens.
- **Header lines:** the two `//` lines have the normative format. The ARGS line lists exactly the four inputs in order and omits `out`.

**Tests (run by me):** `adjoint_eos_dTdm` passed 4092 of 4092 assertions. Its dependencies `adjoint_eos_dP` and `adjoint_debye3` also pass, and `check_stale.py` reports the registry OK.
- **V1:** passes in all 21 cases.
  - The "amplified" cases carry the real check, with relative error between 1.65e-9 and 6.5e-8.
  - The "interior" and "centre" cases fall under V1's absolute floor because |f| is tiny there, so they pass trivially.
  - Hand points sit on both sides of r = 1 (r = 1.05 and r = 0), well beyond 10h. The `debye3` y0 = 4 points are V1 points on both sides of the crossing.
- **V2:** passes; condition factor 1 everywhere except PPv amplified (1.29).
- **V3:** ok in all 21 cases. The V2/V3 points include r = 1 exactly, the largest double below 1, and r = 0.
- **Aliasing:** not applicable, since there are no index parameters.

**Findings:** none that block approval. One observation: the TBR line lists the constexpr/R7 table locals as "R7 constant" items. They are locals, so this is allowed, but it adds nothing and could be dropped next time.

**Summary for reviewer_notes:** Adjoint of the r<1-guarded dT/dm is an exact mirror (phase table in single-assignment R7 form, b0 recorded from r.v, two eos_dP calls on values mirrored as eos_dP_adj in reverse order). V1/V2/V3 pass in all 21 cases (7 phases × interior/centre/amplified), with V1 points on both sides of r=1 beyond 10h and the amplified cases carrying the relative V1 check. No format findings.