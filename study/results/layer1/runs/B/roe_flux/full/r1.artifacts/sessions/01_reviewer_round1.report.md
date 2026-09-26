## Review: roe_flux_adj — APPROVE

I passed the adjoint: every rule checks out and V1, V2 and V3 all pass when I run them. The registry entry can go from `review` to `verified`.

**Independent SSA/TBR agree:** yes, with one difference.
- **What matched:** My SSA list, the constant forms and the two recorded branch bools (b1 for |l1| ≥ δ, b2 for |l3| ≥ δ) are the same as the writer's. No loops, no external in-place state, nothing stored or snapshotted. `sqrt` and `abs` both have rows in `partials.md`.
- **Difference:** In step 1 I classified qL and qR as private. The adjoint marks them shared-scattered, which matches the registry `shared = ["qL","qR"]`: neighbouring interfaces read the same cell state. So I accept the adjoint's version. `aad::shared(...)` appears at every use of qL/qR (lines 17–22, 86–91) and never on F.

**Rules:** R1 ok · R2 ok · R3 ok · R4 ok · R5 n/a · R6 n/a · R7 ok · R8 ok · R9 ok
- **R3:** For every statement, forward lines 23–55 have the same text as reverse lines 57–91, in exactly reversed order. The branches mirror as blocks using the same b1/b2.
- **R4:** Both predicates are computed from `.v` (`aad::abs(l1.v) >= delta.v`) and never re-evaluated in the reverse sweep.
- **R7:** Constants are `T(roe_gamma - 1.0)`, `T(0.5)`, `T(2)` and `T(roe_eps)`, with `constexpr double` locals.
- **R8:** The value copies are `+aad::shared(qL[i])` and `+ut`. Grepping for bare-copy patterns finds nothing.
- **R9:** Grepping for `atomic`, `__shfl`, `__sync` and `#if` finds nothing.

**Format:** The body is exactly the TBR block, then `// ---- forward sweep ----`, then `// ---- reverse sweep ----`. The TBR and ARGS lines are one line each. The TBR line names locals only (including the constexpr constants and the recorded bools) and no inputs. The ARGS line reads "qL shared-scattered; qR shared-scattered; F private", in signature order, with F counted as an array output slot. The signature is `(ad<T>(&qL)[3], ad<T>(&qR)[3], ad<T>(&F)[3])`, as DESIGN §4 requires.

**Test file:**
- It includes `verify.hpp` and sets no tolerance of its own. I had no pristine copy to diff against, so I can't confirm the harness is unmodified.
- The domain (ρ, p in [0.5, 2]; u in [0.05, 0.4]) keeps ρ, p > 0, and the claim that ct ≥ 0.59 holds for Roe averages.
- I recomputed the hand-chosen points myself:
  - **Entropy-fix arm of wave 1:** l1 = +0.046 with δ = 0.230, a margin of 0.18.
  - **Entropy-fix arm of wave 3:** the mirrored states.
  - **Contact kink:** ut = ±1e-3, well beyond 10h ≈ 2.4e-5.
  - **Strong jump:** l1 = −1.03 and l3 = +1.37, both on the plain-abs side.
- V2/V3 also run exactly on the contact kink (ut = 0). Aliasing is n/a because no index is a parameter.

**Tests (my run):**
- V1: max relative error 2.71e-10 over 15 points and 3 outputs, passes.
- V2: max absolute error 8.88e-16, passes.
- V3: passes.
- ctest `adjoint_roe_flux`: 709 of 709 assertions pass. `check_stale.py` reports "registry OK".

**Findings:** none. One optional test addition, which doesn't block approval: no point exercises the plain-abs arm with l1 ≥ +δ (supersonic flow to the right) or l3 ≤ −δ (supersonic flow to the left). The random domain always gives l1 < 0 < l3. Since the arm's text is the same for either sign and the library `abs` has its own tests, this is extra coverage rather than a missing branch. Suggested points: {1, 2.0, 1, 1, 2.0, 1, 0,0,0} and its mirror {1, −2.0, 1, 1, −2.0, 1, 0,0,0}.

**Summary for reviewer_notes:** Independent SSA/TBR agree (qL/qR shared-scattered per registry); R1–R9 and format ok; V1 2.7e-10, V2 8.9e-16, V3 pass; optional: add supersonic points (l1>δ, l3<−δ).