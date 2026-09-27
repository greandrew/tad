## Review: roe_flux_adj — APPROVE

I checked the adjoint's structure by reading it, not with a script. My mechanical diff of the forward and reverse text, and my configure command, were refused by the permission system. So I compared every statement by eye against the forward source, and built with the existing `build/` tree instead of re-configuring it.

**Independent SSA/TBR agree:** yes. My step-1 analysis matches the adjoint:
- **Locals:** 6 value copies (`+qL[i]`, `+qR[i]`), then EL, ER, HL, HR, wL, wR, ut, Ht, ct, rt, l1, `l2 = +ut`, l3, dr, du, dp, a1–a3, delta, s1, s2, s3, w1–w3, and F[0..2], each assigned once.
- **Storage:** there is no external state and no loop, so nothing needs to be stored or snapshotted.
- **Branches:** two recorded bools (my b1/b3, the writer's b1/b2).
- **Arguments:** qL, qR and F are all private, and none is shared. This agrees with the `// ARGS:` line and with registry `shared = []`.
- **Math functions:** `sqrt` has no inf-partial risk because ρ > 0 and c̃² > 0 whenever ρ, p > 0. `abs` has a kink at ũ = 0 in s2. The Harten switch |λ| = δ is smooth to first order (ds/dλ = ±1 and ds/dδ = 0 on both sides), but all four arms still need test points.

**Rules:** R1 ok · R2 ok · R3 ok · R4 ok · R5 n/a · R6 n/a · R7 ok · R8 ok · R9 ok
- **R1:** inputs are never assigned, and each F[k] is assigned once. s1 and s3 are declared, then assigned once in each arm.
- **R3:** the reverse sweep (lines 56–90) is exactly lines 16–54 in reverse order with `adj()` on the left, and the expression text is identical. Each branch mirrors its own recorded bool.
- **R4:** each bool is computed once from `.v` (lines 43 and 47) using the forward's `>=`, and is never re-evaluated.
- **R7:** the `constexpr double` constants are allowed as `constexpr` scalars under §8. Writing `T(roe_gamma - 1.0)` reproduces the forward's `S(...)` exactly, including for `float`.
- **R8:** the only copies are `+qL[i]`, `+qR[i]` and `+ut`.
- **R9:** no device primitives appear, and no `aad::shared` is used, which is correct since nothing is shared.
- **Signature:** `(ad<T>(&qL)[3], ad<T>(&qR)[3], ad<T>(&F)[3])` follows the §4 array mapping.

**Tests (run by me):** `cmake --build build -j` was already up to date and compiles under `-Werror`. Then `ctest -R adjoint_roe_flux -V`:
- **V1:** max relative error 1.37e-09 over 14 points and 3 outputs.
- **V2:** max absolute error 2.66e-15.
- **V3:** ok (701 of 701 assertions passed).
- **Registry:** `check_stale.py` reports "registry OK".
- **Test file:** it includes `verify.hpp` and states no tolerance of its own, and the harness constants (1e-6, 1e-12, 1e-14) match §9. The domain keeps ρ and p in [0.8, 1.2]. I recomputed point A by hand (ũ ≈ 1.173, c̃ ≈ 1.184, l1 ≈ −0.011, δ ≈ 0.237), and it does land in the fix arm with a margin far above 10h.
- **Kink coverage:** V1 has points with ũ > 0 and ũ < 0 for the abs in s2. It covers both arms of b1 (A in the fix arm; C and D in the abs arm with l1 < 0 and l1 > 0) and of b3 (B in the fix arm; C and E with l3 > 0 and l3 < 0). V2/V3 add points exactly on the kinks: ũ = 0, |l1| ≈ δ, and equal left/right states.
- **Aliasing case:** n/a, because no index is a parameter.

**Findings:**
1. `src/adjoint/roe_flux_adj.hpp:11` — **format finding** (TBR block rules). The `// TBR:` line lists `F[0], F[1], F[2] (stmts 35-37) pure output slots, written once and never read, no snapshot`. F is an output argument, not a local or external state, and the item is prose. **Fix:** drop that item; F belongs only on the `// ARGS:` line, where it already appears. This does not by itself cause a rejection.

**Summary for reviewer_notes:** APPROVE — adjoint mirrors the forward exactly (R1–R9 clean, two recorded Harten bools); V1 1.4e-9, V2 2.7e-15, V3 ok, with every entropy-fix and |ũ| arm covered; one format finding: TBR line lists output F (drop it).