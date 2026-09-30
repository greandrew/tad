## Review: eos_dTdm_adj — APPROVE

**Independent SSA/TBR agree:** yes. Before opening the adjoint I derived it from the forward alone. My version had the same steps in the same order: V → gamma → dTdV; the `r < 1` test recorded once from `r.v`; the two `eos_dP` calls on values in the else branch; the return statement. Both agree that V, gamma, dTdV, dPr and dPT are live and nothing needs storing or snapshotting. m, r, rho and T are private and none is shared. The only math functions are `pow(u, c)` twice (for V/V0 > 0 and r ≥ 1) plus the already-verified `eos_dP`. There were two differences, both fine:
- The writer declares the else-branch locals `dPr` and `dPT` ahead of the branch and assigns each once inside it.
- The forward's temperature parameter `T` is renamed `Temp` because `T` is the adjoint's template parameter. The verified `eos_dP_adj` does the same.

**Rules:** R1 ok · R2 ok · R3 ok · R4 ok · R5 n/a · R6 n/a · R7 ok · R8 ok · R9 ok
- **R1:** the phase-table constants are plain `double` and assigned once in every switch case, including `default` (NAN).
- **R3:** each reverse statement has the same text as its forward one (lines 38–40 and 49 against 61, 60, 59 and 55). The then-branch mirrors `out = T(0)` as `adj(out) = T(0)`. The two `eos_dP_adj` calls come in reverse order (wrt 1, then wrt 0) with the same argument order as `eos_dP_adj`.
- **R4:** `b1` is computed once from `r.v` and never recomputed.
- **R7:** constants are the forward's `double`s wrapped as `T(...)`, as in the verified `eos_dP_adj`.
- **R8:** the grep found only plain `double` table assignments, no `ad<T>` copies.
- **R9:** no atomics, warp intrinsics or `#if`; the registry's `shared` list is empty and there is no `aad::shared`.
- **Structure:** the body is exactly the TBR block, the forward-sweep marker and the reverse-sweep marker. The signature is `(m, r, rho, Temp, int phase, out)`, as DESIGN.md §4 requires.
- **TBR/ARGS lines:** exactly two lines. The TBR line lists only locals and no inputs; the ARGS line reads `m; r; rho; Temp private`, in signature order and without `out`. They match my conclusions, so there is no format finding.

**Tests (run by me):** the build is clean and `ctest -R adjoint_eos_dTdm` passes 3380 of 3380 assertions.
- **V1:** max relative error is 1.8e-8 in the scaled near-centre cases for phases 0–5 and 6.5e-8 for phase 6. The centre and planetary cases are about 0.
- **V2:** max absolute error is 5.6e-9, with condition factor 1 in every case.
- **V3:** ok in all 21 cases (7 phases × planetary / scaled near-centre / centre).
- **Test file:** includes `verify.hpp` unchanged and sets no tolerance of its own. The domains respect r ≥ 0, ρ > 0, T > 0.
- **Kink at r = 1:** V1 points at r = 1.01 and r = 0.99, each far more than 10h away (10h ≈ 5e-5). V2/V3 points at r = 1, just below 1, and at r = 0.
- **Inside `eos_dP`:** debye3's switch points (y = 4 and y0 = 4) are covered by `eos_dP`'s own (ρ, T) points.
- **Aliasing:** not applicable, since there are no index parameters.
- **Registry:** `check_stale.py` reports "registry OK".

**Findings:** none.

One limitation, not a rule violation: V1 can't really test the gradient with respect to m. That gradient is about 1e-23 (dT/dm is linear in m, set by G·1e-10/(4πr⁴)), far below V1's absolute error floor of 1e-6. The test file says so. V2 does check the m component as a relative check in the scaled near-centre case, and it passes.

**Summary for reviewer_notes:** The centre branch r < 1 is recorded once in b1, and the two eos_dP_adj calls sit in the else branch in mirrored order. V1/V2/V3 pass for all 7 phases in the planetary, scaled near-centre and centre cases, with V1 points 0.01 either side of r = 1 and V2/V3 points on it. No format findings.