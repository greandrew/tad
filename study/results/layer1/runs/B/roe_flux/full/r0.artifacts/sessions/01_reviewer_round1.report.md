## Review: roe_flux_adj — APPROVE

**Blocked actions:** two Bash calls were denied because the sandbox has no approval prompt. One was a combined Python/grep script to check the mirror, R8, R9 and shared wrapping mechanically. The other chained the build and test with `&&`. I did those four checks by reading `src/adjoint/roe_flux_adj.hpp:15-111` line by line, then ran the build and ctest as separate commands, which worked.

**Independent SSA/TBR agree:** yes. My step-1 analysis, done before opening the adjoint, found:
- **SSA:** value copies `rL…pR = +q[k]`, then EL, ER, HL, HR, wL, wR, ut, Ht, ct, rt, l1, `l2 = +ut`, l3, dr, du, dp, a1–a3, delta, s1 (recorded bool), s2, s3 (recorded bool), w1–w3, F[0..2].
- **Storage:** nothing is overwritten, so nothing needs storing or snapshotting, and every local stays live into the reverse sweep.
- **Arguments:** qL and qR are shared-scattered (this matches the registry `shared` list), and F is private.
- **Math functions:** sqrt (ρ > 0, so the partial is finite) and abs (kink at ut = 0 in s2).
- **Branches:** b1 at |l1| = δ and b2 at |l3| = δ.

The adjoint matches all of this. The one difference is naming: the writer calls the l3 branch `b2`, which is harmless.

**Rules:** R1 ok · R2 ok · R3 ok · R4 ok · R5 n/a · R6 n/a · R7 ok · R8 ok · R9 ok
- **R1:** s1 and s3 are declared, then assigned exactly once in each arm. Inputs are never assigned, and F[k] is written once.
- **R3:** every reverse statement at lines 67–111 has the same text as its forward statement at lines 17–65, in exactly reversed order. The branches mirror as blocks using the same b1/b2.
- **R4:** the conditions at lines 44 and 52 are computed from `.v` once and never re-evaluated.
- **R7:** constants are `T(roe_gamma - 1.0)`, `T(roe_eps)`, `T(2)`, `T(0.5)`.
- **R8:** the only copies are `+aad::shared(q..)` and `+ut`; no RHS is a bare `ad<T>`.
- **R9:** the file has no atomic, `__shfl`, `__sync` or `#if` tokens. All 12 uses of qL/qR are wrapped in `aad::shared`, and F is not.
- **Signature and markers:** the signature maps as DESIGN §4 requires, in the same order. The body is exactly the TBR block, the forward sweep and the reverse sweep. The ARGS line is correct and does not list anything that shouldn't be there.

**Tests (run by me):**
- `cmake --build build -j` built cleanly.
- `ctest -R adjoint_roe_flux -V`:
  - V1 max relative error 1.44e-09 over 15 points.
  - V2 max absolute error 1.78e-15.
  - V3 ok.
  - 747/747 assertions passed.
- `check_stale.py` reports "registry OK" and roe_flux is not stale.
- V4 (device) is n/a because the build tree has no CUDA configuration.

**Test content:**
- The test includes `verify.hpp` and sets no tolerance of its own. I could not diff `verify.hpp` against a baseline because this is not a git repo.
- The domain (ρ, p ∈ [0.2, 2], u ∈ [-1.5, 1.5]) keeps sqrt and the Roe sound speed ct real and positive.
- V1 hand points cover:
  - b1 false and b2 false (margin about 0.15, far more than 10h);
  - the "then" arms with l1 > 0, l1 < 0, l3 > 0 and l3 < 0;
  - ut = ±1e-3, about 100h from the |l2| kink.
- The exact flip and kink points (Sod ut = 0, |l| = δ) are in V2/V3 only, as they should be.
- An aliasing case is n/a because there are no index parameters.

**Findings:**
1. `src/adjoint/roe_flux_adj.hpp:12` — format finding only; it does not reject.
   - **Problem:** the `// TBR:` line should name locals and external state only. It ends with the item "F[0], F[1], F[2] pure output slots written once and never read (§4 array parameters), no snapshot", which names output arguments and adds prose. Several other items also carry commentary beyond the `name (stmt k) live` form.
   - **Fix:** drop the F item, since F is a pure output that is never read and needs no snapshot. Reduce the remaining items to the canonical short form, e.g. `b1 (stmt 29) recorded (R4)`.

**Summary for reviewer_notes:** SSA/TBR match an independent derivation and R1–R9 hold (the reverse sweep mirrors the forward text exactly, and qL/qR are wrapped in `aad::shared` everywhere). V1 1.4e-9, V2 1.8e-15, V3 ok, with both Harten arms and both sides of the |ut| kink covered. One non-blocking format finding: the TBR line lists the F output slots and has extra prose.