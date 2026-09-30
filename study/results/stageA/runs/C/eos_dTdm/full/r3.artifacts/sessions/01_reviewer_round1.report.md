## Review: eos_dTdm_adj — APPROVE

**Independent SSA/TBR agree:** yes, with two differences in how the adjoint is written. Neither changes the result and neither breaks a rule:
- **Where `dP0`/`dP1` are declared:** they are declared empty before the `if` (lines 42–43) and assigned inside the `else` arm (lines 47–48). The canonical form is `ad<T> u = g(...)`. The split is needed because the reverse sweep reads them in a different block. Each is assigned once on the path that uses it, and neither is read when r < 1. Default construction gives `.a == 0`, and `operator=(T)` sets only `.v`.
- **Constant types:** the phase table and physical constants are plain `double`, as in the forward, not `T`. They reach the expressions only through `T(...)`, so they are never `ad<T>`. The verified `eos_dP_adj` does the same thing.

**Rules:** R1 ok · R2 ok · R3 ok · R4 ok · R5 n/a · R6 n/a · R7 ok · R8 ok · R9 ok (no shared arguments; registry `shared = []`)

- **Body shape:** the TBR block, then `// ---- forward sweep ----` (lines 21–50), then `// ---- reverse sweep ----` (lines 52–61). Nothing else is in the body.
- **Mirror:** the reverse sweep repeats each forward statement's expression text exactly, in reverse order:
  - `adj(out)` comes first, in both arms of the recorded `b0`.
  - Then `eos_dP_adj(...,1,dP1)` and `eos_dP_adj(...,0,dP0)`, the reverse of the forward call order, with the same argument order.
  - Then `adj(dTdV)`, `adj(gamma)` and `adj(V)`.
  - `adj(out) = T(0)` correctly consumes the seed in the r < 1 arm.
- **Branch:** `b0 = (r.v < T(1))` is recorded once and never re-evaluated.
- **Signature:** `(m, r, rho, Temp, int phase, out)` follows DESIGN.md §4. The forward's `T` parameter is renamed `Temp` because `T` is the template parameter.
- **TBR/ARGS format:** exactly two lines. The TBR line names locals only (constants, V, gamma, dTdV, b0, dP0, dP1) and no inputs. The ARGS line is `m; r; rho; Temp` private, in signature order, leaving out `phase` and the return output `out`. Both match my step-1 conclusions.
- **Math:** only `pow(u, c)`, which has no kink note in partials.md. Its base V/V0 is positive because rho > 0. `eos_dP_adj` is a registered, verified dependency.

**Tests (my run):** I rebuilt the whole tree and ran `ctest -R adjoint_eos_dTdm`: 3 test cases, 1756 assertions, all passed.
- **V1:** the largest relative error on the formula arm is 6.5e-8 (phase 6 PPv). The other six phases are between 1.7e-9 and 4.6e-9, and the three constant-arm cases are exactly 0. These are within the 1e-6 bound.
- **V2:** the largest absolute error is 4.5e-13 (phase 1), with condition factor 1. The constant-arm cases are 0.
- **V3:** passes for all 10 cases.
- **Coverage:**
  - All seven phases are tested, including the electronic term (phase 1) and the BM3, Vinet and Keane cold curves.
  - The r = 1 branch is covered on both sides:
    - Formula-arm points have r ≥ 1.1, which is 0.1 from the branch, far more than the required 10h of about 1.8e-4.
    - Constant-arm points have r ≤ 0.9 and include r = 0.
    - V2/V3 also check r = 1 exactly and 1 − 2⁻⁵³.
  - The rho and T domains reuse `eos_dP`'s, which keeps debye3's y = 4 region boundary far from the V1 points.
  - No aliasing case is needed because there are no index parameters.
  - `adjoint_eos_dP` also passed when I re-ran it.
- **Not confirmed:** the test includes `tests/adjoint/verify.hpp` and sets no tolerance of its own, but I could not confirm the harness is byte-for-byte unmodified. My permissions allow Bash only for building and running tests, so I had nothing to compare it against.

**Findings:** none.

**Summary for reviewer_notes:** Exact mirror of eos_dTdm: phase table as single-assignment R7 constants, r < 1 recorded in b0 with `adj(out) = T(0)` in the constant arm, the two eos_dP calls held in dP0/dP1 (declared before the branch) with eos_dP_adj at mirrored positions in reverse order; V1/V2/V3 pass for all 7 phases and 3 constant-arm cases, with V1 points 0.1 either side of r = 1 and V2/V3 at r = 1 and 1 − 2⁻⁵³; no format findings.