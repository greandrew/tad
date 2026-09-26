## Review: ba_reproj_adj — APPROVE

**Independent SSA/TBR agree:** yes, no differences. I wrote my own list from the forward function before opening the adjoint:
- **SSA:** p0–p2, then theta2, then the recorded bool `b1 = theta2.v > T(0)`. The b1 arm computes theta, c, s, v0–v2, vp and y0–y2; the else arm computes y0–y2 as first-order forms. Then u0, u1, rsq, dist, err[0], err[1].
- **TBR:** every local is live. There are no loops, so nothing is stored per iteration. There is no in-out state, so nothing is snapshotted. The arm locals are declared before the `if`, and `ad<T>() = default` zeroes `.a`, so assigning y0–y2 with `=` is safe.
- **Arguments:** cam and X are shared-scattered (the registry `shared` list is `["cam","X"]`). w is private. err is private (array output slots). feat is plain `const T (&)[2]` in its forward position (R7).
- **Math functions:** sqrt, cos, sin and `/`, `*`, `+`, `-`, all of which have rows in partials.md. The sqrt v == 0 → inf case can't happen because sqrt only runs on the `theta2 > 0` arm. The division pole y2 = 0 is excluded by the test domain (y2 ≥ 1.2).

**Rules:** R1 ok · R2 ok · R3 ok · R4 ok · R5 n/a · R6 ok · R7 ok · R8 ok · R9 ok
- **Structure:** the body is the TBR line, the ARGS line, then the forward and reverse markers, with nothing else.
- **R1:** inputs are never assigned. y0–y2 are assigned once in each arm, err[0] and err[1] once each.
- **R2:** no left-hand side appears on its own right-hand side.
- **R3:** checked line by line: 52↔50, 53↔49, 54↔48, 55↔47, 56↔46, 57↔45; arm 59–68 ↔ 39–30; else arm 70–72 ↔ 43–41; 74↔17, 75–77 ↔ 16–14. The expression text is identical, and the forward text matches the forward source apart from `S(1)`→`T(1)` and the `aad::shared` wrapping.
- **R4:** b1 is computed once from `.v` and reused in reverse, never re-evaluated.
- **R6:** err[·] never appears on a right-hand side.
- **R7:** the only constant is the literal `T(1)`, and feat is plain `T`.
- **R8:** the grep for bare copies found nothing.
- **R9:** no `atomic`, `__shfl`, `__sync` or `#if` tokens. Every use of cam and X is wrapped in `aad::shared`; w and err are not wrapped.
- **Signature (§4):** matches.
- **TBR/ARGS format:** exactly two lines. The TBR line names no inputs. The ARGS line is in signature order: cam, X, w, err. The `err[0], err[1] … no snapshot` item follows the precedent in `ring_fractions_adj`, so I don't count it as a finding.

**Tests (run by me, host):**
- **Result:** `ctest -R adjoint_ba_reproj` passed: 3/3 test cases, 794 assertions.
- **V1:** max rel err 1.07e-09, over 11 points and 2 outputs.
- **V2:** max abs err 3.55e-15.
- **V3:** ok.
- **Registry:** `check_stale.py` prints "registry OK"; ba_reproj is not stale.
- **Harness:** the test includes `verify.hpp` and sets no tolerance of its own. The harness constants (1e-6 / 1e-12 / 1e-14) match DESIGN §9.
- **Test points:** there are hand-chosen points for the r = 0 else arm (V2/V3 only, which the ≥ 10h rule requires), a small rotation (|r_i| ≥ 5e-4, about 280h from the branch), a single-axis rotation, and a large rotation with maximum distortion.
- **Aliasing case:** not applicable, because no indices are parameters.
- **Not run:** V4, because no CUDA tree was set up in this review.

**Blocked, not done:**
- I couldn't confirm byte-for-byte that `verify.hpp` is unmodified. The system denied, as needing approval, a `find` across the filesystem for a reference copy. I only checked its tolerance constants against DESIGN §9.
- The system also denied my first compound build-and-test command because of its shell operators. I then ran the build and the test as separate plain commands, and both succeeded.

**Findings:** none.

**Summary for reviewer_notes:** Mirror, branch recording (b1 from theta2.v), shared wrapping of cam/X and TBR/ARGS all match an independent derivation; host V1 1.1e-9, V2 3.6e-15, V3 ok, else arm covered at r=0 in V2/V3; V4 not run.