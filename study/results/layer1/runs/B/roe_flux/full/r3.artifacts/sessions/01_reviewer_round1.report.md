## Review: roe_flux_adj — APPROVE

**Independent SSA/TBR agree:** yes, no differences.
- **SSA:** My list of 35 statements (rL…pR as `+q[i]`, EL…w3, F[0..2]) and the branch bools b1 = `abs(l1.v) >= delta.v` and b3 = `abs(l3.v) >= delta.v` match the adjoint.
- **TBR:** Every local is live at its reverse position, and nothing needs storing or snapshotting.
- **ARGS:** `qL private; qR private; F private` agrees with mine: F is a pure-output array, and there is no scalar return output.
- **Math rows:** partials.md has rows for both math functions used. `sqrt` never reaches 0 here because ρ>0 and c̃²>0. The `abs` kink at 0 is tested (see Tests).

**Rules:** R1 ok · R2 ok · R3 ok · R4 ok · R5 n/a · R6 n/a · R7 ok · R8 ok · R9 ok (the `shared` list is empty and nothing is wrapped).
- **R1:** `s1` and `s3` are declared with no initializer and then assigned once in each arm. That is safe because `ad()` zeroes `.a` (`include/aad/ad.hpp:25`).
- **R3:** The reverse sweep is the exact reversed mirror. I compared the expression text of every statement, including the two branch blocks and the copies back to `+qL[i]`/`+qR[i]`.
- **R7:** The two constants are `constexpr double` locals, used only inside `T(...)`. DESIGN.md §8 (lines 252–253) allows `constexpr` scalars.
- **Signature:** `(ad<T>(&qL)[3], ad<T>(&qR)[3], ad<T>(&F)[3])`, in forward order, as §4 requires.
- **Body shape:** the TBR and ARGS lines, then the two markers, and nothing else. The file header comments follow the same pattern as the already verified `ba_reproj_adj.hpp`.
- **TBR format:** exactly two lines, no inputs named, no continuation lines. Listing the F slots as pure outputs with no snapshot follows `ba_reproj_adj.hpp:13` and `ring_fractions_adj.hpp:17`.

**Tests:** run by me with `ctest -R adjoint_roe_flux`: 3/3 test cases and 636/636 assertions passed.
- **V1:** max relative error 7.40e-11 over 13 points.
- **V2:** max absolute error 8.43e-16.
- **V3:** ok.

The test coverage is adequate:
- **Kinks and branches:** V1 has hand-chosen points on:
  - the entropy-fix arm of b1 (fix1: l1≈0.0054 against δ≈0.234, margin 0.23)
  - the entropy-fix arm of b3 (fix3, the exact mirror of fix1)
  - the negative side of `abs(l2)` (neg_ut ut≈−0.23, mixed ut≈−0.060)
  - l1>0 (supersonic)

  I checked these margins by hand; all are far beyond 10h.
- **Threshold points:** V2/V3 add points exactly on ut=0 and on |l1|=δ.
- **Random domain:** ρ,p ∈ [0.8,1.25], u ∈ [0.1,0.4]. This keeps c̃ ≥ 0.947, so the random points stay 0.1 or more from every branch threshold.
- **No aliasing case is needed**, since the function has no index parameters.
- The test includes `verify.hpp` and sets no tolerance of its own.

**Findings:** none.

**Blocked checks:** two of my commands were denied because they needed approval and this session cannot grant it:
- **`verify.hpp` unmodified:** I couldn't confirm this by checksum against the sibling study trees. The test uses only the standard `v1_io`/`v2_io`/`v3_io` drivers, and its output shows the standard tolerance messages.
- **Branch margins:** I computed these by hand instead of with a script.

**Summary for reviewer_notes:** APPROVE: R1–R9 hold, reverse sweep is an exact mirror with recorded b1/b3, TBR/ARGS agree with independent analysis; V1 ≤ 7.4e-11 (13 pts incl. both entropy-fix arms and ut<0), V2 ≤ 8.4e-16, V3 ok incl. ut=0 and |l1|=δ points.