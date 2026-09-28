## Review: roe_flux_adj — APPROVE

**Independent SSA/TBR agree:** yes, with one difference in argument classes. My SSA list (38 statements) matches the adjoint statement for statement: identity copies `+q[k]` for rL…pR and `l2 = +ut`, then EL…w3 and F[0..2]. The two Harten predicates are recorded once from `.v` as `b1`/`b3`. The function is straight-line, so every local stays live, and there is no storage and no snapshot. F is a pure output (every element written once, never read). My own first guess for the arguments was qL/qR private; the registry lists `shared = ["qL", "qR"]` and the adjoint follows it. That is right for a one-thread-per-interface finite-volume sweep, where a cell is qR of one interface and qL of the next, so both are shared-scattered. Math used: `sqrt` (rL, rR > 0 and a positive sound-speed argument) and `abs` (the contact wave has a kink at ut = 0). The Harten switches |l1| = δ and |l3| = δ are C¹ but still get test points in both arms.

**Rules:** R1 ok · R2 ok · R3 ok · R4 ok · R5 n/a · R6 n/a · R7 ok · R8 ok · R9 ok
- **R1:** each local is assigned once per path; `s1`/`s3` are declared ahead and set once in each arm. Inputs are never assigned and each F[k] is assigned once.
- **R3:** I compared all 35 forward/reverse pairs by hand (my scripted diff was blocked by the tool policy). The expression text is identical, the order is exactly reversed, both branches reuse `b1`/`b3`, and the snapshot copies are mirrored as `adj(rL) = +aad::shared(qL[0])`.
- **R7:** constants are `constexpr double` used as `T(roe_gamma - 1.0)`, `T(0.5)`, `T(2)`, which DESIGN §8 allows and other adjoints already do.
- **R8:** there are no bare `ad<T>` values on any right-hand side.
- **R9:** there are no atomic, `__shfl`, `__sync` or `#if` tokens. All 12 uses of qL/qR, in both sweeps, are wrapped in `aad::shared(...)`, and F is not wrapped.
- **Shape and signature:** the body is exactly the TBR/ARGS lines followed by the two sweep markers. The signature `(ad<T>(&qL)[3], ad<T>(&qR)[3], ad<T>(&F)[3])` matches DESIGN §4.
- **TBR/ARGS format:** exactly two lines and no inputs on the TBR line. ARGS reads `qL shared-scattered; qR shared-scattered; F private`, in signature order. Listing F on the TBR line as "pure output slots … no snapshot" follows the existing verified adjoint `ba_reproj_adj`.

**Tests (run by me):** `ctest -R adjoint_roe_flux -V` passed 3 test cases with 3266 assertions.
- **V1:** max relative error 3.0e-12 to 2.0e-11 across the 7 cases.
- **V2:** max absolute error ≤ 5.3e-15, condition factor 1.
- **V3:** ok in all 7 cases.
- **Registry:** `check_stale.py` reports "registry OK".
- **V4:** not run. There is no CUDA build tree here and `ctest -N -R cuda_` finds no device tests.

What the test covers:
- It includes `verify.hpp` and sets no tolerance of its own. I did not hash `verify.hpp` against a reference, but the test only calls the standard `v1_io`/`v2_io`/`v3_io` drivers.
- Every case keeps ρ, p > 0.
- Contact kink: V1 points at ut = ±0.01, far more than 10h ≈ 2.4e-6 from the kink; V2/V3 also test ut = 0 exactly.
- Harten switches: both arms are covered for l1 and l3 with both signs, at 0.8c and 1.2c ± ~0.01. There are also supersonic, subsonic and shock-tube cases.
- No aliasing case is needed because all indices are constants.

**Findings:** none.

**Summary for reviewer_notes:** Mirror, R1–R9, shared wrapping of qL/qR and the TBR/ARGS lines all check out; V1 ≤ 2e-11, V2 ≤ 5.3e-15 and V3 pass in 7 flow regimes, with test points at the contact kink and in both arms of both Harten switches; V4 not run (no CUDA tree).