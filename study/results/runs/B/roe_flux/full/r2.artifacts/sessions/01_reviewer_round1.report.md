## Review: roe_flux_adj — APPROVE

**Independent SSA/TBR agree:** yes. I derived the same 35 statements in the same order (six `+q` value copies, `l2 = +ut`), the same two recorded bools (b1 and b3, computed from `.v`), and the same classification: qL, qR and F are all private, and nothing is shared. The adjoint needs no storage or snapshots. Both math functions have a row in partials.md, and each note in those rows is covered by a test point:
- **sqrt:** the singularity at 0 is out of reach because ρ>0 and c̃²>0.
- **abs:** the kink is at ut=0. The kinks of abs(l1) and abs(l3) can't be reached inside the |λ|≥δ arm.

**Rules:** R1 ok · R2 ok · R3 ok · R4 ok · R5 n/a · R6 n/a · R7 ok · R8 ok · R9 ok
- **Structure:** the body is exactly the TBR line, the ARGS line, the forward marker and the reverse marker.
- **Signature:** matches §4, `(ad<T> (&qL)[3], ad<T> (&qR)[3], ad<T> (&F)[3])`.
- **Mirror (R3):** every reverse statement (lines 56–90) has the same expression text as its forward counterpart and as the source, in exact reverse order. Both branch arms reuse b1/b3 and are never re-evaluated.
- **No copies (R8):** every value copy is written `+x`.
- **Shared leaves (R9):** there is no `aad::shared`, which matches the registry's `shared = []`.
- **TBR/ARGS lines:** exactly two comment lines. The TBR line lists locals and F as external output state. The ARGS line is in signature order and correct.
- **Constants:** `constexpr double roe_gamma/roe_eps` inside the forward sweep copies the forward's constexpr scalars and is only used through `T(...)`. §9 allows constexpr scalars, so I didn't count it as a finding.
- **Checks I did by reading:** the permission hook blocked a combined diff/grep command, so I did the mirror comparison and the R8/R9 token checks by reading the file line by line.

**Test coverage:**
- It includes `verify.hpp` and sets no tolerance of its own. The repo isn't a git checkout, so I couldn't diff `verify.hpp` against a clean copy.
- Every input domain keeps ρ and p positive.
- The random domain always takes b1=b3=true with l1<0, l3>0 and ut≥0.2. The hand-chosen V1 points cover the other cases. I recomputed the margins for the two Harten points: 0.115 and 0.126 from the switch, against 10h≈4e-5.
  - the Harten fix with l1<0 and with l1>0, plus their mirror cases for l3
  - ut<0
  - supersonic flow in both directions
  - Sod's states with ut=0.05
- The V2/V3 points include two where ut==0 exactly.
- No indices are parameters, so no aliasing case is needed.

**Tests (run by me, Release host build):**

| Function | V1 | V2 | V3 | V4 |
|---|---|---|---|---|
| roe_flux | pass, max rel err 1.35e-09 (16 points, 3 outputs) | pass, max abs err 1.78e-15 (condition factor 1) | ok | not run (no CUDA tree configured) |

679 of 679 assertions passed, and `check_stale.py` reports "registry OK".

**Findings:** none.

**Summary for reviewer_notes:** Independent SSA/TBR match; exact mirror with recorded Harten bools b1/b3, no R1–R9 violations; V1 1.35e-9 (16 pts incl. both Harten arms, both abs signs, ut<0), V2 1.8e-15, V3 ok; V4 not run.