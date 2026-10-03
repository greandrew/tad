## Review: piecewise_mix_adj — APPROVE

**Independent SSA/TBR agree: yes.** I worked out the SSA from the forward function alone before opening the adjoint, and it matches the adjoint statement for statement:
- **Forward sweep:** `r=hypot(x,y)`, `th=atan2(y,x)`, `lo=min(x,y)`, `hi=max(y,z)`, `d=abs(z-x)`; `b1=(x.v<=y.v)` → `lo2=+x|+y`; `b2=(y.v>=z.v)` → `hi2=+y|+z`; `b3=(d.v>=r.v)` → `e=d-r|T(0)`; `q=T(0.1)*r*d`; `out=r*lo+th*hi2+d*lo2+hi*e+q`. This includes the `q` term from the maintenance change.
- **TBR:** every local is single-assignment and never overwritten, so all stay live. The only other state is the three recorded bools. There is no external state and no loop, so nothing needs storing or snapshotting.
- **ARGS:** x, y and z are private, and the registry has `shared = []`. `out` is the scalar return, so it is correctly left off the ARGS line.
- **Math functions:** hypot, atan2, min, max and abs all have rows in `partials.md`.

**Rules:** R1 ok R2 ok R3 ok R4 ok R5 n/a R6 n/a R7 ok R8 ok R9 ok
- **R1, R3:** the reverse sweep (lines 28–37) is the exact mirror of lines 11–26. It uses the same expression text, the arms are mirrored as blocks under the same `b1/b2/b3`, and the library calls (`min`, `max`, `abs`, `atan2`, `hypot`) are re-expressed in `adj()` form.
- **R4:** each predicate is computed once from `.v` and never re-evaluated.
- **R7:** constants are written `T(0.1)` and `T(0)`. `adj(e) = T(0)` is a supported statement: `ad.hpp:65` consumes the seed and propagates nothing.
- **R8, R9:** grepping for bare `ad<T>` on a right-hand side, for `atomic`/`__shfl`/`__sync`/`#if`, and for `shared`/`std::` found nothing.
- **Signature:** `(ad<T>& x, ad<T>& y, ad<T>& z, ad<T>& out)` matches DESIGN.md §4.
- **Body and comment lines:** the body is exactly the TBR block plus the two sweep markers. It has exactly one `// TBR:` and one `// ARGS:` line. The TBR items say things like "recorded once from x.v, y.v". That mentions the inputs a bool is computed from, which is the same wording verified adjoints already use (`rational_adj`, `roe_flux_adj`), so it isn't an input listed as a live item. No format finding.

**Tests (run by me):**
- **Main spec:** V1 max rel err 4.09e-11 over 17 points; V2 max abs err 4.44e-16 (condition factor 1); V3 ok.
- **B2 spec:** V1 1.80e-10 over 12 points; V2 4.44e-16; V3 ok.
- **Overall:** 6/6 test cases and 407/407 assertions pass, and `check_stale.py` reports `registry OK`.
- **Kink coverage:** there are hand-chosen V1 points on both sides of x=y, y=z, z=x and d=r, each 1e-3 from the kink. That is ≥60h, since the test puts h at ≤1.6e-5, and every point is well clear of the other kinks. One point sits just above the atan2 cut (y=1e-3, x=−1). The V2/V3 points sit exactly on each kink, on the triple tie and on the atan2 cut.
- **Domain:** x ∈ [0.5, 2] keeps the random points away from the origin, where the hypot and atan2 partials are undefined, and away from the atan2 cut.
- **Harness:** the test includes `verify.hpp` and states no tolerance of its own. There's no aliasing case, which is fine because no indices are parameters.

**Findings:** none that block approval. Three observations:
1. `tests/adjoint/test_piecewise_mix.cpp:25`: the V1 point `{-1.0, 1e-3, 0.5}` lies outside the declared x domain [0.5, 2]. The function is defined there and the FD step only depends on the domain's size, so the check still holds. Optionally widen the x range or note the exception in the comment.
2. `src/forward/tierB/piecewise_mix.hpp:10–16`: the doc comment doesn't mention the new `+ q = 0.1·r·d` term. This is a documentation fix only, and it belongs above the marker so the hash doesn't change.
3. I couldn't confirm byte-for-byte that `verify.hpp` is unmodified, because the directory isn't a git repo. The test file doesn't override any tolerance.

**Blocked actions:** a few shell commands were denied automatically (a `cat` after `cd`, and grep pipelines with `head` or `${…}`). I got the same information with direct file reads and simpler commands, so nothing is missing from the review.

**Summary for reviewer_notes:** Independent SSA/TBR match (incl. new q term); R1–R9 clean, TBR/ARGS format ok; V1 4.1e-11 / 1.8e-10, V2 4.4e-16, V3 ok on both specs with every kink covered on both sides; minor: forward doc omits q, one V1 point outside declared x domain.