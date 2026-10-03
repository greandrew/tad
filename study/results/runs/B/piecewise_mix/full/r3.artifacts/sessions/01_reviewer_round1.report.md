## Review: piecewise_mix_adj — APPROVE

The adjoint is correct and follows the rules, and all three verification tests pass when I run them. There are no findings.

Independent SSA/TBR agree: **yes**. What I wrote down before opening the adjoint matches it statement for statement:
- **Forward sweep:** five library-call locals in the forward's order (`r, th, lo, hi, d`), then three `if` statements recorded in `b1, b2, b3`, then `out`.
- **Reverse sweep:** `out` first, then the branches in the order `b3, b2, b1`, then `d, hi, lo, th, r`.
- **Liveness:** every local is live until `out`, and nothing needs storing or snapshotting.
- **Arguments:** `x`, `y` and `z` are all private; the registry's `shared` list is empty.
- The only difference is placement: the adjoint declares `lo2`/`hi2`/`e` just before each bool, matching the forward. It has no effect on meaning.

Rules: R1 ok R2 ok R3 ok R4 ok R5 n/a R6 n/a R7 ok R8 ok R9 ok
- **R1:** `lo2`, `hi2` and `e` are each assigned once in either arm; inputs are never assigned; `out` is assigned once.
- **R3:** each reverse statement uses exactly the same expression text as its forward statement. The `e = T(0)` arm is mirrored as `adj(e) = T(0)`, as earlier approved adjoints do, and it builds cleanly under `-Werror`.
- **R4:** the three `if` conditions are computed once from `.v` into `b1`–`b3` and never re-evaluated. `min`, `max` and `abs` are library calls, so they need no recorded bool.
- **R8:** value copies are written `+x`, `+y`, `+z`, and no bare `ad<T>` appears on any right-hand side.
- **R9:** no atomic, warp or `#if` tokens, and nothing is wrapped in `aad::shared`, which is correct because `shared = []`.
- **Signature:** `(x, y, z, out)` follows the §4 mapping.
- **TBR/ARGS block:** exactly two lines. The TBR line names locals only and the ARGS line names only `x, y, z`, without the `out` return value, so there is no format finding.

Every math function used (hypot, atan2, min, max, abs) has a row in `partials.md`, and each kink or domain limit in those rows is covered in the test:
- **hypot/atan2 at the origin:** the random domain keeps y ≥ 0.2, so the origin is never reached.
- **atan2 jump at y = 0, x < 0:** the two points with y < 0 are either at x > 0 or 0.6 away from the jump.
- **Branch and tie kinks:** every V1 hand point is 1e-3 from its kink, and for d = r at least 1e-3 along every axis. That is about 80h, well over the 10h minimum, and far from the other kinks. The kinks are x = y (`min` and `b1`), y = z (`max` and `b2`), z = x (`abs`) and d = r (`b3`), with both arms of `b1`, `b2` and `b3` covered.
- **Exact ties:** V2/V3 put points exactly on each tie, including d = r, which is exact in floating point (r = 1.25), and the triple tie x = y = z.
- **Aliasing:** not applicable, since the function takes no index parameters.
- The test uses only `verify.hpp` and sets no tolerance of its own.

Tests (I ran a full rebuild with no errors or warnings, then `ctest -R adjoint_piecewise_mix -V`):
- **V1** (finite difference): max rel err 9.29e-11 over 18 points
- **V2** (dot product): max abs err 8.88e-16, condition factor 1
- **V3** (contract): ok
- 224 of 224 assertions passed, and `tools/check_stale.py` reports "registry OK".

Findings: none.

Two limits on this review:
- I could not confirm that `tests/adjoint/verify.hpp` is byte-for-byte unmodified. There is no reference hash, and I kept Bash to building and running. An `ls`/`grep` I tried in order to locate files was blocked by the permission policy. I found the files by reading the registry instead, so the review itself was not affected.
- Two of the V1 points have y < 0, outside the declared y range [0.2, 2]. They were chosen deliberately to avoid the atan2 jump, and they pass.

Summary for reviewer_notes: Independent SSA/TBR agree (8 live locals, b1–b3 recorded, x/y/z private); exact mirror, R1–R9 and TBR/ARGS format clean; V1 9.3e-11, V2 8.9e-16, V3 ok; kinks x=y, y=z, z=x, d=r covered at ~80h on both sides, exact ties in V2/V3, atan2 jump and origin kept out by the domain.