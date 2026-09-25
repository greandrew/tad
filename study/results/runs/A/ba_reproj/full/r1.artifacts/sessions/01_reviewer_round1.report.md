## Review: ba_reproj_adj — APPROVE

**Independent SSA/TBR agree:** yes. I wrote my SSA list, liveness conclusions and argument classes from the forward function alone, before opening the adjoint:
- **SSA:** p0–p2, theta2, recorded `b1 = theta2.v > T(0)`, the rotation arm (theta, c, s, v0–v2, vp, y0–y2), the first-order arm (y0–y2), then u0, u1, rsq, dist, err[0], err[1].
- **Liveness:** everything is live under SSA. There are no loops and no external state updated in place, so nothing is stored or snapshotted.
- **Arguments:** cam and X shared-scattered (the registry lists `shared = ["cam","X"]`); w private; err private, as array output slots; feat is R7 data.
- **Math used:** sqrt, cos, sin, `/`, `*`, `+`, `-`. The branch keeps sqrt away from its inf partial at 0; y2 ≠ 0 is a domain constraint.

The adjoint's `// TBR:` and `// ARGS:` lines match all of this, including the statement numbering (1–24).

**Rules:** R1 ok · R2 ok · R3 ok · R4 ok · R5 n/a · R6 n/a · R7 ok · R8 ok · R9 ok

- **Body shape:** the body is exactly the two comment lines, the forward sweep and the reverse sweep. The ARGS line is in signature order (cam, X, w, err): it leaves out feat (no adjoint) and has no scalar return output.
- **Signature:** matches DESIGN §4. Arrays become `ad<T> (&)[N]` in place, feat stays `const T (&)[2]` in its position, and err is a pure output with each element written once.
- **R1:** every output is written once. y0–y2 are assigned once in each arm. theta, c, s, v0–v2 and vp are declared ahead of the branch so the mirror arm can read them; on the else path they are neither assigned nor read. The default constructor zeroes `.a` (`ad.hpp:25`), so accumulating into them is safe.
- **R3:** I compared all 24 statement pairs as text (forward 17–45 against reverse 47–72). They are identical, in reversed order, with both arms mirrored under the same `b1`.
- **R4:** `b1` is computed once from `theta2.v` and not re-evaluated.
- **R7:** constants are `T(1)`; feat is plain `T`.
- **R8:** the grep for `= [a-z_]*;` and `= [a-z_]*\[` finds nothing.
- **R9:** no atomic, `__shfl`, `__sync` or `#if` tokens. All 54 element uses of cam and X in the body are `aad::shared(...)`; the only bare `cam[11]` and `X[3]` are in the signature. w and err are never wrapped.

**Test (`tests/adjoint/test_ba_reproj.cpp`):**
- It includes `verify.hpp` and states no tolerance of its own. verify.hpp's tolerances match DESIGN §9, and its mtime (Sep 23) is older than this derivation.
- The domain keeps y2 above about 2.8, so the divisions by y2 are safe.
- The V1 hand-chosen points have |r| = 1e-3, about 550h from the branch at r = 0 (h ≈ 1.8e-6).
- The else arm (r == 0 exactly) is tested in V2 and V3 only. DESIGN §9:294–296 allows V2/V3 points exactly on a branch, and this arm has no interior where a V1 point could sit 10h away.
- No aliasing case is needed: the function takes no index parameters, and cam and X are separate arrays.

**Tests, as run by me:** built, then ran `ctest -R adjoint_ba_reproj -V`:
- V1 max relative error 1.66e-10 (11 points, 2 outputs)
- V2 max absolute error 8.88e-16
- V3 ok
- 829 of 829 assertions passed.

V4 (device) was not run.

**Not run — permission denied:** `python3 tools/check_stale.py` was blocked because the session can't approve commands, so I did not check the forward hash in the registry myself. An earlier combined grep/find was also blocked; I redid its checks with simpler read-only commands.

**Findings:** none.

One optional point, not a rule violation: lines 2–7 of the adjoint file carry a six-line `//` header, where the other adjoints use a single line. It sits outside the body and is not Doxygen, so no rule applies to it.

**Summary for reviewer_notes:** Independent SSA/TBR agrees; mirror checked statement by statement including both b1 arms; cam and X wrapped in aad::shared at every use as the registry requires; V1 1.7e-10, V2 8.9e-16, V3 ok; else arm (r == 0) covered in V2/V3 as DESIGN §9 allows.