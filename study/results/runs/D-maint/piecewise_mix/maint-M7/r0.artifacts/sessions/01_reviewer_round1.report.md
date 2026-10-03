## Review: piecewise_mix_adj — APPROVE

**Independent SSA/TBR agree: yes.** I worked these out from the forward function before opening the adjoint:
- **SSA, in order:** `r = hypot(x,y)`, `th = atan2(y,x)`, `lo = min(x,y)`, `hi = max(y,z)`, `d = abs(z-x)`. Then three recorded bools: `b1 = x.v<=y.v` picks `lo2 = +x | +y`; `b2 = y.v>=z.v` picks `hi2 = +y | +z`; `b3 = d.v>=r.v` picks `e = d-r | T(0)`. Then `hz = T(0.5)*z`, the call `wb = ba_weight(hz.v)` (adjoint `ba_weight_adj(hz, wb)`), and `out = r*lo + th*hi2 + d*lo2 + hi*e*wb`.
- **Liveness:** every local is live at its reverse position and SSA keeps it unchanged, so nothing needs storing or snapshotting. There is no loop and no external state.
- **Arguments:** x, y, z are all private; nothing is shared.
- **Math functions:** hypot, atan2, min, max and abs all have rows in partials.md. Their notes give these test points: kinks at x=y, y=z, z=x and d=r; the atan2 jump at y=0, x<0; and the origin, where hypot and atan2 partials are undefined.

The adjoint matches all of this, including the composite-call form for `ba_weight`.

**Rules:** R1 ok · R2 ok · R3 ok (the reverse sweep runs out, ba_weight_adj, hz, e, hi2, lo2, d, hi, lo, th, r with identical expression text and the same b1/b2/b3) · R4 ok (each bool is computed once from `.v`) · R5 n/a · R6 n/a · R7 ok (`T(0.5)`, `T(0)`) · R8 ok (the greps for `= x;` and `= x[` found nothing; copies use `+x`) · R9 ok (no atomic, `__shfl`, `__sync` or `#if` tokens; the registry's `shared` list is empty and nothing is wrapped). The signature `(x, y, z, out)` matches DESIGN §4. The body has exactly the TBR block and the two sweep markers.

**Tests (run by me):** `cmake --build build -j` then `ctest -R 'adjoint_(piecewise_mix|ba_weight)$' -V`.
- **V1:** max relative error 5.31e-11 (17 points) and 1.59e-10 on the B2 points (12 points).
- **V2:** max absolute error 4.44e-16 and 2.45e-16, condition factor 1.
- **V3:** ok for both specs.
- **ba_weight dependency:** V1 8.5e-16, V2 2.2e-16, V3 ok.
- **Registry:** `check_stale.py` reports "registry OK".

The test includes `verify.hpp` and sets no tolerance of its own. The domain keeps x in [0.5, 2], which avoids the origin and the atan2 cut. There are V1 points 1e-3 (at least 60h) either side of every kink, one V1 point just above the atan2 cut at x<0, and V2/V3 points exactly on each kink, on the triple tie and on the cut. No aliasing case is needed because there are no index parameters. I couldn't confirm that `verify.hpp` is unmodified: there is no git history or checksum to compare against, and it isn't listed in the registry.

**Findings:**
1. `src/adjoint/piecewise_mix_adj.hpp:12` — format finding (TBR line), does not reject. The items for b1, b2 and b3 name inputs ("recorded once from x.v, y.v") and add prose. The TBR line should name locals and external state only. Fix: shorten each to `b1 (stmt 6) recorded (R4)`, and the same for b2 and b3.
2. Outside the adjoint, not a rule violation: the forward doc comment is out of date. `src/forward/tierB/piecewise_mix.hpp:11` describes the last term as `m e`, but the code at line 49 computes `hi * e * ba_weight(S(0.5) * z)`. Fix: update the `@brief` above `// AAD-FORWARD-BEGIN` following doxygen-author. Editing above the marker does not change the hash.

**Summary for reviewer_notes:** APPROVE — mirror exact incl. ba_weight composite and b1/b2/b3; V1 ≤1.6e-10, V2 ≤4.4e-16, V3 ok; nit: TBR items cite inputs (x.v,y.v), forward @brief omits ba_weight factor.

One Bash command was blocked: a `cat` of the test file after a `cd`. There is no way to approve permission prompts in this session, so it was denied automatically. I read the test with the Read tool instead, so the review is complete. Only the extra greps chained to that command (for TBR conventions in other adjoints) were skipped.