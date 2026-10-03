## Review: piecewise_mix_adj — APPROVE

**Independent SSA/TBR agree: yes.** Before opening the adjoint I worked it out myself from the forward function:
- **Steps:** `r = hypot(x,y)`, `th = atan2(y,x)`, `lo = min(x,y)`, `hi = max(y,z)`, `d = abs(z−x)`, then the three source-level branches (`lo2` on `x<=y`, `hi2` on `y>=z`, `e` on `d>=r`), then the return.
- **TBR:** every local is assigned once and the inputs are passed by value and never overwritten. So every local is still live at its reverse position and nothing needs storing or snapshotting. The three `if` conditions need recorded bools. The library `min`/`max`/`abs` calls need none (DESIGN §7).
- **Arguments:** x, y and z are all private scalars, and the return becomes a trailing `out`.
- **Math functions:** all five (`hypot`, `atan2`, `min`, `max`, `abs`) have rows in `partials.md`. Their notes turn into test points: ties take the first argument, `abs` uses sign(0)=+1, `hypot`/`atan2` are undefined at the origin, and `atan2` jumps on its branch cut (y=0, x<0).

**The adjoint, `src/adjoint/piecewise_mix_adj.hpp`:**
- **Body:** just the TBR/ARGS block, the forward sweep and the reverse sweep.
- **Signature:** `(x, y, z, out)`, as §4 requires.
- **Bools:** `b1`/`b2`/`b3` are recorded once from `.v` at the position of each forward `if`.
- **Copies:** the plain copies are written as `+x`, `+y`, `+z`, never as struct copies.
- **Reverse sweep:** lines 26–34 are the exact mirror of lines 10–24 in reverse order, and the branches come back as blocks under the same bools.
- **Zero arm:** `adj(e) = T(0)` only clears `e.a`, which is the correct mirror.
- **Partials:** checked by hand. The 8 contributions from the return statement, the e arm (adds `ē` to `d̄`, subtracts it from `r̄`), the selects, `abs` (`±s·d̄` into z and x), `atan2` (x/(x²+y²) and −y/(x²+y²)) and `hypot` (x/r, y/r) all match.
- **TBR line (line 7):** names only locals and recorded bools. "recorded once from x.v, y.v" is the wording used in `examples.md`, not extra prose. It is one line with `;`-separated items.
- **ARGS line (line 8):** `x private; y private; z private`, in signature order, with `out` left off. Both lines are in the normative format.

**The test, `tests/adjoint/test_piecewise_mix.cpp`:**
- It includes `verify.hpp` and sets no tolerance of its own.
- The domain is [−2,2]³. The origin is excluded by note, and no hand point is at or near it.
- Every kink (x=y, y=z, z=x, d=r) has V1 points 1e-3 away on both sides, about 83h with h ≈ 1.2e-5, and far from the other kinks. d=r is covered with both z<x and z>x, using 3-4-5 triangles. The V1 points with x<0 stay off the `atan2` cut.
- V2/V3 points sit exactly on each kink, on the triple tie x=y=z, and on the `atan2` cut.
- No aliasing case is needed, because there are no index parameters.

**Tests, as run by me** (full build, then `ctest -R adjoint_piecewise_mix -V`):
- V1 max rel err 9.42e-11 over 20 points
- V2 max abs err 4.44e-16, condition factor 1
- V3 ok
- `check_stale.py`: registry OK
- V4 not run (no CUDA tree configured).

**Findings:** none.

**Blocked:** I couldn't confirm that `verify.hpp` is unmodified. The repo has no reference hash for it, and comparing it against the other study trees needed approval, which this session can't get. Its sha256 is `933ed317…7df7f`. The test file itself contains no tolerance overrides.

**Summary for reviewer_notes:** Independent SSA/TBR agree (all locals live, b1–b3 recorded from .v, x/y/z private); exact mirror, R1–R9 and TBR/ARGS format clean; V1 9.4e-11, V2 4.4e-16, V3 ok, with every kink covered at ~83h for V1 and exactly on each kink and the atan2 cut for V2/V3; verify.hpp integrity not hash-checked (permission blocked).