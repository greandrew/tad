## Review: piecewise_mix_adj — APPROVE

**Independent SSA/TBR agree: yes.** My SSA, written before opening the adjoint, matches the adjoint statement for statement. In order: `r` = hypot(x, y), `th` = atan2(y, x), `lo` = min(x, y), `hi` = max(y, z), `d` = abs(z − x). Then `b1`/`lo2` (`+x` | `+y`), `b2`/`hi2` (`+y` | `+z`), `b3`/`e` (`d − r` | `T(0)`), then `out`. The tie conventions `<=`, `>=`, `>=` match the forward function.
- **TBR:** all 8 locals are live because they are factors in the output statement's partials. There is no external state, so nothing is stored or snapshotted. `b1`–`b3` are recorded bools.
- **ARGS:** x, y, z are private; `out` is not listed. The adjoint's lines agree with this.

**Rules:** R1 ok · R2 ok · R3 ok · R4 ok · R5 n/a · R6 n/a · R7 ok · R8 ok · R9 ok
- **R1:** each local is assigned once on every path, inputs are never assigned, and `out` is assigned once.
- **R3:** the reverse order is `out, e, hi2, lo2, d, hi, lo, th, r`. The expression text is identical and the branches use the same recorded bools.
- **R4:** `b1`–`b3` are computed from `.v` and not re-evaluated in the reverse sweep. The library `min`/`max`/`abs` calls need no bool (DESIGN §7).
- **R7:** the constant arm is written `T(0)`, and `adj(e) = T(0)` consumes ē and pushes nothing, which is correct.
- **R8:** value copies are written `+x`/`+y`/`+z`, and the two R8 grep patterns find nothing.
- **R9:** registry `shared = []` and nothing is wrapped. There are no atomic, `__shfl`, `__sync` or `#if` tokens.
- **Shape:** the body is exactly TBR/ARGS lines, forward marker, reverse marker. The signature `(x, y, z, out)` follows §4.

**Math and kink coverage:** every math function used has a row in partials.md, and each row's notes are covered by a test point.
- hypot and atan2: the origin is excluded, and the atan2 jump has V1 points at y = ±1e-3 plus a V2/V3 point exactly on it.
- min, max, abs and the source branches: every kink (x=y, y=z, z=x, d=r) has V1 points at ±1e-3, about 83h from the kink and at least 0.2 from the other kinks (I checked each point by hand). V2/V3 also have points exactly on each kink and a triple tie.
- The test includes `verify.hpp` and states no tolerance of its own. Aliasing is n/a because there are no index parameters.

**Tests (run by me, host Release build):**
- V1: max rel err 9.42e-11 over 18 points
- V2: max abs err 4.44e-16, condition factor 1
- V3: ok
- 3/3 test cases and 214/214 assertions passed; `check_stale.py`: registry OK
- V4 not run: no CUDA tree is configured here.

**Findings:**
1. `src/adjoint/piecewise_mix_adj.hpp:7`, TBR line format (a format finding, not a reason to reject). The `b1` and `b2` items name inputs: "recorded once from x.v, y.v" and "recorded once from y.v, z.v". The TBR line should list locals and external state only. Fix: shorten those two items to `b1 (stmt 6) recorded (R4)` and `b2 (stmt 7) recorded (R4)`. The `b3` item names only locals (`d.v`, `r.v`), so it can stay or be shortened the same way for consistency.

**Not checked:** two commands were blocked by the permission sandbox (no approval was possible in this session).
- A `grep` of DESIGN.md: I read the file with the Read tool instead.
- A timestamp listing of `tests/adjoint/`: this was meant to confirm `verify.hpp` is unmodified. With no git history and no pristine copy, I couldn't verify that beyond seeing that the test includes it and uses only the `AAD_VERIFY_ADJOINT` macro.

**Summary for reviewer_notes:** SSA/TBR independently confirmed; R1–R9 clean; V1 9.4e-11 (18 pts, all 4 kinks + atan2 jump at ±1e-3), V2 4.4e-16, V3 ok; one format finding: TBR items b1/b2 name inputs (x.v/y.v/z.v).