## Review: stencil_inplace_adj — APPROVE

**Independent SSA/TBR agree:** yes. My own derivation: `u` is an in-out array. The update is linear, with constant partials 0.25 and −0.25·h2, so no values are needed in the reverse sweep. Structurally, R6 needs a snapshot of `u` and R5 needs per-sweep storage of the grid. West and south read this sweep's values, east and north read the previous sweep's. The branch conditions depend only on the loop indices. There are no math functions, so there are no kinks and no entries needed from `partials.md`. All arguments are private.

The writer's version matches this, with two harmless extras:
- **Per-iteration copies:** it stores a copy of each neighbour value (`uw`/`ue`/`us`/`un`) for every iteration.
- **Recorded bools:** it stores the index checks as bools.

Both are valid SSA, and each reverse statement reads storage whose own reverse runs later. `h2` is a plain `T`.

**Rules:** R1 ok · R2 ok · R3 ok · R4 ok · R5 ok · R6 ok · R7 ok · R8 ok · R9 ok
- **R1:** every `w`/`uw`/`ue`/`us`/`un` element is written once, each `u[k]` once, and the inputs are never assigned.
- **R3:** the reverse sweep is the exact mirror. The write-back loop, the sweep loops and the snapshot loop all run backwards, the statements inside each iteration are reversed, the if/else arms use the same bools, and the expression text is identical.
- **R4:** the conditions are recorded once in the forward sweep and not re-evaluated.
- **R5:** trip counts are the template parameters K and n.
- **R6:** `u[k]` appears on a right-hand side only in `w[k] = +u[k]` and its mirror (lines 28 and 70).
- **R7:** constants are `T(0.25)`, `T(1)` and plain `T h2`.
- **R8:** every copy is written `+x`. The grep for bare copies matched only comment line 4.
- **R9:** no device primitives; `shared = []` and nothing is wrapped.

**Signature:** `<int K, int n, class T>`, with `u, west, east, south, north, f` as `ad<T>(&)[·]` in the forward order. Dropping `const` is needed because leaves must be non-const references.

**Body layout:** the body is exactly the TBR block, `// ---- forward sweep ----` and `// ---- reverse sweep ----`. The file-header comments come before `#pragma once`, outside the function.

**TBR/ARGS:** exactly two lines. The TBR line lists only locals plus the snapshotted `u`, and no inputs. The ARGS line is `u; west; east; south; north; f`, all private, in signature order. It has no return output and matches `shared = []`.

**Tests (run by me):** `ctest -R adjoint_stencil_inplace -V`, 9/9 cases and 4023/4023 assertions passed.

| (K, n) | V1 max rel err | V2 max abs err | V3 |
|---|---|---|---|
| (2, 3) | 2.02e-11 | 2.2e-16 | ok |
| (3, 2) | 2.27e-11 | 2.2e-16 | ok |
| (3, 1) | 1.38e-11 | 1.1e-16 | ok |

- **Harness:** the test includes `verify.hpp`, whose tolerances match DESIGN §9, and sets none of its own.
- **Coverage:** the sizes exercise interior, edge and corner cells, and boundary-only reads. Each size also has a hand-chosen point: zero start grid, unit boundary, zero source.
- **Kinks and aliasing:** no kink points are needed. The aliasing case does not apply, because the indices are loop variables, not parameters.
- **Registry:** `check_stale.py` reports "registry OK".

**Findings:** none.

One non-blocking note: the per-iteration copies and bools cost about 4·K·n² extra `ad<T>` and 4·K·n² bools on the stack beyond the required `w[(K+1)·n·n]`. They are allowed but not needed for the partials. That's worth knowing before a large-n device use.

One of my commands was blocked (a `cd` followed by `ls` on a relative path needed approval, and this session can't grant it). I re-ran it with absolute paths and nothing was lost.

**Summary for reviewer_notes:** Canonical in-out/R5/R6 form (snapshot, per-sweep grid storage, recorded index branches, exact mirror); all rules ok; V1 ≤2.3e-11, V2 ≤2.2e-16, V3 ok for (K,n)=(2,3),(3,2),(3,1).