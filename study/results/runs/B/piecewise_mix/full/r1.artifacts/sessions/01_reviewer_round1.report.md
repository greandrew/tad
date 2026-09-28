## Review: piecewise_mix_adj — APPROVE

I approve this adjoint. It matches my own derivation statement for statement, follows every rule, and passes all three host checks. There is one small format issue in the TBR comment line, which does not block approval.

**Independent SSA/TBR agree: yes.** I worked out my own version from the forward function before opening the adjoint:
- **SSA:** `r = hypot(x,y)`, `th = atan2(y,x)`, `lo = min(x,y)`, `hi = max(y,z)`, `d = abs(z-x)`. Then three branches, each with a recorded bool computed from `.v`: `lo2 = +x/+y`, `hi2 = +y/+z`, and `e = d - r / T(0)`. Then `out = r*lo + th*hi2 + d*lo2 + hi*e`.
- **TBR:** every local is live because the final statement's partials read all of them; `b1..b3` are recorded bools. Nothing is stored, snapshotted or external.
- **ARGS:** `x private; y private; z private`.

The adjoint's two sweeps are identical to mine. The only differences are the TBR statement numbering and how the items are grouped.

**Rules:** R1 ok · R2 ok · R3 ok · R4 ok · R5 n/a · R6 n/a · R7 ok · R8 ok · R9 ok
- **R1:** `lo2`, `hi2` and `e` are declared ahead of their branch, as in the forward, and assigned once in each arm. Inputs are never assigned and `out` is assigned once.
- **R3:** the reverse sweep mirrors the forward in exact reverse order, with the same expression text and the same `b3`, `b2`, `b1`. The mirror of `e = T(0)` is `adj(e) = T(0)`, which `ad.hpp:65` defines as "consume the seed, push nothing".
- **R4:** `b1`, `b2` and `b3` are computed once from `.v` and never re-evaluated. The `min`, `max` and `abs` library calls re-select on leaves that don't change, as partials.md says, so they need no recorded bool.
- **R8:** the grep for bare `ad<T>` copies found nothing; value copies are written `+x`.
- **R9:** no `atomic`, `__shfl`, `__sync` or `#if` tokens. The registry's `shared` list is `[]` and nothing is wrapped in `aad::shared`.
- **Signature:** `(x, y, z, out)` follows DESIGN §4. The ARGS line matches my classification and correctly leaves out the scalar return `out`.

**Math functions:** `hypot`, `atan2`, `min`, `max`, `abs` and basic arithmetic. Each has a row in partials.md, and each kink or domain note there has a test point:
- **V1:** points sit 1e-3 (at least 80h) on both sides of the kinks x=y, y=z and z=x. They also bracket d=r in both the z>x and z<x arms, and the atan2 jump at y=0, x<0.
- **V2/V3:** points sit exactly on each tie, on the triple tie x=y=z, and on d=r (checked exactly: `hypot(0.75, 1) = 1.25`). They also cover y=±0 on the atan2 cut.
- The origin, where `hypot` and `atan2` partials are NaN, is never used as a point.

The test sets no tolerance of its own. No aliasing case is needed because there are no index parameters.

**Tests (run by me, host Release tree):**
- V1 max relative error 9.42e-11 over 20 points: pass.
- V2 max absolute error 2.22e-16, condition factor 1: pass.
- V3: pass.
- 250/250 assertions pass, and `check_stale.py` reports "registry OK".
- **V4 (device) was not run:** I only ran the host tree and did not configure the CUDA trees.

**Two things I could not do:**
- I could not confirm that `tests/adjoint/verify.hpp` is byte-for-byte unmodified. The hash comparison was denied because the command's shell syntax needed approval. I only checked that the test includes it and adds no tolerance of its own.
- My first attempt to list the adjoint directory was also denied (a `cd` plus a relative path). I read the file by its absolute path instead.

**Findings:**
1. **Format, does not block approval** — `src/adjoint/piecewise_mix_adj.hpp:9`. The TBR line bundles several locals into one item (`r, th, lo, hi, d (stmts 1-5) live`) and adds prose inside items (`recorded once from x.v, y.v, live (R4)`). The normative format asks for one `;`-separated item per local. Fix: `// TBR: r (stmt 1) live; th (stmt 2) live; lo (stmt 3) live; hi (stmt 4) live; d (stmt 5) live; b1 (stmt 6) recorded once (R4); lo2 (stmt 6) live; b2 (stmt 7) recorded once (R4); hi2 (stmt 7) live; b3 (stmt 8) recorded once (R4); e (stmt 8) live`. The ARGS line is correct.

**Summary for reviewer_notes:** APPROVE — mirror matches independent SSA, 3 recorded bools from .v, all kinks/ties/atan2 cut covered by tests; V1 9.4e-11, V2 2.2e-16, V3 ok (host; V4 not run); minor TBR-format finding (grouped items, line 9).