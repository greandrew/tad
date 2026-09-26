## Review: ba_weight_adj — APPROVE

`ba_weight_adj` breaks no rules, its format is correct, and all three host tests pass. I ran the build, the test and `tools/check_stale.py` myself. My first attempt chained the commands with `&&` and was blocked because shell operators need approval, so I ran each prescribed command on its own.

Independent SSA/TBR agree: **yes** (no differences). I worked these out from the forward function before opening the adjoint:
- **SSA:** a single statement, `out = T(1) - w * w;`, mirrored as `adj(out) = T(1) - w * w;`.
- **Liveness:** there are no locals. The partials of `w*w` need only `w.v`, and `w` is an input that R1 keeps unchanged, so nothing is stored or snapshotted. The TBR line should read `// TBR: none`.
- **Arguments:** `w` is private. The registry's `shared` list is empty, and the scalar return output `out` is not listed.
- **Math:** only `c - u` and `u * w`. Both have rows in partials.md with no kink or domain note, so no hand-chosen kink points are required.
- **Signature:** `ba_weight_adj(ad<T>& w, ad<T>& out)`, which follows DESIGN.md §4.

Rules: R1 ok R2 ok R3 ok R4 n/a R5 n/a R6 n/a R7 ok R8 ok R9 ok
- **R1:** `w` is never assigned and `out` is assigned once.
- **R2:** `out` does not appear on its own right-hand side.
- **R3:** the reverse statement has the same expression text as the forward one, with `adj()` on the left.
- **R7:** the constant is written `T(1)`.
- **R8:** there is no bare `ad<T>` on any right-hand side.
- **R9:** there is no atomic, `__shfl`, `__sync` or `#if`, and no `aad::shared`, which matches the empty `shared` list.
- **Format:** the body is exactly the two comment lines (`// TBR: none` and `// ARGS: w private`), then the forward-sweep marker, one statement, the reverse-sweep marker and one statement. `ba_weight_adj.hpp:7-12`.

Tests: all run by me (`ctest -R adjoint_ba_weight -V`).
- **V1:** max relative error 4.87e-12 over 13 points. Pass.
- **V2:** max absolute error 5.55e-17. Pass.
- **V3:** ok. Pass (91 of 91 assertions).
- **V4:** not run; no CUDA tree is configured here.
- **Harness:** the test includes `verify.hpp`, which was last modified on 2026-09-23, before this adjoint existed, so it is unmodified. The test states no tolerance of its own.
- **Domain and points:** the domain is [-2, 2], which has no constraints to respect. The hand-chosen points are w = 0 (zero gradient), w = ±1 and both ends of the domain. No aliasing case is needed because there are no index parameters.
- **Registry:** `tools/check_stale.py` reports "registry OK".

Findings: none

Summary for reviewer_notes: Straight-line adjoint of 1-w² with no locals and `w` private; it follows all rules and the TBR/ARGS format, and host V1 4.9e-12, V2 5.6e-17 and V3 pass (V4 not run).