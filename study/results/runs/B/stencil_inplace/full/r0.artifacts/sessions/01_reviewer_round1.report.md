## Review: stencil_inplace_adj — APPROVE

I'm approving it. Every rule (R1–R9) holds and V1, V2 and V3 all pass. There is one small format problem in the `// TBR:` comment line, which should be fixed but doesn't block approval.

**Independent SSA/TBR agree: yes.** I worked through the forward function before opening the adjoint:
- **SSA:** the adjoint uses the same structure I arrived at. `U[K+1][n*n]` holds the cell values after each sweep, and `U[0]` is filled by the snapshot `+u[k]`. In each sweep, the west and south neighbours are read from `U[s+1]` (already updated this sweep) and the east and north neighbours from `U[s]`. `u` is written once at the end, and `h2` is a plain `T`.
- **TBR:** every update is linear with constant partials (0.25 and −0.25·h2), so the reverse sweep needs no stored values. Per-sweep storage is still required so each value has its own adjoint slot.
- **Differences from my version:** the writer added per-iteration neighbour locals `uw/ue/us/un[s][k]` and recorded bools `bw/be/bs/bn[s][k]`. That is the standard branch form applied to the source's `?:` reads, and it's correct. It is more storage than strictly necessary: (5K+1)·n² `ad<T>`, which is fine at the test size.
- **ARGS:** all six arrays are private, the registry has `shared = []`, and nothing is wrapped in `aad::shared`. This matches my classification.
- **Math:** only `+ - *`, all in partials.md, so there are no kinks. The four branch conditions depend only on cell indices, never on values.

**Rules:** R1 ok · R2 ok · R3 ok · R4 ok · R5 ok · R6 ok · R7 ok · R8 ok · R9 ok
- **R1:** every `U`, `uw…un` and `b*` element is assigned once per path. `u[k]` is written once (line 41), and the input arrays are never assigned.
- **R3:** the reverse statements repeat the forward expression text exactly (lines 37↔48, 36↔49, 34↔50, 32↔51, 30↔52, 41↔43, 24↔56). All loops run backwards, and branches use the same recorded bools.
- **Ordering:** every use of `U[s+1][k]` (by `uw` at k+1, `us` at k+n, `ue`/`un` in sweep s+1, and the final write to `u`) is processed earlier in the reverse sweep, as it must be.
- **R4:** the bools are recorded in the forward sweep and not re-evaluated in reverse. They come from integer indices, since nothing depends on values.
- **R6:** `u[k]` appears on a right-hand side only in its snapshot (lines 24 and 56). `adj(u[k])` consumes the seed and `adj(U[0][k]) = +u[k]` then replaces `.a` with the pre-state adjoint, as the in-out contract requires.
- **R7:** constants are written `T(0.25)`, `T(1)` and `T((n+1)*(n+1))`.
- **R8:** the grep for bare-copy patterns found nothing, and every copy is written `+x`.
- **R9:** no `atomic`, `__shfl`, `__sync`, `#if` or `shared` tokens appear.
- **Signature:** `<int K, int n, class T>` matches the forward's `<int K, int n, class S>`, and every array keeps its position as `ad<T> (&)[N]`. `ad<T>` zeros `.a` when default-constructed (ad.hpp:25), so the local arrays start clean.

**Tests (as run by me):** `ctest -R adjoint_stencil_inplace`, 3/3 test cases and 3310/3310 assertions passed.
- **V1:** max relative error 2.27e-11 over 10 points, all 9 outputs.
- **V2:** max absolute error 2.22e-16.
- **V3:** ok (in-out slot adjoints equal on the second call, pure-input adjoints doubled).

The test includes `verify.hpp` and sets no tolerance of its own, and the tolerances in `verify.hpp` match DESIGN §9. The repo isn't under git, so I couldn't diff `verify.hpp` against a baseline to confirm it is unmodified.

The test uses K=3 so state carries across sweeps, and n=3 so every arm of the four index conditions is taken. The domains are unconstrained, which is right for a linear function. The two hand-chosen points are a harmonic fixed point and a Poisson start from rest. No kink points are needed, and no aliasing case either, because no index is a parameter.

**Build note:** my first build command was blocked automatically because it chained commands with shell operators, and approval isn't available in this session. I re-ran it as separate plain `cmake --build` and `ctest` commands, which worked. The results above come from those runs.

**Findings:**
1. **Format finding, `src/adjoint/stencil_inplace_adj.hpp:11`:** the `// TBR:` line has prose beyond its `;`-separated items. The last item, "update linear, no partial needs a stored value", names no local or external state. The `u` item also carries extra prose: "read only in its snapshot and written once (stmt 7)".
   - **Fix:** remove the final item and shorten the `u` item to `u[k] snapshotted into U[0][k] before update (R6)`. The line would read: `// TBR: h2 (stmt 0) plain T constant (R7), live; u[k] snapshotted into U[0][k] before update (R6); U[s][k] stored per sweep (R5); uw[s][k], ue[s][k], us[s][k], un[s][k] stored per iteration (R5); bw[s][k], be[s][k], bs[s][k], bn[s][k] recorded per iteration (R4, R5)`.
   - This doesn't cause rejection on its own, but the rules say it should not be treated as harmless.

**Summary for reviewer_notes:** Gauss–Seidel in-place grid stored per sweep in U[K+1][n²] with the u snapshot mirrored (R6), R1–R9 clean; V1 2.3e-11, V2 2.2e-16, V3 ok (K=3, n=3, every index arm covered); one format finding: prose item on the TBR line (line 11).