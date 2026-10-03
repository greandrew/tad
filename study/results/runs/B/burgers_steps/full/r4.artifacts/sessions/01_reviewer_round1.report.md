## Review: burgers_steps_adj — APPROVE

**Independent SSA/TBR agree:** yes. Before reading the adjoint, I worked out the SSA myself from the forward: `u` stored per step as `U[N+1][M]`, fluxes as `F[N][M]`, the upwind predicate as recorded bools `b[N][M]` from `.v`, and the running sum as `Js[M+1]`. The wave speed `a` is only used in the predicate, so it is a plain `T` and is not differentiated. There is no external state and `u0` is private. No math-library functions are used (only `+ − *` and `>=`), so there are no `partials.md` rows to check. The one kink is `a = ½(u_i + u_{i+1}) = 0` at each interface and each step. The adjoint matches all of this.

**Rules:** R1 ok R2 ok R3 ok R4 ok R5 ok R6 n/a R7 ok R8 ok R9 ok (`shared = []`; no wrapping, atomics or `#if`)

- **Structure:** the body is exactly the TBR/ARGS block, then `// ---- forward sweep ----` (lines 14–43), then `// ---- reverse sweep ----` (lines 44–66), with nothing else.
- **Signature (§4):** `burgers_steps_adj<N,M,T>(ad<T> (&u0)[M], ad<T>& out)` with `AAD_HD`, which matches the forward. The return value becomes the trailing output.
- **R3 (mirror):** the reverse sweep runs `out`, then `Js` from `M-1…0`, then `Js[0]`, then steps `N-1…0`. Within each step it undoes the update loop before the flux loop, both reversed, and uses the same recorded `b[n][i]`. Finally it undoes the `U[0][i] = +u0[i]` copies. Every mirrored statement has the same expression text as its forward counterpart.
- **R4:** `b` uses `T(0.5)*(U[n][i].v + U[n][ip].v) >= T(0)`, which matches the forward's rounding, and the predicate is never re-evaluated.
- **R8:** grepping for `= name;` and `= name[` found only expression right-hand sides. Value copies are written `+u0[i]` and `+Js[M]`.
- **Format:** there are exactly two comment lines. The TBR line names only locals, and the ARGS line reads `u0 private` and correctly leaves out `out`.

**Tests (run by me with `ctest -R burgers_steps`):**

| Check | N4 M6 right-moving | N4 M6 left-moving | N2 M4 | N1 M1 |
|---|---|---|---|---|
| V1 max rel err | 2.5e-11 | 2.4e-11 | 3.2e-11 | 2.0e-15 |
| V2 max abs err | 3.3e-16 | 2.2e-16 | 4.4e-16 | 5.6e-17 |
| V3 | ok | ok | ok | ok |

- 640/640 assertions pass, and the primal test also passes.
- The test includes `verify.hpp` and sets no tolerance of its own.
- Both branches are covered: the right and left domains each force one branch everywhere. By hand I checked the two mixed V1 points: both take both branches at every step. Their minimum `|a|` is 0.0765 and 0.065, as the test comments claim, which is far more than 10h (about 6e-6).
- The exact-tie points `{±0.5}` and the stationary shock are in V2/V3 only, which is correct because V1 can't be run on a kink.
- N1 M1 covers the periodic index-aliasing case (`ip == im == i`).

**Findings:** none.

**Not checked:** two Bash commands were denied because they needed approval that this session can't give:
- A small Python script to simulate the hand points. I did the arithmetic by hand instead; the numbers above come from that.
- A combined configure/build/test command. Running the build and `ctest` as separate plain commands worked; the build was already up to date, so no files were recompiled.

I also couldn't confirm that `verify.hpp` is unmodified: the directory is not a git repo, I found no clean copy to compare against, and the registry stores no hash for it. The device test (V4) was not run.

**Summary for reviewer_notes:** Independent SSA agrees (U[N+1][M], F[N][M], b[N][M] recorded from .v, Js[M+1]; u0 private); R1–R9 clean, exact mirror; V1 ≤3.2e-11, V2 ≤4.4e-16, V3 ok on 4 configs incl. both-arm hand points ≥0.065 from kink, ties in V2/V3, N1M1 aliasing.