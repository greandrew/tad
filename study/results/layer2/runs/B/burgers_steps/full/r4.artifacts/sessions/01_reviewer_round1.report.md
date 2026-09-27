## Review: burgers_steps_adj — APPROVE

**Independent SSA/TBR agree:** yes. There is one wording difference, and it isn't a problem. I expected a local `a[n][i] = T(0.5)*(u+u_ip)` in the forward sweep. The writer instead puts the wave speed straight into the recorded predicate, computed from `.v` (`b[n][i] = (T(0.5)*(U[n][i].v + U[n][ip].v) >= T(0))`, line 23). That's the correct form under R4: `a` only feeds the predicate, and the arithmetic is the same as `S(0.5)*(u_i+u_ip)` in the forward, so the same arm is taken.

My step-1 conclusions all match the adjoint:
- **TBR:** every state `U[0..N][·]` is stored, because the flux partials need `U[n]`. `F[n][·]` and `b[n][·]` are kept per step and `J[·]` per iteration. There is no external state.
- **ARGS:** `u0` is private. `out` is correctly left off the ARGS line.
- **Math:** only `+ - *` and `>=`, and each has a row in `partials.md`. The one kink is at a = 0 (u_i = −u_{i+1}).
- **J sum:** peeling the first iteration (`J[0] = U[N][0]*U[N][0]`) gives exactly the same value as `0 + u²`, since u² ≥ 0. It needs M ≥ 1, which the forward already requires because a zero-length array isn't valid C++.

**Rules:** R1 ok · R2 ok · R3 ok · R4 ok · R5 ok · R6 n/a · R7 ok · R8 ok · R9 ok
- **R3:** each reverse line has the same expression text as its forward line: 19↔48, 24↔45, 28↔41, 31↔37, 32↔36, 33↔35. Order is reversed at every level: J chain, then the n loop from N−1 down to 0, then within each step the update loop before the flux loop, each running M−1…0. Branch arms are mirrored as whole blocks on the same `b[n][i]`.
- **R5:** N and M are template trip counts, and every loop-carried value has its own storage per step.
- **R7:** the literals are `T(0.5)` and `T(burgers_lambda)`; the `constexpr double` matches the forward's `S(burgers_lambda)`.
- **R8:** the only value copies are `+u0[i]` and `+J[M-1]`, with no bare `ad<T>` on any right-hand side.
- **R9:** the registry's `shared = []`, and nothing in the file is wrapped in `aad::shared`.
- **Signature:** `const S (&u0)[M]` becomes `ad<T> (&u0)[M]`, and the return value becomes a trailing `ad<T>& out`. The template order `<int N, int M, class T>` is kept.
- **Body shape:** the TBR line, ARGS line, forward marker and reverse marker, with nothing else. The `//` header comment sits outside the function.

**Tests (run by me):** `ctest -R adjoint_burgers_steps -V` passed, 1053/1053 assertions, and `check_stale.py` reports "registry OK".

| Case | V1 max rel err | V2 max abs err | V3 |
|---|---|---|---|
| N=16 M=8 u>0 | 1.16e-10 | 8.7e-15 | ok |
| N=16 M=8 u<0 | 9.3e-11 | 3.6e-15 | ok |
| N=2 M=4 mixed | 7.6e-11 | 3.1e-16 | ok |
| N=1 M=3 | 4.1e-11 | 1.1e-16 | ok |
| N=3 M=1 | 2.3e-12 | 1.7e-18 | ok |

The test file itself is sound:
- It includes `verify.hpp`, which predates this session (mtime 2026-09-23), and sets no tolerance of its own.
- Every domain stays within |u| ≤ 1, where the scheme is stable.
- Both arms are covered in long runs (the all-positive and all-negative domains) and mixed in the M=4 and M=3 cases.
- Hand points sit at a01 = ±1e-3, about 160h from the kink (h ≈ 6e-6), and the M=4 hand points hold a margin of at least 0.14.
- The V2/V3 points sit exactly on the kink: alternating ±0.5, a steady shock, and the zero state.
- No aliasing case is needed because no index is a parameter. M=1, where ip = im = i, is covered anyway.

V4 wasn't run: the skill runs it only in separately configured CUDA trees, and I only built and ran the host test.

**Findings:** none that affect the verdict.
- Nit (optional): the TBR line includes `burgers_lambda constexpr scalar (R7)`. It's a local, so the format allows it, but a constant isn't a to-be-recorded value. Dropping it would make the line cleaner.
- My mechanical R8/R9 grep was blocked by the permission system (it needed approval and none was available here). I checked the same things by reading all 49 lines of the adjoint instead.

**Summary for reviewer_notes:** Independent SSA/TBR matches: all U states and F/b stored per step, flux predicate recorded from .v, J sum peeled exactly; R1–R9 ok; V1 ≤1.2e-10, V2 ≤8.7e-15, V3 ok over 5 (N,M) configs covering both arms, ±1e-3 kink points and on-kink V2/V3 points.