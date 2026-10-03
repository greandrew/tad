## Review: burgers_steps_adj — APPROVE

**Independent SSA agrees:** yes. Before opening the adjoint I wrote down this SSA from the forward:
- **Storage:** `u[N+1][M]` with `u[0][i] = +u0[i]`, `F[N][M]`, and bools `b[N][M]`.
- **Predicate:** `b` is recorded once from `T(0.5)*(u[n][i].v + u[n][ip].v) >= T(0)`.
- **Update:** `u[n+1][i] = u[n][i] - T(0.5)*(F[n][i] - F[n][im])`.
- **Sum:** a chain `J[M+1]` with `J[0] = T(0)` and output `out = +J[M]`.

The only argument is `u0`, which is private; the scalar return is seeded, not accumulated. The function uses only `+`, `-`, `*` and unary `+`, so no math-library rows from `partials.md` apply. The one kink is `u_i + u_{i+1} = 0`, at any interface and any step. The adjoint matches this statement for statement. The only difference is that the writer keeps `a` as a plain `const T` used only in the predicate, which is allowed.

**Rules:** R1 ok R2 ok R3 ok R4 ok R5 ok R6 n/a R7 ok R8 ok R9 ok
- **Structure:** the body is exactly the ARGS line plus the two sweep markers. The ARGS line is `// ARGS: u0 private`: one line, in the normative format, with `out` correctly left off. The signature mapping matches: `ad<T> (&u0)[M]` in, a trailing `ad<T>& out`, and template order `<N, M, T>`.
- **R3 mirror:** the reverse sweep is in the correct reversed order:
  1. `out`
  2. the `J` loop, reversed
  3. `J[0]`
  4. for each step `n` from N−1 down to 0: the `u` update loop reversed, then the flux loop reversed
  5. the `u[0]` snapshot loop, reversed

  The expression text is identical at lines 26↔51, 30↔47 and 35↔41. The reverse sweep reuses `b[n][i]` and does not recompute it.
- **R8/R9 grep:** the only R8-grep hits are lines 30 and 47, where the right-hand side is an expression, not a copy. There are no `atomic`, `__shfl`, `__sync` or `#if` tokens. The registry `shared` list is empty and nothing is wrapped in `aad::shared`.

**Tests (run by me):**
- **Harness:** the test includes `verify.hpp` and states no tolerance of its own. `verify.hpp` was last modified 2026-09-27, before this session.
- **Domains:** the random-point domains are [0.2, 0.8] and [−0.8, −0.2], inside the |u| ≤ 1 stability limit.
- **Kink coverage:** both arms are covered: a left-moving domain, a right-moving domain and mixed-sign hand points. The hand-chosen V1 points are stated to stay at least 4.2e-3 from the kink, far more than 10h. The exact tie `a = 0` is tested in the V2/V3 points. Cell indices are not parameters, so no aliasing case is needed; the M=1 and M=2 cases, where neighbour indices coincide, are still covered.
- **Results:**
  - V1: max rel err 1.16e-9 (<8,6> right-moving), 3.6e-12, 4.4e-11, 5.9e-13, 1.4e-15 (<1,1>), 6.3e-11 (<3,2>) — pass
  - V2: max abs err ≤ 1.78e-14, condition factor 1 everywhere — pass
  - V3: ok in all 6 specs
  - `ctest adjoint_burgers_steps`: Passed
  - `check_stale.py`: registry OK
- **V4 not run:** the only build tree has `AAD_CUDA=OFF`.

**Findings:** none.

**Summary for reviewer_notes:** Independent SSA matches; the reverse sweep mirrors the forward exactly with recorded upwind bools b[N][M]; R1–R9 clean; V1 ≤1.2e-9, V2 ≤1.8e-14, V3 ok on 6 specs covering both arms, a=0 ties and M=1/M=2 index coincidence; V4 not run (no CUDA tree).