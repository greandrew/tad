## Review: burgers_steps_adj — APPROVE

**Independent SSA/TBR agree:** yes. I worked out the SSA before opening the adjoint and got the same structure: `U[n][i]` state per step, `F[n][i]` fluxes per step, `b[n][i]` recorded per step from `.v`, and `J` loop-carried so it needs per-index storage. The only difference is cosmetic: the writer peeled the first `J` term (`J[0] = U[N][0]*U[N][0]`) instead of starting from the constant 0. That gives the same value bit for bit, since x·x ≥ +0 so 0 + x·x = x·x.

**Rules:** R1 ok R2 ok R3 ok R4 ok R5 ok R6 n/a R7 ok R8 ok R9 ok/n/a

- **R1:** every `U[n+1][i]`, `F[n][i]`, `b[n][i]` and `J[i]` is assigned once. `u0` is never assigned, and `out` is assigned once (line 43).
- **R3:** the reverse sweep (lines 45–65) mirrors the forward exactly:
  - `out`, then the `J` loop run backwards, then `J[0]`.
  - For each step, n = N−1 … 0: the update loop reversed first, then the flux loop reversed.
  - Finally `adj(U[0][i]) = +u0[i]`.
  - Expression text is identical on both sides, and branch arms are mirrored as blocks.
  - This order is also correct for accumulation: `F[n][·].a` is complete before `adj(F)` runs, and `U[n+1][·].a` is complete before `adj(U[n+1])` runs.
- **R4:** the predicate `T(0.5)*(U[n][i].v + U[n][ip].v) >= T(0)` is the forward's expression evaluated on `.v`. It is recorded in `b[n][i]` and not re-evaluated.
- **R5:** loop counts are the template parameters `N` and `M`, the reverse loops run n−1 … 0, and there is no exit test.
- **R7:** `a` is a plain `T`, the literals are `T(0.5)`/`T(0)`, and `burgers_lambda` is a `constexpr` scalar.
- **R8:** every grep hit is an expression, not a bare copy. The only value copies are `+u0[i]` and `+J[M-1]`.
- **R9:** there are no atomic, intrinsic or `#if` tokens. The registry `shared` list is empty and nothing is wrapped in `aad::shared`.
- **Signature:** `template <int N, int M, class T> void burgers_steps_adj(ad<T> (&u0)[M], ad<T>& out)` matches DESIGN §4.
- **TBR/ARGS block:**
  - It has exactly two lines, lists locals only, and names no inputs.
  - `// ARGS: u0 private` is correct, and the return output is not listed.
  - The header comment above `#pragma once` follows the repo convention (e.g. `llsq_term_adj.hpp`).
- **Math functions:** only `+ - *` are used, so no partials.md rows apply. The only kink is the source-level branch at a = 0.

**Tests:** I built and ran `ctest -R burgers_steps`; `adjoint_burgers_steps` and `primal_burgers_steps` both pass (563 assertions in the adjoint test).

- **V1:** max relative error is 1.58e-8 for N=12/M=8, 3.3e-11 for N=1/M=2, and 3.6e-12 for N=1/M=1 (11 points each).
- **V2:** max absolute error is 1.8e-15, 8.3e-17 and 5.6e-17 for the same three cases.
- **V3:** passes for all three cases.
- **Test setup:** the test includes `verify.hpp` (its tolerances are hard-coded, with nothing set in the test) and the domain is [-1, 1], where the scheme is stable.
- **Hand-chosen points in V1:**
  - All-positive smooth state: takes the left arm everywhere, with a ≥ 0.2, far more than 10h.
  - Its negative: takes the right arm everywhere.
  - A sign step: exercises both arms.
- **On-kink points in V2/V3 only:** alternating ±0.5 puts every interface exactly on the tie, and the zero state puts every predicate at a = 0.
- **M=1:** covers the case where a cell is its own neighbour and the peeled `J` loop runs zero times.
- **Aliasing:** not applicable, because no index is a parameter.

**Findings:** none.

- The TBR line also lists `burgers_lambda` and `a`, which are non-stored R7 locals. That fits the format (locals only, `;`-separated) and is not a finding.
- Tool note: my first build command and a directory-listing command were blocked by the permission sandbox. I reran the build as separate simple commands, so nothing was left unchecked.

**Summary for reviewer_notes:** Exact mirror with per-step U/F storage and recorded upwind bools from `.v`; the peeled `J` sum is bitwise-equivalent; V1/V2/V3 pass for (N,M) = (12,8), (1,2), (1,1), including both-arm, tie (a=0) and self-neighbour cases.