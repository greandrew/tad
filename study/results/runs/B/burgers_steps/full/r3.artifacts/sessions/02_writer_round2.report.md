## burgers_steps_adj
Files: /tmp/aad-study/B-burgers_steps-full-r3/src/adjoint/burgers_steps_adj.hpp (rewritten), /tmp/aad-study/B-burgers_steps-full-r3/tests/adjoint/test_burgers_steps.cpp (V1/V2/V3 points added), /tmp/aad-study/B-burgers_steps-full-r3/adjoints.toml (status `failed` → `review`, hash recorded with `--update`)
SSA: (ip = (i+1)%M, im = (i+M-1)%M)
1. `u[0][i] = +u0[i]`, for i = 0..M-1
2. `b[n][i] = (T(0.5)*(u[n][i].v + u[n][ip].v) >= T(0))`, recorded from `.v` (R4)
3. `F[n][i] = b[n][i] ? T(0.5)*u[n][i]*u[n][i] : T(0.5)*u[n][ip]*u[n][ip]`
4. `u[n+1][i] = u[n][i] - T(burgers_lambda)*(F[n][i] - F[n][im])` (statements 2–4 for n = 0..N-1, i = 0..M-1)
5. `J[0] = u[N][0]*u[N][0]` (first term peeled)
6. `J[i] = J[i-1] + u[N][i]*u[N][i]`, for i = 1..M-1
7. `out = +J[M-1]`

The reverse sweep runs 7, then 6 for i = M-1 down to 1, then 5 (`adj(J[0]) = u[N][0] * u[N][0];`), then 4 and 3 for n = N-1 down to 0 with each i loop reversed, then 1.
TBR: burgers_lambda constexpr (R7); u[n][i] stored per step and cell (R5); b[n][i] recorded per step and cell from .v (R4, R5); F[n][i] stored per step and cell (R5); J[i] stored per iteration (R5). There is no external state, so nothing needs a snapshot.
Args: u0: private
Depends on: none
Tests: V1 max rel err 3.00e-12 (pos) / 4.27e-12 (neg) / 1.74e-11 (mixed, 12 points) / 4.71e-12 (two) / 1.02e-15 (one) | V2 max abs err 6.66e-16 / 8.88e-16 / 2.22e-16 / 1.67e-16 / 1.11e-16, condition factor 1 | V3 ok on all 5 cases. 986/986 assertions passed. `check_stale.py` says "registry OK" with no STALE (transitive) dependents.
Status: review
Judgement calls:
- **Finding 1 (R7), fixed:** `J[0] = T(0)` is gone. J is now `ad<T> J[M]` with the first term peeled as in llsq_term. `M >= 1` because M is an array extent. The <2,1> "one cell" case runs the M = 1 path, where the loop is empty, and it passes.
- **Finding 2 (test coverage), fixed:** I added the reviewer's two mixed-case V1 points, {0.3, 0.6, -0.3, -0.2995} and {0.2995, 0.6, -0.3, -0.3}.
  - I checked them by hand over both steps because I had no permission to write a scratch script.
  - The interface between cells 3 and 0 has a = ±2.5e-4 in step 0 and ±2.1e-4 in step 1. The flip is about 83·h0 away along u0 and about 275·h3 along u3. Every other |a| is at least 0.15.
  - The test's comment block records this. That is somewhat under the "about 100h" example, but far above the 10h rule.
- **Extra V2/V3 points (not asked for):** I also added the two near-kink points and the exact tie {0.3, 0.6, -0.3, -0.3} to the V2/V3 list.
- **Registry note left in place:** I changed only `status`. The old REJECT text is still in `reviewer_notes`, because the main agent writes that field on the next verdict.
- **Harness not verified:** as the reviewer said, `tests/adjoint/verify.hpp` cannot be confirmed unmodified because there is no git repository or reference copy. I did not touch it.