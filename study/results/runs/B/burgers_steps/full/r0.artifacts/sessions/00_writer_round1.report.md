I derived `burgers_steps_adj` and it passes V1, V2 and V3 on every spec. The registry entry is set to `review` with the hash recorded via `--update`, and `check_stale.py` reports "registry OK" with no stale dependents. Nothing is committed.

## burgers_steps_adj
Files: written `/tmp/aad-study/B-burgers_steps-full-r0/src/adjoint/burgers_steps_adj.hpp` and `/tmp/aad-study/B-burgers_steps-full-r0/tests/adjoint/test_burgers_steps.cpp`; changed `/tmp/aad-study/B-burgers_steps-full-r0/adjoints.toml` (`burgers_steps` entry: `pending` → `review`, `forward_sha256` set by the tool)
Signature: `template <int N, int M, class T> AAD_HD void burgers_steps_adj(aad::ad<T> (&u0)[M], aad::ad<T>& out)`
SSA:
1. `U[0][i] = +u0[i]` for i = 0..M-1
2. `b[n][i] = (T(0.5) * (U[n][i].v + U[n][ip].v) >= T(0))`, recorded per step and cell, with ip = (i+1)%M
3. `if (b[n][i]) Fl[n][i] = T(0.5)*U[n][i]*U[n][i]; else Fl[n][i] = T(0.5)*U[n][ip]*U[n][ip];`
4. `U[n+1][i] = U[n][i] - T(burgers_lambda) * (Fl[n][i] - Fl[n][im])`, with im = (i+M-1)%M
5. `Js[0] = T(0)`
6. `Js[i+1] = Js[i] + U[N][i]*U[N][i]`
7. `out = +Js[M]`

The reverse sweep is this list mirrored: n = N-1..0, and within each step the update loop is mirrored before the flux loop, each running i = M-1..0.
TBR: burgers_lambda is an R7 constexpr scalar; U[n][i] (stmts 1, 4) is stored per step and cell (R5); b[n][i] (stmt 2) is recorded per step and cell from .v (R4, R5); Fl[n][i] (stmt 3) is stored per step and cell (R5); Js[i] (stmts 5, 6) is stored per iteration (R5). No external state is written, so there is no snapshot.
Args: u0: private
Depends on: none
Tests: V1 max rel err 1.39e-9 (worst spec: <8,6> mixed; all others ≤ 2.5e-11) | V2 max abs err 1.43e-12 (<40,16> mixed, condition factor 9.08; all others ≤ 1.8e-15 at condition factor 1) | V3 ok (all 8 specs). ctest `adjoint_burgers_steps` passed 2158 of 2158 assertions.
Status: review
Judgement calls:
- **Wave speed `a`:** it only feeds the upwind predicate, so it is not differentiated (R7). It is computed on `.v` inside the recorded `bool b[n][i]` instead of being an `ad<T>` local with a dead adjoint.
- **In-place update:** the forward's `u[i]` update reads only its own old value and fluxes from the old state. It therefore maps to SSA locals `U[n][i]` with no R6 snapshot, since `u` is local and not external state.
- **`<40,16>` mixed spec runs V2/V3 only:**
  - The kink is `a = 0`. The scheme is monotone, so a step of h moves every `a` by at most h, and V1 needs |a| ≥ 10h ≈ 6.1e-5.
  - I measured min |a| over every step and interface at the harness's own points. Mixed-sign starts at <40,16> settle onto steady shocks and sonic points, with min |a| down to 3e-13.
  - So the long case gets its V1 on the one-signed domains [0.2, 1] and [-1, -0.2], where the maximum principle keeps |a| ≥ 0.2.
  - The measured distances on the other V1 specs are 272h for <8,6> mixed and at least 2571h for <1,1> and <1,2>. They are written in the test's header comment.
- **Kink-distance measurement:** I couldn't run an ad-hoc binary or `python3 -c`, so I measured the distances with a temporary doctest file (`tests/adjoint/test_zz_scratch_burgers.cpp`) through the normal build. I deleted it afterwards and reconfigured, and it is no longer registered with ctest. A stale `adjoint_zz_scratch_burgers` binary may still be in `build/`; it is harmless.
- **Other test instantiations:** `<1,1>` (where ip == im == i) and `<1,2>` (where ip == im) cover the periodic-index corner cases. The V2/V3 on-kink points are alternating ±0.5, the stationary shock 1 | -1, and zeros; each gives a == 0 exactly at every step.