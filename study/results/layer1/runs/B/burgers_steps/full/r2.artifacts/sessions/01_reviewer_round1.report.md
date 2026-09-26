## Review: burgers_steps_adj — APPROVE

**Independent SSA/TBR agree: yes** (no differences)

I worked this out from the forward function alone before opening the adjoint:
- **SSA:** `u[0][i] = +u0[i]`. Each step has a plain predicate `a` read from `.v` (`a` only feeds the comparison, so under R7 it is not differentiated). Then `F[n][i]` comes from one of two arms, and `u[n+1][i] = u[n][i] − λ(F[n][i] − F[n][im])`. The sum is loop-carried in `J[i]`, and `out` is assigned once.
- **TBR:** `u[n][i]` is stored per step, because the flux partials need the state from before the update. `F[n][i]` and `J[i]` are per-iteration SSA slots; their values are never needed, because the reverse statements are linear in them. `b[n][i]` is recorded per step. Nothing is snapshotted: `u0` is read-only.
- **ARGS:** `u0` private. No shared or uniform arguments. `out` is not listed.
- **Math:** only `+`, `−`, `*`, so no rows from partials.md apply. The only kink is the source-level upwind switch where `u_i + u_{i+1} = 0` (a `>=` tie takes the first arm). Tests need both arms, points at least 10h from the switch, and exact-tie points for V2/V3.

The adjoint matches all of this.

**Rules:** R1 ok · R2 ok · R3 ok · R4 ok · R5 ok · R6 n/a · R7 ok · R8 ok · R9 ok
- **R1:** every element of `u[N+1][M]`, `F[N][M]`, `b[N][M]` and `J[M]` is assigned once. `u0` is never assigned; `out` is assigned once (line 28).
- **R3:** the reverse sweep mirrors the forward exactly. Lines 30–32 undo the sum. For each `n` from `N−1` down to 0, the update loop (line 34) runs before the flux loop (line 36), both with `i` reversed and using the same `b[n][i]` arms. The `u0` copy is undone last (line 39). Expression text is identical throughout.
- **R4:** the predicate at line 21 uses the same `.v` arithmetic as the forward `a` and is never re-evaluated.
- **R5:** trip counts come from the template parameters `N` and `M`. The loop-carried `u` and `J` are stored per iteration.
- **R7:** only `T(0.5)` and `T(burgers_lambda)`, where `burgers_lambda` is a `constexpr` scalar mirroring the forward. `S J = S(0)` is removed by peeling the first iteration (`0 + x·x == x·x` bitwise, same approach as the `llsq_term` fix), so no `ad<T>` holds a constant.
- **R8:** value copies are only `+u0[i]` and `+J[M-1]`; there are no bare `ad<T>` objects on any right-hand side.
- **R9:** no device primitives. The registry's `shared = []` and nothing is wrapped in `aad::shared`.
- **Signature:** `template <int N, int M, class T> burgers_steps_adj(ad<T> (&u0)[M], ad<T>& out)` keeps the forward's template order, then input array, then trailing output.
- **TBR/ARGS format:** exactly two lines. TBR names locals only, as `;`-separated items. ARGS is `u0 private`, without `out`.

**Tests** (built and run by me with `ctest -R adjoint_burgers_steps -V`; `check_stale.py` reports "registry OK"):

| Spec | V1 max rel err | V2 max abs err | V3 |
|---|---|---|---|
| N=6 M=8 positive | 6.2e-11 | 8.9e-16 | ok |
| N=6 M=8 negative | 6.5e-11 | 1.1e-15 | ok |
| N=2 M=4 mixed | 5.4e-11 | 2.8e-16 | ok |
| N=3 M=2 | 7.0e-11 | 2.2e-16 | ok |
| N=2 M=1 | 3.9e-12 | 5.6e-17 | ok |

- **Harness:** the test includes `verify.hpp` and declares no tolerance. I couldn't diff `verify.hpp` against a reference because the directory isn't a git repo, but its tolerances match DESIGN §9.
- **Domains:** within the declared domains `|u| ≤ 1`, so the CFL condition holds.
- **Branch coverage:** the positive spec takes the first arm everywhere and the negative spec the second. The mixed M=4 spec gives the pattern (+,−,−,−) at both steps. I re-derived its margin by hand: at step 1 the smallest predicate value is `a3' = (u3+u0)(1+(u3−u0)/4)/2 ≤ −0.014`, far above 10h ≈ 6e-5. The hand V1 point (0.8, 0.4, −0.6, −0.9) gives |a| ≥ 0.028.
- **Exact ties:** V2/V3 run on alternating ±0.5 (a = 0 at every interface and step) and on all zeros.
- **Aliasing:** not required, since the indices come from the loops rather than parameters. M=1 still exercises `ip == im == i`.

**Findings:** none. Two notes that don't need a fix:
1. The M=2 and M=1 cases are degenerate: the flux difference cancels, so they only check plumbing, not the branch. Branch coverage comes from the other three specs, which is enough.
2. Some hand V1 points (for M=2 and M=1) lie outside the declared random domain. The harness allows extra points, and the step size stays domain-scaled, so this is fine.

**Summary for reviewer_notes:** Independent SSA/TBR/ARGS agree (u per step, F/J per-iteration slots, b recorded from .v, u0 private); exact mirror with J's first iteration peeled so no constant ad<T> (R7); R1–R9 and TBR format clean; V1 ≤ 7.0e-11, V2 ≤ 1.1e-15, V3 ok on 5 specs covering all-if, all-else and mixed arms plus exact a=0 ties.