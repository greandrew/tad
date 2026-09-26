## burgers_steps_adj

The adjoint passes V1, V2 and V3 on every test case and is registered at `status = "review"`. `check_stale.py` reports "registry OK" with no stale entries, transitive or otherwise, and nothing was committed.

Files:
- written: `/tmp/aad-study/B-burgers_steps-full-r4/src/adjoint/burgers_steps_adj.hpp`
- written: `/tmp/aad-study/B-burgers_steps-full-r4/tests/adjoint/test_burgers_steps.cpp`
- changed: `/tmp/aad-study/B-burgers_steps-full-r4/adjoints.toml` (status `pending` → `review`; `forward_sha256` set to `cd5f936f…` by `--update`)

The signature is `template <int N, int M, class T> AAD_HD void burgers_steps_adj(aad::ad<T> (&u0)[M], aad::ad<T>& J)`. It requires N ≥ 1 and M ≥ 1.

SSA:
1. for i = 0..M-1: `u[0][i] = +u0[i]`
2. for n = 0..N-1, i = 0..M-1: `b[n][i] = (T(0.5) * (u[n][i].v + u[n][(i + 1) % M].v) >= T(0))`
3. same loop: `if (b[n][i]) F[n][i] = T(0.5) * u[n][i] * u[n][i]; else F[n][i] = T(0.5) * u[n][(i + 1) % M] * u[n][(i + 1) % M]`
4. for n = 0..N-1, i = 0..M-1 (second loop in the step): `u[n + 1][i] = u[n][i] - T(burgers_lambda) * (F[n][i] - F[n][(i + M - 1) % M])`
5. `js[0] = u[N][0] * u[N][0]`
6. for i = 1..M-1: `js[i] = js[i - 1] + u[N][i] * u[N][i]`
7. `J = +js[M - 1]`

The reverse sweep is 7 → 1, with every loop running backwards and the branch using the recorded `b[n][i]`. Statement 2 has no mirror.

TBR:
- `u[0][i]` is a value copy of `u0[i]` (R8).
- `u[n][i]`, `F[n][i]` and `js[i]` are stored per step or per iteration (R5).
- `b[n][i]` is recorded per step and cell from `.v` (R4, R5).
- No external state is written: `u0` is read-only, so no R6 snapshot is needed. Every leaf is an SSA element and stays live and unchanged.

Args: u0: private

Depends on: none

Tests (N=5 M=6 positive and negative domains, N=3 M=2 both domains, N=2 M=1):
- **V1 max rel err:** 2.23e-10 (the other cases range from 3.3e-12 to 1.6e-10)
- **V2 max abs err:** 4.44e-16
- **V3:** ok in all five cases
- 729/729 assertions pass.

Status: review

Judgement calls:
1. **Accumulator peeled.** Following the `llsq_term` precedent, `J = S(0)` became `js[0] = u[N][0] * u[N][0]` plus `J = +js[M - 1]`, so no `ad<T>` holds a constant (R7).
2. **Wave speed not differentiated.** `a` only feeds the predicate, so it is not an `ad<T>` (R7). It is inlined into `b[n][i]` using `.v`, including the `T(0.5)` factor, so the comparison matches the forward exactly.
3. **Index expressions inlined.** `ip` and `im` appear as `(i + 1) % M` and `(i + M - 1) % M` in both sweeps. This keeps the statement text identical and avoids extra non-mirrored statements in the reverse sweep.
4. **Lambda constant kept by name.** `constexpr double burgers_lambda = 0.5;` is declared at the top of the forward sweep, and statements use `T(burgers_lambda)` to match the forward text.
5. **Test points checked by hand, not by script.** Running a scratch Python simulation was denied, so the margins rest on analysis:
   - **Random domains:** [0.2, 0.9] and [-0.9, -0.2]. On same-sign data the scheme is plain upwind and monotone, so |a| ≥ 0.2 at every step.
   - **Mixed-sign point:** (0.8, 0.6, -0.4, -0.8, -0.6, 0.4) was simulated by hand over 5 steps, with min |a| ≈ 0.034 (about 600h). Its reflection-negation has the same margins.
   - **Period-2 points:** |a| equals the conserved mean, 0.2 or 0.25.
   - **Kink points (V2/V3 only):** (0.5, -0.5, …) sits on the kink at every step, (0.3, -0.3, …) at one interface at step 0, and all-zero data everywhere.
   - The small sizes M=2 and M=1 exercise the periodic wrap, where `ip == im` and `i == ip == im`.
6. **Multiple spec calls.** The test calls the `v1`/`v2`/`v3` drivers directly over several specs, as `test_llsq_term.cpp` does, rather than using the one-spec `AAD_VERIFY_ADJOINT` macro.