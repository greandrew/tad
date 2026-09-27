## Review: libor_pathwise_adj — APPROVE

**Independent SSA/TBR agree:** yes. My reading of the forward alone gave the same structure:
- **Rates:** `L[s][i]` is renamed per step. The final rates are `L[Nmat][j]` for j ≥ Nmat and `L[n][n]` for n < Nmat (each rate frozen at its maturity).
- **Stored per iteration:** the drift sum `sum[n][i]`, the volatility copy `v[n][i]`, `B[j]`, `V[k][m]`, `payoff[k]` and `disc[n]`. All of them are operands of `*` or `/`, or feed the `exp`, so all are live.
- **Branch:** `b[k]` is recorded from `.v`. There is no external state, so R6 does not apply.
- **Arguments:** `L0` and `lam` are uniform, `Z` is not differentiated (R7), and nothing is shared, which matches `shared = []` in the registry.
- **Math:** `sqrt` is only applied to the constant `delta`. `exp` has no kink. The divisions need 1+δL > 0, which the domain L0 ∈ [0.03, 0.07] satisfies. The only kink is the branch `V_k > 0`.

**Rules:** R1 ok · R2 ok · R3 ok · R4 ok · R5 ok (fixed loops only, all reversed, per-iteration storage) · R6 n/a · R7 ok · R8 ok · R9 ok

- **R1–R3:** every local is assigned once, including `payoff[k+1]` on both arms, and inputs are never assigned. The reverse sweep has the same expression text in reverse order, with each iteration mirrored as L → sum → v.
- **Adjoint ordering:** each value's adjoint is complete before its own reverse statement runs. `L[n+1][i]` collects from step n+1 and from B, V and disc, and `sum[n][i]` collects from `sum[n][i+1]`.
- **Recomputed constants:** `len` and `strike` are recomputed in the reverse sweep. They depend only on the loop index `k`, like loop bounds, not on `.v`, so this does not break R3 or R4.
- **Signature and format:** the signature follows §4 (`Z` stays `const T (&)[Nmat]`, output is the trailing `ad<T>&`). The TBR and ARGS lines are exactly two lines in the normative format, and ARGS correctly leaves out `Z` and `out`.

**Tests (run by me):** `adjoint_libor_pathwise` passed, 8496 of 8496 assertions.
- **V1:** max relative error 4.9e-11 (Nmat=1) and 3.3e-10 (Nmat=40), 11 points each.
- **V2:** max absolute error 1.0e-15 and 1.1e-15.
- **V3:** ok for both cases.
- **Registry:** `check_stale.py` reports OK.
- **Test file:** it includes `verify.hpp`, whose tolerances match §9, and states none of its own.
- **Branch coverage:** L0 = 0.0501 and 0.0499 with lam = 0 put the strike-0.05 swaptions on either arm, about 1e-4 away. That is far more than 10× the change an FD step causes. The exact-kink point L0 = 0.05 is used for V2/V3 only, which is correct.
- **Aliasing case:** not needed, since no indices are parameters.

**Findings:** none that block. Three observations:
1. `src/adjoint/libor_pathwise_adj.hpp:34,41,45,49,56` — the starting values `sum[n][n]`, `B[Nmat]`, `payoff[0]`, `V[k][0]` and `disc[0]` are `ad<T>` elements set to constants, so their adjoints are dead and just get zeroed in reverse. I don't count this as an R7 violation: each is the first element of a differentiated SSA array (the forward declares them `S`), and making it plain `T` would mean peeling the first iteration off every loop. If DESIGN wants this spelled out, it could add a note to R7.
2. `src/adjoint/libor_pathwise_adj.hpp:23,36` — `v[n][i] = +lam[...]` faithfully mirrors the forward's `const S v`, but it costs a Nmat×N array: about 51 KB per thread at Nmat=40, out of about 158 KB in total. That matters for device stack limits in V4. Reading `lam[i-n-1]` directly would be equally correct.
3. `tests/adjoint/test_libor_pathwise.cpp:73-78` — the hand-chosen points use lam = 0, which is outside the declared lam range [0.1, 0.3]. The harness allows this, and the FD step uses the domain size, so it is harmless. If a future revision adds a hand-chosen point with lam > 0 on the out-of-the-money arm, the branch would also be tested with the rates actually moving.

I couldn't confirm byte-for-byte that `verify.hpp` is unmodified: comparing checksums against the sibling study trees was denied, because commands beyond build/test need approval that isn't available in this session. I checked its content instead, and the tolerances and driver logic match DESIGN §9.

**Summary for reviewer_notes:** Independent SSA/TBR agree; R1–R9 clean (fixed loops with per-step L/sum storage, recorded b[k], L0/lam uniform); V1 ≤3.3e-10, V2 ≤1.1e-15, V3 ok for Nmat=1 and 40; non-blocking notes: constant-seeded ad<T> accumulators, redundant v[n][i] storage.