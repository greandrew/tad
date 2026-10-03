## eos_press_adj
`eos_press_adj` is written and passes V1, V2 and V3 for all seven phases. It is registered at `review` and nothing is committed.

Files:
- written `/tmp/aad-study/C-eos_press-full-r3/src/adjoint/eos_press_adj.hpp`
- written `/tmp/aad-study/C-eos_press-full-r3/tests/adjoint/test_eos_press.cpp`
- changed `/tmp/aad-study/C-eos_press-full-r3/adjoints.toml`: the `eos_press` entry now has `status = "review"`, `depends_on = ["debye3"]` and `forward_sha256` set by `--update`

SSA:
- C: constexpr `R, mFe, mSi, mMg, mO`. The phase table (`eqn, n, electronic, V0, K0, K0p, mmol, P0, Theta0, gamma0, beta, gammainf, e0, g, T0`) is plain `double`/`int`/`bool` set by `switch (phase)` and assigned once on every path. `Kinfp = 2*(gammainf + 1./6.)` is a plain const, hoisted.
- b1 = (eqn == 0); b2 = (eqn == 2), recorded (R4)
1. `V = T(mmol) / rho`
2. `eta = T(V0) / V`
3. `Pcold` = BM3 (b1) | Vinet (b2) | Keane (else), forward expression text unchanged
4. `x = V / T(V0)`
5. `xb = pow(x, T(beta))`
6. `gamma = T(gammainf) + T(gamma0 - gammainf) * xb`
7. `Theta = T(Theta0) * pow(x, T(-gammainf)) * exp(T((gamma0 - gammainf) / beta) * (T(1) - xb))`
8. `th = Theta / Temp`
9. `D = debye3(th.v)`, mirrored as `debye3_adj(th, D)`
10. `Eth = T(3 * n * R) * Temp * D`
11. `th0 = Theta / T(T0)`
12. `D0 = debye3(th0.v)`, mirrored as `debye3_adj(th0, D0)`
13. `Eth0 = T(3 * n * R * T0) * D0`
- b3 = (electronic), recorded (R4)
14. `Pth` = electronic arm (b3) | plain arm
15. `out = Pcold + Pth`

The reverse sweep is statements 15 → 1, with the b3 and b1/b2 blocks mirrored.

TBR:
- Every local (statements 1–14) is assigned once and stays live.
- b1, b2 and b3 are recorded once from R7 plain values.
- The phase table, `Kinfp` and the constexpr constants are R7 and never modified.
- No external state is written, so there are no snapshots. There are no loops of its own; `debye3_adj`'s bounded loop is internal.

Args: rho: private, Temp: private (`phase` is an R7 int and gets no accumulation; `out` is the scalar return, so it is not listed)

Depends on: debye3

Tests (one spec per phase 0–6; 8 random points plus 4 hand-chosen points each):
- V1: max rel err 2.90e-10 (Fe liquid); the other phases are between 3.5e-11 and 1.2e-10.
- V2: max abs err 5.68e-14 (PPv); the other phases are between 7.1e-15 and 2.8e-14.
- V3: ok on all 7 phases.
- 840/840 assertions passed, and `adjoint_eos_press` passed under ctest.

Registry: `check_stale.py` reports "registry OK" with no `STALE (transitive)` dependents. `eos_dP_fd`, `eos_density` and `eos_dTdm` are still `PENDING` and will call this adjoint once derived.

Status: review

Judgement calls:
1. **Parameter renamed.** The forward's temperature parameter `T` is called `Temp` in the adjoint, because `T` is the adjoint's template parameter by convention. As a result, statements that use temperature say `Temp` where the forward says `T`; everything else matches the forward text.
2. **Phase table rewritten for R1.** The forward sets defaults and then overwrites some of them in the `switch`, so some locals are assigned twice. I took R1 literally ("every local") and rewrote it with uninitialised declarations, each case assigning all 15 values once and the defaults written out in `default:`. This is R7 data only. The alternative was copying the forward's switch unchanged. V3 compares values against `f<double>` to 1e-14 for every phase, so a copying mistake in any constant the result depends on would fail.
3. **`Kinfp` hoisted.** In the forward it is declared inside the Keane `else` arm. I moved it ahead of the branch chain so both sweeps can read it, which is the same pattern `debye3_adj` uses.
4. **`debye3` arguments made into locals.** The two calls take expressions (`Theta/T`, `Theta/T0`), so I made each argument its own local (`th`, `th0`) to fit the call/adjoint-call form.
5. **Registry dependency added.** The pending entry had `depends_on = []`, but the forward calls the registered `debye3`, so I set `["debye3"]`.
6. **Test coverage.**
   - `debye3`'s internal switches at Θ/T = 4, 35.35 and 708 are not source-level branches in `eos_press`, and D₃ is continuous to about 1e-16 across them, so they are not treated as kinks. The hand-chosen points cover the Chebyshev (T = 8000), exp-sum (random T) and asymptotic (T = 20, 50) regions, plus the reference state (η = 1, T = T0).
   - Phase ids outside 0–6 give NaN from both the function and the adjoint; V1 and V3 cannot compare NaN, so they are not tested.