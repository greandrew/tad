## Review: libor_pathwise_adj — APPROVE

**Independent SSA/TBR agree:** yes. I did my own analysis from the forward alone before reading the adjoint, and it matches:
- **SSA:** the in-place rates become one copy per step, `L[n][i]`. The discount reads `L[n][n]` (each rate frozen at its maturity) and the payoff reads `L[Nmat][j]`.
- **Running values:** `sum`, `V` and `payoff` are each stored per iteration, and so are `B` and `disc`. `v` is a value copy of `lam[i-n-1]` (`+lam[...]`), kept per (n,i).
- **Constants and branches:** `delta` and `sqh` are plain `T`. The `V > 0` test is recorded per k, and its missing else-arm becomes `P[k+1] = +P[k]`.
- **Arguments:** there is no external state and no snapshot. `L0` and `lam` are uniform, `Z` is not differentiated, and the output `y` is correctly left off the ARGS line.
- **Math functions:** `sqrt` only acts on the constant `delta` (0.25), so its zero-input caveat can't arise. `exp` has no kink. The denominator `1+δL` stays positive for rates in the tested range.

The one difference from my own version is harmless: `len[k]` and `strike[k]` are saved per k instead of being recomputed in the reverse sweep.

**Rules:** R1 ok R2 ok R3 ok R4 ok R5 ok R6 n/a R7 ok R8 ok R9 ok
- **R1/R2:** every `L[n][i]` is written once. I checked that each `L[n][i]` is written before it is read (n=0, or i ≥ n), both for the drift at step n and for the payoff and discount reads.
- **R3:** the reverse sweep mirrors the forward exactly:
  - order: `y`, then D, D0, then per k (P, V loop reversed, V init), then P0, then B, B init, then per n (i reversed: L, then sm, then v; then sm init), then L0;
  - each statement uses the same expression text.
- **R4:** `b[k]` is computed from `.v` and reused without re-evaluation.
- **R5:** all trip counts are fixed (from `Nmat` or the recorded constant `len[k]`), and every reverse loop runs backwards with no exit test.
- **R8:** every value copy is written `+x` (lines 31, 36, 54, 83, 88), with no bare `ad<T>` on a right-hand side.
- **R9:** the registry's `shared` list is empty and no `aad::shared` appears. There are no atomics, `__shfl`, `__sync` or `#if` tokens.
- **Layout:** the body is exactly the TBR block plus the two sweep markers. The signature follows DESIGN §4: `L0` and `lam` as `ad<T>(&)[]`, `Z` as `const T(&)[Nmat]`, and the output `y` last.

**Tests:** as run by me, with `cmake --build build -j` (up to date) and `ctest -R adjoint_libor_pathwise -V`:

| Case | V1 max rel err (12 pts) | V2 max abs err | V3 |
|---|---|---|---|
| Nmat=40 | 5.53e-09 | 1.24e-14 | ok |
| Nmat=4 | 5.97e-10 | 7.11e-15 | ok |
| Nmat=1 | 1.60e-10 | 1.33e-15 | ok |

12582/12582 assertions passed.

- **Test file:** it includes `verify.hpp` and sets no tolerances of its own.
- **Domain:** L0 in [0.03, 0.07] and lam in [0.1, 0.3] respect the function's constraints.
- **Kink coverage:** the hand-chosen points put the K=0.05 swaptions about ±1e-4 in and out of the money, which is well over 10h from the kink. `L0=0.03` exercises the else-arm everywhere. `flat(0.05, 0)` sits exactly on the kink but is used only for V2/V3, which is valid.
- **Aliasing:** none needed, since no index is a parameter.

**Findings:**
1. **Format, does not block approval.** `src/adjoint/libor_pathwise_adj.hpp:12`: the last TBR item, "no external state written, no snapshot", is prose rather than a local or external state. Fix: delete that item.
2. **Observations, no action required:**
   - Line 25 declares `double strike[...]` using the forward's bare literals, always read as `T(strike[k])`. This follows the same pattern as the `constexpr double` constants in other verified adjoints, so I don't count it as an R7 violation.
   - The hand V1 points use lam = 0, which is outside the declared lam domain. The function is smooth there and the finite-difference step is based on the domain's size, so this is harmless.
   - About 175 KB of stack at Nmat=40 (`L`, `sm` and `v` are each (Nmat+1)×N `ad<T>`). This matters for performance on the device, not correctness.

**Limits of what I checked:**
- My first build-and-test command was blocked because the session has no approval prompt and it used chained shell operators. The separate plain `cmake --build` and `ctest` commands then ran, so all the test results above are from my own run.
- I could not confirm that `verify.hpp` is unmodified, because this is not a git repository and there is no reference copy.
- I did not run `tools/check_stale.py`.
- V4 (device) was not run.

**Summary for reviewer_notes:** Independent SSA/TBR matches (per-step `L[n][i]`, per-iteration sm/v/B/V/P/D, recorded `b[k]`); R1–R9 clean; V1 ≤5.5e-9, V2 ≤1.3e-14, V3 ok for Nmat 40/4/1; one format nit: prose item at the end of the TBR line (line 12).