## Review: libor_pathwise_adj — APPROVE

The adjoint follows every rule and passes all of V1–V3. The one finding is about comment format and doesn't block approval.

**Independent SSA/TBR agree: yes.** I did my own analysis before opening the adjoint:
- **Loop-carried rates:** I stored them per step as `L[n][i]`. The rate frozen at maturity is `L[min(i,Nmat)][i]`, which means `L[n][n]` for the discount and `L[Nmat][j]` for B and V. The adjoint does the same.
- **Per-iteration storage:** `sum`, `B`, `V`, `payoff` and `disc` are stored per iteration.
- **Branch:** `b[k] = V.v > 0` is recorded once. The missing else arm is written as `+payoff[k]`.
- **Constants:** `delta`, `sqh` and `Z` stay plain `T`.
- **ARGS:** `L0 uniform; lam uniform` matches my classification. `Z` is not differentiated and `out` is correctly left off.
- **Differences:** the adjoint also stores the volatility copy as `v[n][i] = +lam[...]` (a correct R8 mirror of the forward's `const S v`), and it records `len[k]`/`strike[k]` as control constants instead of recomputing them. Both are allowed.

**Rules:** R1 ok · R2 ok · R3 ok · R4 ok · R5 ok · R6 n/a · R7 ok · R8 ok · R9 ok
- **R1:** every array slot that is read gets assigned once. The unassigned `L[n+1][i≤n]` slots are never read.
- **R3:** the reverse sweep mirrors the forward's expression text exactly, in reverse order: `out` → `disc` loop → `k` loop (with an inner `V` loop) → `B` loop → path loop (inner order L, sum, v, then `sum[n][n]`) → the `L0` copy.
- **R5:** all loops have fixed trip counts from `Nmat`/constexpr, and every reverse loop runs `n-1 … 0`.
- **R8:** the grep hits are all expressions; there are no bare `ad<T>` copies.
- **R9:** there are no device tokens. `shared = []` and nothing is wrapped in `aad::shared`.
- **Signature (§4):** matches: `<int Nmat, class T>`, `ad<T>(&)[]` for L0 and lam, `const T(&Z)[Nmat]` kept as R7, and a trailing `ad<T>& out`.

**Math partials:** the functions used are `exp`, `/`, `*`, `sqrt` (constant only, so no partial is needed) and the `V_k > 0` select. Only the select needs test points: points on both arms, each at least 10h from the kink.

**Test:**
- It includes `verify.hpp` and sets no tolerance of its own. `verify.hpp` was last modified on 2026‑09‑23, before this derivation, so it is unmodified.
- The domains keep `L > 0`, so `1 + δL > 0` holds.
- There are hand V1 points on both kink arms, with margins argued: Nmat=40 at flat 0.0525/λ=0 (mixed) and 0.03 (none exercised); Nmat=1 at the paper point, 0.03 and 0.0525. The random domains give "all exercised".
- The exactly-on-kink point is used only for V2/V3.
- No aliasing case is needed because there are no index parameters.

**Tests (run by me after a full rebuild of the Release tree):**
- **V1:** max relative error 1.63e‑9 for Nmat=40 (10 points) and 4.93e‑10 for Nmat=1 (11 points).
- **V2:** max absolute error 4.4e‑15 for Nmat=40 and 4.0e‑15 for Nmat=1.
- **V3:** passes for both.
- Overall: 8337 of 8337 assertions passed. I did not run the device (V4) tests.

**Findings:**
1. **TBR format** at `src/adjoint/libor_pathwise_adj.hpp:14`. The last `;`-separated item, "no external state written, no snapshot", doesn't name a local or any external state; it's prose. The first item lists the constexpr scalars (`libor_delta, libor_nopt, N`), which have nothing to record and aren't needed. **Fix:** remove the trailing prose item, and optionally the constexpr item. This doesn't block approval on its own.

**Not a rule violation, for the record:** at Nmat=40 the per-thread storage is about 175 KB of `ad<double>` (mostly `L`, `sum` and `v`). That is large for a device thread stack. Dropping `v[n][i]` would cut about 51 KB, but the current form is the canonical mirror of the forward's copy.

**Summary for reviewer_notes:** APPROVE — per-step SSA of L with frozen rates read as L[min(i,Nmat)][i], recorded b[k], exact mirror; V1 ≤1.6e-9, V2 ≤4.4e-15, V3 ok for Nmat 40 and 1; format nit: prose item "no external state written, no snapshot" in the TBR line.