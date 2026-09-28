## Review: libor_pathwise_adj — APPROVE

**Independent SSA/TBR agree: yes.** I worked out the SSA, TBR and ARGS from the forward alone before opening the adjoint, and the adjoint matches it:
- **Rates:** `L[n][i]` is rate i after n steps. The drift sum reads the pre-step `L[n][i]`. Rates that stop updating are read at their last version: `L[n][n]` in the discount loop and `L[Nmat][j]` in the B and V loops.
- **Storage:** `sum[n][i]` is stored per step and starts from `T(0)`. `B`, `V[k][i]`, `payoff[k]` and `disc[n]` are stored per iteration.
- **Branch:** `b[k]` is recorded once from `.v`.
- **Constants:** `delta` and `sqh` are plain `T`, and `Z` stays `const T` (not differentiated).
- **ARGS:** `L0 uniform; lam uniform`, and `out` is not listed.
- **Math:** only `exp` (no notes in partials.md) and `sqrt` of a constant. Every divisor is 1+δL, which stays positive on the test domain.

The adjoint also keeps a per-(n,i) copy `v[n][i] = +lam[i-n-1]` of the forward's local `v`. My SSA used `lam` directly; the copy is correct, just not needed.

**Rules:** R1 ok · R2 ok · R3 ok · R4 ok · R5 ok · R6 n/a · R7 ok · R8 ok · R9 ok
- **R1/R2:** every `L[n+1][i]`, `sum[n][i+1]`, `V[k][i+1]`, `B[j+1]`, `disc[n+1]` and `payoff[k+1]` is assigned once on each path, and no left-hand side appears on its own right-hand side. Inputs are never assigned.
- **R3:** every reverse statement uses the forward expression text unchanged. Order is mirrored: out, then disc, then the k loop (payoff, reversed V loop, `V[k][Nmat]`), then `payoff[0]`, B, `B[Nmat]`, the reversed n/i loops (L, sum, v), `sum[n][n+1]`, and finally the `L[0]` snapshot.
- **R4:** the reverse sweep reuses the recorded `b[k]`, and both branch arms are mirrored as blocks.
- **R5:** trip counts are `Nmat`, `N`, or `len[k]`. `len[k]` depends only on k and is recorded per k. All reverse loops run from n-1 down to 0 with no exit test.
- **R7:** `strike[k]` is kept as `double` because the forward declares it `double`. It is converted at the point of use as `T(strike[k])`, which mirrors the forward's `S(strike)`, so I don't count it as a violation.
- **R8:** the grep hits for bare copies are all full expressions, not copies.
- **R9:** none of `atomic`, `__shfl`, `__sync`, `#if` or `shared` appear. The registry's `shared = []` agrees.

**Signature:** `<int Nmat, class T>`, `ad<T>(&)[Nmat+40]`, `ad<T>(&)[Nmat+39]`, `const T(&)[Nmat]`, trailing `ad<T>& out`. This matches DESIGN §4.

**TBR/ARGS format:** exactly two lines with `;`-separated items. No inputs are named on the TBR line, and ARGS is in signature order with no output listed.

**Tests:**
- **Harness:** the test includes `verify.hpp` and sets no tolerance of its own. I couldn't confirm `verify.hpp` is unmodified: the search for a reference hash was blocked by the permission gate, so I have no hash to compare against.
- **Domain:** L0 in [0.03, 0.07] and lam in [0.1, 0.3]. This respects 1+δL > 0.
- **Branch coverage:** the hand-picked flat curves cover both arms of `b[k]`:
  - (0.05, 0.2): mixed in and out of the money.
  - (0.035, 0.15): mostly out of the money.
  - (0.065, 0.25): all in the money.
  - A V2/V3-only point sits exactly on the kink V₀ = 0.
- **Aliasing:** n/a, since no index is a parameter.
- **Cases:** Nmat = 1, 8 and 40.

**My run** (`cmake --build build -j`, then `ctest -R adjoint_libor_pathwise -V`):
- **V1:** max relative error 3.5e-14 (Nmat 1), 8.4e-14 (Nmat 8), 1.9e-13 (Nmat 40), 11 points each. A finite-difference step that crossed a kink would give an error far larger, so none of these points sits too close to a kink.
- **V2:** max absolute error 1.1e-15, 2.2e-15, 3.1e-15, condition factor 1.
- **V3:** ok for all three cases.
- **Totals:** 11,869 of 11,869 assertions passed, and `check_stale.py` reports "registry OK".

**Findings:** none that reject. One optional non-rule note: for Nmat = 40 the adjoint needs about 175 KB of `ad<double>` stack per thread, of which `v[Nmat][N]` is about 51 KB. That array is a redundant copy of `lam` and could be dropped by reading `lam[i-n-1]` directly in both sweeps. That is worth doing if a device run ever hits its stack limit.

**Summary for reviewer_notes:** SSA per-step rates with frozen reads L[n][n]/L[Nmat][j], recorded b[k], exact mirror; R1–R9 clean, L0/lam uniform; V1 ≤1.9e-13, V2 ≤3.1e-15, V3 ok for Nmat 1/8/40.