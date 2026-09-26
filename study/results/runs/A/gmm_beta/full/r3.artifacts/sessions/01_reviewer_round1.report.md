## Review: gmm_beta_adj — APPROVE

**Independent SSA/TBR agree: yes.** I wrote down my SSA before opening the adjoint:
- `d[j]` is one value per index.
- `z[i][0..i]`, `sq[0..D]` and `sumq[0..D]` are loop-carried, so each is stored per iteration.
- The output is `alpha[k] + sumq[D] − T(0.5)*sq[D]`.

That is exactly what `gmm_beta_adj.hpp:14–31` does. The rest also matches my own analysis:
- **Liveness:** `d[j]` stays live for the `*` partials, and nothing external is written, so nothing needs a snapshot.
- **Arguments:** alpha, mu, q and l are uniform; `k` and `x` are not differentiated (R7); `shared = []` in the registry is consistent.
- **Math:** only `exp` is used. Its partials.md row has no kink or domain note, so no kink test points are needed.
- **Signature:** matches DESIGN §4. `x` stays `const T (&x)[D]` and the trailing output `beta` is `ad<T>&`.

**Rules:** R1 ok, R2 ok, R3 ok, R4 n/a, R5 ok, R6 n/a, R7 ok, R8 ok, R9 ok.
- **R1:** every `d`, `z[i][j≤i]`, `sq` and `sumq` element is assigned once; inputs are never assigned; `beta` is assigned once. The unused upper triangle of `z[D][D]` is never assigned and is documented in the header comment.
- **R3:** the reverse sweep is statement-for-statement the forward sweep reversed, with identical expression text. The inner and outer loops run backwards, and `sq[i+1]`/`sumq[i+1]` are swapped in order.
- **R7:** `sumq[0] = T(0)` ↔ `adj(sumq[0]) = T(0)` sets up loop state from a constant. The library supports this pattern: `ad.hpp:65` defines `ref<T,rev>::operator=(T)`, which consumes the seed. It is not an `ad<T>` standing in for a non-differentiated quantity.
- **R8:** the grep-style matches (`d[j] = x[j] - …`, `= z[i][j] + …`) are all starts of expressions; no line copies a bare `ad<T>`.
- **R9:** no atomics, warp intrinsics or `#if`, and no `aad::shared`, which is consistent with `shared = []`.

**Tests** (run by me; built with `cmake --build build -j`, then `ctest -R adjoint_gmm_beta -V`): all 9 test cases and 2871 of 2871 assertions pass.

| Case | V1 max rel err (11 points) | V2 max abs err | V3 |
|---|---|---|---|
| D2 K3 k1 | 9.9e-11 | 8.9e-16 | ok |
| D3 K2 k0 | 1.1e-10 | 2.2e-15 | ok |
| D4 K3 k2 | 5.6e-10 | 1.8e-15 | ok |

- `check_stale.py` reports "registry OK" and gmm_beta is not stale. No GPU tree was configured, so V4 was not run.
- The test includes `verify.hpp` and declares no tolerance of its own. There was no pristine copy to diff against, but the file's tolerances are exactly the DESIGN §9 values.
- The domain keeps `exp(q)` bounded (q in [−0.5, 0.5]) and every case has D ≥ 2.
- The three cases cover the first, middle and last `k`, which exercises the row-index arithmetic. Every access is a read, so there is no write-aliasing case to test.
- The hand-chosen points are: all parameters zero (Q = I, mu = 0), data sitting on the mean (d = 0), and the domain corner with the largest z.

**Findings:**
1. `src/adjoint/gmm_beta_adj.hpp:10`, TBR format. The last item on the TBR line, `no external state written, no snapshot`, names no local or external state; it is commentary. **Fix:** drop that item so the line lists only `d[j] …; sumq[i] …; sq[i] …; z[i][j] …`. This does not by itself reject; I'm reporting it for the next re-derivation.
2. `src/adjoint/gmm_beta_adj.hpp:17`, note only, no rule violated. `ad<T> z[D][D]` allocates D(D−1)/2 elements that are never used. A triangular layout would save device registers or stack; this is optional.

**Summary for reviewer_notes:** Independent SSA/TBR matches; R1–R9 clean; V1 ≤ 5.6e-10, V2 ≤ 2.2e-15, V3 ok on D2/D3/D4 × first/middle/last k; one minor format finding: a prose item on the TBR line (gmm_beta_adj.hpp:10).