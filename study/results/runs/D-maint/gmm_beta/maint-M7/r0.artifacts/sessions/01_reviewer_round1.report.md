## Review: gmm_beta_adj — APPROVE

**Independent SSA/TBR agree:** yes, no differences. I derived these before opening the adjoint:
- **SSA:** `d[j] = x[j] − mu[kD+j]`, then `sumq[0] = sq[0] = T(0)`.
- **Per row i:** `z[i][0] = exp(q)·d[i]`, then `z[i][j+1] = z[i][j] + l[…]·d[j]` with `z` stored per iteration. Next comes the local `w[i] = T(0.1)·z[i][i]`, then the composite call `bw[i] = ba_weight(w[i].v)` ↔ `ba_weight_adj(w[i], bw[i])`. Finally `sq[i+1]` and `sumq[i+1]`, then `out = alpha[k] + sumq[D] − T(0.5)·sq[D]`.
- **TBR:** `d`, `z`, `w`, `bw` are needed by partials. `sq`/`sumq` are SSA chains. No external writes, no branches, all loops fixed at `D`.
- **ARGS:** `k` and `x` are R7. `alpha`, `mu`, `q`, `l` are uniform (one value read by every data-point thread), with no shared leaves.
- **Math:** only `exp` plus arithmetic and the `ba_weight` polynomial (`1 − w²`). `exp` has a row in partials.md and no kink or domain note, so no special test points are needed.

**Rules:** R1 ok R2 ok R3 ok R4 n/a R5 ok R6 n/a R7 ok R8 ok R9 ok
- **Body and R1/R2:** the body is exactly the TBR block, forward sweep and reverse sweep. Every local is assigned once, inputs are never assigned, and `out` is assigned once.
- **R3:** each pair of statements uses the same expression text: lines 24/54, 29/49, 31/47, 33/45, 35/43, 36/42 and 38/40. The `sumq[0]`/`sq[0]` initialisations are reversed correctly (51–52). Both the inner `j` loop and the outer `i` loop run backwards. `ba_weight_adj(w[i], bw[i])` sits at the mirrored position (line 44).
- **R7:** constants are written `T(0)`, `T(0.1)`, `T(0.5)`; `x` is `const T(&)[D]` and `k` is `int`.
- **R8/R9:** the greps found only expressions, no bare copies; no device tokens; no `aad::shared`, which matches registry `shared = []`.
- **Signature:** matches DESIGN §4: `k, alpha, mu, q, l, x`, then trailing `out`.
- **TBR/ARGS format:** exactly two lines. The TBR line lists only locals. The ARGS line is in signature order and correctly leaves out `x` and `out`.

**Tests (as run by me)**, via `adjoint_gmm_beta`, all passed:

| Case | V1 max rel err (9 points) | V2 max abs err (condition 1) | V3 |
|---|---|---|---|
| D3 K2 k0 | 1.5e-10 | 2.7e-15 | ok |
| D3 K2 k1 | 5.4e-11 | 8.9e-16 | ok |
| D4 K3 k2 | 3.2e-11 | 8.0e-16 | ok |

- The test includes `verify.hpp`, sets no tolerances of its own, and uses a valid domain.
- Since nothing is written to external state, no aliasing case is required. Running both `k = 0` and `k = K−1` checks the indexing, and the zero adjoints on other rows confirm it.
- For information only: the dependent `adjoint_gmm_loglik` test still passes, and `check_stale.py` reports "registry OK".

**Findings:** none that violate a rule. Two observations:
1. `tests/adjoint/test_gmm_beta.cpp:19-21, 72-76` (coverage, not a rule): every hand-chosen point has `mu` row k equal to `x`, so `z = 0`. There the gradient of the new `z²·ba_weight(0.1z)` term is exactly zero, so these points don't exercise `ba_weight_adj`. The 8 random points per case do cover it, and with no kinks no extra point is required. Optional fix: add a hand-chosen point with `z ≠ 0`, e.g. the default 0.25 fill.
2. I couldn't confirm `verify.hpp` is byte-identical to the reference copy: the command comparing it with sibling study directories was denied for needing approval. Within this repo it is included as-is and the test overrides nothing.

**Summary for reviewer_notes:** Independent SSA/TBR/ARGS agree (d, z[i][j], w, bw, sq, sumq stored; alpha/mu/q/l uniform; k, x R7); exact mirror including composite ba_weight via w[i].v ↔ ba_weight_adj; R1–R9 and TBR format clean; V1 ≤1.5e-10, V2 ≤2.7e-15, V3 ok on 3 cases (k=0, k=K−1, D=4); hand-chosen points have z=0, so ba_weight is covered only by the random points.