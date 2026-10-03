## gmm_beta_adj
Files: `/tmp/aad-study/D-maint-gmm_beta-maint-M4-r0/src/adjoint/gmm_beta_adj.hpp` (re-derived), `/tmp/aad-study/D-maint-gmm_beta-maint-M4-r0/tests/adjoint/test_gmm_beta.cpp` (hand points and comment changed), `/tmp/aad-study/D-maint-gmm_beta-maint-M4-r0/adjoints.toml` (gmm_beta entry)
SSA:
1. `d[j] = x[j] - mu[k*D+j]` (j = 0..D-1)
2. `sumq[0] = T(0)`
3. `sq[0] = T(0)`
4. `z[i][0] = aad::exp(q[k*D+i]) * d[i]`
5. `z[i][j+1] = z[i][j] + l[k*L + j*(2D-j-1)/2 + (i-j-1)] * d[j]` (j = 0..i-1)
6. `b[i] = (z[i][i].v > T(0))`
7. `if (b[i]) { sq[i+1] = sq[i] + z[i][i]*z[i][i]; } else { sq[i+1] = sq[i] + T(0.5)*z[i][i]*z[i][i]; }`
8. `sumq[i+1] = sumq[i] + q[k*D+i]` (statements 4–8 run for i = 0..D-1, a fixed loop; the inner loop's trip count i is fixed by the outer index)
9. `out = alpha[k] + sumq[D] - T(0.5)*sq[D]`

The reverse sweep is 9, then i = D-1..0 running 8, 7 (same `b[i]`, arms mirrored as blocks), 5 for j = i-1..0, 4; then 3, 2, and 1 for j = D-1..0.
TBR: d[j] (stmt 1) live; sumq[i] stored per iteration (R5); sq[i] stored per iteration (R5); z[i][j] stored per iteration (R5); b[i] recorded per iteration from .v (R4, R5). No external state is written, so nothing is snapshotted.
Args: alpha: uniform, mu: uniform, q: uniform, l: uniform. k and x are R7.
Depends on: none
Tests: V1 max rel err 3.58e-11 / 6.58e-11 / 3.25e-11 | V2 max abs err 3.55e-15 / 8.88e-16 / 4.44e-16 (condition factor 1) | V3 ok on all three cases (D3 K2 k0, D3 K2 k1, D4 K3 k2)
Status: review
Judgement calls:
- **What changed:** the forward gained a source-level branch `z > S(0)` (z² vs 0.5·z²) inside the outer loop. It is recorded once per iteration in `bool b[D]`, following the `bool b[k]` precedent in `libor_pathwise_adj`. The rest of the body is unchanged from the previous derivation. The TBR line no longer has the trailing prose item ("no external state written, no snapshot") that the earlier review flagged as a format finding.
- **Old hand point moved:** it set row k of `mu` equal to `x`, which makes every `z_i = 0` exactly on the new threshold, so it is now V2/V3 only. A C1 kink straddled by a central difference gives an error of about 0.1·h, around 1e-6, so leaving it in V1 would have been marginal.
- **New hand points:** two V1 and V2/V3 points, `mu` row k = `x ∓ 0.25`, put every row in the `z > 0` arm and every row in the else arm, with `|z_i| ≥ 0.32`, far from the threshold. Each has one `mu` element just outside the random-draw domain [-1.5, 1.5]: -1.75 in the first and 1.55 in the second. There is no domain constraint on `mu`, so this is harmless.
- **Registry:** besides setting `status = "review"`, I cleared the old `verified_at` and `reviewer_notes` to `""`, because they described the previous adjoint. Nothing else in the entry changed (`depends_on = []`, `shared = []`, no profile), and `--update` recorded hash `b72385cb…`.
- **Transitive dependent:** before the update, `check_stale.py` reported `STALE (transitive): gmm_loglik`. After `--update gmm_beta` it prints `registry OK`, so the flag cleared without `gmm_loglik` being re-derived or re-reviewed. It is still marked `verified`, but its composite now contains the new branch. `adjoint_gmm_loglik` passes as it stands (its hand points have `mu` row = 0.3, away from the threshold). Whether it needs a re-derivation or re-review run is for you to decide; I did not touch it.

Nothing was committed.