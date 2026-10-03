`gmm_beta` is re-derived, all three tests pass, and it's registered at `review` (not `verified`, nothing committed). The forward had gained the term `t = 0.1·sumq²` in its return value; the new adjoint adds the mirrored statements for it.

## gmm_beta_adj
Files: `/tmp/aad-study/D-maint-gmm_beta-maint-M3-r0/src/adjoint/gmm_beta_adj.hpp` (rewritten); `/tmp/aad-study/D-maint-gmm_beta-maint-M3-r0/adjoints.toml` (gmm_beta entry: status, verified_at, reviewer_notes, and the hash via `--update`); `/tmp/aad-study/D-maint-gmm_beta-maint-M3-r0/tests/adjoint/test_gmm_beta.cpp` unchanged, because the signature is the same and the new term is a smooth polynomial with no kinks or domain limits.
SSA:
1. `d[j] = x[j] - mu[k*D+j]` (j = 0…D-1)
2. `sumq[0] = T(0)`
3. `sq[0] = T(0)`
4. `z[i][0] = exp(q[k*D+i]) * d[i]` (i = 0…D-1)
5. `z[i][j+1] = z[i][j] + l[k*L + j(2D-j-1)/2 + (i-j-1)] * d[j]` (j = 0…i-1)
6. `sq[i+1] = sq[i] + z[i][i]*z[i][i]`
7. `sumq[i+1] = sumq[i] + q[k*D+i]`
8. `t = T(0.1) * sumq[D] * sumq[D]` (new)
9. `out = alpha[k] + sumq[D] + t - T(0.5) * sq[D]` (gains `+ t`)

The reverse sweep is the exact mirror: `adj(out)`, `adj(t)`, then the outer loop i = D-1…0, the inner loop j = i-1…0, `adj(sq[0])`, `adj(sumq[0])`, and `adj(d[j])` for j = D-1…0.
TBR: `d[j]` (stmt 1) live; `sumq[i]`, `sq[i]` and `z[i][j]` stored per iteration (R5); `t` (stmt 8) live. Stmt 8 reads `sumq[D]`, which is never overwritten (R1). No external state is written, so there are no snapshots (R6 n/a). I removed the trailing prose item ("no external state written, no snapshot") that the previous review flagged as a format finding.
Args: alpha: uniform, mu: uniform, q: uniform, l: uniform (k and x are R7; out is the return output and not listed).
Depends on: none
Tests: V1 max rel err 3.50e-11 / 6.30e-11 / 4.49e-11 | V2 max abs err 7.11e-15 / 8.88e-16 / 1.22e-15 (condition factor 1) | V3 ok on all three cases (D3 K2 k0, D3 K2 k1, D4 K3 k2)
Status: review
Judgement calls:
- **Blanked fields:** I set `verified_at` and `reviewer_notes` to `""`, since both described the approval of the previous adjoint. No other `review` entry in the file shows what to do here.
- **ARGS classes:** I kept the four parameter arrays as *uniform*, as in the previously approved entry. Under DESIGN §8 they are one parameter set read by every data-point thread. `gmm_log_wishart` marks its `q`/`l` private, but it runs one thread per component, so it isn't a conflicting precedent.
- **Constant initialisers:** `sumq[0] = T(0)` / `sq[0] = T(0)` and their mirrors stay as before ("T(0) init mirrored per precedent" in the old review).

Registry: before `--update`, `check_stale.py` reported `STALE: gmm_beta` and `STALE (transitive): gmm_loglik`. Afterwards it prints `registry OK`, so `gmm_loglik` is no longer flagged. However, its `verified` status was approved against the old `gmm_beta`, and its adjoint calls `gmm_beta_adj`. Its tests pass against the new adjoint (V1 ≤ 2.38e-10, V2 ≤ 8.88e-16, V3 ok on both cases), but whether it needs re-review is your call. I did not touch it.