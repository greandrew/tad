## Review: rkf45_step_adj — APPROVE

**Independent SSA/TBR agree: yes.** Before opening the adjoint I derived the following from the forward alone:
- **SSA:** stage times x_j = t + T(a_j)·h; stage states yt_j[i]; composite `hydro_rhs` giving k_j[3] and rho_j.
- **Recorded bools:** six, b_j = finite(rho_j.v).
- **Guess chain:** g_j = b_j ? +rho_j : +g_{j−1}.
- **Outputs:** y1[i] once, then read by the 7th call; dydt_out filled by the 7th call; err from `.v` with no reverse statement; out = +g_last.
- **Storage:** none needed. The i-loops are constant-index and independent, so there are no snapshots.
- **ARGS:** all private (t, h, y, k1, Mtot, rho_guess, y1, dydt_out); `shared = []`. No direct math calls; the only kinks are inside the callee.

The adjoint matches this. The only difference is harmless: it copies the input into `g0 = +rho_guess` (mirrored by `adj(g0) = +rho_guess`) where I would have used `rho_guess` directly.

**Rules:** R1 ok · R2 ok · R3 ok · R4 ok · R5 ok (fixed trip count 3, reversed 2…0) · R6 n/a · R7 ok · R8 ok · R9 ok (no device tokens, no `shared`; the registry has none)

- **R3:** every reverse statement is the forward text with `adj()` on the left, and each `hydro_rhs_adj(t_j, yt_j, Mtot, g_{j−1}, dir, phase, k_j, rho_j)` sits at the mirrored position.
  - The plain-`T` value views (`yt2_v[i] = yt2[i].v`) are forward-only R7 computations.
  - The element copies `k2[i] = k2_v[i]` and `dydt_out[i] = dydt_v[i]` go through `ad<T>::operator=(T)`, which sets only the value and leaves `.a` alone. So the caller's seed on `dydt_out` survives until `hydro_rhs_adj` consumes it.
  - I accept these copies as the value half of `ad<T> u = g(...)` for an array output. No earlier adjoint has used this pattern (array-input views do have a precedent in `gmm_loglik_adj`).
- **R8 grep:** the hits are all expression right-hand sides, or plain-`T` sources such as `k2_v[i]`.
- **Signature:** the order is t, h, y, k1, Mtot, rho_guess, dir, phase, y1, `T (&err)[3]`, dydt_out, out, as DESIGN.md §4 requires.
- **Liveness in the reverse sweep:** every value the reverse sweep reads (y1, g5, yt_j, the k_j arrays) is an SSA value that is never overwritten. y1's seed plus what the 7th call accumulates into it is consumed by `adj(y1[i])` after the call, which is correct.

**Tests (run by me):**
- Build clean; `adjoint_rkf45_step` passed (26124 assertions). Cases: 7 phases × both `dir` values, plus a below-P0 surface case for both `dir` values.
- **V1:** max relative error 1.5e-8 (Fe liquid below P0); every other case is at or below 1.0e-8.
- **V2:** passes on every case with condition factor ≤ 1.18. The absolute error of about 1e36 only reflects the outputs' power-of-two unit factors; the check asserted is err ≤ 1e-12·scale.
- **V3:** ok on all 16 cases.
- `check_stale.py`: registry OK.
- The test includes `verify.hpp` and sets no tolerance of its own. The file's mtime (10:32) is earlier than all of this run's files, so the writer didn't touch it. h > 0 across the domain, and indices are not parameters, so no aliasing case is needed.

**Findings:**
1. `src/adjoint/rkf45_step_adj.hpp:24` — **format** (TBR block). The TBR line names argument slots, which are not locals or external state:
   - `y1[i] (stmt 61) output slot written once, live`
   - `dydt_out[i] (stmt 64) output slot written once`
   - `err[i] (stmt 67) R7 output, forward sweep only`

   It also ends with a prose item: `no external state updated in place, no snapshot`. **Fix:** drop those four items; the line should list only locals (constants, g0…g6, t2…t7, yt_j, the `_v` views, k_j, rho_j, bf2…bf7). This does not reject on its own.
2. Coverage note, not a violation: the false arms of bf2…bf7 are never tested. Reaching one needs a NaN stage density, which also makes y1 and dydt_out NaN, so no driver can compare the outputs; the test header documents this. The false arms are textually trivial mirrors (`adj(g_j) = +g_{j−1}`).

**Summary for reviewer_notes:** Exact mirror of rkf45_step: six finite-guess selections recorded in bf2…bf7 with `+x` arms; `hydro_rhs` called on value views, with `hydro_rhs_adj` at mirrored positions (array outputs filled by value-only element copies, seeds kept); err computed from `.v` only. V1 max 1.5e-8 over 7 phases × both `dir` values plus a below-P0 surface case, V2 (condition factor ≤ 1.18) and V3 all pass; one format finding (TBR line lists output slots y1/dydt_out/err and a trailing prose item).