## Review: evolve_step_adj — APPROVE

I'm approving: R1–R9 all hold and V1–V3 pass. Three things still need follow-up. First, on the status = 2 ("bad function") exit the adjoint gives NaN input adjoints where the true derivative is finite. Second, the status = 1 (failure) exit has no test point. Third, the TBR comment line has a format problem.

**Independent SSA/TBR agree: yes.** Before opening the adjoint I derived the signature, the per-attempt storage of step, clip bool, density, `y1` and `d1`, the recorded trip count `n` and exit kind, and one `rkf45_step_adj` call per attempt. Every attempt needs that call because the returned density is threaded through rejected attempts too. The adjoint matches all of this.
- The writer also stores the clipped step `hc[i]` and `tn[i]` per attempt, and plain-`T` value views for the composite calls. This follows the verified `rkf45_step_adj`, so it is not a finding.
- No external state; all arguments private (host-only).
- The only differentiated math is `+` and `-`. `abs` appears only on plain `T`.
- A retried step `hs[i+1] = T(hn[i])` is a constant in an `ad<T>` slot. That is an exact mirror of the forward's `S(hn)`, and verified `eos_density_adj` does the same (`df[0] = T(0)`).

**Rules:** R1 ok · R2 ok · R3 ok · R4 ok · R5 ok · R6 n/a · R7 ok · R8 ok · R9 ok
- **R3:** checked statement by statement. The top-level, per-attempt, prelude and `dt`/`gr` statements are all mirrored in reverse order, and both composite calls use the callees' argument order.
- **R5:** host-only form. Deques get one `emplace_back()` per iteration before assignment, `n = i + 1` is recorded at the break, and the reverse loop runs `n-1 … 0` with no exit test.
- **R8/R9 greps:** every `= x;` / `= x[` hit is a `+x`, a `.v` read or a plain-`T` value array. No `atomic`, `__shfl`, `__sync` or `#if` tokens. The registry's `shared` list is empty and nothing is wrapped.
- **Format:** signature matches DESIGN §4 (`T& h_next`, `int& status`, trailing `out`, `AAD_HOST`). There are exactly two comment lines. The ARGS line is in signature order and omits `out`. It includes `t`, a scalar output slot but not the return value; that is consistent with the array output slots, so it is not a finding.

**Tests (run by me):** `ctest -R adjoint_evolve_step -V`: 8 cases (dir ±1, reuse 0/1, clipped/unclipped, phases 0, 1, 2, 5, 6), 14438/14438 assertions pass.
- V1: max relative error 3.96e-10 – 3.56e-9.
- V2: max absolute error 3.9e-16 – 8.9e-15, condition factor 1.
- V3: ok in all 8 cases.
- The callee tests (`hydro_rhs`, `rkf45_step`, `rkf45_hnew`) pass, and `check_stale.py` reports "registry OK".
- The test includes `verify.hpp` and sets no tolerance of its own. I could not hash-check `verify.hpp` against a reference copy: that command needed approval and was denied.
- Hand-chosen points: V1 at dt < 0, `dydt_in = 0` and `rho_guess = -1`, and ≥ 10 FD steps from the clip switch. V2/V3 at the exact tie h == t1 − t0, at retries with n ≥ 3, and at clipped-then-retried and accepted-unclipped steps. With retries, V1 is limited to points that are accepted on the first attempt; the test comment explains why. No aliasing case is needed because there are no index parameters.

**Findings:**
1. **src/adjoint/evolve_step_adj.hpp:34 — TBR format finding.**
   - The `h_next, status (stmts 18, 19, 37, 40) …` item names output arguments; the TBR line may list only locals and external state.
   - Several items carry prose beyond the `;`-separated form: ", values recomputed identically by …", ", forward sweep only", ", no reverse statement".
   - The "stmt N" numbers match nothing in the code.
   - Fix: drop the `h_next, status` item, cut each item to `name (stmt) live|stored per iteration (R5)|recorded (R4/R5)`, and drop the numbers or make them match.
2. **Not tested: status = 2 exits** (`bbad0` at :76/:130, `bbad[n-1]` at :111/:137).
   - The mirrored `hydro_rhs_adj` / `rkf45_step_adj` evaluate partials at NaN values. `ad` propagation has no zero-`bar` short-circuit (I checked `include/aad/`), so input adjoints such as `y0.a`, `t0.a`, `Mtot.a` and `rho_guess.a` become NaN.
   - The dual tangent of the outputs on this path (y = y0, t = t0, out = `rho_guess` or `r`) is finite. So on this reachable error path the adjoint disagrees with forward mode.
   - The already-verified `rkf45_step_adj` shares this behaviour, and the R3 mirror is required, so this adjoint cannot fix it. The only place it is written down is the test comment (:37–39).
   - Fix: state in the forward docs above `// AAD-FORWARD-BEGIN evolve_step` (the hash is unaffected) that derivatives are undefined when status = 2. Consider a library-level zero-`bar` guard, which is a separate DESIGN change.
3. **tests/adjoint/test_evolve_step.cpp:39–40 — status = 1 exit has no hand point.**
   - Its reverse sweep is the same as the accepted path (nothing in the reverse depends on `brej`), so the risk is low.
   - It looks reachable. With `eps_rel = 0`, D = 1e-15 sits far below the rounding floor of the error estimate. The step should then shrink until t + hn == t.
   - Fix: add a V2/V3 point with `eps_rel = 0` (or 1e-20).

**Summary for reviewer_notes:** APPROVE — SSA/TBR/mirror agree with independent derivation, R1–R9 ok (host-only deque loop, recorded n/bf/bbad/bret, composite calls per rkf45_step_adj precedent); V1 ≤3.6e-9, V2 ≤8.9e-15, V3 ok on 8 cases; TBR-line format finding (outputs h_next/status listed, extra prose); status=2 path yields NaN input adjoints via 0·NaN in callee adjoints (undocumented in forward, untested); status=1 path untested (likely reachable with eps_rel=0); verify.hpp not hash-checked (permission blocked).