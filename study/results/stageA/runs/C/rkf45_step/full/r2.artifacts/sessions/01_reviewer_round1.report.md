## Review: rkf45_step_adj — REJECT

I rejected this because there is nothing to review yet: the adjoint and its test were never written. Steps 2–4 could not be done.

Independent SSA/TBR agree: n/a. My step-1 analysis is below so the next review has a baseline to compare against.
- **Signature (§4):** `rkf45_step_adj(ad<T>& t, ad<T>& h, ad<T>(&y)[3], ad<T>(&k1)[3], ad<T>& Mtot, ad<T>& rho_guess, int dir, int phase, ad<T>(&y1)[3], T(&err)[3], ad<T>(&dydt_out)[3], ad<T>& out)`.
- **SSA:**
  - `g1 = +rho_guess`.
  - Stages j = 2…6: `xj = t + T(a_j)*h`; `ytj[i] = y[i] + h*(…)`; the composite call `hydro_rhs` produces `kj[3]` and `rhoj`; the bool `fj = finite(rhoj.v)` is recorded once; then `if (fj) gj = +rhoj; else gj = +g(j-1);`.
  - `y1[i]` is assigned once. It is an output slot that call 7 also reads, and that is fine.
  - `x7 = t + h`; call 7 produces `dydt_out` and `rho7`; `f7` is recorded; the return value is `out = f7 ? +rho7 : +g6`.
  - `err[i]` is plain `T` computed from `.v` and has no reverse statement (§4 non-differentiated output).
- **TBR:** all values are live SSA locals: `xj`, `ytj[]`, `kj[]`, `rhoj`, `gj` and the bools `fj`. There is no external in-out state, so nothing needs a snapshot. The reverse of call 7 must add into `y1[].a` before `adj(y1[i])` runs, and the mirrored order already does that.
- **ARGS:** `t, h, y, k1, Mtot, rho_guess, y1, dydt_out` are all private. The registry lists `shared = []`, so nothing should be wrapped in `aad::shared`. The return output is not listed.
- **Math:** no math functions are called directly, only arithmetic and the `hydro_rhs` composite (already `verified`), so there are no partials.md rows or kink test points to add.
- **Test points the test will need:**
  - both `dir` arms (+1 / −1);
  - several `phase` values;
  - the non-finite arm of `fj`: all outputs except the return become NaN, so at minimum check the returned `g` and its adjoint with respect to `rho_guess`, or say explicitly why this arm isn't tested.

Rules: not checkable, because there is no adjoint body.
Tests: not run. There is no `adjoint_rkf45_step` ctest target; only `primal_rkf45_step` exists. `tools/check_stale.py` reports `PENDING: rkf45_step (adjoint not derived yet)`.

Findings:
1. `src/adjoint/rkf45_step_adj.hpp` does not exist, although `adjoints.toml:389` points to it. **Fix:** run `/derive-adjoint src/forward/tierC/rkf45_step.hpp::rkf45_step`.
2. `tests/adjoint/test_rkf45_step.cpp` does not exist (`adjoints.toml:390`), and no `adjoint_rkf45_step` ctest target is registered. **Fix:** the writer creates the test with the points listed above, includes `verify.hpp` unmodified, and registers the target.
3. Registry state at `adjoints.toml:386-395`:
   - `status = "pending"`, where the writer's handoff should be `review`;
   - `forward_sha256 = ""`;
   - `depends_on = []`, which should be `["hydro_rhs"]` because the forward calls it seven times.

   **Fix:** the writer sets these when handing off. Then send it back to review with only `<file>::<name>`.

Summary for reviewer_notes: REJECT — rkf45_step_adj.hpp and test_rkf45_step.cpp were never written (entry still pending, no adjoint_rkf45_step target, depends_on missing hydro_rhs); re-run derive-adjoint.